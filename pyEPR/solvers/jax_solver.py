"""
Hardware-agnostic JAX FP64 Simultaneous Hermite-DVR, multi-device, and
differentiable EPR solver.

Runs transparently on CPU, CUDA (including CUDA 13+), AMD ROCm, or TPU using
standard ``jax`` and ``jax.sharding`` SPMD APIs with strict ``float64``
precision (``jax_enable_x64=True``).  Supports:

* Single-device matrix-free Block-Davidson & dense ``eigh`` diagonalization
* Multi-device batch sweeps via ``jax.vmap`` + ``NamedSharding``
* Optional multi-device dense eigensolve via ``jaxmg`` / ``cuSOLVERMp`` if installed
* Exact Hellmann-Feynman gradients (``epr_value_and_grad``) and L-BFGS-B
  closed-loop parameter optimization (Issue #59)
"""
# pylint: disable=invalid-name

from __future__ import annotations

import math
from functools import partial
from typing import Callable, Dict, Optional, Sequence, Tuple, Union

import numpy as np
from scipy.optimize import minimize

from ..calcs.constants import Planck as h
from ..calcs.constants import fluxQ
from ..calcs.dvr_solver import (
    _required_bare_states,
    hermite_dvr_1d,
    identify_dressed_states,
    normalize_fock_trunc,
)

__all__ = [
    "batch_epr_diagonalization",
    "epr_grad",
    "epr_value_and_grad",
    "jax_dvr_diagonalization",
    "optimize_epr_parameters",
]


def _require_jax():
    """Import JAX lazily and enable FP64 precision."""
    try:
        import jax  # pylint: disable=import-error,import-outside-toplevel
        import jax.numpy as jnp  # pylint: disable=import-error,import-outside-toplevel
        from jax.sharding import (  # pylint: disable=import-error,import-outside-toplevel
            Mesh,
            NamedSharding,
            PartitionSpec,
        )

        jax.config.update("jax_enable_x64", True)
        return jax, jnp, Mesh, NamedSharding, PartitionSpec
    except Exception as exc:
        raise ImportError(
            "JAX is required for the pyEPR JAX solver. Install it with "
            "`pip install 'pyEPR-quantum[jax]'` (or `pip install 'jax[cuda13]'` "
            "for CUDA GPUs)."
        ) from exc


def _jax_taylor_cos(x, cos_trunc: int, jnp):
    """Horner Taylor series matching ``MatrixOps.cos_approx`` in JAX FP64."""
    order = int(cos_trunc)
    if order < 2:
        return jnp.zeros_like(x, dtype=jnp.float64)
    x2 = x * x
    coeffs = [
        ((-1.0) ** i) / float(math.factorial(2 * i)) for i in range(2, order + 1)
    ]
    acc = jnp.full_like(x2, coeffs[-1], dtype=jnp.float64)
    for c in reversed(coeffs[:-1]):
        acc = acc * x2 + c
    return acc * (x2 * x2)


def _jax_full_cos(x, jnp):
    """Exact cosine correction ``cos(x) - 1 + x**2 / 2`` in JAX FP64."""
    return jnp.cos(x) - 1.0 + 0.5 * (x * x)


def _resolve_jax_nl_fns(
    n_juncs: int,
    cos_trunc: int,
    use_full_cos: bool,
    non_linear_potential,
    jnp,
):
    """Resolve JAX-traceable vectorized nonlinear potentials per junction."""
    if non_linear_potential is None:
        if use_full_cos:
            return (lambda x: _jax_full_cos(x, jnp),) * n_juncs
        return (lambda x: _jax_taylor_cos(x, cos_trunc, jnp),) * n_juncs

    pot_list = (
        list(non_linear_potential)
        if isinstance(non_linear_potential, (list, tuple))
        else [non_linear_potential] * n_juncs
    )
    if len(pot_list) != n_juncs:
        raise ValueError(f"Expected {n_juncs} potentials, got {len(pot_list)}.")

    resolved = []
    for fn in pot_list:
        if hasattr(fn, "_epr_jax_nl"):
            resolved.append(fn._epr_jax_nl)
            continue
        spec = getattr(fn, "_epr_potential_spec", None)
        if spec is not None:
            if spec.get("kind") == "cos_full":
                resolved.append(lambda x: _jax_full_cos(x, jnp))
                continue
            v_fn = spec["V"]
            phi_min = spec["phi_min"]
            v0 = spec["V0"]
            vpp = spec["Vpp"]
            abs_vpp = spec["abs_Vpp"]
            if v_fn is np.cos:
                v_fn = jnp.cos
            elif v_fn is np.sin:
                v_fn = jnp.sin

            def _make_fn(vf=v_fn, pm=phi_min, c0=v0, c2=vpp, ca=abs_vpp):
                return lambda arr: (vf(pm + arr) - c0 - 0.5 * c2 * (arr * arr)) / ca

            resolved.append(_make_fn())
            continue
        raise TypeError(
            "Custom non_linear_potential for solver='jax' must carry JAX/scalar "
            "potential metadata (from make_nonlinear_potential, cos_full_correction, "
            "or pyEPR.calcs.potentials)."
        )
    return tuple(resolved)


def _jax_tucker(X, dims: Tuple[int, ...], mats, jnp):
    """Apply 1D orthogonal mode factors along every axis in JAX FP64."""
    D, B = X.shape
    out = X
    left = 1
    for n_m, mat in zip(dims, mats):
        right = (D // (left * n_m)) * B
        out = jnp.matmul(mat, out.reshape((left, n_m, right)))
        left *= n_m
    return out.reshape((D, B))


def _build_lin_and_vgrid_jax(
    freqs_hz,
    ljs_h,
    phi_zpf,
    dims: Tuple[int, ...],
    lams_np: Tuple[np.ndarray, ...],
    nl_fns,
    jnp,
):
    """Construct flat ``E_lin`` and ``V_grid`` arrays in JAX FP64."""
    n_modes = len(dims)
    n_juncs = phi_zpf.shape[1]
    e_lin = jnp.zeros(dims, dtype=jnp.float64)
    for m, n_m in enumerate(dims):
        shape = [1] * n_modes
        shape[m] = n_m
        e_lin = e_lin + (freqs_hz[m] * jnp.arange(n_m, dtype=jnp.float64)).reshape(shape)

    fjs_hz = (fluxQ ** 2 / ljs_h) / h
    v_grid = jnp.zeros(dims, dtype=jnp.float64)
    lams_jnp = [jnp.asarray(lam, dtype=jnp.float64) for lam in lams_np]

    for j in range(n_juncs):
        phi_grid = jnp.zeros(dims, dtype=jnp.float64)
        for m in range(n_modes):
            shape = [1] * n_modes
            shape[m] = dims[m]
            phi_grid = phi_grid + (phi_zpf[m, j] * lams_jnp[m]).reshape(shape)
        v_grid = v_grid - fjs_hz[j] * nl_fns[j](phi_grid)

    return e_lin.reshape((-1,)), v_grid.reshape((-1,))


def _jax_block_davidson(
    matmat_fn,
    h_diag_np: np.ndarray,
    dim: int,
    k: int,
    init_indices: Optional[np.ndarray],
    tol: float,
    max_iter: int,
    jnp,
):
    """Preconditioned Block-Davidson in JAX FP64 using JIT-compiled matmat."""
    diag_scale = max(float(np.max(np.abs(h_diag_np))), 1.0)
    precond_floor = 1e-3 * diag_scale
    max_subspace = min(dim, max(4 * k, k + 48))
    max_subspace = max(max_subspace, min(dim, k + 12))
    block_size = max(8, min(24, (max_subspace - k) // 2))

    order = np.argsort(h_diag_np, kind="mergesort")
    n_init = min(dim, max(k + 8, min(max_subspace // 2, k + 16)))
    chosen = list(order[:n_init])
    if init_indices is not None:
        seen = set(chosen)
        for idx in init_indices:
            idx_i = int(idx)
            if idx_i not in seen and 0 <= idx_i < dim:
                chosen.append(idx_i)
                seen.add(idx_i)
        if len(chosen) > max_subspace - block_size:
            chosen = chosen[: max(k + 4, max_subspace - block_size)]

    V_np = np.zeros((dim, len(chosen)), dtype=np.float64)
    for c, r in enumerate(chosen):
        V_np[r, c] = 1.0
    V = jnp.asarray(V_np, dtype=jnp.float64)
    W = matmat_fn(V)
    H_diag_j = jnp.asarray(h_diag_np, dtype=jnp.float64)

    theta = None
    U = None
    ptr = n_init
    for _it in range(max_iter):
        H_sub = V.T @ W
        H_sub = 0.5 * (H_sub + H_sub.T)
        evals_sub, Y = jnp.linalg.eigh(H_sub)
        theta = evals_sub[:k]
        Y_k = Y[:, :k]
        U = V @ Y_k
        HU = W @ Y_k
        R = HU - U * theta[None, :]
        res_norms = jnp.linalg.norm(R, axis=0) / jnp.maximum(jnp.abs(theta), 1.0)
        res_np = np.asarray(res_norms)
        if float(np.max(res_np)) < tol:
            return np.asarray(theta), np.asarray(U)

        active = np.where(res_np >= tol)[0][:block_size]
        theta_act = theta[jnp.asarray(active)]
        denom = H_diag_j[:, None] - theta_act[None, :]
        denom = jnp.where(
            jnp.abs(denom) < precond_floor,
            jnp.where(denom >= 0.0, precond_floor, -precond_floor),
            denom,
        )
        T_new = -R[:, jnp.asarray(active)] / denom

        if V.shape[1] + T_new.shape[1] > max_subspace:
            n_keep = min(V.shape[1], max(k + 8, min(max_subspace // 2, k + 16)))
            Y_keep = Y[:, :n_keep]
            V = V @ Y_keep
            W = W @ Y_keep
            V, R_qr = jnp.linalg.qr(V, mode="reduced")
            W = jnp.linalg.solve(R_qr.T, W.T).T

        # Two-pass DGKS orthogonalization on device
        T_new = T_new - V @ (V.T @ T_new)
        T_new = T_new - V @ (V.T @ T_new)
        norms = np.asarray(jnp.linalg.norm(T_new, axis=0))
        keep = norms > 1e-12
        if not np.any(keep):
            injected = False
            while ptr < dim:
                cand = int(order[ptr])
                ptr += 1
                e_cand = jnp.zeros((dim, 1), dtype=jnp.float64).at[cand, 0].set(1.0)
                e_cand = e_cand - V @ (V.T @ e_cand)
                e_cand = e_cand - V @ (V.T @ e_cand)
                n_e = float(jnp.linalg.norm(e_cand))
                if n_e > 1e-10:
                    Q_add = e_cand / n_e
                    injected = True
                    break
            if not injected:
                break
        else:
            T_kept = T_new[:, jnp.asarray(keep)]
            T_kept = T_kept / jnp.linalg.norm(T_kept, axis=0)
            Q_add, _ = jnp.linalg.qr(T_kept, mode="reduced")
            Q_add = Q_add - V @ (V.T @ Q_add)
            norms2 = np.asarray(jnp.linalg.norm(Q_add, axis=0))
            keep2 = norms2 > 1e-10
            if not np.any(keep2):
                break
            Q_add = Q_add[:, jnp.asarray(keep2)]
            Q_add = Q_add / jnp.linalg.norm(Q_add, axis=0)
            Q_add, _ = jnp.linalg.qr(Q_add, mode="reduced")

        W_add = matmat_fn(Q_add)
        V = jnp.concatenate([V, Q_add], axis=1)
        W = jnp.concatenate([W, W_add], axis=1)

    return np.asarray(theta), np.asarray(U)


def jax_dvr_diagonalization(
    freqs,
    Ljs,
    phi_zpf,
    cos_trunc: int = 8,
    fock_trunc: Union[int, Sequence[int]] = 9,
    use_full_cos: bool = False,
    non_linear_potential=None,
    chi_prime: bool = False,
    dense_threshold: int = 512,
    assignment: str = "hungarian",
    tol: float = 1e-11,
    multi_gpu_dense: bool = False,
):
    """Diagonalize the EPR Hamiltonian on CPU/GPU/TPU via JAX FP64 Hermite-DVR.

    Parameters
    ----------
    freqs : array-like
        Linearized eigenmode frequencies in **GHz**, length ``M``.
    Ljs : array-like
        Junction inductances in **Henries**, length ``J``.
    phi_zpf : array-like
        Reduced zero-point phase fluctuations, shape ``(M, J)``.
    cos_trunc : int, optional
        Taylor truncation order when ``use_full_cos=False``.  Default ``8``.
    fock_trunc : int or sequence of int, optional
        Uniform or per-mode Fock space truncation.  Default ``9``.
    use_full_cos : bool, optional
        Use exact cosine correction.  Default ``False``.
    non_linear_potential : callable or sequence of callable, optional
        Optional custom nonlinear potential(s).
    chi_prime : bool, optional
        Return 3-photon Kerr matrix as third output.  Default ``False``.
    dense_threshold : int, optional
        Use dense ``jnp.linalg.eigh`` when ``D <= dense_threshold``.  Default ``512``.
    assignment : {"hungarian", "greedy"}, optional
        State-labeling algorithm.  Default ``"hungarian"``.
    tol : float, optional
        Davidson residual tolerance.  Default ``1e-11``.
    multi_gpu_dense : bool, optional
        If ``True`` and ``jaxmg`` (cuSOLVERMp) is installed with multiple devices,
        use distributed dense ``eigh`` for large dense problems.

    Returns
    -------
    f_ND : numpy.ndarray
        Dressed mode frequencies in **Hz**.
    chi_ND : numpy.ndarray
        Cross-Kerr / anharmonicity matrix in **MHz** (positive = red shift).
    """
    jax, jnp, Mesh, NamedSharding, PartitionSpec = _require_jax()

    freqs_arr = np.asarray(freqs, dtype=np.float64)
    ljs_arr = np.asarray(Ljs, dtype=np.float64)
    phi_arr = np.asarray(phi_zpf, dtype=np.float64)
    assert np.all(freqs_arr < 1e6), "Please input the frequencies in GHz."
    assert np.all(ljs_arr < 1e-3), "Please input the inductances in Henries."

    n_modes = len(freqs_arr)
    min_req = 4 if chi_prime else 3
    dims = normalize_fock_trunc(fock_trunc, n_modes, min_levels=min_req)
    dim = int(math.prod(dims))
    n_juncs = len(ljs_arr)

    lams_np, qs_np = zip(*(hermite_dvr_1d(n_m) for n_m in dims))
    Qs_jnp = tuple(jnp.asarray(q, dtype=jnp.float64) for q in qs_np)
    QTs_jnp = tuple(jnp.asarray(q.T, dtype=jnp.float64) for q in qs_np)
    Qsq_jnp = tuple(jnp.asarray(q * q, dtype=jnp.float64) for q in qs_np)

    nl_fns = _resolve_jax_nl_fns(
        n_juncs, cos_trunc=cos_trunc, use_full_cos=use_full_cos,
        non_linear_potential=non_linear_potential, jnp=jnp,
    )
    e_lin_j, v_grid_j = _build_lin_and_vgrid_jax(
        jnp.asarray(freqs_arr * 1e9, dtype=jnp.float64),
        jnp.asarray(ljs_arr, dtype=jnp.float64),
        jnp.asarray(phi_arr, dtype=jnp.float64),
        dims, lams_np, nl_fns, jnp,
    )

    # Shard outer vector layout across devices if >1 GPU and dim is large & divisible
    devices = jax.devices()
    use_shard = (
        len(devices) > 1
        and dim > dense_threshold
        and (dim % len(devices) == 0)
    )
    if use_shard:
        mesh = Mesh(np.array(devices), ("dev",))
        vec_sharding = NamedSharding(mesh, PartitionSpec("dev", None))
        v_grid_sharding = NamedSharding(mesh, PartitionSpec("dev"))
        e_lin_j = jax.device_put(e_lin_j, v_grid_sharding)
        v_grid_j = jax.device_put(v_grid_j, v_grid_sharding)
    else:
        vec_sharding = None

    @jax.jit
    def matmat_jit(X):
        T = _jax_tucker(X, dims, QTs_jnp, jnp)
        T = T * v_grid_j[:, None]
        T = _jax_tucker(T, dims, Qs_jnp, jnp)
        return T + e_lin_j[:, None] * X

    if dim <= dense_threshold:
        eye = jnp.eye(dim, dtype=jnp.float64)
        H_raw = matmat_jit(eye)
        H_dense = 0.5 * (H_raw + H_raw.T)
        if multi_gpu_dense and len(devices) > 1:
            try:
                import jaxmg  # pylint: disable=import-error,import-outside-toplevel

                evals_j, evecs_j = jaxmg.eigh(H_dense)
            except (ImportError, AttributeError):
                evals_j, evecs_j = jnp.linalg.eigh(H_dense)
        else:
            evals_j, evecs_j = jnp.linalg.eigh(H_dense)
        evals_np = np.asarray(evals_j)
        evecs_np = np.asarray(evecs_j)
    else:
        @jax.jit
        def exact_diag_jit():
            return e_lin_j + _jax_tucker(v_grid_j[:, None], dims, Qsq_jnp, jnp)[:, 0]

        h_diag_np = np.asarray(exact_diag_jit())
        idx_vac, idx_1, idx_2, idx_3 = _required_bare_states(dims, chi_prime=chi_prime)
        req_indices = [idx_vac] + list(idx_1.values()) + list(idx_2.values())
        if chi_prime:
            req_indices.extend(idx_3.values())
        req_arr = np.asarray(req_indices, dtype=int)

        e_min = float(np.min(h_diag_np))
        e_max_req = float(np.max(h_diag_np[req_arr])) - e_min
        e_cut = e_min + max(e_max_req * 1.25 + 1.0e9, 1.0e9)
        n_below = int(np.sum(h_diag_np <= e_cut))
        k_solve = min(dim, max(n_below + 16, len(req_arr) + 16))

        def _mm(X):
            X_in = jax.device_put(X, vec_sharding) if vec_sharding is not None else X
            return matmat_jit(X_in)

        evals_np, evecs_np = _jax_block_davidson(
            _mm, h_diag_np, dim, k_solve, req_arr, tol=tol, max_iter=200, jnp=jnp
        )
        f1s_hz, chis_hz, chips_hz, diag = identify_dressed_states(
            evals_np, evecs_np, dims, chi_prime=chi_prime, assignment=assignment
        )
        for _retry in range(2):
            if float(np.min(diag["captured_weights"])) >= 0.85 or k_solve >= dim:
                break
            k_solve = min(dim, int(k_solve * 1.6) + 16)
            evals_np, evecs_np = _jax_block_davidson(
                _mm, h_diag_np, dim, k_solve, req_arr, tol=tol, max_iter=200, jnp=jnp
            )
            f1s_hz, chis_hz, chips_hz, diag = identify_dressed_states(
                evals_np, evecs_np, dims, chi_prime=chi_prime, assignment=assignment
            )
        chi_ND_mhz = -1.0 * chis_hz * 1e-6
        if chi_prime:
            return f1s_hz, chi_ND_mhz, -1.0 * chips_hz * 1e-6
        return f1s_hz, chi_ND_mhz

    f1s_hz, chis_hz, chips_hz, _ = identify_dressed_states(
        evals_np, evecs_np, dims, chi_prime=chi_prime, assignment=assignment
    )
    chi_ND_mhz = -1.0 * chis_hz * 1e-6
    if chi_prime:
        return f1s_hz, chi_ND_mhz, -1.0 * chips_hz * 1e-6
    return f1s_hz, chi_ND_mhz


def batch_epr_diagonalization(
    freqs_batch,
    Ljs_batch,
    phi_zpf_batch,
    cos_trunc: int = 8,
    fock_trunc: Union[int, Sequence[int]] = 9,
    use_full_cos: bool = False,
):
    """Vectorized / multi-device batched EPR diagonalization over sweeps.

    Uses ``jax.vmap`` on a single device and automatically shards the batch axis
    across all available ``jax.devices()`` via ``jax.sharding.NamedSharding``
    when multiple devices are present.

    Parameters
    ----------
    freqs_batch : array-like
        Bare eigenfrequencies in **GHz**, shape ``(B, M)``.
    Ljs_batch : array-like
        Junction inductances in **Henries**, shape ``(B, J)``.
    phi_zpf_batch : array-like
        Reduced ZPF arrays, shape ``(B, M, J)``.
    cos_trunc : int, optional
        Taylor series order when ``use_full_cos=False``.  Default ``8``.
    fock_trunc : int or sequence of int, optional
        Uniform or per-mode Fock truncation.  Default ``9``.
    use_full_cos : bool, optional
        Exact cosine correction flag.  Default ``False``.

    Returns
    -------
    f_ND_batch : numpy.ndarray
        Dressed frequencies in **Hz**, shape ``(B, M)``.
    chi_ND_batch : numpy.ndarray
        Cross-Kerr / anharmonicity matrices in **MHz**, shape ``(B, M, M)``.
    """
    jax, jnp, Mesh, NamedSharding, PartitionSpec = _require_jax()

    fg_b = np.asarray(freqs_batch, dtype=np.float64)
    lj_b = np.asarray(Ljs_batch, dtype=np.float64)
    pz_b = np.asarray(phi_zpf_batch, dtype=np.float64)
    batch_size, n_modes = fg_b.shape
    n_juncs = lj_b.shape[1]
    dims = normalize_fock_trunc(fock_trunc, n_modes, min_levels=3)
    dim = int(math.prod(dims))

    lams_np, qs_np = zip(*(hermite_dvr_1d(n_m) for n_m in dims))
    Qs_jnp = tuple(jnp.asarray(q, dtype=jnp.float64) for q in qs_np)
    QTs_jnp = tuple(jnp.asarray(q.T, dtype=jnp.float64) for q in qs_np)
    nl_fns = _resolve_jax_nl_fns(
        n_juncs, cos_trunc=cos_trunc, use_full_cos=use_full_cos,
        non_linear_potential=None, jnp=jnp,
    )

    idx_vac, idx_1, idx_2, _ = _required_bare_states(dims, chi_prime=False)
    bare_indices = [idx_vac] + [idx_1[i] for i in range(n_modes)] + [
        idx_2[(i, j)] for i in range(n_modes) for j in range(i, n_modes)
    ]
    bare_idx_j = jnp.asarray(bare_indices, dtype=jnp.int32)
    eye_dim = jnp.eye(dim, dtype=jnp.float64)

    def _single_solve(fg, lj, pz):
        e_lin, v_grid = _build_lin_and_vgrid_jax(
            fg * 1e9, lj, pz, dims, lams_np, nl_fns, jnp
        )
        T = _jax_tucker(eye_dim, dims, QTs_jnp, jnp)
        T = T * v_grid[:, None]
        H = _jax_tucker(T, dims, Qs_jnp, jnp) + jnp.diag(e_lin)
        H = 0.5 * (H + H.T)
        evals, evecs = jnp.linalg.eigh(H)
        e_shifted = evals - evals[0]
        overlaps = jnp.square(evecs[bare_idx_j, :])
        # Row-wise argmax matching for pure XLA execution inside vmap
        best_cols = jnp.argmax(overlaps, axis=1)
        f1s = e_shifted[best_cols[1 : 1 + n_modes]]
        chis = jnp.zeros((n_modes, n_modes), dtype=jnp.float64)
        ptr = 1 + n_modes
        for i in range(n_modes):
            for j in range(i, n_modes):
                ev2 = e_shifted[best_cols[ptr]]
                chi_val = ev2 - (f1s[i] + f1s[j])
                chis = chis.at[i, j].set(chi_val).at[j, i].set(chi_val)
                ptr += 1
        return f1s, -1.0 * chis * 1e-6

    batched_fn = jax.jit(jax.vmap(_single_solve, in_axes=(0, 0, 0)))

    devices = jax.devices()
    n_devs = len(devices)
    if n_devs > 1 and batch_size >= 2:
        pad = (-batch_size) % n_devs
        if pad:
            fg_b = np.concatenate([fg_b, np.repeat(fg_b[-1:], pad, axis=0)], axis=0)
            lj_b = np.concatenate([lj_b, np.repeat(lj_b[-1:], pad, axis=0)], axis=0)
            pz_b = np.concatenate([pz_b, np.repeat(pz_b[-1:], pad, axis=0)], axis=0)
        mesh = Mesh(np.array(devices), ("batch",))
        s1 = NamedSharding(mesh, PartitionSpec("batch", None))
        s2 = NamedSharding(mesh, PartitionSpec("batch", None, None))
        f_out, chi_out = batched_fn(
            jax.device_put(jnp.asarray(fg_b), s1),
            jax.device_put(jnp.asarray(lj_b), s1),
            jax.device_put(jnp.asarray(pz_b), s2),
        )
        return np.asarray(f_out)[:batch_size], np.asarray(chi_out)[:batch_size]

    f_out, chi_out = batched_fn(
        jnp.asarray(fg_b), jnp.asarray(lj_b), jnp.asarray(pz_b)
    )
    return np.asarray(f_out), np.asarray(chi_out)


def epr_value_and_grad(
    freqs,
    Ljs,
    phi_zpf,
    loss_fn: Optional[Callable] = None,
    *,
    cos_trunc: int = 8,
    fock_trunc: Union[int, Sequence[int]] = 9,
    use_full_cos: bool = False,
    dense_threshold: int = 512,
):
    """Compute EPR parameters, scalar objective, and exact Hellmann-Feynman FP64 gradients.

    Uses ``jax.custom_vjp`` so backward differentiation computes exact
    :math:`\\langle \\psi_k | \\partial_{\\theta}\\hat{H} | \\psi_k \\rangle`
    expectation values without differentiating through iterative eigensolver loops.

    Parameters
    ----------
    freqs : array-like
        Bare eigenfrequencies in **GHz**, length ``M``.
    Ljs : array-like
        Junction inductances in **Henries**, length ``J``.
    phi_zpf : array-like
        Reduced ZPF matrix, shape ``(M, J)``.
    loss_fn : callable, optional
        Scalar loss ``loss_fn(f_ND_hz, chi_ND_mhz) -> scalar`` in ``jax.numpy``.
        Defaults to ``jnp.sum(f_ND_hz) * 1e-9``.
    cos_trunc : int, optional
        Taylor truncation order when ``use_full_cos=False``.  Default ``8``.
    fock_trunc : int or sequence of int, optional
        Uniform or per-mode Fock cutoff.  Default ``9``.
    use_full_cos : bool, optional
        Exact cosine correction flag.  Default ``False``.
    dense_threshold : int, optional
        Dense vs Block-Davidson threshold.  Default ``512``.

    Returns
    -------
    value : float
        Evaluated scalar loss ``loss_fn(f_ND, chi_ND)``.
    grads : dict of str -> numpy.ndarray
        Exact gradients with keys ``"freqs"``, ``"Ljs"``, and ``"phi_zpf"``.
    aux : tuple
        ``(f_ND_hz, chi_ND_mhz)`` from the forward pass.
    """
    jax, jnp, _, _, _ = _require_jax()

    fg0 = jnp.asarray(freqs, dtype=jnp.float64)
    lj0 = jnp.asarray(Ljs, dtype=jnp.float64)
    pz0 = jnp.asarray(phi_zpf, dtype=jnp.float64)
    n_modes = int(fg0.shape[0])
    n_juncs = int(lj0.shape[0])
    dims = normalize_fock_trunc(fock_trunc, n_modes, min_levels=3)
    dim = int(math.prod(dims))

    if loss_fn is None:
        loss_fn = lambda f_hz, chi_mhz: jnp.sum(f_hz) * 1e-9

    lams_np, qs_np = zip(*(hermite_dvr_1d(n_m) for n_m in dims))
    Qs_jnp = tuple(jnp.asarray(q, dtype=jnp.float64) for q in qs_np)
    QTs_jnp = tuple(jnp.asarray(q.T, dtype=jnp.float64) for q in qs_np)
    Qsq_jnp = tuple(jnp.asarray(q * q, dtype=jnp.float64) for q in qs_np)
    nl_fns = _resolve_jax_nl_fns(
        n_juncs, cos_trunc=cos_trunc, use_full_cos=use_full_cos,
        non_linear_potential=None, jnp=jnp,
    )

    idx_vac, idx_1, idx_2, _ = _required_bare_states(dims, chi_prime=False)
    pairs = [(i, j) for i in range(n_modes) for j in range(i, n_modes)]
    req_indices = [idx_vac] + [idx_1[i] for i in range(n_modes)] + [idx_2[p] for p in pairs]
    req_arr = np.asarray(req_indices, dtype=int)

    def _forward_eigen_solve(fg_np, lj_np, pz_np):
        e_lin_j, v_grid_j = _build_lin_and_vgrid_jax(
            jnp.asarray(fg_np * 1e9, dtype=jnp.float64),
            jnp.asarray(lj_np, dtype=jnp.float64),
            jnp.asarray(pz_np, dtype=jnp.float64),
            dims, lams_np, nl_fns, jnp,
        )
        if dim <= dense_threshold:
            eye = jnp.eye(dim, dtype=jnp.float64)
            H = _jax_tucker(_jax_tucker(eye, dims, QTs_jnp, jnp) * v_grid_j[:, None], dims, Qs_jnp, jnp)
            H = H + jnp.diag(e_lin_j)
            H = 0.5 * (H + H.T)
            evals_j, evecs_j = jnp.linalg.eigh(H)
            evals_np, evecs_np = np.asarray(evals_j), np.asarray(evecs_j)
        else:
            @jax.jit
            def mm(X):
                T = _jax_tucker(X, dims, QTs_jnp, jnp) * v_grid_j[:, None]
                return _jax_tucker(T, dims, Qs_jnp, jnp) + e_lin_j[:, None] * X

            h_diag_np = np.asarray(e_lin_j + _jax_tucker(v_grid_j[:, None], dims, Qsq_jnp, jnp)[:, 0])
            e_min = float(np.min(h_diag_np))
            e_max_req = float(np.max(h_diag_np[req_arr])) - e_min
            k_solve = min(dim, max(int(np.sum(h_diag_np <= e_min + max(e_max_req * 1.25 + 1e9, 1e9))) + 16, len(req_arr) + 16))
            evals_np, evecs_np = _jax_block_davidson(
                mm, h_diag_np, dim, k_solve, req_arr, tol=1e-11, max_iter=200, jnp=jnp
            )

        _, _, _, diag = identify_dressed_states(
            evals_np, evecs_np, dims, chi_prime=False, assignment="hungarian"
        )
        assigned = diag["assigned_eigenstates"]
        sel_cols = np.array([assigned[r] for r in req_indices], dtype=int)
        e_sel = evals_np[sel_cols]
        psi_sel = evecs_np[:, sel_cols]
        psi_sel_dvr = np.asarray(
            _jax_tucker(jnp.asarray(psi_sel, dtype=jnp.float64), dims, QTs_jnp, jnp)
        )
        return e_sel, psi_sel, psi_sel_dvr

    @jax.custom_vjp
    def _eig_energies_op(fg, lj, pz):
        e_sel, _, _ = _forward_eigen_solve(np.asarray(fg), np.asarray(lj), np.asarray(pz))
        return jnp.asarray(e_sel, dtype=jnp.float64)

    def _eig_fwd(fg, lj, pz):
        e_sel, psi_sel, psi_sel_dvr = _forward_eigen_solve(
            np.asarray(fg), np.asarray(lj), np.asarray(pz)
        )
        return jnp.asarray(e_sel, dtype=jnp.float64), (
            fg,
            lj,
            pz,
            jnp.asarray(psi_sel, dtype=jnp.float64),
            jnp.asarray(psi_sel_dvr, dtype=jnp.float64),
        )

    def _eig_bwd(res, g_e_sel):
        fg, lj, pz, psi_sel, psi_sel_dvr = res
        w_fock = jnp.sum(jnp.square(psi_sel) * g_e_sel[None, :], axis=1)
        w_dvr = jnp.sum(jnp.square(psi_sel_dvr) * g_e_sel[None, :], axis=1)

        def _hf_surrogate(fg_in, lj_in, pz_in):
            e_lin, v_grid = _build_lin_and_vgrid_jax(
                fg_in * 1e9, lj_in, pz_in, dims, lams_np, nl_fns, jnp
            )
            return jnp.dot(w_fock, e_lin) + jnp.dot(w_dvr, v_grid)

        return jax.grad(_hf_surrogate, argnums=(0, 1, 2))(fg, lj, pz)

    _eig_energies_op.defvjp(_eig_fwd, _eig_bwd)

    def _eval_objective(fg, lj, pz):
        e_sel = _eig_energies_op(fg, lj, pz)
        e0 = e_sel[0]
        f1s = e_sel[1 : 1 + n_modes] - e0
        chis = jnp.zeros((n_modes, n_modes), dtype=jnp.float64)
        ptr = 1 + n_modes
        for i, j in pairs:
            ev2 = e_sel[ptr] - e0
            chi_val = ev2 - (f1s[i] + f1s[j])
            chis = chis.at[i, j].set(chi_val).at[j, i].set(chi_val)
            ptr += 1
        chi_mhz = -1.0 * chis * 1e-6
        val = loss_fn(f1s, chi_mhz)
        return val, (f1s, chi_mhz)

    (val, (f_nd, chi_nd)), (g_fg, g_lj, g_pz) = jax.value_and_grad(
        _eval_objective, argnums=(0, 1, 2), has_aux=True
    )(fg0, lj0, pz0)

    grads = {
        "freqs": np.asarray(g_fg, dtype=np.float64),
        "Ljs": np.asarray(g_lj, dtype=np.float64),
        "phi_zpf": np.asarray(g_pz, dtype=np.float64),
    }
    return float(val), grads, (np.asarray(f_nd), np.asarray(chi_nd))


def epr_grad(freqs, Ljs, phi_zpf, loss_fn=None, **kwargs):
    """Return exact Hellmann-Feynman gradients dict ``{'freqs', 'Ljs', 'phi_zpf'}``."""
    _, grads, _ = epr_value_and_grad(freqs, Ljs, phi_zpf, loss_fn=loss_fn, **kwargs)
    return grads


def optimize_epr_parameters(
    freqs_init,
    Ljs_init,
    phi_zpf_init,
    loss_fn: Callable,
    *,
    optimize_params: Sequence[str] = ("freqs", "Ljs"),
    bounds: Optional[Dict[str, Tuple[np.ndarray, np.ndarray]]] = None,
    cos_trunc: int = 8,
    fock_trunc: Union[int, Sequence[int]] = 9,
    use_full_cos: bool = False,
    maxiter: int = 40,
    gtol: float = 1e-6,
):
    """Gradient-based closed-loop EPR parameter optimization via L-BFGS-B.

    Optimizes selected parameters among ``("freqs", "Ljs", "phi_zpf")`` against
    a differentiable scalar loss ``loss_fn(f_ND_hz, chi_ND_mhz)``.

    Parameters
    ----------
    freqs_init : array-like
        Initial mode frequencies in **GHz**.
    Ljs_init : array-like
        Initial junction inductances in **Henries**.
    phi_zpf_init : array-like
        Initial reduced zero-point fluctuations, shape ``(M, J)``.
    loss_fn : callable
        Differentiable JAX objective ``loss_fn(f_ND_hz, chi_ND_mhz) -> scalar``.
    optimize_params : sequence of str, optional
        Subset of ``("freqs", "Ljs", "phi_zpf")`` to optimize.
    bounds : dict, optional
        Optional ``{param_name: (lower_array, upper_array)}`` bounds.
    cos_trunc, fock_trunc, use_full_cos :
        Passed to :func:`epr_value_and_grad`.
    maxiter : int, optional
        Maximum L-BFGS-B iterations.  Default ``40``.
    gtol : float, optional
        Gradient norm tolerance.  Default ``1e-6``.

    Returns
    -------
    dict
        Contains ``"freqs"``, ``"Ljs"``, ``"phi_zpf"``, ``"f_ND"``, ``"chi_ND"``,
        ``"loss"``, ``"success"``, and ``"scipy_result"``.
    """
    _require_jax()
    state = {
        "freqs": np.array(freqs_init, dtype=np.float64, copy=True),
        "Ljs": np.array(Ljs_init, dtype=np.float64, copy=True),
        "phi_zpf": np.array(phi_zpf_init, dtype=np.float64, copy=True),
    }
    opt_keys = tuple(optimize_params)
    # Rescale variables to O(1) for well-conditioned L-BFGS-B steps
    scales = {}
    x0_parts = []
    scipy_bounds = []
    bounds = bounds or {}
    for key in opt_keys:
        arr = state[key]
        sc = np.maximum(np.abs(arr), 1e-12)
        scales[key] = sc
        x0_parts.append((arr / sc).ravel())
        if key in bounds:
            lo = (np.asarray(bounds[key][0], dtype=np.float64) / sc).ravel()
            hi = (np.asarray(bounds[key][1], dtype=np.float64) / sc).ravel()
            scipy_bounds.extend(zip(lo, hi))
        else:
            scipy_bounds.extend([(None, None)] * arr.size)
    x0 = np.concatenate(x0_parts)

    def _unpack(x):
        cur = {k: v.copy() for k, v in state.items()}
        offset = 0
        for key in opt_keys:
            sz = cur[key].size
            cur[key] = (x[offset : offset + sz].reshape(cur[key].shape)) * scales[key]
            offset += sz
        return cur

    def _obj_and_grad(x):
        cur = _unpack(x)
        val, grads, _ = epr_value_and_grad(
            cur["freqs"],
            cur["Ljs"],
            cur["phi_zpf"],
            loss_fn=loss_fn,
            cos_trunc=cos_trunc,
            fock_trunc=fock_trunc,
            use_full_cos=use_full_cos,
        )
        grad_vec = np.concatenate(
            [(grads[key] * scales[key]).ravel() for key in opt_keys]
        )
        return val, grad_vec

    res = minimize(
        _obj_and_grad,
        x0,
        method="L-BFGS-B",
        jac=True,
        bounds=scipy_bounds,
        options={"maxiter": maxiter, "gtol": gtol},
    )
    opt_state = _unpack(res.x)
    val_final, _, (f_nd, chi_nd) = epr_value_and_grad(
        opt_state["freqs"],
        opt_state["Ljs"],
        opt_state["phi_zpf"],
        loss_fn=loss_fn,
        cos_trunc=cos_trunc,
        fock_trunc=fock_trunc,
        use_full_cos=use_full_cos,
    )
    return {
        "freqs": opt_state["freqs"],
        "Ljs": opt_state["Ljs"],
        "phi_zpf": opt_state["phi_zpf"],
        "f_ND": f_nd,
        "chi_ND": chi_nd,
        "loss": val_final,
        "success": bool(res.success),
        "scipy_result": res,
    }
