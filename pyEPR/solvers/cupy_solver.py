"""
Hardware-agnostic CuPy FP64 Simultaneous Hermite-DVR solver.

Targets NVIDIA CUDA (including CUDA 13 ``cupy-cuda13x``) and AMD ROCm
via standard ``cupy`` arrays with strict ``float64`` precision.
"""
# pylint: disable=invalid-name

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import math
from typing import Optional, Sequence, Tuple, Union

import numpy as np

from ..calcs.constants import Planck as h
from ..calcs.constants import fluxQ
from ..calcs.dvr_solver import (
    _required_bare_states,
    hermite_dvr_1d,
    identify_dressed_states,
    normalize_fock_trunc,
)

__all__ = [
    "batch_cupy_epr_diagonalization",
    "cupy_dvr_diagonalization",
]


def _require_cupy():
    """Import CuPy lazily so import pyEPR never requires a GPU."""
    try:
        import cupy as cp  # pylint: disable=import-error,import-outside-toplevel

        return cp
    except Exception as exc:
        raise ImportError(
            "CuPy is required for the pyEPR CuPy solver. Install it with "
            "`pip install 'pyEPR-quantum[cupy]'` (or `pip install cupy-cuda13x` "
            "for CUDA 13)."
        ) from exc


def _cupy_taylor_cos(x, cos_trunc: int, cp):
    """Horner Taylor cosine correction in CuPy FP64."""
    order = int(cos_trunc)
    if order < 2:
        return cp.zeros_like(x, dtype=cp.float64)
    x2 = x * x
    coeffs = [
        ((-1.0) ** i) / float(math.factorial(2 * i)) for i in range(2, order + 1)
    ]
    acc = cp.full_like(x2, coeffs[-1], dtype=cp.float64)
    for c in reversed(coeffs[:-1]):
        acc = acc * x2 + c
    return acc * (x2 * x2)


def _cupy_tucker(X, dims: Tuple[int, ...], mats, cp):
    """Apply 1D mode matrices along each axis on GPU in FP64."""
    D, B = X.shape
    out = X
    left = 1
    for n_m, mat in zip(dims, mats):
        right = (D // (left * n_m)) * B
        out = cp.matmul(mat, out.reshape((left, n_m, right)))
        left *= n_m
    return out.reshape((D, B))


def _resolve_cupy_nl_fns(n_juncs, cos_trunc, use_full_cos, non_linear_potential, cp):
    """Resolve CuPy-compatible vectorized scalar potentials."""
    if non_linear_potential is None:
        if use_full_cos:
            return (lambda x: cp.cos(x) - 1.0 + 0.5 * (x * x),) * n_juncs
        return (lambda x: _cupy_taylor_cos(x, cos_trunc, cp),) * n_juncs

    pot_list = (
        list(non_linear_potential)
        if isinstance(non_linear_potential, (list, tuple))
        else [non_linear_potential] * n_juncs
    )
    if len(pot_list) != n_juncs:
        raise ValueError(f"Expected {n_juncs} potentials, got {len(pot_list)}.")

    resolved = []
    for fn in pot_list:
        spec = getattr(fn, "_epr_potential_spec", None)
        if spec is not None and spec.get("kind") == "cos_full":
            resolved.append(lambda x: cp.cos(x) - 1.0 + 0.5 * (x * x))
            continue
        if hasattr(fn, "_epr_scalar_nl"):
            scalar_fn = fn._epr_scalar_nl
            resolved.append(
                lambda x, sf=scalar_fn: cp.asarray(
                    sf(cp.asnumpy(x)), dtype=cp.float64
                )
            )
            continue
        raise TypeError(
            "Custom non_linear_potential for solver='cupy' must carry "
            "`_epr_scalar_nl` metadata."
        )
    return tuple(resolved)


def _cupy_block_davidson(
    matmat_fn,
    h_diag_cp,
    dim: int,
    k: int,
    init_indices: Optional[np.ndarray],
    tol: float,
    max_iter: int,
    cp,
):
    """Preconditioned Block-Davidson on GPU in FP64."""
    diag_scale = max(float(cp.max(cp.abs(h_diag_cp)).item()), 1.0)
    precond_floor = 1e-3 * diag_scale
    max_subspace = min(dim, max(4 * k, k + 48))
    max_subspace = max(max_subspace, min(dim, k + 12))
    block_size = max(8, min(24, (max_subspace - k) // 2))

    h_diag_np = cp.asnumpy(h_diag_cp)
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

    V = cp.zeros((dim, len(chosen)), dtype=cp.float64)
    V[cp.asarray(chosen, dtype=cp.int32), cp.arange(len(chosen), dtype=cp.int32)] = 1.0
    W = matmat_fn(V)

    theta = None
    U = None
    ptr = n_init
    for _it in range(max_iter):
        H_sub = V.T @ W
        H_sub = 0.5 * (H_sub + H_sub.T)
        evals_sub, Y = cp.linalg.eigh(H_sub)
        theta = evals_sub[:k]
        Y_k = Y[:, :k]
        U = V @ Y_k
        HU = W @ Y_k
        R = HU - U * theta[None, :]
        res_norms = cp.linalg.norm(R, axis=0) / cp.maximum(cp.abs(theta), 1.0)
        res_np = cp.asnumpy(res_norms)
        if float(np.max(res_np)) < tol:
            return cp.asnumpy(theta), cp.asnumpy(U)

        active = cp.asarray(np.where(res_np >= tol)[0][:block_size], dtype=cp.int32)
        theta_act = theta[active]
        denom = h_diag_cp[:, None] - theta_act[None, :]
        denom = cp.where(
            cp.abs(denom) < precond_floor,
            cp.where(denom >= 0.0, precond_floor, -precond_floor),
            denom,
        )
        T_new = -R[:, active] / denom

        if V.shape[1] + T_new.shape[1] > max_subspace:
            n_keep = min(V.shape[1], max(k + 8, min(max_subspace // 2, k + 16)))
            Y_keep = Y[:, :n_keep]
            V = V @ Y_keep
            W = W @ Y_keep
            V, R_qr = cp.linalg.qr(V, mode="reduced")
            W = cp.linalg.solve(R_qr.T, W.T).T

        T_new = T_new - V @ (V.T @ T_new)
        T_new = T_new - V @ (V.T @ T_new)
        norms = cp.asnumpy(cp.linalg.norm(T_new, axis=0))
        keep = norms > 1e-12
        if not np.any(keep):
            injected = False
            while ptr < dim:
                cand = int(order[ptr])
                ptr += 1
                e_cand = cp.zeros((dim, 1), dtype=cp.float64)
                e_cand[cand, 0] = 1.0
                e_cand = e_cand - V @ (V.T @ e_cand)
                e_cand = e_cand - V @ (V.T @ e_cand)
                n_e = float(cp.linalg.norm(e_cand).item())
                if n_e > 1e-10:
                    Q_add = e_cand / n_e
                    injected = True
                    break
            if not injected:
                break
        else:
            T_kept = T_new[:, cp.asarray(keep)]
            T_kept = T_kept / cp.linalg.norm(T_kept, axis=0)
            Q_add, _ = cp.linalg.qr(T_kept, mode="reduced")
            Q_add = Q_add - V @ (V.T @ Q_add)
            norms2 = cp.asnumpy(cp.linalg.norm(Q_add, axis=0))
            keep2 = norms2 > 1e-10
            if not np.any(keep2):
                break
            Q_add = Q_add[:, cp.asarray(keep2)]
            Q_add = Q_add / cp.linalg.norm(Q_add, axis=0)
            Q_add, _ = cp.linalg.qr(Q_add, mode="reduced")

        W_add = matmat_fn(Q_add)
        V = cp.concatenate([V, Q_add], axis=1)
        W = cp.concatenate([W, W_add], axis=1)

    return cp.asnumpy(theta), cp.asnumpy(U)


def cupy_dvr_diagonalization(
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
    device_id: int = 0,
):
    """Diagonalize the EPR Hamiltonian on GPU via CuPy FP64 Hermite-DVR."""
    cp = _require_cupy()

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
    nl_fns = _resolve_cupy_nl_fns(
        n_juncs, cos_trunc=cos_trunc, use_full_cos=use_full_cos,
        non_linear_potential=non_linear_potential, cp=cp,
    )

    with cp.cuda.Device(int(device_id)):
        Qs_cp = tuple(cp.asarray(q, dtype=cp.float64) for q in qs_np)
        QTs_cp = tuple(cp.asarray(q.T, dtype=cp.float64) for q in qs_np)
        Qsq_cp = tuple(cp.asarray(q * q, dtype=cp.float64) for q in qs_np)

        e_lin = cp.zeros(dims, dtype=cp.float64)
        for m, (n_m, f_ghz) in enumerate(zip(dims, freqs_arr)):
            shape = [1] * n_modes
            shape[m] = n_m
            e_lin += (float(f_ghz) * 1e9 * cp.arange(n_m, dtype=cp.float64)).reshape(shape)
        e_lin_cp = e_lin.reshape((-1,))

        fjs_hz = (fluxQ ** 2 / ljs_arr) / h
        v_grid = cp.zeros(dims, dtype=cp.float64)
        lams_cp = [cp.asarray(lam, dtype=cp.float64) for lam in lams_np]
        for j in range(n_juncs):
            phi_grid = cp.zeros(dims, dtype=cp.float64)
            for m in range(n_modes):
                coef = float(phi_arr[m, j])
                if coef != 0.0:
                    shape = [1] * n_modes
                    shape[m] = dims[m]
                    phi_grid += (coef * lams_cp[m]).reshape(shape)
            v_grid -= float(fjs_hz[j]) * nl_fns[j](phi_grid)
        v_grid_cp = v_grid.reshape((-1,))

        def matmat(X):
            T = _cupy_tucker(X, dims, QTs_cp, cp)
            T *= v_grid_cp[:, None]
            T = _cupy_tucker(T, dims, Qs_cp, cp)
            return T + e_lin_cp[:, None] * X

        if dim <= dense_threshold:
            H_dense = matmat(cp.eye(dim, dtype=cp.float64))
            H_dense = 0.5 * (H_dense + H_dense.T)
            evals_cp, evecs_cp = cp.linalg.eigh(H_dense)
            evals_np = cp.asnumpy(evals_cp)
            evecs_np = cp.asnumpy(evecs_cp)
        else:
            h_diag_cp = e_lin_cp + _cupy_tucker(v_grid_cp[:, None], dims, Qsq_cp, cp)[:, 0]
            idx_vac, idx_1, idx_2, idx_3 = _required_bare_states(dims, chi_prime=chi_prime)
            req_indices = [idx_vac] + list(idx_1.values()) + list(idx_2.values())
            if chi_prime:
                req_indices.extend(idx_3.values())
            req_arr = np.asarray(req_indices, dtype=int)

            h_diag_np = cp.asnumpy(h_diag_cp)
            e_min = float(np.min(h_diag_np))
            e_max_req = float(np.max(h_diag_np[req_arr])) - e_min
            k_solve = min(
                dim,
                max(
                    int(np.sum(h_diag_np <= e_min + max(e_max_req * 1.25 + 1.0e9, 1.0e9))) + 16,
                    len(req_arr) + 16,
                ),
            )
            evals_np, evecs_np = _cupy_block_davidson(
                matmat, h_diag_cp, dim, k_solve, req_arr, tol=tol, max_iter=200, cp=cp
            )
            f1s_hz, chis_hz, chips_hz, diag = identify_dressed_states(
                evals_np, evecs_np, dims, chi_prime=chi_prime, assignment=assignment
            )
            for _retry in range(2):
                if float(np.min(diag["captured_weights"])) >= 0.85 or k_solve >= dim:
                    break
                k_solve = min(dim, int(k_solve * 1.6) + 16)
                evals_np, evecs_np = _cupy_block_davidson(
                    matmat, h_diag_cp, dim, k_solve, req_arr, tol=tol, max_iter=200, cp=cp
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


def batch_cupy_epr_diagonalization(
    freqs_batch,
    Ljs_batch,
    phi_zpf_batch,
    cos_trunc: int = 8,
    fock_trunc: Union[int, Sequence[int]] = 9,
    use_full_cos: bool = False,
    dense_threshold: int = 512,
):
    """Run a sweep batch across all detected CuPy GPU devices."""
    cp = _require_cupy()
    n_devs = max(1, int(cp.cuda.runtime.getDeviceCount()))

    fg_b = np.asarray(freqs_batch, dtype=np.float64)
    lj_b = np.asarray(Ljs_batch, dtype=np.float64)
    pz_b = np.asarray(phi_zpf_batch, dtype=np.float64)
    B, M = fg_b.shape

    f_out = np.empty((B, M), dtype=np.float64)
    chi_out = np.empty((B, M, M), dtype=np.float64)

    def _run_one(b: int):
        dev = b % n_devs
        f_nd, chi_nd = cupy_dvr_diagonalization(
            fg_b[b],
            lj_b[b],
            pz_b[b],
            cos_trunc=cos_trunc,
            fock_trunc=fock_trunc,
            use_full_cos=use_full_cos,
            dense_threshold=dense_threshold,
            device_id=dev,
        )
        return b, f_nd, chi_nd

    if n_devs > 1 and B > 1:
        with ThreadPoolExecutor(max_workers=n_devs) as pool:
            for b, f_nd, chi_nd in pool.map(_run_one, range(B)):
                f_out[b] = f_nd
                chi_out[b] = chi_nd
    else:
        for b in range(B):
            _, f_nd, chi_nd = _run_one(b)
            f_out[b] = f_nd
            chi_out[b] = chi_nd
    return f_out, chi_out
