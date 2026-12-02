"""
Matrix Product Operator (MPO) and Two-Site DMRG Eigensolver for Many-Mode EPR.

Represents the full multi-mode Josephson EPR Hamiltonian as an **exact real FP64
normal-mode Matrix Product Operator** without allocating the exponential
:math:`N^M` Hilbert space:

* Each junction cosine harmonic :math:`\\cos(r(\\hat{\\varphi}_j - \\phi_{\\mathrm{ext},j}))`
  uses an **exact 2x2 real rotation MPO** (bond dimension 2 per harmonic),
  with quadratic subtraction compressed via SVD to at most :math:`\\min(M, J)`
  channels.  The total bond dimension for exact full-cosine Hamiltonians is
  strictly bounded by :math:`\\chi_{\\mathrm{MPO}} \\le 2 + \\min(M, J) + 2\\sum_j R_j`.
* For finite ``cos_trunc`` Taylor expansions, an exact binomial accumulator MPO
  matches :class:`~pyEPR.calcs.dvr_solver.DVRHamiltonian` to machine precision.
* Excited dressed eigenstates for the 0-, 1-, 2-photon (and optional 3-photon)
  manifolds are computed by orthogonality-aware, bare-state-seeded two-site DMRG
  followed by exact MPS Rayleigh-Ritz subspace refinement and :math:`O(M \\chi^2)`
  MPS-to-Fock product overlaps fed into Hungarian assignment.
* Supports pluggable tensor contraction backends (``"numpy"``, ``"jax"``,
  ``"cupy"``, and optional ``"cuquantum"`` for CUDA 13 tensor contractions).
"""
# pylint: disable=invalid-name

from __future__ import annotations

import math
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
from scipy.optimize import linear_sum_assignment

from .. import logger
from ..calcs.constants import Planck as h
from ..calcs.constants import fluxQ
from ..calcs.dvr_solver import (
    _required_bare_states,
    hermite_dvr_1d,
    normalize_fock_trunc,
)

__all__ = [
    "build_epr_mpo",
    "dmrg_numerical_diagonalization",
    "harmonics_nl_potential",
    "mpo_to_dense",
]


class _TensorBackend:
    """Thin backend dispatch for local two-site tensor contractions and SVD."""

    def __init__(self, name: str = "auto"):
        req = str(name).lower()
        if req == "auto":
            self.name = "numpy"
        elif req in ("numpy", "jax", "cupy", "cuquantum"):
            self.name = req
        else:
            raise ValueError(
                f"Unknown tensor backend {name!r}; expected 'auto', 'numpy', "
                "'jax', 'cupy', or 'cuquantum'."
            )

        self._cuq = None
        if self.name == "jax":
            try:
                import jax  # pylint: disable=import-error,import-outside-toplevel
                import jax.numpy as jnp  # pylint: disable=import-error,import-outside-toplevel

                jax.config.update("jax_enable_x64", True)
                self._mod = jnp
            except Exception as exc:
                raise ImportError(
                    "JAX is required for backend='jax'. Install with "
                    "`pip install 'pyEPR-quantum[jax]'`."
                ) from exc
        elif self.name in ("cupy", "cuquantum"):
            try:
                import cupy as cp  # pylint: disable=import-error,import-outside-toplevel

                self._mod = cp
            except Exception as exc:
                raise ImportError(
                    f"CuPy is required for backend={self.name!r}. Install with "
                    "`pip install 'pyEPR-quantum[cupy]'`."
                ) from exc
            if self.name == "cuquantum":
                try:
                    import cuquantum.tensornet as _ctn  # pylint: disable=import-error,import-outside-toplevel

                    self._cuq = _ctn
                except Exception as exc:
                    raise ImportError(
                        "cuQuantum Python (`cuquantum-python` / `cuquantum-cu13`) is "
                        "required for backend='cuquantum'. Install with "
                        "`pip install 'pyEPR-quantum[tn]'`."
                    ) from exc
        else:
            self._mod = np

    def einsum(self, subscripts: str, *operands: np.ndarray) -> np.ndarray:
        """Evaluate tensor contraction on the configured backend in FP64."""
        if self.name == "numpy":
            return np.einsum(subscripts, *operands, optimize=True)
        if self.name == "cuquantum" and self._cuq is not None:
            dev_ops = [self._mod.asarray(op, dtype=np.float64) for op in operands]
            res = self._cuq.contract(subscripts, *dev_ops)
            return self._mod.asnumpy(res)
        if self.name == "cupy":
            dev_ops = [self._mod.asarray(op, dtype=np.float64) for op in operands]
            res = self._mod.einsum(subscripts, *dev_ops)
            return self._mod.asnumpy(res)
        # jax
        dev_ops = [self._mod.asarray(op, dtype=self._mod.float64) for op in operands]
        res = self._mod.einsum(subscripts, *dev_ops)
        return np.asarray(res, dtype=np.float64)


def harmonics_nl_potential(
    phi_ext: float = 0.0,
    harmonics: Optional[Sequence[Tuple[int, float]]] = None,
):
    """Build a DVR/QuTiP-compatible cosine-harmonic nonlinear potential.

    Models :math:`V(\\varphi) = \\sum_{(r, c_r)} c_r \\cos(r(\\varphi - \\phi_{\\mathrm{ext}}))`,
    subtracting constant and quadratic terms and normalizing by
    :math:`|V''(0)|` so it matches :func:`build_epr_mpo` and
    :func:`~pyEPR.calcs.back_box_numeric.make_nonlinear_potential`.
    """
    from ..calcs.back_box_numeric import make_nonlinear_potential  # pylint: disable=import-outside-toplevel

    harms = list(harmonics) if harmonics is not None else [(1, 1.0)]
    phi0 = float(phi_ext)
    vpp0 = sum(-(float(r) ** 2) * float(c) * math.cos(float(r) * phi0) for r, c in harms)
    if abs(vpp0) < 1e-12:
        raise ValueError(
            "Second derivative V''(0) vanishes at the specified phi_ext / harmonics."
        )
    scale = abs(vpp0)
    v0 = sum(float(c) * math.cos(float(r) * phi0) for r, c in harms)

    def _v_scalar(phi):
        arr = phi
        tot = 0.0
        for r, c in harms:
            tot = tot + float(c) * np.cos(float(r) * (arr - phi0))
        return tot

    nl = make_nonlinear_potential(_v_scalar, phi_min=0.0)
    # Attach exact analytic scalar curve (avoiding finite-difference step noise)
    def _exact_scalar(arr):
        tot = np.zeros_like(arr, dtype=np.float64)
        for r, c in harms:
            tot = tot + float(c) * np.cos(float(r) * (arr - phi0))
        return (tot - v0 - 0.5 * vpp0 * (arr * arr)) / scale

    nl._epr_scalar_nl = _exact_scalar  # pylint: disable=protected-access
    nl._epr_analytic_harmonics = (phi0, harms, scale, v0, vpp0)  # pylint: disable=protected-access
    return nl


def _normalize_harmonics_and_flux(
    n_juncs: int,
    phi_ext: Optional[Union[float, Sequence[float]]],
    harmonics: Optional[Sequence[Sequence[Tuple[int, float]]]],
) -> Tuple[np.ndarray, List[List[Tuple[int, float]]]]:
    """Normalize per-junction external fluxes and harmonic coefficient lists."""
    if phi_ext is None:
        phi_arr = np.zeros(n_juncs, dtype=np.float64)
    elif np.ndim(phi_ext) == 0:
        phi_arr = np.full(n_juncs, float(phi_ext), dtype=np.float64)
    else:
        phi_arr = np.asarray(phi_ext, dtype=np.float64)
        if len(phi_arr) != n_juncs:
            raise ValueError(f"Expected {n_juncs} phi_ext values, got {len(phi_arr)}.")

    if harmonics is None:
        harm_list = [[(1, 1.0)] for _ in range(n_juncs)]
    else:
        # Check if user passed a flat harmonic list [(r, c), ...] for J == 1 or broadcast
        if (
            len(harmonics) > 0
            and isinstance(harmonics[0], (tuple, list))
            and len(harmonics[0]) == 2
            and not isinstance(harmonics[0][0], (tuple, list))
        ):
            base = [(int(r), float(c)) for r, c in harmonics]  # type: ignore[misc]
            harm_list = [list(base) for _ in range(n_juncs)]
        else:
            if len(harmonics) != n_juncs:
                raise ValueError(
                    f"Expected {n_juncs} harmonic lists, got {len(harmonics)}."
                )
            harm_list = [
                [(int(r), float(c)) for r, c in h_j] for h_j in harmonics
            ]
    return phi_arr, harm_list


def build_epr_mpo(
    freqs,
    Ljs,
    phi_zpf,
    *,
    fock_trunc: Union[int, Sequence[int]] = 7,
    use_full_cos: bool = True,
    cos_trunc: int = 8,
    phi_ext: Optional[Union[float, Sequence[float]]] = None,
    harmonics: Optional[Sequence[Any]] = None,
) -> List[np.ndarray]:
    """Construct an exact real FP64 Matrix Product Operator for an EPR Hamiltonian.

    Each core ``W[m]`` has shape ``(D_left, N_m, N_m, D_right)`` where ``N_m`` is
    the local Fock dimension of mode ``m``.

    For ``use_full_cos=True``, the bond dimension never exceeds
    :math:`2 + \\min(M, J) + 2\\sum_{j=0}^{J-1} R_j`, where :math:`R_j` is the
    number of cosine harmonics on junction :math:`j`.

    Parameters
    ----------
    freqs : array-like
        Linearized eigenmode frequencies in **GHz**, length ``M``.
    Ljs : array-like
        Junction inductances in **Henries**, length ``J``.
    phi_zpf : array-like
        Reduced zero-point phase fluctuations, shape ``(M, J)``.
    fock_trunc : int or sequence of int, optional
        Uniform or per-mode Fock truncation.  Default ``7``.
    use_full_cos : bool, optional
        If ``True`` (default), build the exact 2x2 real rotation MPO for all
        cosine harmonics plus SVD-compressed quadratic subtraction.  If
        ``False``, build the exact binomial accumulator MPO for the Taylor
        series of order ``cos_trunc``.
    cos_trunc : int, optional
        Taylor truncation order when ``use_full_cos=False``.  Default ``8``.
    phi_ext : float or sequence of float, optional
        Flux offset(s) in radians when ``use_full_cos=True``.  Default ``0.0``.
    harmonics : sequence, optional
        Cosine harmonics ``[(r, c_r), ...]`` (shared or per-junction) when
        ``use_full_cos=True``.  Default ``[(1, 1.0)]`` per junction.

    Returns
    -------
    list of numpy.ndarray
        Real ``float64`` MPO tensor list ``[W_0, ..., W_{M-1}]``, with
        ``W_m.shape == (D_m, N_m, N_m, D_{m+1})``, ``D_0 == 1``, ``D_M == 1``.
    """
    freqs_arr = np.asarray(freqs, dtype=np.float64)
    ljs_arr = np.asarray(Ljs, dtype=np.float64)
    phi_arr = np.asarray(phi_zpf, dtype=np.float64)
    assert np.all(freqs_arr < 1e6), "Please input the frequencies in GHz."
    assert np.all(ljs_arr < 1e-3), "Please input the inductances in Henries."

    n_modes = len(freqs_arr)
    n_juncs = len(ljs_arr)
    dims = normalize_fock_trunc(fock_trunc, n_modes, min_levels=2)
    fjs_hz = (fluxQ ** 2 / ljs_arr) / h

    dvr_data = [hermite_dvr_1d(n_m) for n_m in dims]
    x_ops = []
    n_ops = []
    id_ops = []
    for m, n_m in enumerate(dims):
        lam, Q = dvr_data[m]
        x_ops.append(Q @ np.diag(lam) @ Q.T)
        n_ops.append(np.diag(np.arange(n_m, dtype=np.float64)))
        id_ops.append(np.eye(n_m, dtype=np.float64))

    if use_full_cos:
        phi_ext_arr, harm_list = _normalize_harmonics_and_flux(
            n_juncs, phi_ext, harmonics
        )

        # Normalize each junction identically to make_nonlinear_potential / harmonics_nl_potential
        # H_j = -E_J * [ sum_r c_norm_r cos(r(phi - phi_ext)) - v0_norm - 0.5*vpp0_norm * phi^2 ]
        scales = np.zeros(n_juncs, dtype=np.float64)
        v0_norms = np.zeros(n_juncs, dtype=np.float64)
        quad_weights = np.zeros(n_juncs, dtype=np.float64)
        harm_terms: List[Tuple[int, int, float, float]] = []  # (j, r, coeff_hz, phi_ext_j)

        for j in range(n_juncs):
            phi0 = float(phi_ext_arr[j])
            harms_j = harm_list[j]
            vpp0 = sum(
                -(float(r) ** 2) * float(c) * math.cos(float(r) * phi0)
                for r, c in harms_j
            )
            if abs(vpp0) < 1e-12:
                raise ValueError(
                    f"Junction {j}: second derivative V''(0) vanishes at phi_ext={phi0}."
                )
            sc = abs(vpp0)
            v0 = sum(float(c) * math.cos(float(r) * phi0) for r, c in harms_j)
            scales[j] = sc
            v0_norms[j] = v0 / sc
            # Contribution to Hamiltonian is -E_J * (-0.5 * vpp0 / sc * phi_j^2) = +0.5 * E_J * (vpp0/sc) * phi_j^2
            quad_w = 0.5 * float(fjs_hz[j]) * (vpp0 / sc)
            quad_weights[j] = quad_w
            for r, c in harms_j:
                harm_terms.append(
                    (j, int(r), -float(fjs_hz[j]) * (float(c) / sc), phi0)
                )

        # Constant offset +E_J * sum_j v0_norm
        e_const_hz = float(np.sum(fjs_hz * v0_norms))

        # Compress cross-mode quadratic matrix K = phi @ diag(quad_weights) @ phi^T (rank <= min(M, J))
        K_mat = (phi_arr * quad_weights[None, :]) @ phi_arr.T
        K_mat = 0.5 * (K_mat + K_mat.T)
        if n_modes > 1:
            eig_vals, eig_vecs = np.linalg.eigh(K_mat)
            k_norm = max(float(np.max(np.abs(eig_vals))), 1.0)
            active_k = np.where(np.abs(eig_vals) > 1e-13 * k_norm)[0]
            # Keep at most min(M, J) modes strictly by theoretical rank
            if len(active_k) > min(n_modes, n_juncs):
                order_k = np.argsort(np.abs(eig_vals[active_k]))[::-1]
                active_k = active_k[order_k[: min(n_modes, n_juncs)]]
            mu_k = eig_vals[active_k]
            v_k = eig_vecs[:, active_k]  # shape (M, r_k)
            r_k = len(active_k)
        else:
            mu_k = np.zeros(0, dtype=np.float64)
            v_k = np.zeros((1, 0), dtype=np.float64)
            r_k = 0

        # Precompute local cosine & sine DVR-projected matrices per site and harmonic
        cs_site: List[List[Tuple[np.ndarray, np.ndarray]]] = []
        for m in range(n_modes):
            lam, Q = dvr_data[m]
            row_m = []
            for j, r, _coef, _phi0 in harm_terms:
                ang = float(r) * float(phi_arr[m, j]) * lam
                Cm = Q @ np.diag(np.cos(ang)) @ Q.T
                Sm = Q @ np.diag(np.sin(ang)) @ Q.T
                row_m.append((Cm, Sm))
            cs_site.append(row_m)

        if n_modes == 1:
            n0 = dims[0]
            h_loc = (
                freqs_arr[0] * 1e9 * n_ops[0]
                + K_mat[0, 0] * (x_ops[0] @ x_ops[0])
                + e_const_hz * id_ops[0]
            )
            for idx_h, (_j, r, coef_hz, phi0) in enumerate(harm_terms):
                Cm, Sm = cs_site[0][idx_h]
                a = float(r) * phi0
                h_loc = h_loc + coef_hz * (math.cos(a) * Cm + math.sin(a) * Sm)
            return [h_loc.reshape(1, n0, n0, 1)]

        # Bond layout for internal bonds 1 .. M-1:
        # 0: LEFT_ID, 1: DONE, 2..2+r_k-1: quad channels, 2+r_k ..: 2 per harmonic
        n_harm = len(harm_terms)
        d_bond = 2 + r_k + 2 * n_harm
        mpo: List[np.ndarray] = []

        for m in range(n_modes):
            nm = dims[m]
            x_m = x_ops[m]
            x2_m = x_m @ x_m
            h_local_m = freqs_arr[m] * 1e9 * n_ops[m] + K_mat[m, m] * x2_m
            if m == 0:
                h_local_m = h_local_m + e_const_hz * id_ops[m]

            d_l = 1 if m == 0 else d_bond
            d_r = 1 if m == n_modes - 1 else d_bond
            W = np.zeros((d_l, nm, nm, d_r), dtype=np.float64)

            if m == 0:
                # Start state row 0 -> LEFT_ID (0), DONE (1), quad k, harm (2*idx, 2*idx+1)
                W[0, :, :, 0] = id_ops[m]
                W[0, :, :, 1] = h_local_m
                for k in range(r_k):
                    W[0, :, :, 2 + k] = float(v_k[m, k]) * x_m
                base = 2 + r_k
                for idx_h, (_j, r, _coef, phi0) in enumerate(harm_terms):
                    Cm, Sm = cs_site[m][idx_h]
                    a = float(r) * phi0
                    ca, sa = math.cos(a), math.sin(a)
                    W[0, :, :, base + 2 * idx_h] = ca * Cm + sa * Sm
                    W[0, :, :, base + 2 * idx_h + 1] = -ca * Sm + sa * Cm
            elif m == n_modes - 1:
                # End state column 0 absorbs LEFT_ID local terms, DONE pass-through, and channel closings
                W[0, :, :, 0] = h_local_m
                W[1, :, :, 0] = id_ops[m]
                for k in range(r_k):
                    W[2 + k, :, :, 0] = (2.0 * float(mu_k[k]) * float(v_k[m, k])) * x_m
                base = 2 + r_k
                for idx_h, (_j, _r, coef_hz, _phi0) in enumerate(harm_terms):
                    Cm, Sm = cs_site[m][idx_h]
                    W[base + 2 * idx_h, :, :, 0] = coef_hz * Cm
                    W[base + 2 * idx_h + 1, :, :, 0] = coef_hz * Sm
            else:
                W[0, :, :, 0] = id_ops[m]
                W[0, :, :, 1] = h_local_m
                W[1, :, :, 1] = id_ops[m]
                for k in range(r_k):
                    # Open from LEFT_ID, continue I->I, close into DONE
                    W[0, :, :, 2 + k] = float(v_k[m, k]) * x_m
                    W[2 + k, :, :, 2 + k] = id_ops[m]
                    W[2 + k, :, :, 1] = (2.0 * float(mu_k[k]) * float(v_k[m, k])) * x_m
                base = 2 + r_k
                for idx_h in range(n_harm):
                    Cm, Sm = cs_site[m][idx_h]
                    ic = base + 2 * idx_h
                    is_ = base + 2 * idx_h + 1
                    W[ic, :, :, ic] = Cm
                    W[ic, :, :, is_] = -Sm
                    W[is_, :, :, ic] = Sm
                    W[is_, :, :, is_] = Cm
            mpo.append(W)

        return mpo

    # Finite cos_trunc: exact binomial accumulator MPO matching DVRHamiltonian(..., use_full_cos=False)
    order = max(int(cos_trunc), 2)
    max_pow = 2 * order
    # Coefficients for -E_J * sum_{i=2}^{order} (-1)^i phi^(2i) / (2i)!
    poly_coeffs = {2 * i: ((-1.0) ** i) / float(math.factorial(2 * i)) for i in range(2, order + 1)}

    # Local powers Delta_m^p in DVR-projected algebra for exact parity with DVR grid powers
    delta_pows: List[List[List[np.ndarray]]] = []
    for m in range(n_modes):
        lam, Q = dvr_data[m]
        j_list = []
        for j in range(n_juncs):
            base_vals = float(phi_arr[m, j]) * lam
            pows_j = [id_ops[m]]
            cur = np.ones_like(base_vals)
            for _p in range(1, max_pow + 1):
                cur = cur * base_vals
                pows_j.append(Q @ np.diag(cur) @ Q.T)
            j_list.append(pows_j)
        delta_pows.append(j_list)

    if n_modes == 1:
        n0 = dims[0]
        h_loc = freqs_arr[0] * 1e9 * n_ops[0]
        for j in range(n_juncs):
            for deg, c_deg in poly_coeffs.items():
                h_loc = h_loc - float(fjs_hz[j]) * c_deg * delta_pows[0][j][deg]
        return [h_loc.reshape(1, n0, n0, 1)]

    # Bond states: 0=LEFT_ID, 1=DONE, plus (max_pow - 1) accumulators (p=1..max_pow-1) per junction
    # Actually track u_{j, p} for p = 1..max_pow across internal bonds
    n_states_j = max_pow
    d_bond = 2 + n_juncs * n_states_j
    mpo = []

    for m in range(n_modes):
        nm = dims[m]
        h_lin_m = freqs_arr[m] * 1e9 * n_ops[m]
        # Single-site monomials (Sum_{m} Delta_m)^{deg} contributions from delta_{m}^{deg}:
        # Handled automatically by tracking p = 1..max_pow from m=0..M-1!
        d_l = 1 if m == 0 else d_bond
        d_r = 1 if m == n_modes - 1 else d_bond
        W = np.zeros((d_l, nm, nm, d_r), dtype=np.float64)

        if m == 0:
            W[0, :, :, 0] = id_ops[m]
            W[0, :, :, 1] = h_lin_m
            for j in range(n_juncs):
                offset = 2 + j * n_states_j
                for q in range(1, max_pow + 1):
                    W[0, :, :, offset + (q - 1)] = delta_pows[m][j][q]
        elif m == n_modes - 1:
            W[0, :, :, 0] = h_lin_m
            W[1, :, :, 0] = id_ops[m]
            for j in range(n_juncs):
                offset = 2 + j * n_states_j
                w_j = -float(fjs_hz[j])
                for deg, c_deg in poly_coeffs.items():
                    coeff = w_j * c_deg
                    # S_prev = 0 part (Delta_m^deg from LEFT_ID)
                    W[0, :, :, 0] = W[0, :, :, 0] + coeff * delta_pows[m][j][deg]
                    for p in range(1, deg + 1):
                        W[offset + (p - 1), :, :, 0] = (
                            W[offset + (p - 1), :, :, 0]
                            + coeff * math.comb(deg, p) * delta_pows[m][j][deg - p]
                        )
        else:
            W[0, :, :, 0] = id_ops[m]
            W[0, :, :, 1] = h_lin_m
            W[1, :, :, 1] = id_ops[m]
            for j in range(n_juncs):
                offset = 2 + j * n_states_j
                for q in range(1, max_pow + 1):
                    W[0, :, :, offset + (q - 1)] = delta_pows[m][j][q]
                    for p in range(1, q + 1):
                        W[offset + (p - 1), :, :, offset + (q - 1)] = (
                            math.comb(q, p) * delta_pows[m][j][q - p]
                        )
        mpo.append(W)

    return mpo


def mpo_to_dense(mpo: Sequence[np.ndarray]) -> np.ndarray:
    """Contract an MPO into a dense ``(D, D)`` matrix for small-system checks.

    Only intended for verification on small mode counts where :math:`D = \\prod N_m`
    fits comfortably in memory.
    """
    n_modes = len(mpo)
    if n_modes == 0:
        raise ValueError("Empty MPO.")
    # Track tensor H_cur of shape (d_r, dim_out, dim_in)
    W0 = mpo[0]  # (1, N0, N0, d1)
    cur = np.transpose(W0[0], (2, 0, 1))  # (d1, N0, N0)
    for m in range(1, n_modes):
        Wm = mpo[m]  # (dl, nm, nm, dr)
        dl, nm, _, dr = Wm.shape
        d_prev = cur.shape[1]
        # cur: (dl, P, P), Wm: (dl, nm, nm, dr) -> (dr, P, nm, P, nm)
        joined = np.einsum("lij,lmnr->rimjn", cur, Wm)
        cur = joined.reshape((dr, d_prev * nm, d_prev * nm))
    return cur[0]


# ---------------------------------------------------------------------------
# MPS algebra and exact O(M * chi^2) / O(M * chi^3) primitives
# ---------------------------------------------------------------------------


def _bare_product_mps(occ: Sequence[int], dims: Tuple[int, ...]) -> List[np.ndarray]:
    """Build exact bond-dimension-1 MPS for bare Fock state ``occ``."""
    mps = []
    for n_idx, n_dim in zip(occ, dims):
        A = np.zeros((1, n_dim, 1), dtype=np.float64)
        A[0, int(n_idx), 0] = 1.0
        mps.append(A)
    return mps


def _mps_left_canonicalize(mps: List[np.ndarray]) -> List[np.ndarray]:
    """QR-sweep left-to-right so sites ``0 .. M-2`` are left-isometric."""
    out = [a.copy() for a in mps]
    for m in range(len(out) - 1):
        dl, nm, dr = out[m].shape
        Q, R = np.linalg.qr(out[m].reshape(dl * nm, dr), mode="reduced")
        new_r = Q.shape[1]
        out[m] = Q.reshape(dl, nm, new_r)
        out[m + 1] = np.einsum("ij,jnr->inr", R, out[m + 1])
    norm = float(np.linalg.norm(out[-1]))
    if norm > 0.0:
        out[-1] = out[-1] / norm
    return out


def _mps_overlap(mps_a: Sequence[np.ndarray], mps_b: Sequence[np.ndarray], tb: _TensorBackend) -> float:
    """Compute exact inner product ``<mps_a | mps_b>`` in ``O(M * chi^3)``."""
    env = np.ones((1, 1), dtype=np.float64)
    for A, B in zip(mps_a, mps_b):
        # env: (da_l, db_l), A: (da_l, n, da_r), B: (db_l, n, db_r)
        env = tb.einsum("ab,ani,bnj->ij", env, A, B)
    return float(env[0, 0])


def _mps_fock_overlap(mps: Sequence[np.ndarray], occ: Sequence[int]) -> float:
    """Compute exact overlap ``<occ | mps>`` in ``O(M * chi^2)`` without full vectors."""
    vec = np.ones((1, 1), dtype=np.float64)
    for A, n_m in zip(mps, occ):
        vec = vec @ A[:, int(n_m), :]
    return float(vec[0, 0])


def _mps_expectation_mpo(
    mps_a: Sequence[np.ndarray],
    mpo: Sequence[np.ndarray],
    mps_b: Sequence[np.ndarray],
    tb: _TensorBackend,
) -> float:
    """Compute ``<mps_a | MPO | mps_b>`` in ``O(M * d_mpo * chi^3)``."""
    E = np.ones((1, 1, 1), dtype=np.float64)  # (bra_l, w_l, ket_l)
    for A, W, B in zip(mps_a, mpo, mps_b):
        # A:(al, n, ar), W:(wl, n, m, wr), B:(bl, m, br)
        T = tb.einsum("awb,ani->wibn", E, A)  # (wl, ar, bl, n)
        T2 = tb.einsum("wibn,wnmv->ivbm", T, W)  # (ar, wr, bl, m)
        E = tb.einsum("ivbm,bmj->ivj", T2, B)  # (ar, wr, br)
    return float(E[0, 0, 0])


def _build_all_right_envs(
    mps: Sequence[np.ndarray], mpo: Sequence[np.ndarray], tb: _TensorBackend
) -> List[np.ndarray]:
    """Compute right MPO environments ``R[m]`` to the right of site ``m``."""
    n_modes = len(mps)
    R_envs: List[Optional[np.ndarray]] = [None] * n_modes
    R = np.ones((1, 1, 1), dtype=np.float64)  # (bra_r, w_r, ket_r)
    R_envs[n_modes - 1] = R
    for m in range(n_modes - 1, 0, -1):
        A = mps[m]  # (al, n, ar)
        W = mpo[m]  # (wl, n, p, wr)
        M1 = tb.einsum("juk,cpk->jucp", R, A)
        M2 = tb.einsum("jucp,wnpu->jwcn", M1, W)
        R = tb.einsum("anj,jwcn->awc", A, M2)
        R_envs[m - 1] = R
    return [r for r in R_envs if r is not None]


def _update_left_env(
    L: np.ndarray, A: np.ndarray, W: np.ndarray, B: np.ndarray, tb: _TensorBackend
) -> np.ndarray:
    """Propagate left environment ``L(a, w, b)`` one step rightward."""
    # L:(a,w,b), A:(a,n,i), W:(w,n,p,v), B:(b,p,j)
    T1 = tb.einsum("awb,ani->wnbi", L, A)
    T2 = tb.einsum("wnbi,wnpv->vpbi", T1, W)
    return tb.einsum("vpbi,bpj->ivj", T2, B)


def _update_right_env(
    R: np.ndarray, A: np.ndarray, W: np.ndarray, B: np.ndarray, tb: _TensorBackend
) -> np.ndarray:
    """Propagate right environment ``R(j, u, k)`` one step leftward."""
    # R:(j,u,k), B:(c,p,k), W:(w,n,p,u), A:(a,n,j)
    M1 = tb.einsum("juk,cpk->jucp", R, B)
    M2 = tb.einsum("jucp,wnpu->jwcn", M1, W)
    return tb.einsum("anj,jwcn->awc", A, M2)


def _apply_two_site_heff(
    theta: np.ndarray,
    L: np.ndarray,
    W1: np.ndarray,
    W2: np.ndarray,
    R: np.ndarray,
    tb: _TensorBackend,
) -> np.ndarray:
    """Apply exact two-site effective Hamiltonian ``H_eff`` to ``theta(a,n,m,j)``."""
    T1 = tb.einsum("awb,bpqk->awpqk", L, theta)
    T2 = tb.einsum("awpqk,wnpu->anqku", T1, W1)
    T3 = tb.einsum("anqku,umqv->anmkv", T2, W2)
    return tb.einsum("anmkv,ivk->anmi", T3, R)


def _local_heff_diag(
    L: np.ndarray,
    W1: np.ndarray,
    W2: np.ndarray,
    R: np.ndarray,
    tb: _TensorBackend,
) -> np.ndarray:
    """Compute exact diagonal of ``H_eff`` in ``O(chi * N * d_mpo^2)``."""
    L_d = np.einsum("awa->aw", L)  # (a, w)
    W1_d = np.einsum("wnnu->wnu", W1)  # (w, n, u)
    W2_d = np.einsum("ummv->umv", W2)  # (u, m, v)
    R_d = np.einsum("ivi->iv", R)  # (i, v)
    T1 = tb.einsum("aw,wnu->anu", L_d, W1_d)
    T2 = tb.einsum("anu,umv->anmv", T1, W2_d)
    return tb.einsum("anmv,iv->anmi", T2, R_d)


def _solve_local_targeted(
    L: np.ndarray,
    W1: np.ndarray,
    W2: np.ndarray,
    R: np.ndarray,
    theta_init: np.ndarray,
    ortho_local: Sequence[np.ndarray],
    tb: _TensorBackend,
    max_dense_dim: int = 512,
    max_davidson_iter: int = 24,
) -> np.ndarray:
    """Solve the local two-site eigenvalue problem for targeted/DMRG-X root tracking."""
    shape4 = theta_init.shape
    dim_loc = int(math.prod(shape4))
    c0 = theta_init.reshape(-1)
    norm0 = float(np.linalg.norm(c0))
    if norm0 > 0.0:
        c0 = c0 / norm0

    def _matvec(v_flat: np.ndarray) -> np.ndarray:
        return _apply_two_site_heff(
            v_flat.reshape(shape4), L, W1, W2, R, tb
        ).reshape(-1)

    # Orthogonalize only against substantial genuine overlaps (avoid magnifying 1e-9 tails)
    Q_orth = None
    if ortho_local:
        mat_o = np.column_stack([q.reshape(-1) for q in ortho_local])
        u_o, s_o, _ = np.linalg.svd(mat_o, full_matrices=False)
        keep_o = s_o > 0.05
        if np.any(keep_o):
            Q_orth = u_o[:, keep_o]

    if dim_loc <= max_dense_dim:
        H_loc = np.empty((dim_loc, dim_loc), dtype=np.float64)
        eye = np.eye(dim_loc, dtype=np.float64)
        for col in range(dim_loc):
            H_loc[:, col] = _matvec(eye[:, col])
        H_loc = 0.5 * (H_loc + H_loc.T)
        if Q_orth is not None and Q_orth.shape[1] < dim_loc:
            P_perp = np.eye(dim_loc, dtype=np.float64) - Q_orth @ Q_orth.T
            shift = float(np.max(np.abs(np.diag(H_loc)))) * 10.0 + 1e12
            H_eff = P_perp @ H_loc @ P_perp + shift * (Q_orth @ Q_orth.T)
            _, vecs = np.linalg.eigh(0.5 * (H_eff + H_eff.T))
            leak = np.sum((Q_orth.T @ vecs) ** 2, axis=0)
            valid = np.where(leak < 0.25)[0]
            cand_vecs = vecs[:, valid] if len(valid) > 0 else vecs
            c0_proj = P_perp @ c0
            if np.linalg.norm(c0_proj) > 1e-10:
                c0_proj = c0_proj / np.linalg.norm(c0_proj)
            else:
                c0_proj = c0
            overlaps = np.abs(c0_proj @ cand_vecs)
            best = int(np.argmax(overlaps))
            return cand_vecs[:, best].reshape(shape4)

        _, vecs = np.linalg.eigh(H_loc)
        overlaps = np.abs(c0 @ vecs)
        best = int(np.argmax(overlaps))
        return vecs[:, best].reshape(shape4)

    # Large local dimension: Targeted Preconditioned Davidson using exact diag(H_eff)
    h_diag = _local_heff_diag(L, W1, W2, R, tb).reshape(-1)
    diag_scale = max(float(np.max(np.abs(h_diag))), 1.0)
    precond_floor = 1e-4 * diag_scale

    v0 = c0.copy()
    if Q_orth is not None and Q_orth.shape[1] < dim_loc:
        v0 = v0 - Q_orth @ (Q_orth.T @ v0)
        nv = float(np.linalg.norm(v0))
        v0 = (v0 / nv) if nv > 1e-10 else c0.copy()

    def _mv_proj(v_vec: np.ndarray) -> np.ndarray:
        w = _matvec(v_vec)
        if Q_orth is not None:
            w = w - Q_orth @ (Q_orth.T @ w)
        return w

    V_cols: List[np.ndarray] = [v0]
    W_cols: List[np.ndarray] = [_mv_proj(v0)]
    u_cur = v0
    max_sub = min(dim_loc, max_davidson_iter + 4)

    for _it in range(max_davidson_iter):
        V_mat = np.column_stack(V_cols)
        W_mat = np.column_stack(W_cols)
        H_sub = 0.5 * (V_mat.T @ W_mat + W_mat.T @ V_mat)
        evals_s, Y_s = np.linalg.eigh(H_sub)
        ritz_vecs = V_mat @ Y_s
        overlaps = np.abs(v0 @ ritz_vecs)
        best = int(np.argmax(overlaps))
        theta_cur = float(evals_s[best])
        u_cur = ritz_vecs[:, best]
        r_vec = (W_mat @ Y_s[:, best]) - theta_cur * u_cur
        if float(np.linalg.norm(r_vec)) / max(abs(theta_cur), 1.0) < 1e-9:
            break

        denom = h_diag - theta_cur
        denom = np.where(
            np.abs(denom) < precond_floor,
            np.where(denom >= 0.0, precond_floor, -precond_floor),
            denom,
        )
        t_new = -r_vec / denom
        if Q_orth is not None:
            t_new = t_new - Q_orth @ (Q_orth.T @ t_new)
        # Two-pass MGS orthogonalization against V_mat
        for _pass in range(2):
            for vc in V_cols:
                t_new = t_new - float(np.dot(vc, t_new)) * vc
        nt = float(np.linalg.norm(t_new))
        if nt < 1e-12:
            break
        t_new /= nt
        if len(V_cols) >= max_sub:
            # Restart around top-overlap vector plus r_vec residual direction
            r_dir = r_vec.copy()
            r_dir = r_dir - float(np.dot(u_cur, r_dir)) * u_cur
            nr = float(np.linalg.norm(r_dir))
            V_cols = [u_cur]
            W_cols = [_mv_proj(u_cur)]
            if nr > 1e-12:
                r_dir /= nr
                V_cols.append(r_dir)
                W_cols.append(_mv_proj(r_dir))
        V_cols.append(t_new)
        W_cols.append(_mv_proj(t_new))

    n_u = float(np.linalg.norm(u_cur))
    if n_u > 0.0:
        u_cur = u_cur / n_u
    return u_cur.reshape(shape4)


def _solve_single_state_dmrg_x(
    mpo: Sequence[np.ndarray],
    init_mps: List[np.ndarray],
    prev_states: Sequence[List[np.ndarray]],
    tb: _TensorBackend,
    chi_max: int = 32,
    n_sweeps: int = 4,
    svd_tol: float = 1e-11,
) -> List[np.ndarray]:
    """Refine an MPS eigenstate via two-site DMRG-X sweeps."""
    n_modes = len(mpo)
    mps = _mps_left_canonicalize(init_mps)
    if n_modes == 1:
        W0 = mpo[0]
        H0 = W0[0, :, :, 0]
        H0 = 0.5 * (H0 + H0.T)
        _, vecs = np.linalg.eigh(H0)
        c0 = mps[0].reshape(-1)
        best = int(np.argmax(np.abs(c0 @ vecs)))
        return [vecs[:, best].reshape(1, H0.shape[0], 1)]

    # Precompute MPO right environments and overlap right environments against prev_states
    R_envs = _build_all_right_envs(mps, mpo, tb)
    L_envs: List[Optional[np.ndarray]] = [None] * n_modes
    L_envs[0] = np.ones((1, 1, 1), dtype=np.float64)

    n_prev = len(prev_states)
    prev_L = [[np.ones((1, 1), dtype=np.float64) for _ in range(n_modes)] for _ in range(n_prev)]
    prev_R: List[List[np.ndarray]] = []
    for p_mps in prev_states:
        r_list = [np.ones((1, 1), dtype=np.float64)] * n_modes
        cur = np.ones((1, 1), dtype=np.float64)
        r_list[n_modes - 1] = cur
        for m in range(n_modes - 1, 0, -1):
            # cur: (p_r, s_r), p_mps[m]: (p_l, n, p_r), mps[m]: (s_l, n, s_r)
            cur = tb.einsum("ij,ani,bnj->ab", cur, p_mps[m], mps[m])
            r_list[m - 1] = cur
        prev_R.append(r_list)

    def _svd_split(theta: np.ndarray, direction: str) -> Tuple[np.ndarray, np.ndarray]:
        dl, n1, n2, dr = theta.shape
        mat = theta.reshape(dl * n1, n2 * dr)
        U, S, Vt = np.linalg.svd(mat, full_matrices=False)
        keep = S > (svd_tol * max(float(S[0]), 1e-16))
        chi = max(1, min(int(np.sum(keep)), chi_max))
        U = U[:, :chi]
        S = S[:chi]
        Vt = Vt[:chi, :]
        sn = float(np.linalg.norm(S))
        if sn > 0.0:
            S = S / sn
        if direction == "right":
            return U.reshape(dl, n1, chi), (S[:, None] * Vt).reshape(chi, n2, dr)
        return (U * S[None, :]).reshape(dl, n1, chi), Vt.reshape(chi, n2, dr)

    def _local_ortho_vecs(b_idx: int) -> List[np.ndarray]:
        vecs = []
        for pid in range(n_prev):
            Lp = prev_L[pid][b_idx]  # (p_l, s_l)
            Rp = prev_R[pid][b_idx + 1]  # (p_r, s_r)
            P1 = prev_states[pid][b_idx]
            P2 = prev_states[pid][b_idx + 1]
            # Lp:(pl, sl), P1:(pl, n, pm), P2:(pm, m, pr), Rp:(pr, sr) -> (sl, n, m, sr)
            loc = tb.einsum("ab,ani,imj,jk->bnmk", Lp, P1, P2, Rp)
            if np.linalg.norm(loc) > 1e-10:
                vecs.append(loc)
        return vecs

    for _sweep in range(n_sweeps):
        # Rightward sweep: bonds 0 .. M-2
        for b in range(n_modes - 1):
            theta0 = tb.einsum("ani,imj->anmj", mps[b], mps[b + 1])
            ortho = _local_ortho_vecs(b)
            theta_sol = _solve_local_targeted(
                L_envs[b], mpo[b], mpo[b + 1], R_envs[b + 1], theta0, ortho, tb
            )
            A_l, B_r = _svd_split(theta_sol, direction="right")
            mps[b] = A_l
            mps[b + 1] = B_r
            if b + 1 < n_modes - 1:
                L_envs[b + 1] = _update_left_env(L_envs[b], A_l, mpo[b], A_l, tb)
                for pid in range(n_prev):
                    prev_L[pid][b + 1] = tb.einsum(
                        "ab,ani,bnj->ij", prev_L[pid][b], prev_states[pid][b], A_l
                    )

        # Leftward sweep: bonds M-2 .. 0
        for b in range(n_modes - 2, -1, -1):
            theta0 = tb.einsum("ani,imj->anmj", mps[b], mps[b + 1])
            ortho = _local_ortho_vecs(b)
            theta_sol = _solve_local_targeted(
                L_envs[b], mpo[b], mpo[b + 1], R_envs[b + 1], theta0, ortho, tb
            )
            A_l, B_r = _svd_split(theta_sol, direction="left")
            mps[b] = A_l
            mps[b + 1] = B_r
            if b > 0:
                R_envs[b] = _update_right_env(R_envs[b + 1], B_r, mpo[b + 1], B_r, tb)
                for pid in range(n_prev):
                    prev_R[pid][b] = tb.einsum(
                        "ij,ani,bnj->ab", prev_R[pid][b + 1], prev_states[pid][b + 1], B_r
                    )

    return _mps_left_canonicalize(mps)


def dmrg_numerical_diagonalization(
    freqs,
    Ljs,
    phi_zpf,
    *,
    cos_trunc: int = 8,
    fock_trunc: Union[int, Sequence[int]] = 7,
    use_full_cos: bool = True,
    chi_prime: bool = False,
    chi_max: int = 32,
    n_sweeps: int = 4,
    backend: str = "auto",
    phi_ext: Optional[Union[float, Sequence[float]]] = None,
    harmonics: Optional[Sequence[Any]] = None,
    assignment: str = "hungarian",
):
    """Diagonalize the EPR Hamiltonian via MPO + Two-Site DMRG without ``N^M`` vectors.

    Parameters
    ----------
    freqs : array-like
        Linearized eigenmode frequencies in **GHz**, length ``M``.
    Ljs : array-like
        Junction inductances in **Henries**, length ``J``.
    phi_zpf : array-like
        Reduced zero-point phase fluctuations, shape ``(M, J)``.
    cos_trunc : int, optional
        Cosine Taylor truncation when ``use_full_cos=False``.  Default ``8``.
    fock_trunc : int or sequence of int, optional
        Uniform or per-mode Fock truncation.  Default ``7``.
    use_full_cos : bool, optional
        If ``True`` (default), use exact full cosine harmonics via the 2x2 real
        rotation MPO.  If ``False``, use the binomial ``cos_trunc`` Taylor MPO.
    chi_prime : bool, optional
        Also extract 3-photon Kerr matrix ``chi_prime_ND`` (MHz).  Default ``False``.
    chi_max : int, optional
        Maximum MPS bond dimension during two-site DMRG sweeps.  Default ``32``.
    n_sweeps : int, optional
        Number of back-and-forth DMRG sweeps per target state.  Default ``4``.
    backend : {"auto", "numpy", "jax", "cupy", "cuquantum"}, optional
        Tensor contraction backend.  Default ``"auto"``.
    phi_ext : float or sequence of float, optional
        Flux bias(es) in radians when ``use_full_cos=True``.  Default ``None``.
    harmonics : sequence, optional
        Cosine harmonic tuples ``[(r, c_r), ...]`` when ``use_full_cos=True``.
    assignment : {"hungarian", "greedy"}, optional
        Bare-state labeling method.  Default ``"hungarian"``.

    Returns
    -------
    f_ND : numpy.ndarray
        Dressed frequencies in **Hz**, shape ``(M,)``.
    chi_ND : numpy.ndarray
        Anharmonicity / cross-Kerr matrix in **MHz** (positive = red shift).
    chi_prime_ND : numpy.ndarray, optional
        3-photon Kerr matrix in **MHz** when ``chi_prime=True``.
    """
    tb = _TensorBackend(backend)
    freqs_arr = np.asarray(freqs, dtype=np.float64)
    ljs_arr = np.asarray(Ljs, dtype=np.float64)
    phi_arr = np.asarray(phi_zpf, dtype=np.float64)
    assert np.all(freqs_arr < 1e6), "Please input the frequencies in GHz."
    assert np.all(ljs_arr < 1e-3), "Please input the inductances in Henries."

    n_modes = len(freqs_arr)
    min_req = 4 if chi_prime else 3
    dims = normalize_fock_trunc(fock_trunc, n_modes, min_levels=min_req)

    mpo = build_epr_mpo(
        freqs_arr,
        ljs_arr,
        phi_arr,
        fock_trunc=dims,
        use_full_cos=use_full_cos,
        cos_trunc=cos_trunc,
        phi_ext=phi_ext,
        harmonics=harmonics,
    )

    # Enumerate bare Fock occupations needed for 0-, 1-, 2- (and optional 3-) photon manifolds
    req_occs: List[Tuple[int, ...]] = [(0,) * n_modes]
    occ_1: Dict[int, int] = {}
    for i in range(n_modes):
        occ = [0] * n_modes
        occ[i] = 1
        occ_1[i] = len(req_occs)
        req_occs.append(tuple(occ))

    occ_2: Dict[Tuple[int, int], int] = {}
    for i in range(n_modes):
        for j in range(i, n_modes):
            occ = [0] * n_modes
            occ[i] += 1
            occ[j] += 1
            occ_2[(i, j)] = len(req_occs)
            req_occs.append(tuple(occ))

    occ_3: Dict[Tuple[int, int], int] = {}
    if chi_prime:
        for i in range(n_modes):
            for j in range(i, n_modes):
                occ = [0] * n_modes
                occ[i] += 1
                occ[j] += 2
                occ_3[(i, j)] = len(req_occs)
                req_occs.append(tuple(occ))

    # Sort target bare states by bare energy so lower states anchor orthogonalization cleanly
    bare_energies = [float(np.dot(freqs_arr, occ)) for occ in req_occs]
    solve_order = sorted(range(len(req_occs)), key=lambda idx: bare_energies[idx])

    mps_list: List[List[np.ndarray]] = [None] * len(req_occs)  # type: ignore[list-item]
    solved_so_far: List[List[np.ndarray]] = []

    for r_idx in solve_order:
        occ = req_occs[r_idx]
        init_mps = _bare_product_mps(occ, dims)
        st_mps = _solve_single_state_dmrg_x(
            mpo,
            init_mps,
            [],
            tb,
            chi_max=chi_max,
            n_sweeps=n_sweeps,
        )
        # If exact degeneracy / resonance caused collapse onto a previous state,
        # re-solve orthogonally against collided partner(s).
        collided = [
            prev
            for prev in solved_so_far
            if abs(_mps_overlap(st_mps, prev, tb)) > 0.35
        ]
        if collided:
            st_mps = _solve_single_state_dmrg_x(
                mpo,
                init_mps,
                collided,
                tb,
                chi_max=chi_max,
                n_sweeps=n_sweeps,
            )
        mps_list[r_idx] = st_mps
        solved_so_far.append(st_mps)

    # Exact MPS Rayleigh-Ritz subspace diagonalization over all K target states
    k_tot = len(req_occs)
    S_sub = np.zeros((k_tot, k_tot), dtype=np.float64)
    H_sub = np.zeros((k_tot, k_tot), dtype=np.float64)
    for a in range(k_tot):
        S_sub[a, a] = _mps_overlap(mps_list[a], mps_list[a], tb)
        H_sub[a, a] = _mps_expectation_mpo(mps_list[a], mpo, mps_list[a], tb)
        for b in range(a + 1, k_tot):
            sab = _mps_overlap(mps_list[a], mps_list[b], tb)
            hab = _mps_expectation_mpo(mps_list[a], mpo, mps_list[b], tb)
            S_sub[a, b] = S_sub[b, a] = sab
            H_sub[a, b] = H_sub[b, a] = hab

    S_sub = 0.5 * (S_sub + S_sub.T)
    H_sub = 0.5 * (H_sub + H_sub.T)
    s_vals, s_vecs = np.linalg.eigh(S_sub)
    keep_s = s_vals > 1e-10
    s_inv_sqrt = s_vecs[:, keep_s] @ np.diag(1.0 / np.sqrt(s_vals[keep_s])) @ s_vecs[:, keep_s].T
    H_orth = s_inv_sqrt @ H_sub @ s_inv_sqrt
    H_orth = 0.5 * (H_orth + H_orth.T)
    evals_hz, C_orth = np.linalg.eigh(H_orth)
    C_mix = s_inv_sqrt @ C_orth  # shape (k_tot, n_eig)

    # O(M * chi^2) exact overlaps between every bare occ[a] and every MPS mps_list[b]
    overlaps_bare_mps = np.zeros((k_tot, k_tot), dtype=np.float64)
    for a, occ in enumerate(req_occs):
        for b in range(k_tot):
            overlaps_bare_mps[a, b] = _mps_fock_overlap(mps_list[b], occ)
    overlaps_dressed = overlaps_bare_mps @ C_mix  # (k_tot_bare, n_eig)
    overlaps_sq = np.square(overlaps_dressed)

    if assignment == "hungarian":
        row_ind, col_ind = linear_sum_assignment(-overlaps_sq)
        assigned = {int(r): int(c) for r, c in zip(row_ind, col_ind)}
    elif assignment == "greedy":
        assigned = {r: int(np.argmax(overlaps_sq[r])) for r in range(k_tot)}
    else:
        raise ValueError(
            f"Unknown assignment method {assignment!r}; expected 'hungarian' or 'greedy'."
        )

    # Verify eigenstate vacuum weight (warn only if low)
    if float(overlaps_sq[0, assigned[0]]) < 0.5:
        logger.warning(
            "Low bare-to-dressed vacuum overlap (%.3f) in DMRG solver; consider raising chi_max or n_sweeps.",
            float(overlaps_sq[0, assigned[0]]),
        )

    e_vac = float(evals_hz[assigned[0]])
    e_shifted = evals_hz - e_vac

    f1s_hz = np.array([e_shifted[assigned[occ_1[i]]] for i in range(n_modes)], dtype=np.float64)
    chis_hz = np.zeros((n_modes, n_modes), dtype=np.float64)
    chips_hz = np.zeros((n_modes, n_modes), dtype=np.float64) if chi_prime else None

    for i in range(n_modes):
        for j in range(i, n_modes):
            idx2 = occ_2[(i, j)]
            chi_val = e_shifted[assigned[idx2]] - (f1s_hz[i] + f1s_hz[j])
            chis_hz[i, j] = chi_val
            chis_hz[j, i] = chi_val
            if chi_prime and chips_hz is not None:
                idx3 = occ_3[(i, j)]
                chip_val = e_shifted[assigned[idx3]] - (f1s_hz[i] + 2.0 * f1s_hz[j]) - 2.0 * chi_val
                chips_hz[i, j] = chip_val
                chips_hz[j, i] = chip_val

    chi_ND_mhz = -1.0 * chis_hz * 1e-6
    if chi_prime and chips_hz is not None:
        return f1s_hz, chi_ND_mhz, -1.0 * chips_hz * 1e-6
    return f1s_hz, chi_ND_mhz
