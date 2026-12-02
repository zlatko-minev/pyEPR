"""
Multi-port Black-Box Quantization (BBQ) and Barycentric AAA Immittance Modeling.

Implements:

* :func:`aaa_rational_fit` — Nakatsukasa-Sete-Trefethen Adaptive Antoulas-Anderson
  (AAA) barycentric rational approximation with analytic derivative, pole, and
  zero extraction (*SIAM J. Sci. Comput.* 2018).
* :func:`immittance_quantization` — Exact :math:`J`-port Foster/eigen-zero
  admittance quantization (:math:`Y(\\omega) = Z(\\omega)^{-1}`), recovering
  multi-mode frequencies, quality factors, and **exact signed** multi-junction
  :math:`\\varphi_{\\mathrm{zpf}}` matrices directly from simulated or measured
  :math:`Z(\\omega)` matrices.
"""
# pylint: disable=invalid-name

from __future__ import annotations

from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
from scipy import linalg as scipy_linalg
from scipy.optimize import brentq

from .constants import hbar
from .constants import fluxQ

__all__ = [
    "aaa_rational_fit",
    "immittance_quantization",
]


def _barycentric_eval(
    x_eval: np.ndarray,
    z_sup: np.ndarray,
    f_sup: np.ndarray,
    w_sup: np.ndarray,
) -> np.ndarray:
    """Evaluate barycentric rational approximant safely at support and non-support points."""
    x_arr = np.atleast_1d(np.asarray(x_eval, dtype=np.complex128))
    out = np.empty(x_arr.shape, dtype=np.complex128)

    diff = x_arr[:, None] - z_sup[None, :]
    exact_mask = np.abs(diff) == 0.0
    any_exact = np.any(exact_mask, axis=1)

    if np.any(~any_exact):
        d_sub = diff[~any_exact]
        inv_d = 1.0 / d_sub
        num = inv_d @ (w_sup * f_sup)
        den = inv_d @ w_sup
        out[~any_exact] = num / den

    if np.any(any_exact):
        rows = np.where(any_exact)[0]
        cols = np.argmax(exact_mask[rows], axis=1)
        out[rows] = f_sup[cols]

    return out


def _barycentric_eval_and_deriv(
    x_scalar: float,
    z_sup: np.ndarray,
    f_sup: np.ndarray,
    w_sup: np.ndarray,
) -> Tuple[complex, complex]:
    """Evaluate barycentric ``r(x)`` and exact analytic derivative ``r'(x)``."""
    x_c = complex(x_scalar)
    diff = x_c - z_sup
    exact = np.where(np.abs(diff) < 1e-14 * max(abs(x_c), 1.0))[0]
    if len(exact) > 0:
        # Exact derivative at support point j via limit formula:
        j = int(exact[0])
        val = complex(f_sup[j])
        other = [k for k in range(len(z_sup)) if k != j]
        if not other:
            return val, 0.0j
        dz = z_sup[j] - z_sup[other]
        num_lim = np.sum(w_sup[other] * (f_sup[other] - f_sup[j]) / dz)
        return val, complex(num_lim / w_sup[j])

    inv_d = 1.0 / diff
    inv_d2 = inv_d * inv_d
    N = np.sum(w_sup * f_sup * inv_d)
    D = np.sum(w_sup * inv_d)
    Np = -np.sum(w_sup * f_sup * inv_d2)
    Dp = -np.sum(w_sup * inv_d2)
    val = N / D
    deriv = (Np * D - N * Dp) / (D * D)
    return complex(val), complex(deriv)


def aaa_rational_fit(
    points: np.ndarray,
    values: np.ndarray,
    *,
    tol: float = 1e-11,
    max_terms: int = 40,
) -> Dict[str, Any]:
    """Compute a barycentric AAA rational approximant to tabular complex data.

    Parameters
    ----------
    points : array-like
        Sample coordinates (typically angular frequencies ``omega`` or scaled
        frequencies).
    values : array-like
        Complex or real function samples matching ``points``.
    tol : float, optional
        Relative stopping tolerance.  Default ``1e-11``.
    max_terms : int, optional
        Maximum number of support points.  Default ``40``.

    Returns
    -------
    dict
        Keys ``"eval"`` (callable ``r(x)``), ``"eval_deriv"`` (callable
        ``(r(x), r'(x))``), ``"poles"``, ``"zeros"``, ``"support_points"``,
        ``"support_values"``, ``"weights"``, and ``"max_rel_error"``.
    """
    Z = np.asarray(points, dtype=np.complex128).ravel()
    F = np.asarray(values, dtype=np.complex128).ravel()
    if len(Z) != len(F) or len(Z) < 2:
        raise ValueError("`points` and `values` must have matching length >= 2.")

    # Rescale domain to [-1, 1] for optimal Loewner matrix conditioning
    z_center = 0.5 * (np.min(Z.real) + np.max(Z.real)) + 1j * 0.5 * (np.min(Z.imag) + np.max(Z.imag))
    z_scale = max(float(np.max(np.abs(Z - z_center))), 1.0)
    Z_s = (Z - z_center) / z_scale

    M = len(Z_s)
    f_norm = max(float(np.max(np.abs(F))), 1e-30)
    max_m = min(int(max_terms), M)

    sup_idx: List[int] = []
    # Start greedy point furthest from mean
    idx0 = int(np.argmax(np.abs(F - np.mean(F))))
    sup_idx.append(idx0)

    W = np.ones(1, dtype=np.complex128)
    rel_err = np.inf

    for _step in range(1, max_m):
        mask = np.ones(M, dtype=bool)
        mask[sup_idx] = False
        rem_idx = np.where(mask)[0]
        if len(rem_idx) == 0:
            break

        if len(sup_idx) == 1:
            R_rem = np.full(len(rem_idx), F[sup_idx[0]], dtype=np.complex128)
        else:
            R_rem = _barycentric_eval(Z_s[rem_idx], Z_s[sup_idx], F[sup_idx], W)

        errs = np.abs(F[rem_idx] - R_rem)
        max_pos = int(np.argmax(errs))
        rel_err = float(errs[max_pos]) / f_norm
        if rel_err <= tol and len(sup_idx) >= 2:
            break

        sup_idx.append(int(rem_idx[max_pos]))
        mask = np.ones(M, dtype=bool)
        mask[sup_idx] = False
        rem_idx = np.where(mask)[0]
        if len(rem_idx) == 0:
            break

        z_s = Z_s[sup_idx]
        f_s = F[sup_idx]
        z_r = Z_s[rem_idx]
        f_r = F[rem_idx]

        # Loewner matrix C_{i,j} * (f_r[i] - f_s[j]) = (f_r[i] - f_s[j]) / (z_r[i] - z_s[j])
        C = 1.0 / (z_r[:, None] - z_s[None, :])
        L = C * (f_r[:, None] - f_s[None, :])
        _, _, Vh = np.linalg.svd(L, full_matrices=False)
        W = np.conj(Vh[-1, :])

    z_sup_orig = Z[sup_idx]
    f_sup = F[sup_idx]
    w_sup = W

    # Arrowhead companion generalized eigenproblems for poles and zeros
    m_s = len(z_sup_orig)
    poles = np.array([], dtype=np.complex128)
    zeros = np.array([], dtype=np.complex128)
    if m_s >= 2:
        B_mat = np.eye(m_s + 1, dtype=np.complex128)
        B_mat[0, 0] = 0.0
        A_p = np.zeros((m_s + 1, m_s + 1), dtype=np.complex128)
        A_p[0, 1:] = w_sup
        A_p[1:, 0] = 1.0
        A_p[1:, 1:] = np.diag(Z_s[sup_idx])
        eig_p = scipy_linalg.eigvals(A_p, B_mat, check_finite=False)
        finite_p = np.isfinite(eig_p) & (np.abs(eig_p) < 1e8)
        poles = z_center + z_scale * eig_p[finite_p]

        A_z = A_p.copy()
        A_z[0, 1:] = w_sup * f_sup
        eig_z = scipy_linalg.eigvals(A_z, B_mat, check_finite=False)
        finite_z = np.isfinite(eig_z) & (np.abs(eig_z) < 1e8)
        zeros = z_center + z_scale * eig_z[finite_z]

    R_all = _barycentric_eval(Z, z_sup_orig, f_sup, w_sup)
    final_rel = float(np.max(np.abs(F - R_all))) / f_norm

    def _eval(x):
        x_a = np.asarray(x, dtype=np.complex128)
        scalar = x_a.ndim == 0
        res = _barycentric_eval(x_a.ravel(), z_sup_orig, f_sup, w_sup)
        return res[0] if scalar else res.reshape(x_a.shape)

    def _eval_deriv(x_scalar: float) -> Tuple[complex, complex]:
        return _barycentric_eval_and_deriv(float(x_scalar), z_sup_orig, f_sup, w_sup)

    return {
        "eval": _eval,
        "eval_deriv": _eval_deriv,
        "poles": poles,
        "zeros": zeros,
        "support_points": z_sup_orig,
        "support_values": f_sup,
        "weights": w_sup,
        "max_rel_error": final_rel,
    }


def _evaluate_admittance_and_deriv(
    omega: float,
    fits: Optional[List[List[Optional[Dict[str, Any]]]]],
    omega_grid: np.ndarray,
    Y_grid: np.ndarray,
    method: str,
) -> Tuple[np.ndarray, np.ndarray]:
    """Evaluate ``Y(omega)`` and ``dY/domega`` using AAA rational models or local cubic."""
    n_j = Y_grid.shape[1]
    Y = np.zeros((n_j, n_j), dtype=np.complex128)
    dY = np.zeros((n_j, n_j), dtype=np.complex128)

    if method == "aaa" and fits is not None:
        for i in range(n_j):
            for j in range(i, n_j):
                val, der = fits[i][j]["eval_deriv"](omega)
                Y[i, j] = Y[j, i] = val
                dY[i, j] = dY[j, i] = der
        return Y, dY

    # Fallback local polynomial interpolation (3rd-order / 4-point stencil in omega)
    idx = int(np.searchsorted(omega_grid, omega))
    lo = max(0, min(len(omega_grid) - 4, idx - 2))
    hi = min(len(omega_grid), lo + 4)
    w_loc = omega_grid[lo:hi]
    w0 = w_loc[0]
    w_scale = max(float(w_loc[-1] - w0), 1.0)
    x_loc = (w_loc - w0) / w_scale
    x_eval = (omega - w0) / w_scale
    deg = min(3, len(w_loc) - 1)
    for i in range(n_j):
        for j in range(i, n_j):
            re_p = np.polyfit(x_loc, Y_grid[lo:hi, i, j].real, deg)
            im_p = np.polyfit(x_loc, Y_grid[lo:hi, i, j].imag, deg)
            re_v = float(np.polyval(re_p, x_eval))
            im_v = float(np.polyval(im_p, x_eval))
            re_d = float(np.polyval(np.polyder(re_p), x_eval)) / w_scale
            im_d = float(np.polyval(np.polyder(im_p), x_eval)) / w_scale
            Y[i, j] = Y[j, i] = re_v + 1j * im_v
            dY[i, j] = dY[j, i] = re_d + 1j * im_d
    return Y, dY


def immittance_quantization(
    freqs,
    zmat,
    ljs,
    *,
    method: str = "aaa",
    cos_trunc: int = 8,
    fock_trunc: Union[int, Sequence[int]] = 8,
    use_full_cos: bool = False,
    solver: str = "dvr",
    return_modes: bool = False,
    show_fit: bool = False,
):
    """Multi-port Black-Box Quantization (BBQ) from frequency-domain ``Z(f)``.

    Computes ``Y(f) = Z(f)^(-1)`` at every sampled frequency, constructs an
    analytic multi-port immittance model (Barycentric AAA rational fit by
    default), locates every upward eigen-zero :math:`\\lambda_r(\\omega_m) = 0`
    of the Hermitian susceptance :math:`B(\\omega) = \\tfrac{1}{2i}(Y - Y^\\dagger)`,
    extracts **exact signed** multi-junction :math:`\\varphi_{\\mathrm{zpf}}^{(m,j)}`
    from the null eigenvector :math:`\\mathbf{v}_m` and generalized Foster slope
    :math:`C_{\\mathrm{eff}, m} = \\tfrac{1}{2}\\mathbf{v}_m^\\dagger B'(\\omega_m)\\mathbf{v}_m`,
    and diagonalizes the resulting nonlinear EPR Hamiltonian.

    Parameters
    ----------
    freqs : array-like
        Sampled frequencies in **Hz** (or automatically treated as GHz if
        ``max(freqs) < 1e6``).
    zmat : array-like
        Complex impedance matrices of shape ``(N_f, J, J)`` including linearized
        junction reactances.
    ljs : array-like
        Junction inductances in **Henries**, length ``J``.
    method : {"aaa", "poly"}, optional
        Immittance interpolator: barycentric AAA rational fit (``"aaa"``,
        default) or local polynomial fit (``"poly"``).
    cos_trunc, fock_trunc, use_full_cos, solver :
        Quantization options passed to
        :func:`~pyEPR.calcs.back_box_numeric.epr_numerical_diagonalization`.
    return_modes : bool, optional
        If ``True``, return an expanded dictionary containing ``f_ND``,
        ``chi_ND``, ``f0_hz``, ``Q_modes``, ``kappa_hz``, ``C_eff_F``,
        and ``phi_zpf``.
    show_fit : bool, optional
        If ``True``, plot ``Im(Y_00)`` zero crossings on the current figure.

    Returns
    -------
    tuple or dict
        By default ``(f_ND_hz, chi_ND_mhz, phi_zpf, f0_hz)`` matching
        ``black_box_hamiltonian_nq`` conventions, or full mode dict if
        ``return_modes=True``.
    """
    from .back_box_numeric import epr_numerical_diagonalization  # pylint: disable=import-outside-toplevel

    freqs_arr = np.asarray(freqs, dtype=np.float64)
    if np.max(freqs_arr) < 1e6:
        freqs_hz = freqs_arr * 1e9
    else:
        freqs_hz = freqs_arr
    ljs_arr = np.asarray(ljs, dtype=np.float64)
    z_arr = np.asarray(zmat, dtype=np.complex128)
    n_f, n_j, n_j2 = z_arr.shape
    assert n_f == len(freqs_hz) and n_j == n_j2 == len(ljs_arr)

    order = np.argsort(freqs_hz)
    freqs_hz = freqs_hz[order]
    z_arr = z_arr[order]
    omega_grid = 2.0 * np.pi * freqs_hz

    Y_grid = np.empty_like(z_arr)
    for k in range(n_f):
        Y_grid[k] = np.linalg.inv(z_arr[k])
    B_grid = 0.5 * (Y_grid - np.conj(np.swapaxes(Y_grid, 1, 2))) / 1j
    B_grid = 0.5 * (B_grid + np.conj(np.swapaxes(B_grid, 1, 2))).real

    fits: Optional[List[List[Optional[Dict[str, Any]]]]] = None
    if method == "aaa":
        fits = [[None] * n_j for _ in range(n_j)]
        for i in range(n_j):
            for j in range(i, n_j):
                fits[i][j] = aaa_rational_fit(omega_grid, Y_grid[:, i, j], tol=1e-10)
    elif method != "poly":
        raise ValueError(f"Unknown method {method!r}; expected 'aaa' or 'poly'.")

    # Evaluate B(omega) eigenvalues on a fine grid to bracket every upward eigen-zero (- -> +)
    fine_n = max(512, 8 * n_f)
    omega_fine = np.linspace(omega_grid[0], omega_grid[-1], fine_n)
    evals_fine = np.empty((fine_n, n_j), dtype=np.float64)
    for k, om in enumerate(omega_fine):
        Yk, _ = _evaluate_admittance_and_deriv(om, fits, omega_grid, Y_grid, method)
        Bk = 0.5 * (Yk - Yk.conj().T) / 1j
        Bk = 0.5 * (Bk + Bk.T).real
        evals_fine[k] = np.linalg.eigvalsh(Bk)

    # Detect upward sign flips along sorted eigenvalue branches (avoiding pole wrap-arounds)
    cand_roots: List[Tuple[float, np.ndarray]] = []
    for branch in range(n_j):
        lam_b = evals_fine[:, branch]
        # Only track finite smooth crossings (skip huge pole jumps!)
        med_scale = max(float(np.median(np.abs(lam_b))), 1e-6)
        up = np.where((lam_b[:-1] <= 0.0) & (lam_b[1:] > 0.0) & (np.abs(lam_b[1:] - lam_b[:-1]) < 200.0 * med_scale))[0]
        for k in up:
            w_a, w_b = float(omega_fine[k]), float(omega_fine[k + 1])

            def _branch_val(w_val: float, br: int = branch) -> float:
                Yw, _ = _evaluate_admittance_and_deriv(w_val, fits, omega_grid, Y_grid, method)
                Bw = 0.5 * (Yw - Yw.conj().T) / 1j
                Bw = 0.5 * (Bw + Bw.T).real
                return float(np.linalg.eigvalsh(Bw)[br])

            w_root = float(brentq(_branch_val, w_a, w_b, xtol=1e-12 * max(w_b, 1.0)))
            Yw, dYw = _evaluate_admittance_and_deriv(w_root, fits, omega_grid, Y_grid, method)
            Bw = 0.5 * (Yw - Yw.conj().T) / 1j
            Bw = 0.5 * (Bw + Bw.T).real
            dBw = 0.5 * (dYw - dYw.conj().T) / 1j
            dBw = 0.5 * (dBw + dBw.T).real
            wvals, wvecs = np.linalg.eigh(Bw)
            idx_zero = int(np.argmin(np.abs(wvals)))
            if abs(wvals[idx_zero]) > 1e-2 * max(med_scale, 1.0):
                continue
            v_m = wvecs[:, idx_zero]
            # Gauge-fix sign so largest component is positive
            j_ref = int(np.argmax(np.abs(v_m)))
            if v_m[j_ref] < 0.0:
                v_m = -v_m
            slope = float(v_m @ dBw @ v_m)
            if slope > 0.0:
                cand_roots.append((w_root, v_m))

    # Deduplicate any identical roots within 1e-6 relative frequency tolerance
    cand_roots.sort(key=lambda item: item[0])
    unique_roots: List[Tuple[float, np.ndarray]] = []
    for w_r, v_r in cand_roots:
        if not unique_roots or abs(w_r - unique_roots[-1][0]) > 1e-6 * max(w_r, 1.0):
            unique_roots.append((w_r, v_r))

    if not unique_roots:
        raise RuntimeError(
            "No upward susceptance eigen-zeros found in frequency sweep."
        )

    n_modes = len(unique_roots)
    f0s_hz = np.zeros(n_modes, dtype=np.float64)
    c_eff = np.zeros(n_modes, dtype=np.float64)
    q_modes = np.zeros(n_modes, dtype=np.float64)
    kappa_hz = np.zeros(n_modes, dtype=np.float64)
    phi_zpf = np.zeros((n_modes, n_j), dtype=np.float64)

    for m, (w_m, v_m) in enumerate(unique_roots):
        Yw, dYw = _evaluate_admittance_and_deriv(w_m, fits, omega_grid, Y_grid, method)
        Gw = 0.5 * (Yw + Yw.conj().T).real
        dBw = 0.5 * (dYw - dYw.conj().T) / 1j
        dBw = 0.5 * (dBw + dBw.T).real

        c_m = 0.5 * float(v_m @ dBw @ v_m)
        g_m = float(v_m @ Gw @ v_m)
        f0s_hz[m] = w_m / (2.0 * np.pi)
        c_eff[m] = c_m
        kap_rad = max(g_m / c_m, 0.0)
        kappa_hz[m] = kap_rad / (2.0 * np.pi)
        q_modes[m] = (w_m / kap_rad) if kap_rad > 0.0 else np.inf
        phi_zpf[m, :] = (v_m * np.sqrt(hbar / (2.0 * w_m * c_m))) / fluxQ

    if show_fit:
        import matplotlib.pyplot as plt

        y00 = [
            _evaluate_admittance_and_deriv(om, fits, omega_grid, Y_grid, method)[0][0, 0].imag
            for om in omega_fine
        ]
        plt.plot(omega_fine / (2.0 * np.pi * 1e9), y00, label="Im Y[0,0]")
        for f0 in f0s_hz:
            plt.axvline(f0 * 1e-9, ls="--", lw=0.8)

    f_nd, chi_nd = epr_numerical_diagonalization(
        f0s_hz * 1e-9,
        ljs_arr,
        phi_zpf,
        cos_trunc=cos_trunc,
        fock_trunc=fock_trunc,
        use_full_cos=use_full_cos,
        solver=solver,
    )

    if return_modes:
        return {
            "f_ND": f_nd,
            "chi_ND": chi_nd,
            "f0_hz": f0s_hz,
            "phi_zpf": phi_zpf,
            "C_eff_F": c_eff,
            "Q_modes": q_modes,
            "kappa_hz": kappa_hz,
        }
    return f_nd, chi_nd, phi_zpf, f0s_hz
