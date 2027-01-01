"""
Exact Simultaneous Hermite-DVR and Matrix-Free FP64 Eigensolver for EPR.

Exploits the algebraic structure of multi-mode Josephson circuit Hamiltonians:
all junction phase operators are linear combinations of single-mode quadrature
operators :math:`\\hat{x}_m = \\hat{a}_m + \\hat{a}_m^\\dagger` acting on distinct
modes.  A single tensor-product Gauss-Hermite Discrete Variable Representation
(DVR) transform :math:`Q = \\bigotimes_m Q_m` simultaneously diagonalizes every
junction phase operator :math:`\\hat{\\varphi}_j` at once, collapsing the entire
multi-junction nonlinear potential into a single real ``float64`` diagonal grid.

The matrix-free operator applies :math:`\\hat{H}` to blocks of vectors using
only :math:`O(D \\sum_m N_m)` real FP64 FLOPs and :math:`O(D)` memory (where
:math:`D = \\prod_m N_m`), paired with an exact Fock-diagonal Preconditioned
Block-Davidson solver and Hungarian optimal state assignment.
"""
# pylint: disable=invalid-name

from __future__ import annotations

import math
from typing import Callable, Dict, Iterable, Optional, Sequence, Tuple, Union

import numpy as np
from scipy import linalg as scipy_linalg
from scipy.optimize import linear_sum_assignment

from .. import logger
from .constants import Planck as h
from .constants import fluxQ

__all__ = [
    "DVRHamiltonian",
    "block_davidson",
    "dvr_numerical_diagonalization",
    "hermite_dvr_1d",
    "identify_dressed_states",
    "normalize_fock_trunc",
    "supports_dvr_potential",
]


def normalize_fock_trunc(
    fock_trunc: Union[int, Sequence[int], np.ndarray],
    n_modes: int,
    min_levels: int = 2,
) -> Tuple[int, ...]:
    """Normalize scalar or per-mode Fock truncation into a tuple of integers.

    Parameters
    ----------
    fock_trunc : int or sequence of int
        Uniform truncation per mode (``int``) or per-mode truncations of
        length ``n_modes``.
    n_modes : int
        Number of eigenmodes.
    min_levels : int, optional
        Minimum allowed Hilbert-space dimension per mode.  Default ``2``.

    Returns
    -------
    tuple of int
        Per-mode Fock space dimensions ``(N_0, ..., N_{M-1})``.

    Raises
    ------
    ValueError
        If length does not match ``n_modes`` or any entry is below ``min_levels``.
    """
    if isinstance(fock_trunc, (int, np.integer)):
        dims = (int(fock_trunc),) * n_modes
    else:
        dims = tuple(int(d) for d in fock_trunc)
        if len(dims) != n_modes:
            raise ValueError(
                f"fock_trunc has length {len(dims)}, expected n_modes={n_modes}."
            )
    if any(d < min_levels for d in dims):
        raise ValueError(
            f"All entries in fock_trunc must be >= {min_levels}; got {dims}."
        )
    return dims


def hermite_dvr_1d(n_fock: int) -> Tuple[np.ndarray, np.ndarray]:
    """Compute 1D Gauss-Hermite DVR quadrature nodes and orthogonal transform.

    Diagonalizes the real symmetric quadrature matrix
    :math:`\\hat{x} = \\hat{a} + \\hat{a}^\\dagger` in the truncated Fock basis of
    dimension ``n_fock``, yielding eigenvalues ``lam`` and orthogonal matrix
    ``Q`` satisfying :math:`\\hat{x} = Q\\,\\mathrm{diag}(\\lambda)\\,Q^T`.

    Parameters
    ----------
    n_fock : int
        Number of Fock states in this mode (``>= 2``).

    Returns
    -------
    lam : numpy.ndarray
        Sorted real quadrature eigenvalues, shape ``(n_fock,)``.
    Q : numpy.ndarray
        Real orthogonal eigenvector matrix, shape ``(n_fock, n_fock)``.
    """
    n = int(n_fock)
    if n < 2:
        raise ValueError(f"n_fock must be >= 2; got {n_fock}.")
    off_diag = np.sqrt(np.arange(1, n, dtype=np.float64))
    x_mat = np.zeros((n, n), dtype=np.float64)
    idx = np.arange(n - 1)
    x_mat[idx, idx + 1] = off_diag
    x_mat[idx + 1, idx] = off_diag
    lam, Q = np.linalg.eigh(x_mat)
    return lam, Q


def _taylor_cos_correction(x: np.ndarray, cos_trunc: int) -> np.ndarray:
    """Evaluate truncated cosine correction matching ``MatrixOps.cos_approx``.

    Computes :math:`\\sum_{i=2}^{\\mathrm{cos\\_trunc}} (-1)^i x^{2i} / (2i)!`
    via Horner's scheme in ``x^2``.
    """
    order = int(cos_trunc)
    if order < 2:
        return np.zeros_like(x, dtype=np.float64)
    x2 = x * x
    coeffs = [
        ((-1.0) ** i) / float(math.factorial(2 * i)) for i in range(2, order + 1)
    ]
    acc = np.full_like(x2, coeffs[-1], dtype=np.float64)
    for c in reversed(coeffs[:-1]):
        acc = acc * x2 + c
    return acc * (x2 * x2)


def _full_cos_correction(x: np.ndarray) -> np.ndarray:
    """Exact cosine correction ``cos(x) - 1 + x**2 / 2``."""
    return np.cos(x) - 1.0 + 0.5 * (x * x)


def supports_dvr_potential(
    non_linear_potential: Optional[Union[Callable, Sequence[Callable]]]
) -> bool:
    """Return ``True`` if ``non_linear_potential`` can be evaluated elementwise by DVR."""
    if non_linear_potential is None:
        return True
    if isinstance(non_linear_potential, (list, tuple)):
        return all(hasattr(fn, "_epr_scalar_nl") for fn in non_linear_potential)
    return hasattr(non_linear_potential, "_epr_scalar_nl")


def _resolve_junction_potentials(
    n_juncs: int,
    cos_trunc: int,
    use_full_cos: bool,
    non_linear_potential: Optional[Union[Callable, Sequence[Callable]]],
) -> Tuple[Callable[[np.ndarray], np.ndarray], ...]:
    """Resolve scalar vectorized nonlinear potentials for all ``n_juncs`` junctions."""
    if non_linear_potential is None:
        if use_full_cos:
            return (_full_cos_correction,) * n_juncs
        return (lambda x: _taylor_cos_correction(x, cos_trunc),) * n_juncs

    if isinstance(non_linear_potential, (list, tuple)):
        if len(non_linear_potential) != n_juncs:
            raise ValueError(
                f"Expected {n_juncs} per-junction potentials, got {len(non_linear_potential)}."
            )
        fns = []
        for fn in non_linear_potential:
            if not hasattr(fn, "_epr_scalar_nl"):
                raise TypeError(
                    "Custom non_linear_potential without `_epr_scalar_nl` metadata "
                    "cannot be evaluated in DVR; use make_nonlinear_potential(V) or solver='qutip'."
                )
            fns.append(fn._epr_scalar_nl)
        return tuple(fns)

    if not hasattr(non_linear_potential, "_epr_scalar_nl"):
        raise TypeError(
            "Custom non_linear_potential without `_epr_scalar_nl` metadata "
            "cannot be evaluated in DVR; use make_nonlinear_potential(V) or solver='qutip'."
        )
    return (non_linear_potential._epr_scalar_nl,) * n_juncs


def apply_tucker_factors(
    tensor_flat: np.ndarray,
    dims: Sequence[int],
    factor_mats: Sequence[np.ndarray],
) -> np.ndarray:
    """Apply 1D mode operators ``factor_mats[m]`` along every mode axis.

    Parameters
    ----------
    tensor_flat : numpy.ndarray
        Real array of shape ``(D, B)`` where ``D = prod(dims)``.
    dims : sequence of int
        Mode dimensions ``(N_0, ..., N_{M-1})``.
    factor_mats : sequence of numpy.ndarray
        Matrices of shape ``(N_m, N_m)`` applied along each mode axis.

    Returns
    -------
    numpy.ndarray
        Transformed real array of shape ``(D, B)``.
    """
    D, B = tensor_flat.shape
    out = np.asarray(tensor_flat, dtype=np.float64)
    left = 1
    for n_m, mat in zip(dims, factor_mats):
        right = (D // (left * n_m)) * B
        out = np.matmul(mat, out.reshape(left, n_m, right))
        left *= n_m
    return out.reshape(D, B)


class DVRHamiltonian:
    """Matrix-free real ``float64`` EPR Hamiltonian via Simultaneous Hermite-DVR.

    Parameters
    ----------
    freqs_hz : array-like
        Linearized eigenmode frequencies in **Hz**, length ``M``.
    ljs_h : array-like
        Junction linear inductances in **Henries**, length ``J``.
    phi_zpf : array-like
        Reduced zero-point phase fluctuations, shape ``(M, J)``.
    fock_trunc : int or sequence of int, optional
        Fock truncation per mode.  Default ``9``.
    cos_trunc : int, optional
        Taylor truncation order when ``use_full_cos=False``.  Default ``8``.
    use_full_cos : bool, optional
        Use exact ``cos(phi) - 1 + phi**2 / 2`` instead of truncated Taylor series.
    non_linear_potential : callable or sequence of callable, optional
        Potential(s) annotated with ``_epr_scalar_nl`` (such as
        :func:`~pyEPR.calcs.back_box_numeric.make_nonlinear_potential` or
        :func:`~pyEPR.calcs.back_box_numeric.cos_full_correction`).
    """

    def __init__(
        self,
        freqs_hz: Sequence[float],
        ljs_h: Sequence[float],
        phi_zpf: np.ndarray,
        fock_trunc: Union[int, Sequence[int]] = 9,
        cos_trunc: int = 8,
        use_full_cos: bool = False,
        non_linear_potential: Optional[Union[Callable, Sequence[Callable]]] = None,
    ):
        self.freqs_hz = np.asarray(freqs_hz, dtype=np.float64)
        self.ljs_h = np.asarray(ljs_h, dtype=np.float64)
        self.phi_zpf = np.asarray(phi_zpf, dtype=np.float64)

        self.n_modes = int(self.freqs_hz.shape[0])
        self.n_juncs = int(self.ljs_h.shape[0])

        if self.freqs_hz.shape != (self.n_modes,):
            raise ValueError("freqs_hz must be 1-D.")
        if self.phi_zpf.shape != (self.n_modes, self.n_juncs):
            raise ValueError(
                f"phi_zpf shape {self.phi_zpf.shape} does not match "
                f"({self.n_modes}, {self.n_juncs})."
            )
        if np.isnan(self.phi_zpf).any() or np.isnan(self.ljs_h).any() or np.isnan(self.freqs_hz).any():
            raise ValueError("NaN values are not allowed in frequencies, Ljs, or phi_zpf.")

        self.dims = normalize_fock_trunc(fock_trunc, self.n_modes, min_levels=2)
        self.dim = int(math.prod(self.dims))

        ejs_j = fluxQ ** 2 / self.ljs_h
        self.fjs_hz = ejs_j / h

        self.lams: Tuple[np.ndarray, ...]
        self.Qs: Tuple[np.ndarray, ...]
        lams_list = []
        qs_list = []
        for n_m in self.dims:
            lam_m, q_m = hermite_dvr_1d(n_m)
            lams_list.append(lam_m)
            qs_list.append(q_m)
        self.lams = tuple(lams_list)
        self.Qs = tuple(qs_list)
        self.QTs = tuple(np.ascontiguousarray(q.T) for q in self.Qs)

        # Harmonic Fock diagonal: E_lin[n_0, ..., n_{M-1}] = sum_m f_m * n_m
        e_lin = np.zeros(self.dims, dtype=np.float64)
        for m, (n_m, f_m) in enumerate(zip(self.dims, self.freqs_hz)):
            shape = [1] * self.n_modes
            shape[m] = n_m
            e_lin += (f_m * np.arange(n_m, dtype=np.float64)).reshape(shape)
        self.E_lin_flat = np.ascontiguousarray(e_lin.reshape(-1))

        # Combined DVR potential grid (O(D) scratch, independent of n_juncs)
        nl_fns = _resolve_junction_potentials(
            self.n_juncs, cos_trunc=cos_trunc, use_full_cos=use_full_cos,
            non_linear_potential=non_linear_potential,
        )
        v_grid = np.zeros(self.dims, dtype=np.float64)
        phi_grid = np.empty(self.dims, dtype=np.float64)
        for j in range(self.n_juncs):
            phi_grid.fill(0.0)
            for m, lam_m in enumerate(self.lams):
                coef = self.phi_zpf[m, j]
                if coef != 0.0:
                    shape = [1] * self.n_modes
                    shape[m] = self.dims[m]
                    phi_grid += (coef * lam_m).reshape(shape)
            v_grid -= self.fjs_hz[j] * np.asarray(nl_fns[j](phi_grid), dtype=np.float64)
        self.V_grid_flat = np.ascontiguousarray(v_grid.reshape(-1))
        self._diag_cache: Optional[np.ndarray] = None

    def exact_diagonal(self) -> np.ndarray:
        """Return exact diagonal entries of ``H`` in the bare Fock basis (``O(D sum N_m)``)."""
        if self._diag_cache is None:
            q_sq = tuple(q * q for q in self.Qs)
            v_diag = apply_tucker_factors(
                self.V_grid_flat[:, None], self.dims, q_sq
            )[:, 0]
            self._diag_cache = self.E_lin_flat + v_diag
        return self._diag_cache

    def matmat(self, X: np.ndarray) -> np.ndarray:
        """Apply ``H`` to a block of Fock-space vectors ``X`` of shape ``(D, B)``."""
        X_arr = np.asarray(X, dtype=np.float64)
        squeeze = X_arr.ndim == 1
        if squeeze:
            X_arr = X_arr[:, None]
        T = apply_tucker_factors(X_arr, self.dims, self.QTs)
        T *= self.V_grid_flat[:, None]
        T = apply_tucker_factors(T, self.dims, self.Qs)
        T += self.E_lin_flat[:, None] * X_arr
        return T[:, 0] if squeeze else T

    def matvec(self, x: np.ndarray) -> np.ndarray:
        """Apply ``H`` to a single Fock-space vector ``x`` of shape ``(D,)``."""
        return self.matmat(x[:, None])[:, 0]

    def to_dense(self) -> np.ndarray:
        """Materialize the exact real symmetric ``(D, D)`` Hamiltonian matrix."""
        if self.n_modes == 1:
            q = self.Qs[0]
            h_nl = (q * self.V_grid_flat[None, :]) @ q.T
            h_mat = h_nl.copy()
            h_mat.flat[:: self.dim + 1] += self.E_lin_flat
            return 0.5 * (h_mat + h_mat.T)
        h_mat = self.matmat(np.eye(self.dim, dtype=np.float64))
        return 0.5 * (h_mat + h_mat.T)


def _orthonormalize_against(
    V: np.ndarray, T: np.ndarray, norm_tol: float = 1e-12
) -> np.ndarray:
    """Two-pass DGKS orthogonalization of ``T`` against orthonormal columns ``V``."""
    if T.shape[1] == 0:
        return T
    # First projection + internal QR
    T = T - V @ (V.T @ T)
    T = T - V @ (V.T @ T)
    col_norms = np.linalg.norm(T, axis=0)
    keep = col_norms > norm_tol
    if not np.any(keep):
        return np.empty((V.shape[0], 0), dtype=np.float64)
    T = T[:, keep] / col_norms[keep]
    Q, _ = np.linalg.qr(T, mode="reduced")
    # Second orthogonalization pass for machine-precision orthogonality
    Q = Q - V @ (V.T @ Q)
    col_norms = np.linalg.norm(Q, axis=0)
    keep = col_norms > 1e-10
    if not np.any(keep):
        return np.empty((V.shape[0], 0), dtype=np.float64)
    Q = Q[:, keep] / col_norms[keep]
    Q, R = np.linalg.qr(Q, mode="reduced")
    diag_r = np.abs(np.diag(R))
    valid = diag_r > 1e-10
    if not np.all(valid):
        Q = Q[:, valid]
    return Q


def block_davidson(
    op: DVRHamiltonian,
    k: int,
    tol: float = 1e-11,
    max_iter: int = 200,
    max_subspace: Optional[int] = None,
    block_size: Optional[int] = None,
    init_indices: Optional[Sequence[int]] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute the lowest ``k`` eigenpairs of ``op`` via Preconditioned Block-Davidson.

    Parameters
    ----------
    op : DVRHamiltonian
        Matrix-free real symmetric Hamiltonian operator.
    k : int
        Number of lowest algebraic eigenpairs to compute.
    tol : float, optional
        Relative residual convergence tolerance.  Default ``1e-11``.
    max_iter : int, optional
        Maximum Davidson iterations.  Default ``200``.
    max_subspace : int, optional
        Maximum subspace dimension before thick restart.
    block_size : int, optional
        Maximum number of correction vectors added per iteration.
    init_indices : sequence of int, optional
        Bare Fock basis indices guaranteed to be included in the initial subspace.

    Returns
    -------
    evals : numpy.ndarray
        Lowest ``k`` real eigenvalues in ascending order, shape ``(k,)``.
    evecs : numpy.ndarray
        Orthonormal eigenvectors, shape ``(D, k)``.
    """
    D = op.dim
    k = min(int(k), D)
    if k >= D - 2 or D <= 256:
        evals, evecs = scipy_linalg.eigh(op.to_dense())
        return evals[:k], evecs[:, :k]

    H_diag = op.exact_diagonal()
    diag_scale = max(float(np.max(np.abs(H_diag))), 1.0)
    precond_floor = 1e-3 * diag_scale

    if max_subspace is None:
        max_subspace = min(D, max(4 * k, k + 48))
    max_subspace = max(max_subspace, min(D, k + 12))
    if block_size is None:
        block_size = max(8, min(24, (max_subspace - k) // 2))

    # Build initial orthonormal subspace from lowest-H_diag Fock basis vectors
    order = np.argsort(H_diag, kind="mergesort")
    n_init = min(D, max(k + 8, min(max_subspace // 2, k + 16)))
    chosen = list(order[:n_init])
    if init_indices is not None:
        seen = set(chosen)
        for idx in init_indices:
            idx_i = int(idx)
            if idx_i not in seen and 0 <= idx_i < D:
                chosen.append(idx_i)
                seen.add(idx_i)
        if len(chosen) > max_subspace - block_size:
            chosen = chosen[: max(k + 4, max_subspace - block_size)]

    V = np.zeros((D, len(chosen)), dtype=np.float64)
    for col, row in enumerate(chosen):
        V[row, col] = 1.0
    W = op.matmat(V)

    next_order_ptr = n_init
    theta = np.empty(k, dtype=np.float64)
    U = np.empty((D, k), dtype=np.float64)

    for _it in range(max_iter):
        H_sub = V.T @ W
        H_sub = 0.5 * (H_sub + H_sub.T)
        evals_sub, Y = scipy_linalg.eigh(H_sub)

        theta = evals_sub[:k]
        Y_k = Y[:, :k]
        U = V @ Y_k
        HU = W @ Y_k

        R = HU - U * theta[None, :]
        denom_norm = np.maximum(np.abs(theta), 1.0)
        res_norms = np.linalg.norm(R, axis=0) / denom_norm
        max_res = float(np.max(res_norms))
        if max_res < tol:
            return theta, U

        active = np.where(res_norms >= tol)[0]
        if len(active) > block_size:
            # Focus on the largest unconverged lowest states
            active = active[:block_size]

        denom = H_diag[:, None] - theta[active][None, :]
        small = np.abs(denom) < precond_floor
        denom = np.where(small, np.where(denom >= 0.0, precond_floor, -precond_floor), denom)
        T_new = -R[:, active] / denom

        # Thick restart when subspace nears capacity
        if V.shape[1] + T_new.shape[1] > max_subspace:
            n_keep = min(V.shape[1], max(k + 8, min(max_subspace // 2, k + 16)))
            Y_keep = Y[:, :n_keep]
            V = V @ Y_keep
            W = W @ Y_keep
            # Re-orthonormalize Ritz basis for numerical cleanliness
            V, R_qr = np.linalg.qr(V, mode="reduced")
            W = np.linalg.solve(R_qr.T, W.T).T

        Q_add = _orthonormalize_against(V, T_new)
        if Q_add.shape[1] == 0:
            # Inject fresh canonical basis vector if subspace collapsed
            injected = False
            while next_order_ptr < D:
                cand = int(order[next_order_ptr])
                next_order_ptr += 1
                e_cand = np.zeros((D, 1), dtype=np.float64)
                e_cand[cand, 0] = 1.0
                Q_add = _orthonormalize_against(V, e_cand)
                if Q_add.shape[1] > 0:
                    injected = True
                    break
            if not injected:
                break

        W_add = op.matmat(Q_add)
        V = np.hstack([V, Q_add])
        W = np.hstack([W, W_add])

    logger.warning(
        "block_davidson reached max_iter=%d with max residual %.3e (tol=%.1e)",
        max_iter, max_res, tol,
    )
    return theta, U


def _fock_flat_index(occ: Sequence[int], dims: Sequence[int]) -> int:
    """Convert occupation tuple ``(n_0, ..., n_{M-1})`` to flat row-major index."""
    idx = 0
    for n_m, d_m in zip(occ, dims):
        idx = idx * d_m + n_m
    return idx


def _required_bare_states(
    dims: Sequence[int], chi_prime: bool = False
) -> Tuple[int, Dict[int, int], Dict[Tuple[int, int], int], Dict[Tuple[int, int], int]]:
    """Build flat bare Fock indices for vacuum, 1-, 2-, and optional 3-photon manifolds."""
    n_modes = len(dims)
    min_req = 4 if chi_prime else 3
    if any(d < min_req for d in dims):
        raise ValueError(
            f"All per-mode fock_trunc entries must be >= {min_req} to extract "
            f"{'chi_prime' if chi_prime else 'self-Kerr anharmonicity'}; got {dims}."
        )

    idx_vac = _fock_flat_index((0,) * n_modes, dims)
    idx_1: Dict[int, int] = {}
    for i in range(n_modes):
        occ = [0] * n_modes
        occ[i] = 1
        idx_1[i] = _fock_flat_index(occ, dims)

    idx_2: Dict[Tuple[int, int], int] = {}
    idx_3: Dict[Tuple[int, int], int] = {}
    for i in range(n_modes):
        for j in range(i, n_modes):
            occ2 = [0] * n_modes
            occ2[i] += 1
            occ2[j] += 1
            idx_2[(i, j)] = _fock_flat_index(occ2, dims)
            if chi_prime:
                occ3 = list(occ2)
                occ3[j] += 1
                idx_3[(i, j)] = _fock_flat_index(occ3, dims)

    return idx_vac, idx_1, idx_2, idx_3


def identify_dressed_states(
    evals_hz: np.ndarray,
    evecs: np.ndarray,
    dims: Sequence[int],
    chi_prime: bool = False,
    assignment: str = "hungarian",
    overlap_warn_threshold: float = 0.5,
) -> Tuple[np.ndarray, np.ndarray, Optional[np.ndarray], Dict[str, object]]:
    """Assign bare Fock labels to eigenstates and extract dressed parameters.

    Parameters
    ----------
    evals_hz : numpy.ndarray
        Eigenvalues in **Hz**, shape ``(K,)``.
    evecs : numpy.ndarray
        Orthonormal eigenvectors in Fock basis, shape ``(D, K)``.
    dims : sequence of int
        Mode Hilbert-space dimensions ``(N_0, ..., N_{M-1})``.
    chi_prime : bool, optional
        Also extract 3-photon Kerr matrix ``chips``.  Default ``False``.
    assignment : {"hungarian", "greedy"}, optional
        ``"hungarian"`` (default) uses optimal bijective assignment via
        ``scipy.optimize.linear_sum_assignment`` so no two bare states can
        collide onto the same dressed eigenstate near avoided crossings.
        ``"greedy"`` selects per-state ``argmax`` overlap (legacy behaviour).
    overlap_warn_threshold : float, optional
        Emit a warning if any assigned bare-state overlap :math:`|<n|\\psi>|^2`
        falls below this value.  Default ``0.5``.

    Returns
    -------
    f1s_hz : numpy.ndarray
        Dressed single-photon frequencies in **Hz**, shape ``(M,)``.
    chis_hz : numpy.ndarray
        Signed cross-Kerr / anharmonicity matrix in **Hz** (negative = red
        shift, matching ``make_dispersive``), shape ``(M, M)``.
    chips_hz : numpy.ndarray or None
        Higher-order Kerr matrix in **Hz** if ``chi_prime=True``, else ``None``.
    diagnostics : dict
        Contains ``min_overlap``, ``overlaps``, ``captured_weights``, and
        ``assigned_eigenstates``.
    """
    n_modes = len(dims)
    idx_vac, idx_1, idx_2, idx_3 = _required_bare_states(dims, chi_prime=chi_prime)

    bare_list = [idx_vac]
    bare_list.extend(idx_1[i] for i in range(n_modes))
    pairs = [(i, j) for i in range(n_modes) for j in range(i, n_modes)]
    bare_list.extend(idx_2[p] for p in pairs)
    if chi_prime:
        bare_list.extend(idx_3[p] for p in pairs)

    bare_arr = np.asarray(bare_list, dtype=int)
    # Overlap-squared matrix O[r, k] = |<bare_r | evec_k>|^2
    overlaps_sq = np.abs(evecs[bare_arr, :]) ** 2
    captured_weights = np.sum(overlaps_sq, axis=1)

    if assignment == "hungarian":
        row_ind, col_ind = linear_sum_assignment(-overlaps_sq)
        assigned = {int(bare_arr[r]): int(c) for r, c in zip(row_ind, col_ind)}
        assigned_overlaps = {
            int(bare_arr[r]): float(overlaps_sq[r, c]) for r, c in zip(row_ind, col_ind)
        }
    elif assignment == "greedy":
        best_cols = np.argmax(overlaps_sq, axis=1)
        assigned = {int(bare_arr[r]): int(best_cols[r]) for r in range(len(bare_arr))}
        assigned_overlaps = {
            int(bare_arr[r]): float(overlaps_sq[r, best_cols[r]])
            for r in range(len(bare_arr))
        }
    else:
        raise ValueError(f"Unknown assignment method {assignment!r}; use 'hungarian' or 'greedy'.")

    min_ov = min(assigned_overlaps.values())
    if min_ov < overlap_warn_threshold:
        logger.warning(
            "Strong mode hybridization detected during state assignment: minimum "
            "bare-state overlap |<n|psi>|^2 = %.3f (< %.2f). Avoided crossings or "
            "insufficient Fock truncation may affect Kerr extraction.",
            min_ov, overlap_warn_threshold,
        )

    # Shift energy reference to ground state (vacuum)
    e0_ref = float(evals_hz[0])
    e_shifted = evals_hz - e0_ref

    f1s = np.array([e_shifted[assigned[idx_1[i]]] for i in range(n_modes)], dtype=np.float64)
    chis = np.zeros((n_modes, n_modes), dtype=np.float64)
    chips = np.zeros((n_modes, n_modes), dtype=np.float64) if chi_prime else None

    for i, j in pairs:
        ev2 = e_shifted[assigned[idx_2[(i, j)]]]
        chi_val = ev2 - (f1s[i] + f1s[j])
        chis[i, j] = chi_val
        chis[j, i] = chi_val
        if chi_prime and chips is not None:
            ev3 = e_shifted[assigned[idx_3[(i, j)]]]
            chip_val = ev3 - (f1s[i] + 2.0 * f1s[j]) - 2.0 * chi_val
            chips[i, j] = chip_val
            chips[j, i] = chip_val

    diagnostics = {
        "min_overlap": min_ov,
        "overlaps": assigned_overlaps,
        "captured_weights": captured_weights,
        "assigned_eigenstates": assigned,
    }
    return f1s, chis, chips, diagnostics


def dvr_numerical_diagonalization(
    freqs,
    Ljs,
    phi_zpf,
    cos_trunc: int = 8,
    fock_trunc: Union[int, Sequence[int]] = 9,
    use_full_cos: bool = False,
    non_linear_potential: Optional[Union[Callable, Sequence[Callable]]] = None,
    chi_prime: bool = False,
    dense_threshold: int = 512,
    assignment: str = "hungarian",
    tol: float = 1e-11,
    return_diagnostics: bool = False,
):
    """Diagonalize the EPR Hamiltonian via Simultaneous Hermite-DVR.

    Parameters
    ----------
    freqs : array-like
        Linearized eigenmode frequencies in **GHz**, length ``M``.
    Ljs : array-like
        Junction inductances in **Henries**, length ``J``.
    phi_zpf : array-like
        Reduced zero-point phase fluctuations, shape ``(M, J)``.
    cos_trunc : int, optional
        Taylor series order when ``use_full_cos=False``.  Default ``8``.
    fock_trunc : int or sequence of int, optional
        Uniform or per-mode Fock space truncation.  Default ``9``.
    use_full_cos : bool, optional
        Use exact cosine correction instead of Taylor series.  Default ``False``.
    non_linear_potential : callable or sequence of callable, optional
        Potential(s) annotated with ``_epr_scalar_nl``.
    chi_prime : bool, optional
        Return higher-order Kerr matrix ``chi_prime_ND`` as third value if ``True``.
    dense_threshold : int, optional
        Use direct dense ``scipy.linalg.eigh`` when ``D <= dense_threshold``.
        Default ``512``.
    assignment : {"hungarian", "greedy"}, optional
        State-labeling algorithm.  Default ``"hungarian"``.
    tol : float, optional
        Davidson residual tolerance.  Default ``1e-11``.
    return_diagnostics : bool, optional
        If ``True``, append diagnostics dictionary to return tuple.

    Returns
    -------
    f_ND : numpy.ndarray
        Dressed mode frequencies in **Hz**.
    chi_ND : numpy.ndarray
        Anharmonicity / cross-Kerr matrix in **MHz** (positive = red shift).
    """
    freqs_arr = np.asarray(freqs, dtype=np.float64)
    ljs_arr = np.asarray(Ljs, dtype=np.float64)
    phi_arr = np.asarray(phi_zpf, dtype=np.float64)
    assert np.all(freqs_arr < 1e6), "Please input the frequencies in GHz."
    assert np.all(ljs_arr < 1e-3), "Please input the inductances in Henries."

    n_modes = len(freqs_arr)
    min_req = 4 if chi_prime else 3
    dims = normalize_fock_trunc(fock_trunc, n_modes, min_levels=min_req)

    op = DVRHamiltonian(
        freqs_hz=freqs_arr * 1e9,
        ljs_h=ljs_arr,
        phi_zpf=phi_arr,
        fock_trunc=dims,
        cos_trunc=cos_trunc,
        use_full_cos=use_full_cos,
        non_linear_potential=non_linear_potential,
    )

    idx_vac, idx_1, idx_2, idx_3 = _required_bare_states(dims, chi_prime=chi_prime)
    req_indices = [idx_vac] + list(idx_1.values()) + list(idx_2.values())
    if chi_prime:
        req_indices.extend(idx_3.values())
    req_arr = np.asarray(req_indices, dtype=int)

    if op.dim <= dense_threshold:
        evals_hz, evecs = scipy_linalg.eigh(op.to_dense())
        f1s_hz, chis_hz, chips_hz, diag = identify_dressed_states(
            evals_hz, evecs, dims, chi_prime=chi_prime, assignment=assignment
        )
    else:
        H_diag = op.exact_diagonal()
        e_min = float(np.min(H_diag))
        e_max_req = float(np.max(H_diag[req_arr])) - e_min
        e_cut = e_min + max(e_max_req * 1.25 + 1.0e9, 1.0e9)
        n_below = int(np.sum(H_diag <= e_cut))
        k_solve = min(op.dim, max(n_below + 16, len(req_arr) + 16))

        evals_hz, evecs = block_davidson(
            op, k=k_solve, tol=tol, init_indices=req_arr
        )
        f1s_hz, chis_hz, chips_hz, diag = identify_dressed_states(
            evals_hz, evecs, dims, chi_prime=chi_prime, assignment=assignment
        )

        # Ensure every required bare state is well captured in the solved subspace
        for _retry in range(2):
            min_captured = float(np.min(diag["captured_weights"]))
            if min_captured >= 0.85 or k_solve >= op.dim:
                break
            k_solve = min(op.dim, int(k_solve * 1.6) + 16)
            if k_solve >= int(0.45 * op.dim) and op.dim <= 4096:
                evals_hz, evecs = scipy_linalg.eigh(op.to_dense())
            else:
                evals_hz, evecs = block_davidson(
                    op, k=k_solve, tol=tol, init_indices=req_arr
                )
            f1s_hz, chis_hz, chips_hz, diag = identify_dressed_states(
                evals_hz, evecs, dims, chi_prime=chi_prime, assignment=assignment
            )

    chi_ND_mhz = -1.0 * chis_hz * 1e-6
    diag["dim"] = op.dim
    diag["dims"] = dims

    if chi_prime:
        chip_ND_mhz = -1.0 * chips_hz * 1e-6
        if return_diagnostics:
            return f1s_hz, chi_ND_mhz, chip_ND_mhz, diag
        return f1s_hz, chi_ND_mhz, chip_ND_mhz

    if return_diagnostics:
        return f1s_hz, chi_ND_mhz, diag
    return f1s_hz, chi_ND_mhz
