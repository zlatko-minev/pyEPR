"""
High-order Schrieffer-Wolff / quasi-degenerate perturbation theory for EPR.

Provides fast many-mode (10–50+ modes) extraction of dressed frequencies,
anharmonicities, and cross-Kerr matrices without full tensor-product Fock
diagonalization:

* Uses **pymablock** (``pymablock.block_diagonalize``; Araya Day et al.,
  *SciPost Phys.* 2024, arXiv:2404.03728) on sparse excitation-truncated
  Fock manifolds when installed (arbitrary perturbation order).
* Falls back cleanly to an exact pure-NumPy/SciPy 2nd-order Schrieffer-Wolff /
  Lowdin perturbation engine when ``pymablock`` is not installed.
"""
# pylint: disable=invalid-name

from __future__ import annotations

import math
from itertools import combinations_with_replacement
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import sparse

from ..calcs.constants import Planck as h
from ..calcs.constants import fluxQ

__all__ = ["schrieffer_wolff_epr"]


def _generate_excitation_states(n_modes: int, max_exc: int) -> List[Tuple[int, ...]]:
    """Generate sorted multi-index occupation tuples with ``sum(occ) <= max_exc``."""
    states: List[Tuple[int, ...]] = [(0,) * n_modes]
    for total in range(1, max_exc + 1):
        for comb in combinations_with_replacement(range(n_modes), total):
            occ = [0] * n_modes
            for m in comb:
                occ[m] += 1
            states.append(tuple(occ))
    return states


def _build_quadrature_matrix(
    states_col: List[Tuple[int, ...]],
    col_to_row: Dict[Tuple[int, ...], int],
    n_rows: int,
    phi_col: np.ndarray,
) -> sparse.csc_matrix:
    """Build sparse quadrature ``sum_m phi[m] (a_m + a_m^dagger)`` mapping col -> row."""
    n_cols = len(states_col)
    rows: List[int] = []
    cols: List[int] = []
    vals: List[float] = []

    for c_idx, occ in enumerate(states_col):
        for m, coef in enumerate(phi_col):
            if coef == 0.0:
                continue
            n_m = occ[m]
            # Annihilation a_m
            if n_m > 0:
                occ_dn = list(occ)
                occ_dn[m] = n_m - 1
                r_idx = col_to_row.get(tuple(occ_dn))
                if r_idx is not None:
                    rows.append(r_idx)
                    cols.append(c_idx)
                    vals.append(float(coef) * math.sqrt(n_m))
            # Creation a_m^dagger
            occ_up = list(occ)
            occ_up[m] = n_m + 1
            r_idx = col_to_row.get(tuple(occ_up))
            if r_idx is not None:
                rows.append(r_idx)
                cols.append(c_idx)
                vals.append(float(coef) * math.sqrt(n_m + 1))

    return sparse.csc_matrix((vals, (rows, cols)), shape=(n_rows, n_cols), dtype=np.float64)


def _nonlinear_sparse_block(
    states_sub: List[Tuple[int, ...]],
    states_ext: List[Tuple[int, ...]],
    ext_map: Dict[Tuple[int, ...], int],
    fjs_hz: np.ndarray,
    phi_zpf: np.ndarray,
    cos_trunc: int,
) -> sparse.csc_matrix:
    """Construct exact sparse ``H_nl`` on ``states_sub`` using extended virtual states."""
    n_sub = len(states_sub)
    n_ext = len(states_ext)
    n_juncs = len(fjs_hz)

    H1 = sparse.csc_matrix((n_sub, n_sub), dtype=np.float64)
    # Build powers up to cos_trunc (default phi^4 + phi^6 = cos_trunc 2 or 3)
    order = max(int(cos_trunc), 2)
    # Identify sub-block rows inside ext (states_sub is prefix of states_ext!)
    sub_eye = sparse.eye(n_ext, n_sub, format="csc", dtype=np.float64)

    for j in range(n_juncs):
        X_ext = _build_quadrature_matrix(states_ext, ext_map, n_ext, phi_zpf[:, j])
        # Compute X^2 |sub> (and reuse powers symmetrically to eliminate boundary error)
        V1 = X_ext @ sub_eye  # (n_ext, n_sub)
        V2 = X_ext @ V1       # (n_ext, n_sub)
        nl_j = (1.0 / 24.0) * (V2.T @ V2)

        prev_V = V2
        for i in range(3, order + 1):
            V_i = X_ext @ prev_V
            if i == 3:
                term = (V_i.T @ V_i) / float(math.factorial(6))
            else:
                # For cos_trunc >= 4, evaluate via V_i^T @ V_i = phi^(2i)
                term = (V_i.T @ V_i) / float(math.factorial(2 * i))
            nl_j = nl_j + ((-1.0) ** i) * term
            prev_V = V_i

        H1 = H1 - float(fjs_hz[j]) * nl_j

    return (0.5 * (H1 + H1.T)).tocsc()


def schrieffer_wolff_epr(
    freqs,
    Ljs,
    phi_zpf,
    *,
    order: int = 2,
    cos_trunc: int = 3,
    chi_prime: bool = False,
    max_exc: Optional[int] = None,
    backend: str = "auto",
) -> Tuple[np.ndarray, ...]:
    """Quasi-degenerate Schrieffer-Wolff perturbation solver for EPR Hamiltonians.

    Constructs the excitation-truncated Fock manifold (polynomial size in mode
    count ``M``, avoiding the exponential :math:`N^M` full Hilbert space) and
    computes the effective low-energy Hamiltonian for the 0-, 1-, and 2-photon
    manifolds (and 3-photon if ``chi_prime=True``).

    Parameters
    ----------
    freqs : array-like
        Linearized eigenmode frequencies in **GHz**, length ``M``.
    Ljs : array-like
        Junction inductances in **Henries**, length ``J``.
    phi_zpf : array-like
        Reduced zero-point phase fluctuations, shape ``(M, J)``.
    order : int, optional
        Schrieffer-Wolff perturbation order (``1`` projects ``H_0 + H_1`` onto
        the target low-excitation manifold with exact within-block hybridization,
        converging to diagonal ``PT_O1`` in the dispersive limit; ``2`` adds
        second-order virtual-excitation corrections; ``>= 3`` requires
        ``pymablock``).  Default ``2``.
    cos_trunc : int, optional
        Cosine Taylor order in powers of ``phi^2`` (``2`` includes ``phi^4``,
        ``3`` includes ``phi^4 + phi^6``).  Default ``3``.
    chi_prime : bool, optional
        Also extract 3-photon Kerr matrix ``chi_prime_ND`` (MHz).  Default ``False``.
    max_exc : int, optional
        Total photon excitation cutoff for the auxiliary subspace ``B``.
        Defaults to ``6`` for ``M <= 8`` and ``4`` for ``M > 8``.
    backend : {"auto", "pymablock", "scipy"}, optional
        ``"auto"`` uses ``pymablock`` when installed and falls back to the
        built-in SciPy 2nd-order Schrieffer-Wolff solver otherwise.

    Returns
    -------
    f_SW : numpy.ndarray
        Effective dressed mode frequencies in **Hz**, shape ``(M,)``.
    chi_SW : numpy.ndarray
        Anharmonicity / cross-Kerr matrix in **MHz** (positive = red shift).
    chi_prime_SW : numpy.ndarray, optional
        3-photon Kerr matrix in **MHz** when ``chi_prime=True``.
    """
    freqs_arr = np.asarray(freqs, dtype=np.float64)
    ljs_arr = np.asarray(Ljs, dtype=np.float64)
    phi_arr = np.asarray(phi_zpf, dtype=np.float64)
    assert np.all(freqs_arr < 1e6), "Please input the frequencies in GHz."
    assert np.all(ljs_arr < 1e-3), "Please input the inductances in Henries."

    n_modes = len(freqs_arr)
    fjs_ghz = ((fluxQ ** 2 / ljs_arr) / h) * 1e-9

    target_max = 3 if chi_prime else 2
    if max_exc is None:
        max_exc = max(target_max + 2, 6 if n_modes <= 8 else 4)
    if max_exc < target_max + 2:
        max_exc = target_max + 2

    # Virtual padding ensures <a | phi^4 | b> and <a | phi^6 | b> inside target block have zero edge truncation
    ext_exc = max_exc + max(int(cos_trunc), 2)
    states_ext_all = _generate_excitation_states(n_modes, ext_exc)
    states_sub_raw = [occ for occ in states_ext_all if sum(occ) <= max_exc]
    states_outer = [occ for occ in states_ext_all if sum(occ) > max_exc]

    e0_raw = np.array(
        [float(np.dot(freqs_arr, occ)) for occ in states_sub_raw], dtype=np.float64
    )
    target_mask = np.array([sum(occ) <= target_max for occ in states_sub_raw], dtype=bool)

    # Pull any auxiliary state that is accidentally degenerate with the target manifold
    # into Block 0 so quasi-degenerate Sylvester equations stay strictly non-singular.
    e_tgt = e0_raw[target_mask]
    aux_idx = np.where(~target_mask)[0]
    if len(aux_idx) > 0:
        close_to_tgt = np.any(
            np.isclose(e_tgt[:, None], e0_raw[aux_idx][None, :], rtol=2e-4, atol=1e-4),
            axis=0,
        )
        target_mask[aux_idx[close_to_tgt]] = True

    tgt_order = np.where(target_mask)[0]
    aux_order = np.where(~target_mask)[0]
    perm = np.concatenate([tgt_order, aux_order])
    states_sub = [states_sub_raw[i] for i in perm]
    states_ext = states_sub + states_outer
    ext_map = {occ: idx for idx, occ in enumerate(states_ext)}

    n_sub = len(states_sub)
    state_to_sub = {occ: idx for idx, occ in enumerate(states_sub)}
    n_target = len(tgt_order)
    subspace_indices = np.zeros(n_sub, dtype=int)
    subspace_indices[n_target:] = 1

    e0_sub = e0_raw[perm]
    H0_csc = sparse.diags(e0_sub, offsets=0, format="csc", dtype=np.float64)
    H1_csc = _nonlinear_sparse_block(
        states_sub, states_ext, ext_map, fjs_ghz, phi_arr, cos_trunc=cos_trunc
    )

    use_pymablock = False
    if backend == "pymablock":
        use_pymablock = True
    elif backend == "auto":
        if order >= 3:
            use_pymablock = True
        else:
            try:
                import pymablock as _pmb  # pylint: disable=import-error,import-outside-toplevel,unused-import

                use_pymablock = True
            except ImportError:
                use_pymablock = False
    elif backend != "scipy":
        raise ValueError(
            f"Unknown backend {backend!r}; expected 'auto', 'pymablock', or 'scipy'."
        )

    if use_pymablock:
        try:
            from pymablock import block_diagonalize  # pylint: disable=import-error,import-outside-toplevel
        except ImportError as exc:
            raise ImportError(
                "pymablock is required for this Schrieffer-Wolff configuration. "
                "Install it with `pip install 'pyEPR-quantum[pt]'`."
            ) from exc

        H_tilde, _, _ = block_diagonalize([H0_csc, H1_csc], subspace_indices=subspace_indices)
        h_eff = H_tilde[0, 0, 0]
        for k_ord in range(1, order + 1):
            h_eff = h_eff + H_tilde[0, 0, k_ord]
        h_eff_dense = (
            h_eff.toarray() if sparse.issparse(h_eff) else np.asarray(h_eff, dtype=np.float64)
        )
    else:
        if order > 2:
            raise ValueError(
                "Built-in SciPy Schrieffer-Wolff supports order <= 2; install "
                "pymablock (`pip install 'pyEPR-quantum[pt]'`) for higher orders."
            )
        H1_AA = H1_csc[:n_target, :n_target].toarray()
        h_eff_dense = np.diag(e0_sub[:n_target]) + H1_AA
        if order == 2 and n_sub > n_target:
            H1_AB = H1_csc[:n_target, n_target:].toarray()  # (n_A, n_B)
            eA = e0_sub[:n_target]
            eB = e0_sub[n_target:]
            denom = eA[:, None] - eB[None, :]  # (n_A, n_B)
            denom = np.where(np.abs(denom) < 1e-6, np.sign(denom + 1e-30) * 1e-6, denom)
            inv_d_half = 0.5 * (H1_AB / denom)  # (n_A, n_B)
            # H_eff^(2)_{a,a'} = 0.5 * sum_b H_{ab} H_{ba'} (1/(Ea-Eb) + 1/(Ea'-Eb))
            h_eff_dense = h_eff_dense + inv_d_half @ H1_AB.T + H1_AB @ inv_d_half.T

    h_eff_dense = 0.5 * (h_eff_dense + h_eff_dense.T)
    evals_ghz, evecs = np.linalg.eigh(h_eff_dense)
    evals_hz = (evals_ghz - evals_ghz[0]) * 1e9

    # Map dressed eigenstates in target manifold back to bare 0-, 1-, 2-photon labels
    from scipy.optimize import linear_sum_assignment

    overlaps_sq = np.abs(evecs) ** 2
    row_ind, col_ind = linear_sum_assignment(-overlaps_sq)
    assigned = {int(r): int(c) for r, c in zip(row_ind, col_ind)}

    f1s = np.zeros(n_modes, dtype=np.float64)
    for i in range(n_modes):
        occ = [0] * n_modes
        occ[i] = 1
        idx_i = state_to_sub[tuple(occ)]
        f1s[i] = evals_hz[assigned[idx_i]]

    chis_hz = np.zeros((n_modes, n_modes), dtype=np.float64)
    chips_hz = np.zeros((n_modes, n_modes), dtype=np.float64) if chi_prime else None
    for i in range(n_modes):
        for j in range(i, n_modes):
            occ2 = [0] * n_modes
            occ2[i] += 1
            occ2[j] += 1
            idx2 = state_to_sub[tuple(occ2)]
            chi_val = evals_hz[assigned[idx2]] - (f1s[i] + f1s[j])
            chis_hz[i, j] = chi_val
            chis_hz[j, i] = chi_val
            if chi_prime and chips_hz is not None:
                occ3 = list(occ2)
                occ3[j] += 1
                idx3 = state_to_sub[tuple(occ3)]
                chip_val = evals_hz[assigned[idx3]] - (f1s[i] + 2.0 * f1s[j]) - 2.0 * chi_val
                chips_hz[i, j] = chip_val
                chips_hz[j, i] = chip_val

    chi_ND_mhz = -1.0 * chis_hz * 1e-6
    if chi_prime and chips_hz is not None:
        return f1s, chi_ND_mhz, -1.0 * chips_hz * 1e-6
    return f1s, chi_ND_mhz
