"""
Optional accelerator, differentiable, and tensor-network EPR solvers.

All sub-backends (``jax``, ``cupy``, ``pymablock``, ``cuquantum``) are imported
lazily so ``import pyEPR`` never requires GPU drivers or extra solver packages.
"""

from __future__ import annotations

import importlib.util
from typing import Dict

__all__ = ["available_backends", "solve_epr"]


def available_backends() -> Dict[str, bool]:
    """Report which optional solver packages are discoverable in the environment.

    Returns
    -------
    dict of str -> bool
        Availability flags for ``"numpy"``, ``"jax"``, ``"cupy"``,
        ``"pymablock"``, and ``"cuquantum"``.
    """
    return {
        "numpy": True,
        "jax": importlib.util.find_spec("jax") is not None,
        "cupy": importlib.util.find_spec("cupy") is not None,
        "pymablock": importlib.util.find_spec("pymablock") is not None,
        "cuquantum": importlib.util.find_spec("cuquantum") is not None,
    }


def solve_epr(
    freqs,
    Ljs,
    phi_zpf,
    *,
    solver: str = "auto",
    cos_trunc: int = 8,
    fock_trunc=9,
    use_full_cos: bool = False,
    non_linear_potential=None,
    chi_prime: bool = False,
    assignment: str = "hungarian",
    **solver_kwargs,
):
    """Unified dispatcher across core CPU and optional accelerated EPR solvers.

    Parameters
    ----------
    freqs : array-like
        Linearized eigenmode frequencies in **GHz**.
    Ljs : array-like
        Junction linear inductances in **Henries**.
    phi_zpf : array-like
        Reduced zero-point phase fluctuations, shape ``(M, J)``.
    solver : {"auto", "dvr", "qutip", "jax", "cupy", "schrieffer_wolff"}, optional
        Solver backend name.
    cos_trunc : int, optional
        Taylor truncation order when ``use_full_cos=False``.  Default ``8``.
    fock_trunc : int or sequence of int, optional
        Uniform or per-mode Fock space cutoff.  Default ``9``.
    use_full_cos : bool, optional
        Whether to use exact cosine correction.  Default ``False``.
    non_linear_potential : callable or sequence of callable, optional
        Optional custom nonlinear potential(s).
    chi_prime : bool, optional
        Whether to return 3-photon Kerr matrix as third output.
    assignment : {"hungarian", "greedy"}, optional
        State-labeling rule.  Default ``"hungarian"``.
    **solver_kwargs
        Additional backend-specific keyword arguments (for example ``order``
        for ``"schrieffer_wolff"`` or ``dense_threshold`` for ``"jax"``).

    Returns
    -------
    tuple
        ``(f_ND, chi_ND)`` or ``(f_ND, chi_ND, chi_prime_ND)`` with frequencies
        in **Hz** and Kerr coefficients in **MHz** (positive = red shift).
    """
    if solver in ("auto", "dvr", "qutip"):
        from ..calcs.back_box_numeric import epr_numerical_diagonalization

        return epr_numerical_diagonalization(
            freqs,
            Ljs,
            phi_zpf,
            cos_trunc=cos_trunc,
            fock_trunc=fock_trunc,
            non_linear_potential=non_linear_potential,
            use_full_cos=use_full_cos,
            solver=solver,
            assignment=assignment,
            chi_prime=chi_prime,
        )

    if solver == "jax":
        from .jax_solver import jax_dvr_diagonalization

        return jax_dvr_diagonalization(
            freqs,
            Ljs,
            phi_zpf,
            cos_trunc=cos_trunc,
            fock_trunc=fock_trunc,
            use_full_cos=use_full_cos,
            non_linear_potential=non_linear_potential,
            chi_prime=chi_prime,
            assignment=assignment,
            **solver_kwargs,
        )

    if solver == "cupy":
        from .cupy_solver import cupy_dvr_diagonalization

        return cupy_dvr_diagonalization(
            freqs,
            Ljs,
            phi_zpf,
            cos_trunc=cos_trunc,
            fock_trunc=fock_trunc,
            use_full_cos=use_full_cos,
            non_linear_potential=non_linear_potential,
            chi_prime=chi_prime,
            assignment=assignment,
            **solver_kwargs,
        )

    if solver == "schrieffer_wolff":
        from .perturbation import schrieffer_wolff_epr

        return schrieffer_wolff_epr(
            freqs,
            Ljs,
            phi_zpf,
            cos_trunc=cos_trunc,
            chi_prime=chi_prime,
            **solver_kwargs,
        )

    raise ValueError(
        f"Unknown solver {solver!r}; expected one of "
        "'auto', 'dvr', 'qutip', 'jax', 'cupy', or 'schrieffer_wolff'."
    )
