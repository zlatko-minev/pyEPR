"""
Domain-specific superconducting Josephson & non-cosine circuit potentials.

All builders return EPR-compatible callables constructed through
:func:`~pyEPR.calcs.back_box_numeric.make_nonlinear_potential`, carrying exact
scalar/DVR metadata (``_epr_scalar_nl`` and ``_epr_potential_spec``) plus lazy
JAX support so they work transparently across QuTiP, Hermite-DVR, JAX, and CuPy
solvers.
"""
# pylint: disable=invalid-name

from __future__ import annotations

import math
from typing import Callable, Dict, Iterable, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from .back_box_numeric import make_nonlinear_potential

__all__ = [
    "asymmetric_squid_potential",
    "ats_potential",
    "fluxonium_potential",
    "gatemon_andreev_potential",
    "josephson_harmonics_potential",
    "snail_kerr_free_flux",
    "snail_potential",
]


def _attach_jax_fn(nl_fn: Callable, jax_builder: Callable) -> Callable:
    """Attach a lazy JAX-compatible scalar evaluator while keeping QuTiP/DVR intact."""
    nl_fn._epr_jax_nl_factory = jax_builder  # pylint: disable=protected-access
    return nl_fn


def josephson_harmonics_potential(
    harmonics: Union[Mapping[int, float], Sequence[Tuple[int, float]], Sequence[float]],
    phi_ext: float = 0.0,
    phi_min: Optional[float] = None,
):
    """Josephson junction with higher-order Cooper-pair tunneling harmonics.

    Implements the multi-harmonic potential (Willsch *et al.*, *Nature Physics*
    2024):

    .. math::

        U(\\varphi) \\propto -\\sum_{m} c_m \\cos\\!\\bigl(m(\\varphi - \\phi_{\\mathrm{ext}})\\bigr)

    Parameters
    ----------
    harmonics : mapping, sequence of (int, float), or sequence of float
        Either ``{m: c_m}`` (e.g. ``{1: 1.0, 2: -0.05}``), ``[(1, 1.0), (2, -0.05)]``,
        or positional coefficients ``[c_1, c_2, ...]``.
    phi_ext : float, optional
        Flux offset in radians.  Default ``0.0``.
    phi_min : float, optional
        Expansion equilibrium phase.  Defaults to ``phi_ext`` if it is a
        local stable minimum, or searches near ``phi_ext``.

    Returns
    -------
    callable
        EPR-compatible nonlinear potential ``nl(phi_op)``.
    """
    if isinstance(harmonics, Mapping):
        terms = [(int(m), float(c)) for m, c in harmonics.items()]
    else:
        seq = list(harmonics)
        if seq and isinstance(seq[0], (tuple, list)):
            terms = [(int(m), float(c)) for m, c in seq]
        else:
            terms = [(idx + 1, float(c)) for idx, c in enumerate(seq)]

    if not terms:
        raise ValueError("`harmonics` must contain at least one harmonic term.")

    phi0 = float(phi_ext)

    def V(phi):
        tot = 0.0
        for m, cm in terms:
            tot = tot + cm * np.cos(m * (phi - phi0))
        return tot

    if phi_min is None:
        vpp_guess = sum(-(m ** 2) * cm for m, cm in terms)
        if vpp_guess < -1e-10:
            phi_min = phi0
        else:
            res = minimize_scalar(lambda x: -float(V(x)), bounds=(phi0 - np.pi, phi0 + np.pi), method="bounded")
            phi_min = float(res.x)

    from .hamiltonian import MatrixOps  # pylint: disable=import-outside-toplevel

    phi_m = float(phi_min)
    # Use exact analytic Taylor derivatives so QuTiP and DVR agree to FP64 machine precision
    v0 = float(sum(cm * math.cos(m * (phi_m - phi0)) for m, cm in terms))
    vpp = float(sum(-(m ** 2) * cm * math.cos(m * (phi_m - phi0)) for m, cm in terms))
    abs_vpp = abs(vpp)
    if abs_vpp < 1e-12:
        raise ValueError(
            f"V''(phi_min={phi_m}) ~ 0: provide a valid potential minimum via phi_min."
        )

    def nl(phi_op):
        """Exact nonlinear correction nl(dphi) = [V(phi_m+dphi) - V(phi_m) - 0.5*V''*dphi^2]/|V''|."""
        import qutip

        v_op = MatrixOps.apply_scalar_function(phi_op, lambda x: V(phi_m + x))
        ident = qutip.qeye(phi_op.dims[0])
        return (v_op - v0 * ident - 0.5 * vpp * (phi_op ** 2)) / abs_vpp

    def _exact_scalar_nl(phi_arr):
        arr = np.asarray(phi_arr, dtype=np.float64)
        tot = np.zeros_like(arr, dtype=np.float64)
        for m, cm in terms:
            tot = tot + cm * np.cos(float(m) * (phi_m + arr - phi0))
        return (tot - v0 - 0.5 * vpp * (arr * arr)) / abs_vpp

    nl._epr_scalar_nl = _exact_scalar_nl  # pylint: disable=protected-access
    nl._epr_potential_spec = {  # pylint: disable=protected-access
        "kind": "custom_scalar",
        "V": V,
        "phi_min": phi_m,
        "V0": v0,
        "Vpp": vpp,
        "abs_Vpp": abs_vpp,
    }
    nl._epr_analytic_harmonics = (phi0 - phi_m, terms, abs_vpp, v0, vpp)  # pylint: disable=protected-access

    def _jax_nl(arr, jnp):
        tot = jnp.zeros_like(arr, dtype=jnp.float64)
        for m, cm in terms:
            tot = tot + cm * jnp.cos(float(m) * (phi_m + arr - phi0))
        return (tot - v0 - 0.5 * vpp * (arr * arr)) / abs_vpp

    return _attach_jax_fn(nl, _jax_nl)


def fluxonium_potential(
    Ej: float,
    El: float,
    phi_ext: float = 0.0,
    phi_min: Optional[float] = None,
):
    """Flux-biased fluxonium nonlinear potential centered at its global minimum.

    For inductive energy :math:`E_L` and Josephson energy :math:`E_J`, solves for
    the true equilibrium :math:`\\varphi_{\\min}` minimizing
    :math:`U(\\varphi) = \\tfrac{1}{2} E_L \\varphi^2 - E_J \\cos(\\varphi - \\phi_{\\mathrm{ext}})`
    and constructs the normalized cosine nonlinear correction around
    :math:`\\varphi_{\\min}` (breaking parity symmetry automatically for
    :math:`\\phi_{\\mathrm{ext}} \\notin \\{0, \\pi\\}`).

    Parameters
    ----------
    Ej, El : float
        Josephson and inductive energies in matching units (e.g. GHz).
    phi_ext : float, optional
        External reduced flux :math:`2\\pi \\Phi_{\\mathrm{ext}} / \\Phi_0`.
    phi_min : float, optional
        Override equilibrium phase minimum; solved automatically when ``None``.
    """
    ej = float(Ej)
    el = float(El)
    if ej <= 0.0 or el <= 0.0:
        raise ValueError("`Ej` and `El` must be strictly positive.")
    phi0 = float(phi_ext)

    if phi_min is None:
        grid = np.linspace(-2.5 * np.pi, 2.5 * np.pi, 2001)
        u_grid = 0.5 * el * (grid ** 2) - ej * np.cos(grid - phi0)
        idx0 = int(np.argmin(u_grid))
        lo = grid[max(idx0 - 2, 0)]
        hi = grid[min(idx0 + 2, len(grid) - 1)]
        res = minimize_scalar(
            lambda ph: 0.5 * el * (ph ** 2) - ej * math.cos(ph - phi0),
            bounds=(lo, hi),
            method="bounded",
        )
        phi_min = float(res.x)

    def V(phi):
        # Quadratic E_L phi^2 term cancels analytically in nl(delta_phi);
        # keep normalized cosine centered at phi_min if curvature non-zero,
        # else include inductive stiffness scale cleanly.
        vpp_cos = -math.cos(float(phi_min) - phi0)
        if abs(vpp_cos) >= 0.05:
            return np.cos(phi - phi0)
        return np.cos(phi - phi0) - 0.5 * (el / ej) * (phi * phi)

    return make_nonlinear_potential(V, phi_min=float(phi_min))


def asymmetric_squid_potential(Ej1: float, Ej2: float, phi_ext: float = 0.0):
    """Flux-tunable asymmetric DC-SQUID effective junction potential.

    Models :math:`U(\\varphi) = -E_{J1}\\cos\\varphi - E_{J2}\\cos(\\varphi - \\phi_{\\mathrm{ext}})`
    expanded around its exact equilibrium :math:`\\varphi_{\\min} = \\operatorname{atan2}(E_{J2}\\sin\\phi_{\\mathrm{ext}}, E_{J1} + E_{J2}\\cos\\phi_{\\mathrm{ext}})`.
    """
    e1 = float(Ej1)
    e2 = float(Ej2)
    if e1 < 0.0 or e2 < 0.0 or (e1 + e2) <= 0.0:
        raise ValueError("`Ej1` and `Ej2` must be non-negative with Ej1 + Ej2 > 0.")
    phi0 = float(phi_ext)
    phi_min = math.atan2(e2 * math.sin(phi0), e1 + e2 * math.cos(phi0))
    scale = e1 + e2

    def V(phi):
        return (e1 * np.cos(phi) + e2 * np.cos(phi - phi0)) / scale

    return make_nonlinear_potential(V, phi_min=phi_min)


def _snail_equil_and_derivs(alpha: float, n_large: int, phi_ext: float) -> Tuple[float, float, float, float]:
    """Find equilibrium phase and ``(c2, c3, c4)`` derivatives for a SNAIL."""
    n = int(n_large)
    if n < 2:
        raise ValueError("`n_large` must be >= 2 for a SNAIL element.")
    phi0 = float(phi_ext)

    grid = np.linspace(-np.pi * n, np.pi * n, max(2001, 401 * n))
    u_grid = -alpha * np.cos(grid - phi0) - n * np.cos(grid / n)
    idx0 = int(np.argmin(u_grid))
    lo = grid[max(idx0 - 2, 0)]
    hi = grid[min(idx0 + 2, len(grid) - 1)]
    res = minimize_scalar(
        lambda ph: -alpha * math.cos(ph - phi0) - n * math.cos(ph / n),
        bounds=(lo, hi),
        method="bounded",
    )
    pm = float(res.x)
    c2 = alpha * math.cos(pm - phi0) + math.cos(pm / n) / n
    c3 = -alpha * math.sin(pm - phi0) - math.sin(pm / n) / (n ** 2)
    c4 = -alpha * math.cos(pm - phi0) - math.cos(pm / n) / (n ** 3)
    return pm, c2, c3, c4


def snail_kerr_free_flux(
    alpha: float, n_large: int = 3, participation: float = 1.0
) -> float:
    """Compute the Kerr-free external flux ``phi_ext`` (radians) for a SNAIL.

    Solves :math:`c_2(\\phi_{\\mathrm{ext}}) c_4(\\phi_{\\mathrm{ext}}) - \\frac{5}{3} p\\, c_3(\\phi_{\\mathrm{ext}})^2 = 0`
    in :math:`(0, \\pi]` where quartic Kerr vanishes at leading order while
    cubic 3-wave mixing remains non-zero (Frattini *et al.*, 2017/2018).
    """
    a = float(alpha)
    n = int(n_large)
    p_eff = float(participation)

    def _kerr_metric(phi_e: float) -> float:
        _pm, c2, c3, c4 = _snail_equil_and_derivs(a, n, phi_e)
        if c2 <= 1e-12:
            return -1.0
        return c4 - (5.0 / 3.0) * p_eff * (c3 * c3) / c2

    phis = np.linspace(0.05 * np.pi, 0.99 * np.pi, 96)
    vals = [_kerr_metric(float(p)) for p in phis]
    for i in range(len(phis) - 1):
        if vals[i] * vals[i + 1] <= 0.0:
            return float(brentq(_kerr_metric, float(phis[i]), float(phis[i + 1])))
    raise ValueError(
        f"No Kerr-free flux found in (0, pi] for alpha={alpha}, n_large={n_large}."
    )


def snail_potential(
    Ej: float,
    alpha: float,
    n_large: int = 3,
    phi_ext: float = 0.0,
    phi_min: Optional[float] = None,
):
    """SNAIL (Superconducting Nonlinear Asymmetric Inductive eLement) potential.

    Models :math:`M = n_{\\mathrm{large}}` array junctions in parallel with one
    junction of ratio :math:`\\alpha`:

    .. math::

        U(\\varphi) = -\\alpha E_J \\cos(\\varphi - \\phi_{\\mathrm{ext}})
                      - n_{\\mathrm{large}} E_J \\cos(\\varphi / n_{\\mathrm{large}})
    """
    ej = float(Ej)
    a = float(alpha)
    n = int(n_large)
    if ej <= 0.0 or a <= 0.0 or n < 2:
        raise ValueError("Require Ej > 0, alpha > 0, and n_large >= 2.")
    phi0 = float(phi_ext)
    if phi_min is None:
        phi_min, _c2, _c3, _c4 = _snail_equil_and_derivs(a, n, phi0)

    def V(phi):
        return a * np.cos(phi - phi0) + n * np.cos(phi / n)

    return make_nonlinear_potential(V, phi_min=float(phi_min))


def ats_potential(
    Ej1: float,
    Ej2: float,
    El: float,
    phi_sum: float = np.pi / 2.0,
    phi_delta: float = 0.0,
    phi_min: Optional[float] = None,
):
    """Asymmetric Threaded SQUID (ATS) potential (Lescanne *et al.*, 2020).

    Models a SQUID split by a central superinductance :math:`E_L` under common
    flux :math:`\\phi_\\Sigma` and differential flux :math:`\\phi_\\Delta`:

    .. math::

        U(\\varphi) = \\tfrac{1}{2}E_L\\varphi^2
                      - E_{J1}\\cos(\\varphi + \\phi_\\Sigma + \\phi_\\Delta)
                      - E_{J2}\\cos(\\varphi - \\phi_\\Sigma + \\phi_\\Delta)
    """
    e1 = float(Ej1)
    e2 = float(Ej2)
    el = float(El)
    if e1 < 0.0 or e2 < 0.0 or el <= 0.0:
        raise ValueError("Require Ej1 >= 0, Ej2 >= 0, and El > 0 for an ATS.")
    ps = float(phi_sum)
    pd_ = float(phi_delta)

    if phi_min is None:
        grid = np.linspace(-np.pi, np.pi, 1001)
        u_grid = 0.5 * el * (grid ** 2) - e1 * np.cos(grid + ps + pd_) - e2 * np.cos(grid - ps + pd_)
        idx0 = int(np.argmin(u_grid))
        lo = grid[max(idx0 - 2, 0)]
        hi = grid[min(idx0 + 2, len(grid) - 1)]
        res = minimize_scalar(
            lambda ph: 0.5 * el * (ph ** 2) - e1 * math.cos(ph + ps + pd_) - e2 * math.cos(ph - ps + pd_),
            bounds=(lo, hi),
            method="bounded",
        )
        phi_min = float(res.x)

    def V(phi):
        return (
            e1 * np.cos(phi + ps + pd_)
            + e2 * np.cos(phi - ps + pd_)
            - 0.5 * el * (phi * phi)
        )

    return make_nonlinear_potential(V, phi_min=float(phi_min))


def gatemon_andreev_potential(
    Delta: float,
    transparencies: Union[float, Sequence[float]],
    phi_ext: float = 0.0,
):
    """Mesoscopic Andreev Bound State (gatemon / nanowire) junction potential.

    .. math::

        U(\\varphi) = -\\Delta \\sum_{k} \\sqrt{1 - \\tau_k \\sin^2\\!\\left(\\frac{\\varphi - \\phi_{\\mathrm{ext}}}{2}\\right)}

    where :math:`\\tau_k \\in (0, 1]` are conduction-channel transparencies.
    """
    delta = float(Delta)
    if delta <= 0.0:
        raise ValueError("Superconducting gap `Delta` must be positive.")
    taus = (
        [float(transparencies)]
        if isinstance(transparencies, (int, float, np.floating))
        else [float(t) for t in transparencies]
    )
    if not taus or any((t <= 0.0 or t > 1.0) for t in taus):
        raise ValueError("Channel transparencies must lie in (0, 1].")
    phi0 = float(phi_ext)

    def V(phi):
        s2 = np.sin(0.5 * (phi - phi0)) ** 2
        tot = 0.0
        for tau in taus:
            tot = tot + np.sqrt(np.maximum(1.0 - tau * s2, 1e-12))
        return delta * tot

    return make_nonlinear_potential(V, phi_min=float(phi0))
