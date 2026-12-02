"""
Open-quantum-system Hamiltonian and Lindblad collapse operator builder for EPR.

Constructs coherent EPR Hamiltonians together with temperature-aware Markovian
Lindblad collapse operators (spontaneous emission and thermal excitation at
finite cryostat base temperature ``T_bath_mK``) ready for QuTiP ``mesolve`` /
``steadystate`` time-domain and spectral simulations.
"""
# pylint: disable=invalid-name

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Union

import numpy as np

from scipy.constants import Boltzmann as k_B

from .back_box_numeric import black_box_hamiltonian, cos_full_correction
from .constants import Planck as h
from .constants import fluxQ
from .dvr_solver import normalize_fock_trunc

__all__ = ["build_open_system"]


def _thermal_occupation(freq_hz: float, temp_mk: float) -> float:
    """Bose-Einstein thermal photon occupation ``n_th(freq_hz, T_bath_mK)``."""
    if temp_mk <= 0.0:
        return 0.0
    temp_k = float(temp_mk) * 1e-3
    x = (h * float(freq_hz)) / (k_B * temp_k)
    if x > 700.0:
        return 0.0
    if x < 1e-9:
        return 1.0 / x - 0.5
    return 1.0 / math.expm1(x)


def build_open_system(
    freqs,
    Ljs,
    phi_zpf,
    *,
    Q_modes: Optional[Sequence[float]] = None,
    kappa_hz: Optional[Sequence[float]] = None,
    T_bath_mK: float = 20.0,
    fock_trunc: Union[int, Sequence[int]] = 5,
    use_full_cos: bool = True,
    cos_trunc: int = 8,
    as_qobj: bool = True,
) -> Dict[str, Any]:
    """Build coherent Hamiltonian and thermal Lindblad operators from EPR data.

    Parameters
    ----------
    freqs : array-like
        Linearized mode frequencies in **GHz**, length ``M``.
    Ljs : array-like
        Junction inductances in **Henries**, length ``J``.
    phi_zpf : array-like
        Reduced zero-point phase fluctuations, shape ``(M, J)``.
    Q_modes : sequence of float, optional
        Loaded quality factor per mode (used to compute ``kappa_hz = f_hz / Q``
        when ``kappa_hz`` is not given).
    kappa_hz : sequence of float, optional
        Linewidth :math:`\\kappa_m` in **Hz** per mode.  Overrides ``Q_modes``.
    T_bath_mK : float, optional
        Effective bath temperature in **millikelvin**.  Default ``20.0`` mK.
    fock_trunc : int or sequence of int, optional
        Fock truncation per mode.  Default ``5``.
    use_full_cos : bool, optional
        Use exact cosine correction in ``black_box_hamiltonian``.  Default ``True``.
    cos_trunc : int, optional
        Taylor truncation when ``use_full_cos=False``.  Default ``8``.
    as_qobj : bool, optional
        If ``True`` (default), return QuTiP ``Qobj`` objects for ``H_hz`` and
        ``c_ops``.  If ``False``, return dense NumPy arrays.

    Returns
    -------
    dict
        Contains ``"H_hz"``, ``"c_ops"``, ``"n_thermal"``, ``"kappa_hz"``,
        ``"gamma_down_hz"``, ``"gamma_up_hz"``, and ``"T1_s"``.
    """
    freqs_arr = np.asarray(freqs, dtype=np.float64)
    ljs_arr = np.asarray(Ljs, dtype=np.float64)
    phi_arr = np.asarray(phi_zpf, dtype=np.float64)
    assert np.all(freqs_arr < 1e6), "Please input the frequencies in GHz."
    assert np.all(ljs_arr < 1e-3), "Please input the inductances in Henries."

    n_modes = len(freqs_arr)
    dims = normalize_fock_trunc(fock_trunc, n_modes, min_levels=2)
    freqs_hz = freqs_arr * 1e9

    if kappa_hz is not None:
        kap = np.asarray(kappa_hz, dtype=np.float64)
        if len(kap) != n_modes:
            raise ValueError(f"Expected {n_modes} kappa_hz values, got {len(kap)}.")
    elif Q_modes is not None:
        qs = np.asarray(Q_modes, dtype=np.float64)
        if len(qs) != n_modes:
            raise ValueError(f"Expected {n_modes} Q_modes values, got {len(qs)}.")
        with np.errstate(divide="ignore", invalid="ignore"):
            kap = np.where(np.isfinite(qs) & (qs > 0.0), freqs_hz / qs, 0.0)
    else:
        kap = np.zeros(n_modes, dtype=np.float64)

    n_th = np.array(
        [_thermal_occupation(float(f_hz), float(T_bath_mK)) for f_hz in freqs_hz],
        dtype=np.float64,
    )
    gamma_down = kap * (n_th + 1.0)
    gamma_up = kap * n_th
    with np.errstate(divide="ignore", invalid="ignore"):
        t1_s = np.where(kap > 0.0, 1.0 / (2.0 * np.pi * kap), np.inf)

    H_qobj = black_box_hamiltonian(
        freqs_hz,
        ljs_arr,
        fluxQ * phi_arr,
        cos_trunc=cos_trunc,
        fock_trunc=dims,
        individual=False,
        non_linear_potential=(cos_full_correction if use_full_cos else None),
    )

    c_ops: List[Any] = []
    import qutip

    for m in range(n_modes):
        a_m = qutip.tensor(
            *[
                qutip.destroy(dims[k]) if k == m else qutip.qeye(dims[k])
                for k in range(n_modes)
            ]
        )
        if gamma_down[m] > 0.0:
            op_dn = math.sqrt(float(gamma_down[m])) * a_m
            c_ops.append(op_dn if as_qobj else op_dn.full())
        if gamma_up[m] > 0.0:
            op_up = math.sqrt(float(gamma_up[m])) * a_m.dag()
            c_ops.append(op_up if as_qobj else op_up.full())

    H_out = H_qobj if as_qobj else H_qobj.full()
    return {
        "H_hz": H_out,
        "c_ops": c_ops,
        "n_thermal": n_th,
        "kappa_hz": kap,
        "gamma_down_hz": gamma_down,
        "gamma_up_hz": gamma_up,
        "T1_s": t1_s,
    }
