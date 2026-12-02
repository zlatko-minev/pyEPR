"""
Tests for PR 6: Frontier superconducting potentials, multi-port AAA immittance
quantization, open quantum system Lindblad builders, versioned HDF5 persistence,
Issue #56 multi-variable sweeps, junction capacitance parsing, and PyAEDT upgrades.
"""
# pylint: disable=invalid-name

import builtins
import types

import matplotlib
import numpy as np
import pandas as pd
import pytest

matplotlib.use("Agg")

from pyEPR.ansys_pyaedt import PyaedtDistributedAnalysis, _GrpcFieldCalc
from pyEPR.calcs.back_box_numeric import (
    black_box_hamiltonian_nq,
    epr_numerical_diagonalization,
)
from pyEPR.calcs.constants import Planck as h
from pyEPR.calcs.constants import hbar, fluxQ
from pyEPR.calcs.immittance import aaa_rational_fit, immittance_quantization
from pyEPR.calcs.open_system import build_open_system
from pyEPR.calcs.potentials import (
    asymmetric_squid_potential,
    ats_potential,
    fluxonium_potential,
    gatemon_andreev_potential,
    josephson_harmonics_potential,
    snail_kerr_free_flux,
    snail_potential,
)
from pyEPR.core_distributed_analysis import DistributedAnalysis
from pyEPR.core_quantum_analysis import QuantumAnalysis
from pyEPR.io_hdf5 import SCHEMA_VERSION, is_hdf5_file, load_epr_hdf5, save_epr_hdf5


# ── Frontier Potentials ──────────────────────────────────────────────────────


class TestFrontierPotentials:
    """Validate domain-specific nonlinear potentials across QuTiP and DVR."""

    def test_josephson_harmonics_parity_and_shift(self):
        freqs = np.array([5.0])
        ljs = np.array([10e-9])
        pz = np.array([[0.22]])

        nl_cos_only = josephson_harmonics_potential({1: 1.0})
        nl_with_c2 = josephson_harmonics_potential([(1, 1.0), (2, -0.05)])

        f_ref, c_ref = epr_numerical_diagonalization(
            freqs, ljs, pz, fock_trunc=11, use_full_cos=True
        )
        f_h1, c_h1 = epr_numerical_diagonalization(
            freqs, ljs, pz, fock_trunc=11, non_linear_potential=nl_cos_only, solver="dvr"
        )
        np.testing.assert_allclose(f_h1, f_ref, rtol=1e-11)
        np.testing.assert_allclose(c_h1, c_ref, rtol=1e-10)

        f_h2_dvr, c_h2_dvr = epr_numerical_diagonalization(
            freqs, ljs, pz, fock_trunc=11, non_linear_potential=nl_with_c2, solver="dvr"
        )
        f_h2_qt, c_h2_qt = epr_numerical_diagonalization(
            freqs, ljs, pz, fock_trunc=11, non_linear_potential=nl_with_c2, solver="qutip"
        )
        np.testing.assert_allclose(f_h2_dvr, f_h2_qt, rtol=1e-10)
        np.testing.assert_allclose(c_h2_dvr, c_h2_qt, rtol=1e-9)
        # Negative 2nd harmonic measurably reduces/shifts anharmonicity vs pure cos
        assert abs(c_h2_dvr[0, 0] - c_ref[0, 0]) > 5.0

    def test_fluxonium_asymmetric_squid_snail_ats_gatemon(self):
        freqs = np.array([4.8])
        ljs = np.array([12e-9])
        pz = np.array([[0.30]])

        # Fluxonium at 0 and non-zero flux (broken parity)
        nl_fl_0 = fluxonium_potential(Ej=8.0, El=0.5, phi_ext=0.0)
        nl_fl_b = fluxonium_potential(Ej=8.0, El=0.5, phi_ext=0.3 * np.pi)
        f0, c0 = epr_numerical_diagonalization(freqs, ljs, pz, fock_trunc=13, non_linear_potential=nl_fl_0)
        fb, cb = epr_numerical_diagonalization(freqs, ljs, pz, fock_trunc=13, non_linear_potential=nl_fl_b)
        assert f0[0] > 0.0 and fb[0] > 0.0
        assert abs(fb[0] - f0[0]) > 1e6

        # Asymmetric SQUID analytic minimum matches atan2 formula
        ej1, ej2, pe = 10.0, 4.0, 0.7
        nl_sq = asymmetric_squid_potential(ej1, ej2, phi_ext=pe)
        expected_min = np.arctan2(ej2 * np.sin(pe), ej1 + ej2 * np.cos(pe))
        assert nl_sq._epr_potential_spec["phi_min"] == pytest.approx(expected_min, abs=1e-12)

        # SNAIL Kerr-free point sharply suppresses self-Kerr compared to phi_ext=0 (p = 1 regime)
        phi_kf = snail_kerr_free_flux(alpha=0.25, n_large=3)
        assert 0.0 < phi_kf < np.pi
        lj_sn = 10e-9
        ej_ghz = ((fluxQ ** 2 / lj_sn) / h) * 1e-9
        pz_sn = 0.05
        f_sn = 2.0 * ej_ghz * (pz_sn ** 2)  # exact p = 1.0 relation: omega = 2 * E_J * phi_zpf^2
        nl_sn_0 = snail_potential(Ej=ej_ghz, alpha=0.25, n_large=3, phi_ext=0.0)
        nl_sn_kf = snail_potential(Ej=ej_ghz, alpha=0.25, n_large=3, phi_ext=phi_kf)
        _, chi_sn_0 = epr_numerical_diagonalization([f_sn], [lj_sn], [[pz_sn]], fock_trunc=13, non_linear_potential=nl_sn_0)
        _, chi_sn_kf = epr_numerical_diagonalization([f_sn], [lj_sn], [[pz_sn]], fock_trunc=13, non_linear_potential=nl_sn_kf)
        assert abs(chi_sn_kf[0, 0]) < 0.1 * abs(chi_sn_0[0, 0])

        # ATS at symmetric Kerr-free saddle pi/2 remains strictly well-conditioned via E_L
        nl_ats = ats_potential(Ej1=15.0, Ej2=15.0, El=5.0, phi_sum=np.pi / 2.0, phi_delta=0.0)
        f_ats, c_ats = epr_numerical_diagonalization([5.5], [10e-9], [[0.15]], fock_trunc=9, non_linear_potential=nl_ats)
        assert np.isfinite(f_ats[0])
        assert abs(c_ats[0, 0]) < 1e-6

        # Gatemon ABS: higher channel transparency suppresses anharmonicity vs low transparency
        nl_gt_low = gatemon_andreev_potential(Delta=40.0, transparencies=[0.05])
        nl_gt_hi = gatemon_andreev_potential(Delta=40.0, transparencies=[0.90])
        _, c_low = epr_numerical_diagonalization([5.0], [10e-9], [[0.20]], fock_trunc=11, non_linear_potential=nl_gt_low)
        _, c_hi = epr_numerical_diagonalization([5.0], [10e-9], [[0.20]], fock_trunc=11, non_linear_potential=nl_gt_hi)
        assert c_hi[0, 0] < c_low[0, 0]


# ── AAA Immittance & Multi-Port Black-Box Quantization ───────────────────────


class TestImmittanceQuantization:
    """Validate AAA rational fitting and multi-port Y(w) eigen-zero quantization."""

    def test_aaa_rational_fit_exact_poles_zeros(self):
        # f(w) = (w^2 - w1^2) / (w * (w^2 - w2^2)) over [2, 8] GHz
        f_hz = np.linspace(2e9, 8e9, 150)
        w = 2.0 * np.pi * f_hz
        w1 = 2.0 * np.pi * 4.5e9
        w2 = 2.0 * np.pi * 6.0e9
        vals = (w ** 2 - w1 ** 2) / (w * (w ** 2 - w2 ** 2) + 1e-3 * 1j)
        fit = aaa_rational_fit(w, vals, tol=1e-11)
        assert fit["max_rel_error"] < 1e-10
        val_test, deriv_test = fit["eval_deriv"](2.0 * np.pi * 5.0e9)
        assert np.isfinite(val_test) and np.isfinite(deriv_test)

    def test_single_port_rlc_exact_analytics_and_black_box_nq(self):
        L = 10e-9
        C = 85e-15
        R = 5e5
        f_res = 1.0 / (2.0 * np.pi * np.sqrt(L * C))
        w_res = 2.0 * np.pi * f_res

        freqs_hz = np.linspace(f_res * 0.8, f_res * 1.2, 161)
        om = 2.0 * np.pi * freqs_hz
        Y = (1.0 / R) + 1j * (om * C - 1.0 / (om * L))
        Z = (1.0 / Y)[:, None, None]

        out = immittance_quantization(
            freqs_hz, Z, [L], method="aaa", fock_trunc=11, use_full_cos=True, return_modes=True
        )
        assert out["f0_hz"][0] == pytest.approx(f_res, rel=1e-9)
        assert out["C_eff_F"][0] == pytest.approx(C, rel=1e-8)
        assert out["Q_modes"][0] == pytest.approx(w_res * R * C, rel=1e-8)

        phi_exact = np.sqrt(hbar / (2.0 * w_res * C)) / fluxQ
        assert abs(out["phi_zpf"][0, 0]) == pytest.approx(phi_exact, rel=1e-8)

        f_dir, chi_dir = epr_numerical_diagonalization(
            [f_res * 1e-9], [L], [[phi_exact]], fock_trunc=11, use_full_cos=True
        )
        np.testing.assert_allclose(out["f_ND"], f_dir, rtol=1e-7)
        np.testing.assert_allclose(out["chi_ND"], chi_dir, rtol=1e-6)

        # Upgraded black_box_hamiltonian_nq returns (f1s_hz, chis_hz, fzpfs_wb, f0s_hz)
        f1_bbq, chi_bbq, fz_bbq, f0_bbq = black_box_hamiltonian_nq(
            freqs_hz, Z, [L], cos_trunc=8, fock_trunc=11, show_fit=False
        )
        assert f0_bbq[0] == pytest.approx(f_res, rel=1e-8)
        assert f1_bbq[0] == pytest.approx(out["f_ND"][0], rel=1e-4)
        assert abs(fz_bbq[0, 0]) == pytest.approx(phi_exact * fluxQ, rel=1e-7)
        assert chi_bbq[0, 0] < 0.0  # make_dispersive sign convention

    def test_two_port_coupled_circuit_exact_signed_modes(self):
        # Two identical L=10nH, C=80fF transmons coupled via Cg=8fF
        L = 10e-9
        C = 80e-15
        Cg = 8e-15
        f_plus = 1.0 / (2.0 * np.pi * np.sqrt(L * C))
        f_minus = 1.0 / (2.0 * np.pi * np.sqrt(L * (C + 2.0 * Cg)))

        freqs_hz = np.linspace(min(f_minus, f_plus) * 0.85, max(f_minus, f_plus) * 1.15, 220)
        om = 2.0 * np.pi * freqs_hz
        Z = np.empty((len(om), 2, 2), dtype=np.complex128)
        for k, w in enumerate(om):
            y_diag = 1j * (w * (C + Cg) - 1.0 / (w * L))
            y_off = -1j * w * Cg
            Y_mat = np.array([[y_diag, y_off], [y_off, y_diag]], dtype=np.complex128)
            Z[k] = np.linalg.inv(Y_mat)

        out = immittance_quantization(
            freqs_hz, Z, [L, L], method="aaa", fock_trunc=7, return_modes=True
        )
        assert len(out["f0_hz"]) == 2
        # Mode 0 is antisymmetric (-, +) or (+, -) at lower frequency f_minus
        # Mode 1 is symmetric (+, +) at higher frequency f_plus
        np.testing.assert_allclose(out["f0_hz"], [f_minus, f_plus], rtol=1e-7)
        pz = out["phi_zpf"]
        assert pz[0, 0] * pz[0, 1] < 0.0
        assert pz[1, 0] * pz[1, 1] > 0.0
        # Magnitudes match exact normal-mode formulas 1/sqrt(2) * sqrt(hbar / (2*w*C_mode)) / fluxQ
        phi_minus_ref = np.sqrt(hbar / (2.0 * 2.0 * np.pi * f_minus * (C + 2.0 * Cg))) / (np.sqrt(2.0) * fluxQ)
        phi_plus_ref = np.sqrt(hbar / (2.0 * 2.0 * np.pi * f_plus * C)) / (np.sqrt(2.0) * fluxQ)
        np.testing.assert_allclose(np.abs(pz[0]), [phi_minus_ref, phi_minus_ref], rtol=1e-6)
        np.testing.assert_allclose(np.abs(pz[1]), [phi_plus_ref, phi_plus_ref], rtol=1e-6)


# ── Open Quantum System Lindblad Builder ─────────────────────────────────────


def test_build_open_system_detailed_balance_and_steadystate():
    qutip = pytest.importorskip("qutip")
    freqs = [5.0]
    ljs = [10e-9]
    pz = [[0.20]]
    res = build_open_system(
        freqs, ljs, pz, Q_modes=[1e4], T_bath_mK=150.0, fock_trunc=6, as_qobj=True
    )
    assert res["T1_s"][0] == pytest.approx(1e4 / (2.0 * np.pi * 5e9), rel=1e-12)
    # Detailed balance gamma_up / gamma_down == n_th / (n_th + 1)
    ratio_rates = res["gamma_up_hz"][0] / res["gamma_down_hz"][0]
    n_th = res["n_thermal"][0]
    assert n_th > 0.05
    assert ratio_rates == pytest.approx(n_th / (n_th + 1.0), rel=1e-12)

    # Steady-state occupation matches Bose-Einstein n_th on weak-anharmonicity check
    res_lin = build_open_system(
        [5.0], [1e-6], [[1e-4]], Q_modes=[1e4], T_bath_mK=150.0, fock_trunc=8, use_full_cos=False, cos_trunc=2
    )
    rho_ss = qutip.steadystate(res_lin["H_hz"], res_lin["c_ops"])
    n_op = qutip.num(8)
    n_meas = float(qutip.expect(n_op, rho_ss))
    assert n_meas == pytest.approx(res_lin["n_thermal"][0], rel=1e-3)


# ── HDF5 v2.0 Persistence & Issue #56 Multi-Variable Sweeps ──────────────────


def _make_2d_sweep_data():
    """Construct synthetic 2x2 parameter sweep (Lj x gap) compatible with DistributedAnalysis."""
    modes = [0, 1]
    jnames = ["j0"]
    sweep = [
        ("0", "10nH", "20um", 5.2, 7.0),
        ("1", "12nH", "20um", 4.8, 7.0),
        ("2", "10nH", "30um", 5.25, 7.05),
        ("3", "12nH", "30um", 4.85, 7.05),
    ]
    results = {}
    for var, lj_str, gap_str, fq, fr in sweep:
        lj_val = float(lj_str.replace("nH", "")) * 1e-9
        pm_df = pd.DataFrame([[0.90], [0.05]], index=modes, columns=jnames)
        pm_cap = pd.DataFrame([[0.04], [0.01]], index=modes, columns=jnames)
        sm_df = pd.DataFrame([[1], [1]], index=modes, columns=["s_j0"])
        om_df = pd.DataFrame({0: pd.Series({"freq_GHz": fq}), 1: pd.Series({"freq_GHz": fr})})
        qm = pd.DataFrame([[1e5], [2e5]], index=modes, columns=jnames)
        ljs = pd.Series([lj_val], index=jnames, dtype="float64")
        cjs = pd.Series([1.5e-15], index=jnames, dtype="float64")
        qs = pd.Series([1e5, 2e5], index=modes, dtype="float64")
        f_ser = pd.Series([fq, fr], index=modes, dtype="float64")
        hvars = pd.Series({"_Lj": lj_str, "_gap": gap_str}, dtype="object")
        u_e = 1e-23
        energies = {
            0: {"U_E": u_e, "U_H": 0.1 * u_e, "U_tot_ind": u_e, "U_tot_cap": 1.04 * u_e, "U_norm": 1.04 * u_e},
            1: {"U_E": u_e, "U_H": 0.95 * u_e, "U_tot_ind": u_e, "U_tot_cap": 1.01 * u_e, "U_norm": 1.01 * u_e},
        }
        results[var] = {
            "Pm": pm_df,
            "Pm_cap": pm_cap,
            "Sm": sm_df,
            "Om": om_df,
            "sols": pd.DataFrame({"U_H": [0.1 * u_e, 0.95 * u_e], "U_E": [u_e, u_e]}, index=modes),
            "Qm_coupling": qm,
            "Ljs": ljs,
            "Cjs": cjs,
            "Qs": qs,
            "freqs_hfss_GHz": f_ser,
            "hfss_variables": hvars,
            "modes": modes,
            "I_peak": pd.Series({0: pd.Series([1e-6], index=jnames), 1: pd.Series([2e-7], index=jnames)}),
            "V_peak": pd.Series({0: pd.Series([1.0], index=jnames), 1: pd.Series([0.2], index=jnames)}),
            "ansys_energies": energies,
            "mesh": None,
            "convergence": None,
            "convergence_f_pass": None,
        }
    return {"project_info": {"project_name": "test_proj", "design_name": "test_des"}, "results": results}


def test_hdf5_roundtrip_and_issue56_multivar_plotting(tmp_path):
    pytest.importorskip("h5py")
    payload = _make_2d_sweep_data()
    h5_file = tmp_path / "epr_sweep.h5"
    save_epr_hdf5(h5_file, payload)

    assert is_hdf5_file(h5_file)
    assert not is_hdf5_file(tmp_path / "missing.npz")

    loaded = load_epr_hdf5(h5_file)
    assert loaded.project_info["project_name"] == "test_proj"
    assert set(loaded.results.keys()) == {"0", "1", "2", "3"}

    qa_h5 = QuantumAnalysis(h5_file, do_print_info=False)
    res_h5 = qa_h5.analyze_all_variations(cos_trunc=6, fock_trunc=7, print_result=False)
    assert set(res_h5.keys()) == {"0", "1", "2", "3"}

    # Check schema_version attribute
    import h5py

    with h5py.File(h5_file, "r") as fh:
        assert fh.attrs["schema_version"] == SCHEMA_VERSION

    # Issue #56: fixed_variables selects exact 1D slice cleanly
    f_slice = qa_h5.results.vs_variations(
        "f_ND", vs="Lj", to_dataframe=True, fixed_variables={"gap": "20um"}
    )
    assert list(f_slice.columns) == [10.0, 12.0]

    # Issue #56: plot_hamiltonian_results works both filtered and un-filtered on 2D sweep!
    fig1, axs1 = qa_h5.plot_hamiltonian_results(swp_variable="Lj", fixed_variables={"gap": "30um"})
    assert fig1 is not None and axs1.shape == (2, 2)

    fig2, axs2 = qa_h5.plot_hamiltonian_results(swp_variable="Lj")
    assert fig2 is not None and axs2.shape == (2, 2)


def test_missing_h5py_gives_clear_error(tmp_path, monkeypatch):
    real_import = builtins.__import__

    def _fake_imp(name, *args, **kwargs):
        if name == "h5py" or name.startswith("h5py."):
            raise ImportError("no h5py")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", _fake_imp)
    with pytest.raises(ImportError, match="pyEPR-quantum\\[hdf5\\]"):
        save_epr_hdf5(tmp_path / "fail.h5", {"a": 1})


# ── DistributedAnalysis & PyAEDT Upgrades ────────────────────────────────────


def test_distributed_analysis_cj_parsing_and_surface_helpers(tmp_path):
    stub = types.SimpleNamespace(
        _hfss_variables={"0": {"_Lj1": "11nH", "_Cj1": "1.75fF", "_Lj2": "14nH"}},
        pinfo=types.SimpleNamespace(
            junctions={
                "j1": {"Lj_variable": "Lj1", "Cj_variable": "Cj1"},
                "j2": {"Lj_variable": "Lj2"},
            }
        ),
        results={"0": {"val": 1}},
        data_filename=str(tmp_path / "out.npz"),
        U_E=1e-23,
        U_H=1e-23,
        _field_energy_cache={"k": 1},
    )
    stub.get_junctions_L_and_C = DistributedAnalysis.get_junctions_L_and_C.__get__(stub)
    stub.clear_field_energy_cache = DistributedAnalysis.clear_field_energy_cache.__get__(stub)
    stub.save = DistributedAnalysis.save.__get__(stub)
    stub.load = DistributedAnalysis.load.__get__(stub)

    ljs, cjs = stub.get_junctions_L_and_C("0")
    assert ljs["j1"] == pytest.approx(11e-9)
    assert cjs["j1"] == pytest.approx(1.75e-15)
    assert cjs["j2"] == pytest.approx(0.0)  # no longer hardcoded 2e-15!

    stub.clear_field_energy_cache()
    assert stub._field_energy_cache is None and stub.U_E is None

    # Save pickle fallback and reload
    stub.save(project_info={"name": "p"}, format="pickle")
    loaded = stub.load()
    assert loaded["project_info"]["name"] == "p"


def test_pyaedt_upgrades_student_version_magnetic_surface_and_multivar(tmp_path, monkeypatch):
    # Verify _GrpcFieldCalc energy_magnetic, surface_energy, dynamic set_mode
    calls = []

    class _FakeOfr:
        def CalcStack(self, op):
            calls.append(("CalcStack", op))

        def EnterQty(self, q):
            calls.append(("EnterQty", q))

        def ClcMaterial(self, mat, mode):
            calls.append(("ClcMaterial", mat, mode))

        def CalcOp(self, op):
            calls.append(("CalcOp", op))

        def EnterVol(self, v):
            calls.append(("EnterVol", v))

        def EnterSurf(self, s):
            calls.append(("EnterSurf", s))

        def EnterLine(self, ln):
            calls.append(("EnterLine", ln))

        def CalculatorWrite(self, path, sol, ph):
            with open(path, "w", encoding="utf-8") as fh:
                fh.write("header\n4.25e-23\n")

    class _FakeSol:
        def __init__(self):
            self.edit_calls = []

        def EditSources(self, payload):
            self.edit_calls.append(payload)

    fake_sol = _FakeSol()
    fake_hfss = types.SimpleNamespace(
        ofieldsreporter=_FakeOfr(),
        odesign=types.SimpleNamespace(GetModule=lambda name: fake_sol),
        working_directory=str(tmp_path),
    )
    fc = _GrpcFieldCalc(fake_hfss, "Setup1 : LastAdaptive", n_modes=4)
    fc.set_mode(1)
    assert len(fake_sol.edit_calls[-1][1][3]) == 4  # dynamic 4 modes, not hardcoded 10!
    assert fc.energy_magnetic("Box1") == pytest.approx(4.25e-23)
    assert ("EnterSurf", "SubstrateSurf") not in calls
    assert fc.surface_energy("SubstrateSurf") == pytest.approx(4.25e-23)
    assert ("EnterSurf", "SubstrateSurf") in calls

    # Verify student_version forwarded cleanly on PyaedtDistributedAnalysis
    recorded = {}

    def _fake_active_sessions(version=None, student_version=False, non_graphical=False):
        recorded["active_sessions_student"] = student_version
        return {}

    class _FakeHfssCls:
        def __init__(self, **kwargs):
            recorded["hfss_kwargs"] = kwargs

    monkeypatch.setattr("pyEPR.ansys_pyaedt._require_pyaedt", lambda: (_FakeHfssCls, _fake_active_sessions))
    pinfo = types.SimpleNamespace(
        junctions={"j1": {"Lj_henries": 10e-9, "line": "L1"}},
        project_path=str(tmp_path / "Proj.aedt"),
        project_name="Proj",
        design_name="Des",
        setup_name="Setup1",
    )
    pda = PyaedtDistributedAnalysis(pinfo, aedt_version="2026.1", student_version=True)
    pda.connect()
    assert recorded["active_sessions_student"] is True
    assert recorded["hfss_kwargs"]["student_version"] is True
