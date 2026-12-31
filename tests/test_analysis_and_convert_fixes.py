"""
Regression tests for QuantumAnalysis, DistributedAnalysis, and Convert bug fixes:
- n_zpf uses capacitive participation PJ_cap
- PJ_cap mode slicing in analyze_variation
- use_full_cos=True with cos_trunc=None
- isinstance(variation, int) in get_variation_str
- calc_p_junction returning per-junction I_peak / V_peak for all junctions
- calc_current evaluating v_calc_real once
- Convert.available_units listing "Wb" and "J" separately

All tests run purely offline without an Ansys HFSS session.
"""
import pickle
import types

import numpy as np
import pandas as pd
import pytest

import pyEPR as epr
from pyEPR.calcs.convert import Convert
from pyEPR.core_distributed_analysis import DistributedAnalysis
from pyEPR.core_quantum_analysis import QuantumAnalysis


def _write_synthetic_epr_file(tmp_path, n_modes=2, n_juncs=2):
    """Build and pickle a minimal DistributedAnalysis-compatible dataset."""
    modes = list(range(n_modes))
    jnames = [f"j{j}" for j in range(n_juncs)]

    pm_data = np.full((n_modes, n_juncs), 0.02)
    for m in range(min(n_modes, n_juncs)):
        pm_data[m, m] = 0.90

    pm_cap_data = np.full((n_modes, n_juncs), 0.01)
    for m in range(min(n_modes, n_juncs)):
        pm_cap_data[m, m] = 0.05

    sm_data = np.ones((n_modes, n_juncs), dtype=int)
    freqs_ghz = pd.Series([5.0 + 1.5 * m for m in modes], index=modes, dtype="float64")
    om_df = pd.DataFrame({m: pd.Series({"freq_GHz": freqs_ghz[m]}) for m in modes})
    qs_bare = pd.Series([1e5] * n_modes, index=modes, dtype="float64")
    ljs = pd.Series([10e-9 * (j + 1) for j in range(n_juncs)], index=jnames, dtype="float64")
    cjs = pd.Series([2e-15] * n_juncs, index=jnames, dtype="float64")

    ansys_energies = {}
    for m in modes:
        u_e = 1.0e-23
        u_j_ind = float(pm_data[m].sum()) * u_e
        u_j_cap = float(pm_cap_data[m].sum()) * u_e
        u_h = u_e - u_j_ind
        ansys_energies[m] = {
            "U_J_inds": {jnames[j]: float(pm_data[m, j] * u_e) for j in range(n_juncs)},
            "U_J_caps": {jnames[j]: float(pm_cap_data[m, j] * u_e) for j in range(n_juncs)},
            "U_H": u_h,
            "U_E": u_e,
            "U_tot_ind": u_h + u_j_ind,
            "U_tot_cap": u_e + u_j_cap,
            "U_norm": u_e + u_j_cap,
            "U_diff": 0.0,
        }

    qm_coupling = pd.DataFrame(
        np.full((n_modes, n_juncs), 1e5), index=modes, columns=jnames
    )

    results = {}
    for idx, lj_val in enumerate(["10nH", "12nH"]):
        v = str(idx)
        results[v] = {
            "Pm": pd.DataFrame(pm_data, index=modes, columns=jnames),
            "Pm_cap": pd.DataFrame(pm_cap_data, index=modes, columns=jnames),
            "Sm": pd.DataFrame(sm_data, index=modes, columns=jnames),
            "Om": om_df,
            "sols": pd.DataFrame({"U_H": [0.1e-23] * n_modes, "U_E": [1.0e-23] * n_modes}, index=modes),
            "Qm_coupling": qm_coupling,
            "Ljs": ljs,
            "Cjs": cjs,
            "Qs": qs_bare,
            "freqs_hfss_GHz": freqs_ghz,
            "hfss_variables": pd.Series({"_Lj0": lj_val}),
            "modes": modes,
            "I_peak": pd.Series({m: pd.Series({jn: 1e-6 for jn in jnames}) for m in modes}),
            "V_peak": pd.Series({m: pd.Series({jn: 1e-4 for jn in jnames}) for m in modes}),
            "ansys_energies": ansys_energies,
            "mesh": None,
            "convergence": None,
            "convergence_f_pass": None,
        }

    data_file = tmp_path / "synthetic_epr.hdf5"
    with open(data_file, "wb") as handle:
        pickle.dump({"project_info": {}, "results": results}, handle)
    return data_file


def test_analyze_variation_use_full_cos_without_cos_trunc(tmp_path):
    """use_full_cos=True with fock_trunc set and cos_trunc=None must run ND."""
    data_file = _write_synthetic_epr_file(tmp_path, n_modes=1, n_juncs=1)
    epra = QuantumAnalysis(str(data_file), do_print_info=False)
    res = epra.analyze_variation(
        "0", cos_trunc=None, fock_trunc=10, use_full_cos=True, print_result=False
    )
    assert res["fock_trunc"] == 10
    assert not res["f_ND"].empty
    assert np.all(np.isfinite(np.real(res["f_ND"].values)))
    assert res["chi_ND"].shape == (1, 1)
    assert np.isfinite(np.real(res["chi_ND"].values[0, 0]))


def test_analyze_variation_none_fock_trunc_skips_nd(tmp_path):
    """When fock_trunc is None, ND must still be skipped even if use_full_cos=True."""
    data_file = _write_synthetic_epr_file(tmp_path, n_modes=1, n_juncs=1)
    epra = QuantumAnalysis(str(data_file), do_print_info=False)
    res = epra.analyze_variation(
        "0", cos_trunc=None, fock_trunc=None, use_full_cos=True, print_result=False
    )
    assert res["f_ND"].empty
    assert res["chi_ND"].empty


def test_analyze_variation_mode_slicing_pj_cap_and_nzpf(tmp_path, monkeypatch):
    """modes subset without junctions must slice PJ_cap on modes (2D), and pass PJ_cap to epr_cap_to_nzpf."""
    data_file = _write_synthetic_epr_file(tmp_path, n_modes=2, n_juncs=2)
    epra = QuantumAnalysis(str(data_file), do_print_info=False)

    captured = {}
    orig_fn = epr.calcs.basic.CalcsBasic.epr_cap_to_nzpf

    def spy_epr_cap_to_nzpf(Pmj_cap, SJ, Om, Ec):
        captured["Pmj_cap"] = np.array(Pmj_cap, copy=True)
        return orig_fn(Pmj_cap, SJ, Om, Ec)

    monkeypatch.setattr(epr.calcs.basic.CalcsBasic, "epr_cap_to_nzpf", staticmethod(spy_epr_cap_to_nzpf))

    PJ, _, _, _, _, PJ_cap, _ = epra.get_epr_base_matrices("0")
    assert "Pmj_cap" in captured
    assert np.allclose(captured["Pmj_cap"], PJ_cap)
    assert not np.allclose(captured["Pmj_cap"], PJ)

    res = epra.analyze_variation("0", modes=[0], print_result=False)
    assert res["ZPF"].shape == (1, 2)


@pytest.mark.parametrize("modes", [[1], [1, 0], [2, 0]])
def test_analysis_of_some_modes_only(tmp_path, modes):
    """After do_EPR_analysis(modes=...), each mode must keep its own frequency."""
    data_file = _write_synthetic_epr_file(tmp_path, n_modes=3, n_juncs=2)
    trunc = dict(cos_trunc=4, fock_trunc=4, print_result=False)
    expected = QuantumAnalysis(str(data_file)).analyze_variation("0", modes=modes, **trunc)

    with open(data_file, "rb") as handle:
        data = pickle.load(handle)
    for res in data["results"].values():  # as DistributedAnalysis saves it
        for key in ("Pm", "Pm_cap", "Sm", "sols", "Qm_coupling"):
            res[key] = res[key].loc[modes]
        res["Om"] = res["Om"][modes]
        res["ansys_energies"] = {m: res["ansys_energies"][m] for m in modes}
        res["modes"] = modes
    with open(data_file, "wb") as handle:
        pickle.dump(data, handle)

    res = QuantumAnalysis(str(data_file)).analyze_variation("0", **trunc)
    for key in ("f_0", "f_1", "f_ND", "chi_O1", "chi_ND", "Pm_normed"):
        np.testing.assert_allclose(res[key], expected[key], err_msg=key)
    assert list(res["f_0"].index) == modes


def test_print_variation_accepts_int(tmp_path):
    """print_variation(0) with an int index must convert to '0' without KeyError."""
    data_file = _write_synthetic_epr_file(tmp_path, n_modes=1, n_juncs=1)
    epra = QuantumAnalysis(str(data_file), do_print_info=False)
    # Should not raise KeyError: 0
    epra.print_variation(0)


def test_convert_weber_and_joule_si_units():
    """'Wb' and 'J' must both be recognized as unprefixed SI units."""
    assert "Wb" in Convert._SI_units
    assert "J" in Convert._SI_units
    assert Convert.toSI(2.5, "Wb") == pytest.approx(2.5)
    assert Convert.toSI(3.0, "J") == pytest.approx(3.0)
    assert Convert.fromSI(2.5, "Wb") == pytest.approx(2.5)
    assert Convert.fromSI(3.0, "J") == pytest.approx(3.0)


def test_calc_current_using_line_voltage_single_eval(monkeypatch):
    """calc_current_using_line_voltage must evaluate the real line integral only once."""
    eval_calls = []

    class _FakeCalc:
        def __init__(self, tag="init"):
            self.tag = tag

        def getQty(self, q):
            return _FakeCalc(q)

        def real(self):
            return _FakeCalc(f"{self.tag}_real")

        def imag(self):
            return _FakeCalc(f"{self.tag}_imag")

        def integrate_line_tangent(self, name):
            return _FakeCalc(f"{self.tag}_{name}")

        def evaluate(self, lv=None):
            eval_calls.append(self.tag)
            if "real" in self.tag and "E_" in self.tag:
                return -3.0
            if "imag" in self.tag:
                return 4.0
            return 5.0e9

    monkeypatch.setattr("pyEPR.core_distributed_analysis.CalcObject", lambda ops, setup: _FakeCalc(str(ops)))

    stub = types.SimpleNamespace(
        setup=object(),
        _get_lv=lambda v: [],
    )
    stub.calc_current_using_line_voltage = DistributedAnalysis.calc_current_using_line_voltage.__get__(stub)

    I_peak, V, freq = stub.calc_current_using_line_voltage("0", "jj_line", 10e-9, Cj_Farads=0.0)
    real_evals = [c for c in eval_calls if "E_real" in c]
    assert len(real_evals) == 1
    assert V == pytest.approx(-5.0)
    assert freq == pytest.approx(5.0e9)
    assert I_peak == pytest.approx(-5.0 / (2 * np.pi * 5.0e9 * 10e-9))


def test_calc_p_junction_returns_all_junctions():
    """calc_p_junction must return Series keyed by every junction name, not only the last scalar."""
    pinfo = types.SimpleNamespace(
        options=types.SimpleNamespace(method_calc_P_mj="line_voltage"),
        junctions={
            "j1": {"line": "line1", "rect": "rect1"},
            "j2": {"line": "line2", "rect": "rect2"},
        },
    )
    stub = types.SimpleNamespace(pinfo=pinfo)

    voltages = {"line1": -1.0, "line2": 2.0}

    def fake_line_voltage(variation, line_name, Lj, Cj=None):
        v = voltages[line_name]
        f = 5e9
        return v / (2 * np.pi * f * Lj), v, f

    stub.calc_current_using_line_voltage = fake_line_voltage
    stub.calc_p_junction = DistributedAnalysis.calc_p_junction.__get__(stub)

    Ljs = {"j1": 10e-9, "j2": 20e-9}
    Cjs = {"j1": 0.0, "j2": 0.0}
    Pj, Sj, PCj, I_ser, V_ser, energies = stub.calc_p_junction("0", 1e-23, 1e-23, Ljs, Cjs)

    assert list(I_ser.index) == ["j1", "j2"]
    assert list(V_ser.index) == ["j1", "j2"]
    assert V_ser["j1"] == pytest.approx(-1.0)
    assert V_ser["j2"] == pytest.approx(2.0)
    assert Sj["s_j1"] == -1
    assert Sj["s_j2"] == 1
    assert len(Pj) == 2 and len(PCj) == 2
    assert "U_J_inds" in energies
