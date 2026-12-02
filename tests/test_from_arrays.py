"""
Regression tests for ``QuantumAnalysis.from_arrays`` (solver-neutral array entry point).

This entry point lets non-Ansys electromagnetic backends (e.g. AWS Palace,
``scikit-fem``, ElmerFEM, or analytical lumped models in Quantum Metal) hand
bare frequencies, junction inductances, and signed participations directly to
``pyEPR.QuantumAnalysis`` without any Ansys session or on-disk archive.
"""
# pylint: disable=invalid-name

import json
import numpy as np
import pytest

import pyEPR as epr
from pyEPR.calcs.back_box_numeric import epr_numerical_diagonalization
from pyEPR.calcs.basic import CalcsBasic
from pyEPR.calcs.constants import Planck as h
from pyEPR.calcs.constants import e_el as e_charge
from pyEPR.calcs.constants import fluxQ
from pyEPR.palace import from_palace_output, parse_palace_output


def test_from_arrays_analytic_single_transmon_in_memory():
    """Single-junction transmon via from_arrays creates no stray files and matches O1/ND physics."""
    f0_ghz = 5.0
    Lj_h = 12.0e-9
    # Effective shunt capacitance from omega_0 = 1/sqrt(L_J C_eff)
    omega0 = 2.0 * np.pi * f0_ghz * 1e9
    C_eff = 1.0 / (omega0**2 * Lj_h)
    ec_ghz = (e_charge**2) / (2.0 * C_eff) / h * 1e-9
    expected_alpha_mhz = ec_ghz * 1e3  # pyEPR reports positive redshift magnitude in MHz

    qa = epr.QuantumAnalysis.from_arrays(
        [f0_ghz],
        {"jj_q": Lj_h},
        [[1.0]],
        Qs=[1.0e5],
        junction_names=["jj_q"],
        mode_names=["qubit"],
        do_print_info=False,
    )
    assert qa.data_filename is None
    assert qa.results._in_memory is True
    assert qa.n_modes == 1
    assert list(qa.PM["0"].columns) == ["jj_q"]

    res = qa.analyze_all_variations(cos_trunc=8, fock_trunc=11, print_result=False)["0"]
    assert res["chi_O1"].iloc[0, 0] == pytest.approx(expected_alpha_mhz, rel=1e-12)
    assert res["chi_ND"].iloc[0, 0] > expected_alpha_mhz  # full cosine softens higher transitions further
    assert res["f_ND"].iloc[0] < f0_ghz * 1e3


def test_from_arrays_multi_junction_signed_parity():
    """Mixed-sign p_signed preserves Sm signs and matches direct CalcsBasic + ND."""
    freqs = np.array([4.6, 6.4])
    Ljs = np.array([10.0e-9, 14.0e-9])
    p_signed = np.array([[0.65, -0.30], [0.015, 0.025]])

    qa = epr.QuantumAnalysis.from_arrays(
        freqs,
        Ljs,
        p_signed,
        Cjs_F=[1.5e-15, 2.0e-15],
        junction_names=["j1", "j2"],
        do_print_info=False,
    )
    np.testing.assert_array_equal(qa.SM["0"].to_numpy(), [[1, -1], [1, 1]])
    np.testing.assert_allclose(qa.PM["0"].to_numpy(), np.abs(p_signed), rtol=1e-14)

    res = qa.analyze_variation("0", cos_trunc=6, fock_trunc=7, print_result=False)

    # Compare against raw CalcsBasic + epr_numerical_diagonalization
    Om = np.diagflat(freqs)
    EJ = np.diagflat((fluxQ**2 / Ljs / h) * 1e-9)
    phi_zpf = CalcsBasic.epr_to_zpf(np.abs(p_signed), qa.SM["0"].to_numpy(), Om, EJ)
    f_direct, chi_direct = epr_numerical_diagonalization(freqs, Ljs, phi_zpf, cos_trunc=6, fock_trunc=7)

    np.testing.assert_allclose(res["ZPF"], phi_zpf, rtol=1e-12)
    np.testing.assert_allclose(res["f_ND"].values, f_direct * 1e-6, rtol=1e-11)
    np.testing.assert_allclose(res["chi_ND"].to_numpy(), chi_direct, rtol=1e-11)


def test_from_arrays_matches_palace_fixture_and_saves_when_requested(tmp_path):
    """Array bridge matches PalaceDistributedAnalysis/from_palace_output bit-for-bit."""
    out_dir = tmp_path / "palace_out"
    out_dir.mkdir(parents=True, exist_ok=True)
    cfg_path = tmp_path / "palace.json"
    cfg = {
        "Problem": {"Type": "Eigenmode", "Verbose": 2, "Output": str(out_dir)},
        "Model": {"Mesh": "transmon.msh", "L0": 1e-6},
        "Boundaries": {
            "LumpedPort": [
                {"Index": 1, "Attributes": [10], "R": 50.0, "Direction": "+X"},
                {"Index": 3, "Attributes": [12], "L": 14.86e-9, "C": 2.0e-15, "Direction": "+Z"},
            ]
        },
        "Solver": {"Order": 2, "Eigenmode": {"N": 2, "Tol": 1e-8, "Target": 3.5}},
    }
    cfg_path.write_text(json.dumps(cfg), encoding="utf-8")
    (out_dir / "eig.csv").write_text(
        "m, Re{f} (GHz), Im{f} (GHz), Q\n"
        "1, 4.099115457610e+00, 1.104722583251e-04, 1.855269151390e+04\n"
        "2, 5.603265962190e+00, 2.500000000000e-05, 1.120653192438e+05\n",
        encoding="utf-8",
    )
    (out_dir / "port-EPR.csv").write_text(
        "m, p[3]\n"
        "1, 9.919140981726e-01\n"
        "2, 1.483698297746e-03\n",
        encoding="utf-8",
    )
    (out_dir / "port-V.csv").write_text(
        "m, Re{V[3]} (V), Im{V[3]} (V)\n"
        "1, -1.142182546437e+01, 1.867183456569e-02\n"
        "2, 4.120000000000e-01, -6.730000000000e-04\n",
        encoding="utf-8",
    )
    (out_dir / "domain-E.csv").write_text(
        "m, E_elec (J), E_mag (J), E_cap (J), E_ind (J)\n"
        "1, 1.0, 0.0080859018274, 0.0, 0.9919140981726\n"
        "2, 1.0, 0.9985163017023, 0.0, 0.0014836982977\n",
        encoding="utf-8",
    )

    qa_palace = from_palace_output(out_dir, config_path=cfg_path, cos_trunc=8, fock_trunc=9)
    parsed = parse_palace_output(out_dir, config_path=cfg_path)
    jnames = list(parsed["junctions"].keys())
    ljs = [parsed["junctions"][k]["Lj_henries"] for k in jnames]
    cjs = [parsed["junctions"][k]["Cj_farads"] for k in jnames]

    archive = tmp_path / "saved_arrays.npz"
    qa_arr = epr.QuantumAnalysis.from_arrays(
        parsed["freqs_GHz"],
        ljs,
        parsed["Pm"] * parsed["Sm"],
        Qs=parsed["Qs"],
        Cjs_F=cjs,
        p_cap=parsed["Pm_cap"],
        junction_names=jnames,
        data_filename=archive,
    )
    assert archive.is_file()
    res_arr = qa_arr.analyze_variation("0", cos_trunc=8, fock_trunc=9, print_result=False)
    res_pal = qa_palace.results["0"]

    np.testing.assert_allclose(res_arr["f_1"].values, res_pal["f_1"].values, rtol=1e-12)
    np.testing.assert_allclose(res_arr["f_ND"].values, res_pal["f_ND"].values, rtol=1e-11)
    np.testing.assert_allclose(res_arr["chi_O1"].to_numpy(), res_pal["chi_O1"].to_numpy(), rtol=1e-12)
    np.testing.assert_allclose(res_arr["chi_ND"].to_numpy(), res_pal["chi_ND"].to_numpy(), rtol=1e-11)


def test_from_arrays_multi_variation_sweep_queries():
    """Multi-variation variations_data supports vs_variations/get_frequencies/get_chis."""
    variations_data = {
        "v0": {
            "freqs_GHz": [4.5, 6.5],
            "Ljs_H": [12.0e-9],
            "p_signed": [[0.92], [0.02]],
            "variables": {"Lj": "12nH"},
            "dissipatives": {"p_surf_ma": [1.1e-3, 2.0e-4]},
        },
        "v1": {
            "freqs_GHz": [4.9, 6.5],
            "Ljs_H": [10.0e-9],
            "p_signed": [[0.90], [0.03]],
            "variables": {"Lj": "10nH"},
            "dissipatives": {"p_surf_ma": [1.0e-3, 1.8e-4]},
        },
    }
    qa = epr.QuantumAnalysis.from_arrays(
        junction_names=["jj0"],
        variations_data=variations_data,
    )
    qa.analyze_all_variations(cos_trunc=6, fock_trunc=7, print_result=False)

    f_df = qa.get_frequencies(swp_variable="Lj", numeric=True)
    assert sorted(f_df.columns.tolist()) == [10.0, 12.0]
    chi_01 = qa.get_chis(swp_variable="Lj", m=0, n=1, numeric=True)
    assert len(chi_01) == 2
    assert "p_surf_ma" in qa.sols["v0"].columns


def test_from_arrays_validation_errors():
    """Invalid shapes, empty arrays, and non-positive values raise ValueError."""
    with pytest.raises(ValueError, match="Provide either"):
        epr.QuantumAnalysis.from_arrays()
    with pytest.raises(ValueError, match="freqs_GHz"):
        epr.QuantumAnalysis.from_arrays([-5.0], [10e-9], [[1.0]])
    with pytest.raises(ValueError, match="Ljs_H"):
        epr.QuantumAnalysis.from_arrays([5.0], [0.0], [[1.0]])
    with pytest.raises(ValueError, match="p_signed must have finite shape"):
        epr.QuantumAnalysis.from_arrays([5.0, 6.0], [10e-9], [[1.0]])


def test_ansys_release_without_com(monkeypatch):
    """COMWrapper.release and ansys.release must not raise NameError without pywin32."""
    from pyEPR import ansys

    monkeypatch.setattr(ansys, "CDispatch", None)
    monkeypatch.setattr(ansys, "pythoncom", None)
    wrapper = ansys.COMWrapper()
    wrapper.dummy = "value"
    wrapper.release()
    ansys.release()
