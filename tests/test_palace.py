"""
Tests for the AWS Palace license-free FEM eigenmode backend (`pyEPR.palace`).
Uses verbatim Palace v0.20.0 CSV schemas and offline fixtures — no live
Palace binary is required.
"""
# pylint: disable=invalid-name

import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import pyEPR as epr
from pyEPR.calcs.back_box_numeric import epr_numerical_diagonalization
from pyEPR.calcs.basic import CalcsBasic
from pyEPR.calcs.constants import Planck as h
from pyEPR.calcs.constants import fluxQ
from pyEPR.palace import (
    PalaceDistributedAnalysis,
    from_palace_output,
    parse_palace_config,
    parse_palace_output,
    run_palace,
)


def _write_palace_transmon_fixture(base_dir: Path, config_path: Path, negative_epr: bool = False):
    """Write Palace v0.20.0 transmon regression CSVs and JSON config."""
    base_dir.mkdir(parents=True, exist_ok=True)
    cfg = {
        "Problem": {
            "Type": "Eigenmode",
            "Verbose": 2,
            "Output": str(base_dir),
        },
        "Model": {"Mesh": "transmon.msh", "L0": 1e-6},
        "Boundaries": {
            "LumpedPort": [
                {"Index": 1, "Attributes": [10], "R": 50.0, "Direction": "+X"},
                {"Index": 2, "Attributes": [11], "R": 50.0, "Direction": "+X"},
                {
                    "Index": 3,
                    "Attributes": [12],
                    "L": 14.86e-9,
                    "C": 2.0e-15,
                    "Direction": "+Z",
                },
            ]
        },
        "Solver": {
            "Order": 2,
            "Eigenmode": {"N": 2, "Tol": 1e-8, "Target": 3.5},
        },
    }
    config_path.write_text(json.dumps(cfg, indent=2), encoding="utf-8")

    sign = -1.0 if negative_epr else 1.0
    # Verbatim Palace v0.20.0 transmon_coarse values
    (base_dir / "eig.csv").write_text(
        "       m,            Re{f} (GHz),            Im{f} (GHz),                      Q,         Error (Bkwd.),          Error (Abs.)\n"
        " 1.00e+00, +4.099115457610e+00, +1.104722583251e-04, +1.855269151390e+04, +1.23e-09, +2.34e-09\n"
        " 2.00e+00, +5.603265962190e+00, +2.500000000000e-05, +1.120653192438e+05, +1.10e-09, +1.98e-09\n",
        encoding="utf-8",
    )
    (base_dir / "port-EPR.csv").write_text(
        "       m,                   p[3]\n"
        f" 1.00e+00, {sign * 9.919140981726e-01:+.12e}\n"
        f" 2.00e+00, {sign * 1.483698297746e-03:+.12e}\n",
        encoding="utf-8",
    )
    (base_dir / "port-V.csv").write_text(
        "       m,             Re{V[3]} (V),             Im{V[3]} (V)\n"
        " 1.00e+00, -1.142182546437e+01, +1.867183456569e-02\n"
        " 2.00e+00, +4.120000000000e-01, -6.730000000000e-04\n",
        encoding="utf-8",
    )
    w1 = 2.0 * np.pi * 4.099115457610e9
    w2 = 2.0 * np.pi * 5.603265962190e9
    Lj = 14.86e-9
    i1 = (-11.42182546437 + 0.01867183456569j) / (1j * w1 * Lj)
    i2 = (0.412 - 0.000673j) / (1j * w2 * Lj)
    (base_dir / "port-I.csv").write_text(
        "       m,             Re{I[3]} (A),             Im{I[3]} (A)\n"
        f" 1.00e+00, {i1.real:+.12e}, {i1.imag:+.12e}\n"
        f" 2.00e+00, {i2.real:+.12e}, {i2.imag:+.12e}\n",
        encoding="utf-8",
    )
    (base_dir / "port-Q.csv").write_text(
        "       m,                Q_ext[1],         κ_ext[1] (GHz),                Q_ext[2],         κ_ext[2] (GHz)\n"
        " 1.00e+00, +1.855269151390e+04, +1.104722583251e-04, +1.000000000000e+09, +2.000000000000e-09\n"
        " 2.00e+00, +1.120653192438e+05, +2.500000000000e-05, +8.000000000000e+08, +3.500000000000e-09\n",
        encoding="utf-8",
    )
    # Match Palace v0.20.0 domain-E.csv convention:
    # E_ind = 1/4 L |I|^2 (lumped), E_cap = 1/4 C |V|^2 (lumped),
    # U_tot = E_elec + E_cap = E_mag + E_ind, and p[3] = E_ind / (E_mag + E_ind).
    e_j1 = 0.25 * Lj * (abs(i1) ** 2)
    u_tot1 = e_j1 / 9.919140981726e-01
    e_mag1 = u_tot1 - e_j1
    e_cap1 = 0.25 * 2e-15 * (11.42184 ** 2)
    e_j2 = 0.25 * Lj * (abs(i2) ** 2)
    u_tot2 = e_j2 / 1.483698297746e-03
    e_mag2 = u_tot2 - e_j2
    e_cap2 = 0.25 * 2e-15 * (0.412 ** 2)
    (base_dir / "domain-E.csv").write_text(
        "       m,             E_elec (J),              E_mag (J),              E_cap (J),              E_ind (J),           p_elec[1]\n"
        f" 1.00e+00, {u_tot1 - e_cap1:+.12e}, {e_mag1:+.12e}, {e_cap1:+.12e}, {e_j1:+.12e}, +9.100000000000e-01\n"
        f" 2.00e+00, {u_tot2 - e_cap2:+.12e}, {e_mag2:+.12e}, {e_cap2:+.12e}, {e_j2:+.12e}, +8.800000000000e-01\n",
        encoding="utf-8",
    )
    (base_dir / "surface-Q.csv").write_text(
        "       m,               p_surf[1],               Q_surf[1]\n"
        " 1.00e+00, +1.250000000000e-03, +8.000000000000e+05\n"
        " 2.00e+00, +2.000000000000e-04, +5.000000000000e+06\n",
        encoding="utf-8",
    )


def test_parse_palace_config_jsonc_and_ports(tmp_path):
    cfg_path = tmp_path / "model.jsonc"
    cfg_path.write_text(
        """
        {
          // Palace JSONC comment test with URL "https://example.com//keep"
          "Problem": { "Type": "Eigenmode", "Output": "out_dir" },
          /* Multi-line
             block comment */
          "Boundaries": {
            "LumpedPort": [
              { "Index": 1, "Attributes": [2], "R": 50.0 },
              { "Index": 3, "Attributes": [4], "L": 12e-9, "C": 1.5e-15 }
            ]
          },
          "Solver": { "Order": 2, "Eigenmode": { "N": 2 } }
        }
        """,
        encoding="utf-8",
    )
    parsed = parse_palace_config(cfg_path)
    assert parsed["output_dir"] == (tmp_path / "out_dir").resolve()
    assert 3 in parsed["junction_ports"]
    assert 1 in parsed["coupling_ports"]
    assert parsed["junction_ports"][3]["L"] == pytest.approx(12e-9)
    assert parsed["raw"]["Problem"]["Type"] == "Eigenmode"


def test_palace_transmon_regression_to_quantum_analysis(tmp_path):
    out_dir = tmp_path / "postpro"
    cfg_path = tmp_path / "transmon.json"
    _write_palace_transmon_fixture(out_dir, cfg_path, negative_epr=True)

    qa = from_palace_output(out_dir, config_path=cfg_path, cos_trunc=8, fock_trunc=11)
    assert "0" in qa.results
    res = qa.results["0"]

    # Non-negative Pm even when raw CSV had negative sign
    assert np.all(np.asarray(res["Pm_normed"]) >= 0.0)
    np.testing.assert_allclose(
        qa.PM["0"].to_numpy().ravel(),
        [0.9919140981726, 0.001483698297746],
        rtol=1e-10,
    )
    assert qa.Qs["0"].iloc[0] == pytest.approx(1.855269151390e4, rel=1e-10)
    assert "p_surf_1" in qa.sols["0"].columns
    assert "p_elec_dom_1" in qa.sols["0"].columns

    # Exact parity against direct epr_numerical_diagonalization
    pj, sj, om, ej, phi_zpf, _, _ = qa.get_epr_base_matrices("0")
    f_direct, chi_direct = epr_numerical_diagonalization(
        qa.freqs_hfss["0"].values, qa.Ljs["0"].values, phi_zpf, cos_trunc=8, fock_trunc=11
    )
    np.testing.assert_allclose(res["f_ND"].values, f_direct * 1e-6, rtol=1e-11)
    np.testing.assert_allclose(res["chi_ND"].to_numpy(), chi_direct, rtol=1e-11)
    # Transmon qubit at ~3.88 GHz with positive anharmonicity (> 150 MHz) & finite cross-Kerr
    assert 3600.0 < res["f_ND"].iloc[0] < 4000.0
    assert res["chi_ND"].iloc[0, 0] > 150.0
    assert res["chi_ND"].iloc[0, 1] > 0.1


def test_two_junction_phasor_signs_and_gauge_invariance(tmp_path):
    """Complex eigenmode global phase e^(i*alpha) must leave Sm and physics invariant."""
    def _build_case(tag: str, theta0: float, theta1: float) -> Path:
        out_dir = tmp_path / tag
        out_dir.mkdir(parents=True, exist_ok=True)
        cfg = {
            "Problem": {"Type": "Eigenmode", "Output": str(out_dir)},
            "Boundaries": {
                "LumpedPort": [
                    {"Index": 1, "L": 10e-9, "Name": "jA"},
                    {"Index": 2, "L": 12e-9, "Name": "jB"},
                ]
            },
        }
        (out_dir / "config.json").write_text(json.dumps(cfg), encoding="utf-8")
        (out_dir / "eig.csv").write_text(
            "m, Re{f} (GHz), Im{f} (GHz), Q\n"
            "1, 4.8, 1e-5, 2.4e5\n"
            "2, 6.2, 1e-5, 3.1e5\n",
            encoding="utf-8",
        )
        (out_dir / "port-EPR.csv").write_text(
            "m, p[1], p[2]\n"
            "1, 0.55, 0.35\n"
            "2, 0.04, 0.05\n",
            encoding="utf-8",
        )
        # Mode 1: jA and jB in-phase (+1, +1); Mode 2: out-of-phase (+1, -1)
        v1 = np.array([10.0, 7.2]) * np.exp(1j * theta0)
        v2 = np.array([-3.0, +4.1]) * np.exp(1j * theta1)
        (out_dir / "port-V.csv").write_text(
            "m, Re{V[1]} (V), Im{V[1]} (V), Re{V[2]} (V), Im{V[2]} (V)\n"
            f"1, {v1[0].real}, {v1[0].imag}, {v1[1].real}, {v1[1].imag}\n"
            f"2, {v2[0].real}, {v2[0].imag}, {v2[1].real}, {v2[1].imag}\n",
            encoding="utf-8",
        )
        (out_dir / "domain-E.csv").write_text(
            "m, E_elec (J), E_mag (J), E_cap (J), E_ind (J)\n"
            "1, 1.0, 0.10, 0.0, 0.90\n"
            "2, 1.0, 0.91, 0.0, 0.09\n",
            encoding="utf-8",
        )
        return out_dir

    dir_a = _build_case("gauge_a", 0.0, 0.0)
    dir_b = _build_case("gauge_b", 2.13, -1.37)

    parsed_a = parse_palace_output(dir_a)
    parsed_b = parse_palace_output(dir_b)

    # Check exact relative signs: mode 0 same sign, mode 1 opposite sign
    assert parsed_a["Sm"][0, 0] * parsed_a["Sm"][0, 1] == 1
    assert parsed_a["Sm"][1, 0] * parsed_a["Sm"][1, 1] == -1
    # Dominant port sign must be gauge-fixed (+1)
    assert parsed_a["Sm"][1, 1] == 1
    assert parsed_a["Sm"][1, 0] == -1

    np.testing.assert_array_equal(parsed_a["Sm"], parsed_b["Sm"])
    np.testing.assert_allclose(parsed_a["Pm"], parsed_b["Pm"], rtol=1e-14)

    qa_a = from_palace_output(dir_a, fock_trunc=7, cos_trunc=6)
    qa_b = from_palace_output(dir_b, fock_trunc=7, cos_trunc=6)
    np.testing.assert_allclose(qa_a.results["0"]["f_ND"], qa_b.results["0"]["f_ND"], rtol=1e-12)
    np.testing.assert_allclose(
        qa_a.results["0"]["chi_ND"].to_numpy(),
        qa_b.results["0"]["chi_ND"].to_numpy(),
        rtol=1e-12,
    )


def test_inferred_epr_without_port_epr_csv(tmp_path):
    """When port-EPR.csv is omitted, compute p_mj = (1/4*Lj*|I|^2)/(E_mag+E_ind)."""
    out_dir = tmp_path / "no_epr_csv"
    out_dir.mkdir()
    Lj = 12e-9
    f_ghz = 5.0
    i_peak = 1.0e-6
    e_j = 0.25 * Lj * (i_peak ** 2)
    u_tot = e_j / 0.80

    (out_dir / "eig.csv").write_text(f"m, Re{{f}} (GHz), Q\n1, {f_ghz}, 1e5\n", encoding="utf-8")
    (out_dir / "port-I.csv").write_text(
        f"m, Re{{I[1]}} (A), Im{{I[1]}} (A)\n1, {i_peak}, 0.0\n", encoding="utf-8"
    )
    (out_dir / "domain-E.csv").write_text(
        f"m, E_elec (J), E_mag (J), E_cap (J), E_ind (J)\n1, {u_tot}, {0.2*u_tot}, 0.0, {e_j}\n",
        encoding="utf-8",
    )

    parsed = parse_palace_output(
        out_dir, junctions={"jQ": {"port_index": 1, "Lj_henries": Lj}}
    )
    np.testing.assert_allclose(parsed["Pm"], [[0.80]], rtol=1e-12)


def test_amr_iterations_and_multi_variation_sweep(tmp_path):
    cfg_path = tmp_path / "amr_cfg.json"
    out1 = tmp_path / "sweep_1"
    out2 = tmp_path / "sweep_2"

    # Populate iteration1, iteration2, and top-level final solve (Palace AMR convention)
    _write_palace_transmon_fixture(out1 / "iteration1", cfg_path)
    (out1 / "iteration1" / "error-indicators.csv").write_text(
        "Norm, Minimum, Maximum, Mean\n0.28, 1e-5, 1e-2, 2e-4\n", encoding="utf-8"
    )
    (out1 / "iteration1" / "palace.json").write_text(
        json.dumps({"Problem": {"MeshElements": 12000, "DegreesOfFreedom": 75000}}),
        encoding="utf-8",
    )
    _write_palace_transmon_fixture(out1 / "iteration2", cfg_path)
    (out1 / "iteration2" / "eig.csv").write_text(
        "m, Re{f} (GHz), Im{f} (GHz), Q\n"
        "1, 4.101, 1.1e-4, 1.86e4\n"
        "2, 5.605, 2.5e-5, 1.12e5\n",
        encoding="utf-8",
    )
    (out1 / "iteration2" / "error-indicators.csv").write_text(
        "Norm, Minimum, Maximum, Mean\n0.21, 2e-6, 3e-3, 5e-5\n", encoding="utf-8"
    )
    (out1 / "iteration2" / "palace.json").write_text(
        json.dumps({"Problem": {"MeshElements": 24000, "DegreesOfFreedom": 152000}}),
        encoding="utf-8",
    )
    # Top-level directory holds the final (most recent) AMR solve
    _write_palace_transmon_fixture(out1, cfg_path)
    (out1 / "eig.csv").write_text(
        "m, Re{f} (GHz), Im{f} (GHz), Q\n"
        "1, 4.104, 1.1e-4, 1.87e4\n"
        "2, 5.606, 2.5e-5, 1.13e5\n",
        encoding="utf-8",
    )
    (out1 / "error-indicators.csv").write_text(
        "Norm, Minimum, Maximum, Mean\n0.14, 1e-6, 1e-3, 2e-5\n", encoding="utf-8"
    )
    (out1 / "palace.json").write_text(
        json.dumps({"Problem": {"MeshElements": 48000, "DegreesOfFreedom": 310000}}),
        encoding="utf-8",
    )

    # Verify AMR selection: "latest" MUST pick top-level pass 3, not iteration2!
    p_latest = parse_palace_output(out1, config_path=cfg_path, amr_iteration="latest")
    p_iter1 = parse_palace_output(out1, config_path=cfg_path, amr_iteration=1)
    p_iter2 = parse_palace_output(out1, config_path=cfg_path, amr_iteration=2)
    p_iter3 = parse_palace_output(out1, config_path=cfg_path, amr_iteration=3)
    assert p_latest["selected_amr_iteration"] == 3
    assert p_latest["data_dir"] == out1
    assert p_latest["freqs_GHz"][0] == pytest.approx(4.104)
    assert p_iter3["freqs_GHz"][0] == pytest.approx(4.104)
    assert p_iter2["freqs_GHz"][0] == pytest.approx(4.101)
    assert p_iter1["freqs_GHz"][0] == pytest.approx(4.099115457610)

    conv = p_latest["convergence"]
    assert list(conv["Pass Number"]) == [1, 2, 3]
    # Real element counts come from palace.json, NOT error-indicators.csv Norm!
    assert list(conv["Solved Elements"]) == [12000, 24000, 48000]
    assert list(conv["Degrees of Freedom"]) == [75000, 152000, 310000]
    np.testing.assert_allclose(conv["Error Indicator Norm"].to_numpy(), [0.28, 0.21, 0.14])
    assert conv["Max Delta Freq. %"].iloc[-1] > 0.0
    # Top-level final solve is also the last row of convergence_f_pass
    assert p_latest["convergence_f_pass"].iloc[-1, 0] == pytest.approx(4.104)

    # Sweep variation 2 with shifted Lj (verify both in-memory and explicit save)
    _write_palace_transmon_fixture(out2, tmp_path / "cfg2.json")
    pda = PalaceDistributedAnalysis(
        {"v0": out1, "v1": out2},
        config_path={"v0": cfg_path, "v1": tmp_path / "cfg2.json"},
        variation_variables={"v0": {"Lj": "14.86nH", "gap": "20um"}, "v1": {"Lj": "15.00nH", "gap": "30um"}},
        data_filename=tmp_path / "palace_sweep.npz",
    )
    fname, vars_out = pda.do_EPR_analysis()
    assert vars_out == ["v0", "v1"]
    assert fname is not None and Path(fname).is_file()

    # In-memory handoff via from_arrays AND disk reload produce identical results
    qa_mem = pda.to_quantum_analysis(do_print_info=False)
    qa_disk = epr.QuantumAnalysis(fname, do_print_info=False)
    res_mem = qa_mem.analyze_all_variations(cos_trunc=6, fock_trunc=7, print_result=False)
    res_disk = qa_disk.analyze_all_variations(cos_trunc=6, fock_trunc=7, print_result=False)
    assert set(res_mem.keys()) == {"v0", "v1"}
    np.testing.assert_allclose(res_mem["v0"]["f_ND"], res_disk["v0"]["f_ND"], rtol=1e-12)
    f_df = qa_mem.results.get_frequencies_ND(vs="gap")
    assert list(f_df.columns) == [20.0, 30.0]


def test_real_palace_transmon_amr_fixture():
    """Verify against official AWS Palace transmon_amr reference output (3 AMR passes)."""
    fixture_dir = Path(__file__).parent / "data" / "palace_transmon_amr"
    cfg_path = fixture_dir / "transmon_amr.json"

    parsed_latest = parse_palace_output(fixture_dir, config_path=cfg_path, amr_iteration="latest")
    parsed_1 = parse_palace_output(fixture_dir, config_path=cfg_path, amr_iteration=1)
    parsed_2 = parse_palace_output(fixture_dir, config_path=cfg_path, amr_iteration=2)
    parsed_3 = parse_palace_output(fixture_dir, config_path=cfg_path, amr_iteration=3)

    # Top-level eig.csv is the final (3rd) solve, NOT iteration2!
    assert parsed_latest["selected_amr_iteration"] == 3
    assert parsed_latest["data_dir"] == fixture_dir
    np.testing.assert_allclose(
        parsed_latest["freqs_GHz"],
        [4.401766590719, 5.707782637994],
        rtol=1e-12,
    )
    np.testing.assert_allclose(parsed_3["freqs_GHz"], parsed_latest["freqs_GHz"], rtol=1e-14)
    assert parsed_1["freqs_GHz"][0] == pytest.approx(4.291377978227, rel=1e-12)
    assert parsed_2["freqs_GHz"][0] == pytest.approx(4.358521766935, rel=1e-12)

    # Convergence table: 3 rows with top-level solve last; error norm kept separate from Solved Elements
    conv = parsed_latest["convergence"]
    assert list(conv["Pass Number"]) == [1, 2, 3]
    assert np.all(np.isnan(conv["Solved Elements"].to_numpy()))
    np.testing.assert_allclose(
        conv["Error Indicator Norm"].to_numpy(),
        [0.2865252105010, 0.2302674966564, 0.1693366889592],
        rtol=1e-12,
    )
    assert parsed_latest["convergence_f_pass"].iloc[-1, 0] == pytest.approx(4.401766590719, rel=1e-12)

    # End-to-end quantization via from_palace_output matches QuantumAnalysis.from_arrays directly
    qa = from_palace_output(fixture_dir, config_path=cfg_path, cos_trunc=8, fock_trunc=9)
    assert qa.data_filename is None  # stays in-memory without writing into fixture_dir
    res = qa.results["0"]
    assert 4100.0 < res["f_ND"].iloc[0] < 4400.0
    assert res["chi_ND"].iloc[0, 0] > 150.0
    assert res["chi_ND"].iloc[0, 1] > 0.1

    # Direct comparison against QuantumAnalysis.from_arrays with energies
    dom = parsed_latest["domain_energies"]
    energies = {
        m: {
            "U_E": float(dom["E_elec"][m]),
            "U_H": float(dom["E_mag"][m]),
            "U_tot_cap": float(dom["E_elec"][m] + dom["E_cap"][m]),
            "U_tot_ind": float(dom["E_mag"][m] + dom["E_ind"][m]),
            "U_norm": float(dom["E_elec"][m] + dom["E_cap"][m]),
        }
        for m in range(2)
    }
    qa_direct = epr.QuantumAnalysis.from_arrays(
        freqs_GHz=parsed_latest["freqs_GHz"],
        Ljs_H=[1.486e-8],
        Cjs_F=[5.5e-15],
        p_signed=parsed_latest["Pm"] * parsed_latest["Sm"],
        p_cap=parsed_latest["Pm_cap"],
        Qs=parsed_latest["Qs"],
        junction_names=["j_3"],
        energies=energies,
    )
    qa_direct.analyze_all_variations(cos_trunc=8, fock_trunc=9, print_result=False)
    np.testing.assert_allclose(res["f_ND"].to_numpy(), qa_direct.results["0"]["f_ND"].to_numpy(), rtol=1e-12)
    np.testing.assert_allclose(
        res["chi_ND"].to_numpy(), qa_direct.results["0"]["chi_ND"].to_numpy(), rtol=1e-12
    )


def test_explicit_junctions_excludes_linear_inductor_port(tmp_path):
    """Config with both a JJ (port 3) and a linear inductor (port 4) can select only port 3."""
    out_dir = tmp_path / "postpro"
    cfg_path = tmp_path / "with_linear_inductor.json"
    _write_palace_transmon_fixture(out_dir, cfg_path)
    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    cfg["Boundaries"]["LumpedPort"].append(
        {"Index": 4, "Attributes": [13], "L": 5.0e-9, "Direction": "+Z"}
    )
    cfg_path.write_text(json.dumps(cfg), encoding="utf-8")

    # By default both L>0 ports are collected in config; explicit junctions= restricts to the JJ
    parsed_cfg = parse_palace_config(cfg_path)
    assert set(parsed_cfg["junction_ports"].keys()) == {3, 4}

    parsed = parse_palace_output(
        out_dir,
        config_path=cfg_path,
        junctions={"jQ": {"port_index": 3, "Lj_henries": 14.86e-9, "Cj_farads": 2.0e-15}},
    )
    assert list(parsed["junctions"].keys()) == ["jQ"]
    assert parsed["Pm"].shape == (2, 1)


def test_run_palace_subprocess_mock(tmp_path, monkeypatch):
    cfg_path = tmp_path / "sim.json"
    out_dir = tmp_path / "postpro"
    cfg_path.write_text(json.dumps({"Problem": {"Output": str(out_dir)}}), encoding="utf-8")

    captured = {}

    def _fake_run(cmd, check=True, env=None, cwd=None):
        captured["cmd"] = cmd
        captured["check"] = check
        captured["cwd"] = cwd
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr("subprocess.run", _fake_run)
    res_path = run_palace(cfg_path, n_procs=4, palace_exe="/opt/palace/bin/palace")
    assert res_path == out_dir.resolve()
    assert captured["cmd"] == ["mpiexec", "-n", "4", "/opt/palace/bin/palace", str(cfg_path.resolve())]

    def _missing(*args, **kwargs):
        raise FileNotFoundError("no binary")

    monkeypatch.setattr("subprocess.run", _missing)
    with pytest.raises(FileNotFoundError, match="Palace or MPI launcher not found"):
        run_palace(cfg_path, n_procs=1, mpiexec=None, palace_exe="missing_palace")


def test_unknown_junction_port_raises():
    """A wrong port number gave a participation of 0 without an error."""
    data = Path(__file__).parent / "data" / "palace_transmon_amr"
    with pytest.raises(KeyError, match="port 9 is not in the Palace output"):
        parse_palace_output(data, junctions={"j": {"port_index": 9, "Lj_henries": 1e-8}})
