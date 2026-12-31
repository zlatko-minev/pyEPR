"""Tests for multi-variable sweep slicing, mixed-unit handling, and plotting (Issue #56)."""

import pickle

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

matplotlib.use("Agg")

from pyEPR.ansys import ureg
from pyEPR.core_quantum_analysis import QuantumAnalysis


def _write_sweep_pickle(path, sweep_rows):
    """Build a synthetic multi-variation sweep pickle for QuantumAnalysis.

    Each item in ``sweep_rows`` is ``(var, vars_dict, lj_H, fq, fr, q0, q1)``.
    """
    modes = [0, 1]
    jnames = ["j0"]
    results = {}
    for var, vars_dict, lj_val, fq, fr, q0, q1 in sweep_rows:
        pm_df = pd.DataFrame([[0.90], [0.05]], index=modes, columns=jnames)
        pm_cap = pd.DataFrame([[0.04], [0.01]], index=modes, columns=jnames)
        sm_df = pd.DataFrame([[1], [1]], index=modes, columns=["s_j0"])
        om_df = pd.DataFrame(
            {0: pd.Series({"freq_GHz": fq}), 1: pd.Series({"freq_GHz": fr})}
        )
        qm = pd.DataFrame([[q0], [q1]], index=modes, columns=jnames)
        ljs = pd.Series([lj_val], index=jnames, dtype="float64")
        cjs = pd.Series([1.5e-15], index=jnames, dtype="float64")
        qs = pd.Series([q0, q1], index=modes, dtype="float64")
        f_ser = pd.Series([fq, fr], index=modes, dtype="float64")
        hvars = pd.Series(
            {f"_{k}": v for k, v in vars_dict.items()}, dtype="object"
        )
        results[var] = {
            "Pm": pm_df,
            "Pm_cap": pm_cap,
            "Sm": sm_df,
            "Om": om_df,
            "Ljs": ljs,
            "Cjs": cjs,
            "Qs": qs,
            "Qm_coupling": qm,
            "freqs_hfss_GHz": f_ser,
            "hfss_variables": hvars,
            "modes": modes,
            "I_peak": pd.Series([1.0], index=jnames),
            "V_peak": pd.Series([1.0], index=jnames),
            "sols": pd.DataFrame(
                {"freq_GHz": [fq, fr], "Q": [q0, q1]}, index=modes
            ),
            "ansys_energies": {
                0: {"U_H": 1.0, "U_E": 1.0, "U_tot_ind": 1.0, "U_tot_cap": 1.0},
                1: {"U_H": 1.0, "U_E": 1.0, "U_tot_ind": 1.0, "U_tot_cap": 1.0},
            },
            "mesh": {},
            "convergence": pd.DataFrame(),
            "convergence_f_pass": pd.DataFrame(),
        }

    payload = {
        "project_info": {"project_name": "test_proj", "design_name": "test_des"},
        "results": results,
    }
    with open(path, "wb") as handle:
        pickle.dump(payload, handle)
    return path


def _analyzed_2d_qa(tmp_path):
    # Deliberately mix ordering of Lj across variations to verify numeric sorting
    rows = [
        ("0", {"Lj": "12nH", "gap": "20um"}, 12e-9, 4.80, 7.00, 1.0e5, 2.0e5),
        ("1", {"Lj": "10nH", "gap": "20um"}, 10e-9, 5.20, 7.01, 1.1e5, 2.1e5),
        ("2", {"Lj": "12nH", "gap": "30um"}, 12e-9, 4.85, 7.05, 1.2e5, 2.2e5),
        ("3", {"Lj": "10nH", "gap": "30um"}, 10e-9, 5.25, 7.06, 1.3e5, 2.3e5),
    ]
    pkl = _write_sweep_pickle(tmp_path / "sweep_2d.npz", rows)
    qa = QuantumAnalysis(pkl, do_print_info=False)
    qa.analyze_all_variations(cos_trunc=6, fock_trunc=6, print_result=False)
    return qa


def test_vs_variations_raises_on_duplicate_sweep_values(tmp_path):
    qa = _analyzed_2d_qa(tmp_path)
    with pytest.raises(ValueError, match="fixed_variables"):
        qa.results.vs_variations("f_ND", vs="Lj", to_dataframe=False)
    with pytest.raises(ValueError, match="fixed_variables"):
        qa.get_frequencies(swp_variable="Lj")


def test_vs_variations_and_getters_with_fixed_variables(tmp_path):
    qa = _analyzed_2d_qa(tmp_path)

    f_slice = qa.get_frequencies(swp_variable="Lj", fixed_variables={"gap": "20um"})
    assert list(f_slice.columns) == [10.0, 12.0]
    assert f_slice.loc[0, 10.0] > f_slice.loc[0, 12.0]

    # Pint Quantity and unit-equivalent strings match the same physical slice
    q_slice = qa.get_quality_factors(
        swp_variable="Lj", fixed_variables={"gap": "0.03mm"}
    )
    assert list(q_slice.columns) == [10.0, 12.0]
    assert q_slice.loc[0, 10.0] == pytest.approx(1.3e5)

    q_qty = qa.get_quality_factors(
        swp_variable="Lj", fixed_variables={"gap": 30.0 * ureg.um}
    )
    assert list(q_qty.columns) == [10.0, 12.0]
    assert q_qty.loc[0, 10.0] == pytest.approx(1.3e5)

    chi_slice = qa.get_chis(swp_variable="Lj", fixed_variables={"gap": "30um"})
    assert list(chi_slice.index.get_level_values(0).unique()) == [10.0, 12.0]

    p_slice = qa.get_participations(swp_variable="Lj", fixed_variables={"gap": "20um"})
    assert list(p_slice.index.get_level_values(0).unique()) == [10.0, 12.0]

    p_sub = qa.get_participations(swp_variable="Lj", variations=["0", "1"])
    assert list(p_sub.index.get_level_values(0).unique()) == [10.0, 12.0]

    # Bare unitless number must NOT match a dimensional variable like "20um"
    with pytest.raises(ValueError, match="No variations match fixed_variables"):
        qa.get_frequencies(swp_variable="Lj", fixed_variables={"gap": 20.0})

    with pytest.raises(ValueError, match="No variations match fixed_variables"):
        qa.get_frequencies(swp_variable="Lj", fixed_variables={"gap": "999um"})


def test_mixed_units_fixed_variables_and_sweep_axis_sorting(tmp_path):
    """Mixed units (nm / um / mm) compare and sort by physical value, not raw magnitude."""
    rows = [
        # gap=20um (represented as 20um and 0.02mm!) vs gap=20nm (different physical value!)
        ("0", {"gap": "20um", "width": "1um"}, 10e-9, 5.10, 7.00, 1.0e5, 2.0e5),
        ("1", {"gap": "0.02mm", "width": "500nm"}, 10e-9, 5.30, 7.01, 1.1e5, 2.1e5),
        ("2", {"gap": "20um", "width": "0.002mm"}, 10e-9, 4.90, 7.02, 1.2e5, 2.2e5),
        ("3", {"gap": "20nm", "width": "1um"}, 10e-9, 6.00, 7.50, 1.3e5, 2.3e5),
    ]
    pkl = _write_sweep_pickle(tmp_path / "sweep_mixed_units.npz", rows)
    qa = QuantumAnalysis(pkl, do_print_info=False)
    qa.analyze_all_variations(cos_trunc=6, fock_trunc=6, print_result=False)

    # fixed_variables={"gap": "20um"} MUST match "0.02mm" (var "1") and EXCLUDE "20nm" (var "3")
    f_df = qa.get_frequencies(swp_variable="width", fixed_variables={"gap": "20um"})
    cols = list(f_df.columns)
    assert len(cols) == 3
    # Mixed width units convert to base SI (meters): 500nm < 1um < 0.002mm
    np.testing.assert_allclose(cols, [5.0e-7, 1.0e-6, 2.0e-6], rtol=1e-12)
    # Frequencies must follow physical width ordering (500nm -> 5.30 GHz, 1um -> 5.10, 2um -> 4.90)
    assert f_df.iloc[0, 0] > f_df.iloc[0, 1] > f_df.iloc[0, 2]

    # Selecting gap="20nm" returns only variation "3" (bare freq ~6.0 GHz), never "20um"
    f_nm = qa.get_frequencies(swp_variable="width", fixed_variables={"gap": "20nm"})
    assert list(f_nm.columns) == pytest.approx([1.0e-6])
    assert f_nm.iloc[0, 0] > 5500.0  # MHz

    # Mixed-unit duplicate detection: "20um" and "0.02mm" collide on sweep axis "gap"
    with pytest.raises(ValueError, match="Duplicate values for sweep variable 'gap'"):
        qa.get_frequencies(swp_variable="gap", variations=["0", "1"])

    # Auto-grouped plotting groups "20um" and "0.02mm" into the SAME curve, separate from "20nm"
    fig, axs = qa.plot_hamiltonian_results(swp_variable="width")
    assert fig is not None and axs.shape == (2, 2)
    legend_texts = [t.get_text() for t in axs[0, 1].get_legend().get_texts()]
    assert any("gap=20um" in t for t in legend_texts)
    assert any("gap=20nm" in t for t in legend_texts)
    assert not any("gap=0.02mm" in t for t in legend_texts)
    plt.close(fig)


def test_dimensionless_fixed_variables_still_match_numeric(tmp_path):
    """Dimensionless HFSS variables match both numeric scalars and numeric strings."""
    rows = [
        ("0", {"Lj": "10nH", "N": "3"}, 10e-9, 5.20, 7.00, 1.0e5, 2.0e5),
        ("1", {"Lj": "12nH", "N": "3"}, 12e-9, 4.80, 7.01, 1.1e5, 2.1e5),
        ("2", {"Lj": "10nH", "N": "5"}, 10e-9, 5.10, 7.02, 1.2e5, 2.2e5),
    ]
    pkl = _write_sweep_pickle(tmp_path / "sweep_dimless.npz", rows)
    qa = QuantumAnalysis(pkl, do_print_info=False)
    qa.analyze_all_variations(cos_trunc=6, fock_trunc=6, print_result=False)

    f_df = qa.get_frequencies(swp_variable="Lj", fixed_variables={"N": 3})
    assert list(f_df.columns) == [10.0, 12.0]


def test_plot_hamiltonian_results_multivar_subset_fixed_and_auto_group(tmp_path):
    qa = _analyzed_2d_qa(tmp_path)

    # 1. Explicit variations subset with non-default swp_variable (previously raised KeyError in Qs[variations])
    fig_sub, axs_sub = qa.plot_hamiltonian_results(
        swp_variable="Lj", variations=["0", "1"]
    )
    assert fig_sub is not None and axs_sub.shape == (2, 2)
    plt.close(fig_sub)

    # 2. Filtered 1D slice via fixed_variables
    fig_fix, axs_fix = qa.plot_hamiltonian_results(
        swp_variable="Lj", fixed_variables={"gap": "30um"}
    )
    assert fig_fix is not None and axs_fix.shape == (2, 2)
    plt.close(fig_fix)

    # 3. Unfiltered 2D sweep automatically groups by secondary variable (gap=20um, gap=30um)
    fig_grp, axs_grp = qa.plot_hamiltonian_results(swp_variable="Lj")
    assert fig_grp is not None and axs_grp.shape == (2, 2)
    legend_texts = [t.get_text() for t in axs_grp[0, 1].get_legend().get_texts()]
    assert any("gap=20um" in t for t in legend_texts)
    assert any("gap=30um" in t for t in legend_texts)
    plt.close(fig_grp)
