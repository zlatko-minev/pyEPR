"""
Regression tests for ``QuantumAnalysis.from_arrays``, ``renorm_pj=False``,
and Windows COM import guards.

``QuantumAnalysis.from_arrays`` lets non-Ansys electromagnetic backends (e.g.
AWS Palace, ``scikit-fem``, ElmerFEM, or analytical lumped models in Quantum
Metal) hand bare frequencies, junction inductances, signed participations, and
optional total energies directly to ``pyEPR.QuantumAnalysis`` without any Ansys
session or on-disk archive.
"""
# pylint: disable=invalid-name

import logging
from pathlib import Path
import pickle

import numpy as np
import pandas as pd
import pytest

import pyEPR as epr
from pyEPR.calcs.back_box_numeric import epr_numerical_diagonalization
from pyEPR.calcs.basic import CalcsBasic
from pyEPR.calcs.constants import Planck as h
from pyEPR.calcs.constants import e_el as e_charge
from pyEPR.calcs.constants import fluxQ
from pyEPR.toolbox.pythonic import Dict


class _AttrDictShim(Dict):
    """Compat shim to unpickle legacy attrdict-backed fixtures on Python 3.10+."""

    def __setstate__(self, state):
        if isinstance(state, tuple) and state and isinstance(state[0], dict):
            self.update(state[0])
            return
        if isinstance(state, dict):
            if "_mapping" in state and isinstance(state["_mapping"], dict):
                self.update(state["_mapping"])
            else:
                self.update(state)


class _LegacyFixtureUnpickler(pickle.Unpickler):
    """Unpickler mapping legacy attrdict and pandas<2.0 NumericIndex classes."""

    def find_class(self, module, name):
        if module.startswith("attrdict"):
            return _AttrDictShim
        if module == "pandas.core.indexes.numeric":
            return pd.Index
        return super().find_class(module, name)


def _load_legacy_hfss_data_npz():
    """Load ``tests/data.npz`` and backfill the ``modes`` key omitted by older pyEPR."""
    data_path = Path(__file__).resolve().parent / "data.npz"
    with open(data_path, "rb") as handle:
        raw = _LegacyFixtureUnpickler(handle).load()
    for var_res in raw["results"].values():
        if "modes" not in var_res:
            var_res["modes"] = list(range(len(var_res["freqs_hfss_GHz"])))
    return raw


def test_from_arrays_analytic_single_transmon_in_memory():
    """Single-junction transmon via from_arrays creates no stray files and matches O1/ND physics."""
    f0_ghz = 5.0
    Lj_h = 12.0e-9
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
        renorm_pj=False,
        do_print_info=False,
    )
    assert qa.data_filename is None
    assert qa.results._in_memory is True
    assert qa.n_modes == 1
    assert list(qa.PM["0"].columns) == ["jj_q"]

    res = qa.analyze_all_variations(cos_trunc=8, fock_trunc=11, print_result=False)["0"]
    assert res["chi_O1"].iloc[0, 0] == pytest.approx(expected_alpha_mhz, rel=1e-12)
    assert res["chi_ND"].iloc[0, 0] > expected_alpha_mhz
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

    Om = np.diagflat(freqs)
    EJ = np.diagflat((fluxQ**2 / Ljs / h) * 1e-9)
    phi_zpf = CalcsBasic.epr_to_zpf(np.abs(p_signed), qa.SM["0"].to_numpy(), Om, EJ)
    f_direct, chi_direct = epr_numerical_diagonalization(
        freqs, Ljs, phi_zpf, cos_trunc=6, fock_trunc=7
    )

    np.testing.assert_allclose(res["ZPF"], phi_zpf, rtol=1e-12)
    np.testing.assert_allclose(res["f_ND"].values, f_direct * 1e-6, rtol=1e-11)
    np.testing.assert_allclose(res["chi_ND"].to_numpy(), chi_direct, rtol=1e-11)


def test_from_arrays_roundtrip_hfss_data_npz_and_renorm_energies(tmp_path, caplog):
    """Round-trip tests/data.npz: with energies matches original; without logs and matches renorm_pj=False."""
    raw = _load_legacy_hfss_data_npz()
    v0 = raw["results"]["0"]

    # Persist patched archive (with 'modes' field) and run standard QuantumAnalysis
    patched = tmp_path / "data_with_modes.npz"
    with open(patched, "wb") as handle:
        pickle.dump(raw, handle)

    qa_orig = epr.QuantumAnalysis(str(patched), do_print_info=False)
    res_orig = qa_orig.analyze_variation("0", cos_trunc=6, fock_trunc=6, print_result=False)

    # Extract plain arrays from the HFSS fixture
    freqs_GHz = v0["freqs_hfss_GHz"].to_numpy(dtype=float)
    Ljs_H = v0["Ljs"].to_numpy(dtype=float)
    Cjs_F = v0["Cjs"].to_numpy(dtype=float)
    jnames = list(v0["Pm"].columns)
    p_signed = v0["Pm"].to_numpy(dtype=float) * v0["Sm"].to_numpy(dtype=float)
    p_cap = v0["Pm_cap"].to_numpy(dtype=float)
    Qs = v0["Qs"].to_numpy(dtype=float)
    orig_energies = v0["ansys_energies"]

    # 1. With solver-neutral `energies` -> exact match to original HFSS data file (~161.7 MHz)
    with caplog.at_level(logging.INFO, logger="pyEPR"):
        qa_with_e = epr.QuantumAnalysis.from_arrays(
            freqs_GHz,
            Ljs_H,
            p_signed,
            Qs=Qs,
            Cjs_F=Cjs_F,
            p_cap=p_cap,
            junction_names=jnames,
            energies=orig_energies,
            do_print_info=False,
        )
    assert not any("no `energies` provided" in rec.message for rec in caplog.records)
    res_with_e = qa_with_e.analyze_variation("0", cos_trunc=6, fock_trunc=6, print_result=False)

    assert np.real(res_orig["chi_ND"].iloc[0, 0]) == pytest.approx(161.7, abs=0.2)
    np.testing.assert_allclose(res_with_e["f_ND"].values, res_orig["f_ND"].values, rtol=1e-12)
    np.testing.assert_allclose(res_with_e["chi_ND"].to_numpy(), res_orig["chi_ND"].to_numpy(), rtol=1e-12)
    np.testing.assert_allclose(res_with_e["chi_O1"].to_numpy(), res_orig["chi_O1"].to_numpy(), rtol=1e-12)

    # Backwards-compatible `ansys_energies` alias gives the identical result
    qa_alias = epr.QuantumAnalysis.from_arrays(
        freqs_GHz,
        Ljs_H,
        p_signed,
        Qs=Qs,
        Cjs_F=Cjs_F,
        p_cap=p_cap,
        junction_names=jnames,
        ansys_energies=orig_energies,
        do_print_info=False,
    )
    res_alias = qa_alias.analyze_variation("0", cos_trunc=6, fock_trunc=6, print_result=False)
    np.testing.assert_allclose(res_alias["chi_ND"].to_numpy(), res_orig["chi_ND"].to_numpy(), rtol=1e-12)

    # 2. Without `energies` -> logs informational message and skips renorm (~154.1 MHz)
    caplog.clear()
    with caplog.at_level(logging.INFO, logger="pyEPR"):
        qa_no_e = epr.QuantumAnalysis.from_arrays(
            freqs_GHz,
            Ljs_H,
            p_signed,
            Qs=Qs,
            Cjs_F=Cjs_F,
            p_cap=p_cap,
            junction_names=jnames,
            do_print_info=False,
        )
    assert any("no `energies` provided" in rec.message for rec in caplog.records)
    res_no_e = qa_no_e.analyze_variation("0", cos_trunc=6, fock_trunc=6, print_result=False)
    assert np.real(res_no_e["chi_ND"].iloc[0, 0]) == pytest.approx(154.1, abs=0.2)
    assert abs(np.real(res_no_e["chi_ND"].iloc[0, 0]) - np.real(res_orig["chi_ND"].iloc[0, 0])) > 5.0

    # 3. Passing U_H / U_E via `sols` alone does NOT trigger renorm_pj rescaling
    sols_only = {
        m: {"U_H": float(orig_energies[m]["U_H"]), "U_E": float(orig_energies[m]["U_E"])}
        for m in orig_energies
    }
    qa_sols_only = epr.QuantumAnalysis.from_arrays(
        freqs_GHz,
        Ljs_H,
        p_signed,
        Qs=Qs,
        Cjs_F=Cjs_F,
        p_cap=p_cap,
        junction_names=jnames,
        sols=sols_only,
        do_print_info=False,
    )
    res_sols_only = qa_sols_only.analyze_variation("0", cos_trunc=6, fock_trunc=6, print_result=False)
    np.testing.assert_allclose(res_sols_only["chi_ND"].to_numpy(), res_no_e["chi_ND"].to_numpy(), rtol=1e-12)

    # 4. Explicit `renorm_pj=False` works on both standard QuantumAnalysis and from_arrays
    qa_orig_noren = epr.QuantumAnalysis(str(patched), do_print_info=False)
    qa_orig_noren._renorm_pj = False
    res_orig_noren = qa_orig_noren.analyze_variation("0", cos_trunc=6, fock_trunc=6, print_result=False)
    np.testing.assert_allclose(res_orig_noren["chi_ND"].to_numpy(), res_no_e["chi_ND"].to_numpy(), rtol=1e-12)
    np.testing.assert_allclose(res_orig_noren["_Pm_norm"].to_numpy(), [1.0, 1.0])
    np.testing.assert_allclose(res_orig_noren["_Pm_cap_norm"].to_numpy(), [1.0, 1.0])

    # Mode subset with renorm_pj=False also succeeds without TypeError
    res_subset = qa_orig_noren.analyze_variation("0", modes=[0], cos_trunc=6, fock_trunc=6, print_result=False)
    assert list(res_subset["_Pm_norm"].index) == [0]
    assert float(res_subset["_Pm_norm"].iloc[0]) == 1.0

    # from_arrays with renorm_pj=False does not log the missing-energies notice
    caplog.clear()
    with caplog.at_level(logging.INFO, logger="pyEPR"):
        qa_arr_noren = epr.QuantumAnalysis.from_arrays(
            freqs_GHz,
            Ljs_H,
            p_signed,
            Qs=Qs,
            Cjs_F=Cjs_F,
            p_cap=p_cap,
            junction_names=jnames,
            energies=orig_energies,
            renorm_pj=False,
            do_print_info=False,
        )
    assert not any("no `energies` provided" in rec.message for rec in caplog.records)
    res_arr_noren = qa_arr_noren.analyze_variation("0", cos_trunc=6, fock_trunc=6, print_result=False)
    np.testing.assert_allclose(res_arr_noren["chi_ND"].to_numpy(), res_no_e["chi_ND"].to_numpy(), rtol=1e-12)


def test_from_arrays_saves_and_reloads_when_data_filename_given(tmp_path):
    """Passing data_filename persists an archive readable by standard QuantumAnalysis."""
    archive = tmp_path / "saved_arrays.npz"
    qa_arr = epr.QuantumAnalysis.from_arrays(
        [4.5, 6.2],
        [11.0e-9],
        [[0.92], [0.015]],
        Qs=[1.0e5, 2.0e5],
        Cjs_F=[2.0e-15],
        junction_names=["jj0"],
        data_filename=archive,
        do_print_info=False,
    )
    assert archive.is_file()
    res_arr = qa_arr.analyze_variation("0", cos_trunc=8, fock_trunc=9, print_result=False)

    qa_reloaded = epr.QuantumAnalysis(str(archive), do_print_info=False)
    res_rel = qa_reloaded.analyze_variation("0", cos_trunc=8, fock_trunc=9, print_result=False)
    np.testing.assert_allclose(res_arr["f_ND"].values, res_rel["f_ND"].values, rtol=1e-12)
    np.testing.assert_allclose(res_arr["chi_ND"].to_numpy(), res_rel["chi_ND"].to_numpy(), rtol=1e-12)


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
    """Invalid shapes, empty arrays, conflicting energy aliases, and non-positive values raise ValueError."""
    with pytest.raises(ValueError, match="Provide either"):
        epr.QuantumAnalysis.from_arrays()
    with pytest.raises(ValueError, match="freqs_GHz"):
        epr.QuantumAnalysis.from_arrays([-5.0], [10e-9], [[1.0]])
    with pytest.raises(ValueError, match="Ljs_H"):
        epr.QuantumAnalysis.from_arrays([5.0], [0.0], [[1.0]])
    with pytest.raises(ValueError, match="p_signed must have finite shape"):
        epr.QuantumAnalysis.from_arrays([5.0, 6.0], [10e-9], [[1.0]])
    with pytest.raises(ValueError, match="not both"):
        epr.QuantumAnalysis.from_arrays(
            [5.0],
            [10e-9],
            [[0.9]],
            energies={0: {"U_H": 0.1, "U_E": 1.0, "U_tot_cap": 1.0, "U_tot_ind": 1.0, "U_norm": 1.0}},
            ansys_energies={0: {"U_H": 0.1, "U_E": 1.0, "U_tot_cap": 1.0, "U_tot_ind": 1.0, "U_norm": 1.0}},
        )


def test_ansys_release_without_com(monkeypatch):
    """COMWrapper.release and ansys.release must not raise NameError without pywin32."""
    from pyEPR import ansys

    monkeypatch.setattr(ansys, "CDispatch", None)
    monkeypatch.setattr(ansys, "pythoncom", None)
    wrapper = ansys.COMWrapper()
    wrapper.dummy = "value"
    wrapper.release()
    ansys.release()
