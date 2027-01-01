"""
Tests for optional accelerated, differentiable, and Schrieffer-Wolff solvers
in pyEPR.solvers.

Tests run cleanly in CI without jax/cupy/pymablock (verifying lazy imports and
pure-SciPy Schrieffer-Wolff), and automatically exercise JAX and pymablock live
when those optional packages are present. GPU-only CuPy tests are marked
with ``@pytest.mark.gpu``.
"""
import builtins
import pickle

import numpy as np
import pandas as pd
import pytest

from pyEPR.calcs.back_box_numeric import epr_numerical_diagonalization
from pyEPR.calcs.basic import CalcsBasic
from pyEPR.calcs.convert import Convert
from pyEPR.calcs.dvr_solver import dvr_numerical_diagonalization
from pyEPR.calcs.transmon import CalcsTransmon
from pyEPR.core_quantum_analysis import QuantumAnalysis
from pyEPR.solvers import available_backends, solve_epr
from pyEPR.solvers.perturbation import schrieffer_wolff_epr


def _make_synthetic_qa_file(tmp_path, n_modes=2, n_juncs=1):
    """Create a minimal synthetic QuantumAnalysis pickle file."""
    modes = list(range(n_modes))
    jnames = [f"j{j}" for j in range(n_juncs)]
    pm_data = np.full((n_modes, n_juncs), 0.05)
    for m in range(min(n_modes, n_juncs)):
        pm_data[m, m] = 0.90
    pm_cap = np.zeros((n_modes, n_juncs))
    sm_data = np.ones((n_modes, n_juncs), dtype=int)
    freqs_ghz = pd.Series([5.0 + 1.5 * m for m in modes], index=modes, dtype="float64")
    om_df = pd.DataFrame({m: pd.Series({"freq_GHz": freqs_ghz[m]}) for m in modes})
    qs_bare = pd.Series([1e5] * n_modes, index=modes, dtype="float64")
    ljs = pd.Series([10e-9 * (j + 1) for j in range(n_juncs)], index=jnames, dtype="float64")
    cjs = pd.Series([0.0] * n_juncs, index=jnames, dtype="float64")
    ansys_energies = {
        m: {
            "U_J_inds": {jn: float(pm_data[m, j] * 1e-23) for j, jn in enumerate(jnames)},
            "U_J_caps": {jn: 0.0 for jn in jnames},
            "U_H": 1e-23 * (1.0 - float(pm_data[m].sum())),
            "U_E": 1e-23,
            "U_tot_ind": 1e-23,
            "U_tot_cap": 1e-23,
            "U_norm": 1e-23,
            "U_diff": 0.0,
        }
        for m in modes
    }
    results = {}
    for idx, lj_str in enumerate(["10nH", "12nH"]):
        results[str(idx)] = {
            "Pm": pd.DataFrame(pm_data, index=modes, columns=jnames),
            "Pm_cap": pd.DataFrame(pm_cap, index=modes, columns=jnames),
            "Sm": pd.DataFrame(sm_data, index=modes, columns=jnames),
            "Om": om_df,
            "sols": pd.DataFrame({"U_H": [0.1e-23] * n_modes, "U_E": [1e-23] * n_modes}, index=modes),
            "Qm_coupling": pd.DataFrame(np.full((n_modes, n_juncs), 1e5), index=modes, columns=jnames),
            "Ljs": ljs,
            "Cjs": cjs,
            "Qs": qs_bare,
            "freqs_hfss_GHz": freqs_ghz,
            "hfss_variables": pd.Series({"_Lj0": lj_str}),
            "modes": modes,
            "I_peak": pd.Series({m: pd.Series({jn: 1e-6 for jn in jnames}) for m in modes}),
            "V_peak": pd.Series({m: pd.Series({jn: 1e-4 for jn in jnames}) for m in modes}),
            "ansys_energies": ansys_energies,
            "mesh": None,
            "convergence": None,
            "convergence_f_pass": None,
        }
    data_file = tmp_path / "synthetic_batch.hdf5"
    with open(data_file, "wb") as handle:
        pickle.dump({"project_info": {}, "results": results}, handle)
    return data_file


class TestOptionalImportHygiene:
    """pyEPR must never require jax, cupy, or pymablock at import time."""

    def test_available_backends_reports_dict(self):
        info = available_backends()
        assert info["numpy"] is True
        assert set(info.keys()) == {"numpy", "jax", "cupy", "pymablock", "cuquantum"}

    @pytest.mark.parametrize(
        "blocked,solver_name,expected_msg",
        [
            ("jax", "jax", "JAX is required"),
            ("cupy", "cupy", "CuPy is required"),
            ("pymablock", "schrieffer_wolff", "pymablock is required"),
        ],
    )
    def test_missing_optional_dependency_raises_helpful_error(
        self, monkeypatch, blocked, solver_name, expected_msg
    ):
        real_import = builtins.__import__

        def fake_import(name, *args, **kwargs):
            if name == blocked or name.startswith(blocked + "."):
                raise ImportError(f"Simulated missing {blocked}")
            return real_import(name, *args, **kwargs)

        monkeypatch.setattr(builtins, "__import__", fake_import)
        freqs = np.array([5.0])
        ljs = np.array([10e-9])
        phi_zpf = np.array([[0.15]])

        kwargs = {"fock_trunc": 6}
        if solver_name == "schrieffer_wolff":
            kwargs = {"backend": "pymablock"}

        with pytest.raises(ImportError, match=expected_msg):
            solve_epr(freqs, ljs, phi_zpf, solver=solver_name, **kwargs)


class TestSchriefferWolffPerturbation:
    """Validate pure-SciPy and pymablock Schrieffer-Wolff perturbation solvers."""

    def test_order1_matches_calcs_transmon_pt_o1(self):
        from pyEPR.calcs.constants import Planck as h, fluxQ
        from pyEPR.solvers.perturbation import (
            _generate_excitation_states,
            _nonlinear_sparse_block,
        )

        # 1) Exact diagonal check: H1 diagonal elements match PT_O1 to machine precision
        freqs = np.array([5.0, 6.5])
        ljs = np.array([10e-9])
        Pmj = np.array([[0.90], [0.05]])
        SJ = np.array([[1.0], [1.0]])
        Om = np.diag(freqs)
        Ej_GHz = np.diag([Convert.Ej_from_Lj(float(lj), "H", "GHz") for lj in ljs])
        phi_zpf = CalcsBasic.epr_to_zpf(Pmj, SJ, Om, Ej_GHz)
        f_o1, chi_o1 = CalcsTransmon.dispersiveH_params_PT_O1(Pmj, Om, Ej_GHz)

        fjs_ghz = ((fluxQ ** 2 / ljs) / h) * 1e-9
        states_ext = _generate_excitation_states(2, 4)
        states_sub = [s for s in states_ext if sum(s) <= 2]
        ext_map = {s: idx for idx, s in enumerate(states_ext)}
        H1 = _nonlinear_sparse_block(
            states_sub, states_ext, ext_map, fjs_ghz, phi_zpf, cos_trunc=2
        ).toarray()
        h_diag = np.array([np.dot(freqs, s) for s in states_sub]) + np.diag(H1)
        h_diag -= h_diag[0]
        smap = {s: idx for idx, s in enumerate(states_sub)}
        f_diag = np.array([h_diag[smap[(1, 0)]], h_diag[smap[(0, 1)]]])
        chi_diag = np.zeros((2, 2))
        for i in range(2):
            for j in range(2):
                occ = [0, 0]
                occ[i] += 1
                occ[j] += 1
                chi_diag[i, j] = -(h_diag[smap[tuple(occ)]] - f_diag[i] - f_diag[j]) * 1e3
        np.testing.assert_allclose(f_diag, f_o1, rtol=1e-12)
        np.testing.assert_allclose(chi_diag, chi_o1, rtol=1e-12)

        # 2) Full Block-A order=1 convergence in the dispersive regime
        freqs_d = np.array([4.0, 8.3])
        ljs_d = np.array([15e-9])
        Pmj_d = np.array([[0.30], [0.01]])
        Om_d = np.diag(freqs_d)
        Ej_d = np.diag([Convert.Ej_from_Lj(float(lj), "H", "GHz") for lj in ljs_d])
        phi_d = CalcsBasic.epr_to_zpf(Pmj_d, SJ, Om_d, Ej_d)
        f_o1_d, chi_o1_d = CalcsTransmon.dispersiveH_params_PT_O1(Pmj_d, Om_d, Ej_d)
        f_sw1, chi_sw1 = schrieffer_wolff_epr(
            freqs_d, ljs_d, phi_d, order=1, cos_trunc=2, backend="scipy"
        )
        np.testing.assert_allclose(f_sw1 * 1e-9, f_o1_d, rtol=1e-4)
        np.testing.assert_allclose(chi_sw1, chi_o1_d, rtol=2e-2, atol=0.05)

    def test_order2_improves_over_order1_vs_exact_nd(self):
        freqs = np.array([4.9, 6.4, 7.3])
        ljs = np.array([11e-9])
        phi_zpf = np.array([[0.22], [0.03], [0.015]])

        f_nd, chi_nd = dvr_numerical_diagonalization(
            freqs, ljs, phi_zpf, fock_trunc=(8, 5, 5), use_full_cos=True
        )
        f_sw1, chi_sw1 = schrieffer_wolff_epr(
            freqs, ljs, phi_zpf, order=1, cos_trunc=3, backend="scipy"
        )
        f_sw2, chi_sw2 = schrieffer_wolff_epr(
            freqs, ljs, phi_zpf, order=2, cos_trunc=3, backend="scipy"
        )

        err_chi_1 = np.max(np.abs(chi_sw1 - chi_nd))
        err_chi_2 = np.max(np.abs(chi_sw2 - chi_nd))
        assert err_chi_2 < 0.25 * err_chi_1
        assert np.max(np.abs(f_sw2 - f_nd)) < np.max(np.abs(f_sw1 - f_nd))

    def test_12mode_many_mode_scaling_scipy(self):
        rng = np.random.default_rng(7)
        n_modes, n_juncs = 12, 3
        freqs = np.linspace(4.2, 8.6, n_modes)
        ljs = np.array([10e-9, 12e-9, 14e-9])
        phi_zpf = rng.uniform(0.005, 0.03, size=(n_modes, n_juncs))
        phi_zpf[0, 0] = 0.16
        phi_zpf[4, 1] = 0.15
        phi_zpf[8, 2] = 0.14

        f_sw, chi_sw = epr_numerical_diagonalization(
            freqs, ljs, phi_zpf, cos_trunc=2, solver="schrieffer_wolff"
        )
        assert f_sw.shape == (n_modes,)
        assert chi_sw.shape == (n_modes, n_modes)
        np.testing.assert_allclose(chi_sw, chi_sw.T, atol=1e-10)
        assert np.all(chi_sw.diagonal()[[0, 4, 8]] > 1.5)
        assert chi_sw[0, 0] > chi_sw[4, 4] > chi_sw[8, 8] > chi_sw[1, 1]

    def test_pymablock_matches_scipy_order2_and_supports_order3(self):
        pytest.importorskip("pymablock", reason="pymablock optional extra not installed")
        freqs = np.array([4.9, 6.4])
        ljs = np.array([11e-9])
        phi_zpf = np.array([[0.22], [0.03]])

        f_nd, chi_nd = dvr_numerical_diagonalization(
            freqs, ljs, phi_zpf, fock_trunc=(10, 6), use_full_cos=True
        )
        f_sp, chi_sp = schrieffer_wolff_epr(
            freqs, ljs, phi_zpf, order=2, cos_trunc=3, backend="scipy"
        )
        f_pm2, chi_pm2 = schrieffer_wolff_epr(
            freqs, ljs, phi_zpf, order=2, cos_trunc=3, backend="pymablock"
        )
        f_pm3, chi_pm3 = schrieffer_wolff_epr(
            freqs, ljs, phi_zpf, order=3, cos_trunc=3, backend="pymablock"
        )
        np.testing.assert_allclose(f_pm2, f_sp, rtol=1e-8)
        np.testing.assert_allclose(chi_pm2, chi_sp, rtol=1e-6, atol=1e-6)
        assert np.max(np.abs(chi_pm3 - chi_nd)) < np.max(np.abs(chi_pm2 - chi_nd))


class TestJaxFP64AndDifferentiableEPR:
    """Validate JAX FP64 Hermite-DVR, batching, Hellmann-Feynman gradients, and optimization."""

    def test_jax_dvr_parity_dense_and_matrix_free(self):
        pytest.importorskip("jax", reason="jax optional extra not installed")
        # 1. Fluxonium exact cosine
        f_ref, chi_ref = dvr_numerical_diagonalization(
            [0.5], [450e-9], [[2.0]], fock_trunc=20, use_full_cos=True
        )
        f_jax, chi_jax = epr_numerical_diagonalization(
            [0.5], [450e-9], [[2.0]], fock_trunc=20, use_full_cos=True, solver="jax"
        )
        np.testing.assert_allclose(f_jax, f_ref, rtol=1e-11)
        np.testing.assert_allclose(chi_jax, chi_ref, rtol=1e-9, atol=1e-8)

        # 2. 3-mode forced matrix-free Davidson (D=729)
        freqs = np.array([4.8, 5.5, 7.0])
        ljs = np.array([10e-9, 13e-9])
        phi_zpf = np.array([[0.19, 0.02], [0.02, 0.17], [0.015, 0.02]])
        f_ref3, chi_ref3 = dvr_numerical_diagonalization(
            freqs, ljs, phi_zpf, fock_trunc=9, use_full_cos=True, dense_threshold=0
        )
        f_jax3, chi_jax3 = solve_epr(
            freqs, ljs, phi_zpf, solver="jax", fock_trunc=9, use_full_cos=True, dense_threshold=0
        )
        np.testing.assert_allclose(f_jax3, f_ref3, rtol=1e-10)
        np.testing.assert_allclose(chi_jax3, chi_ref3, rtol=1e-6, atol=1e-6)

    def test_jax_batch_and_quantum_analysis_batch(self, tmp_path):
        pytest.importorskip("jax", reason="jax optional extra not installed")
        from pyEPR.solvers.jax_solver import batch_epr_diagonalization

        freqs_b = np.array([[4.8, 6.5], [5.0, 6.5], [5.2, 6.5], [5.4, 6.5]])
        ljs_b = np.array([[10e-9], [11e-9], [12e-9], [13e-9]])
        phi_b = np.array(
            [
                [[0.16], [0.015]],
                [[0.17], [0.016]],
                [[0.18], [0.017]],
                [[0.19], [0.018]],
            ]
        )
        f_b, chi_b = batch_epr_diagonalization(
            freqs_b, ljs_b, phi_b, fock_trunc=(8, 4), use_full_cos=True
        )
        for idx in range(len(freqs_b)):
            f_seq, chi_seq = dvr_numerical_diagonalization(
                freqs_b[idx], ljs_b[idx], phi_b[idx], fock_trunc=(8, 4), use_full_cos=True
            )
            np.testing.assert_allclose(f_b[idx], f_seq, rtol=1e-10)
            np.testing.assert_allclose(chi_b[idx], chi_seq, rtol=1e-6, atol=1e-7)

        # QuantumAnalysis analyze_all_variations(..., batch=True)
        data_file = _make_synthetic_qa_file(tmp_path, n_modes=2, n_juncs=1)
        epra_seq = QuantumAnalysis(str(data_file), do_print_info=False)
        res_seq = epra_seq.analyze_all_variations(
            fock_trunc=8, use_full_cos=True, print_result=False, batch=False
        )
        epra_bat = QuantumAnalysis(str(data_file), do_print_info=False)
        res_bat = epra_bat.analyze_all_variations(
            fock_trunc=8, use_full_cos=True, print_result=False, batch=True, solver="jax"
        )
        for v in res_seq:
            np.testing.assert_allclose(
                res_bat[v]["f_ND"].values, np.real(res_seq[v]["f_ND"].values), rtol=1e-9
            )
            np.testing.assert_allclose(
                res_bat[v]["chi_ND"].values, np.real(res_seq[v]["chi_ND"].values), rtol=1e-6, atol=1e-6
            )

    @pytest.mark.parametrize("dense_threshold", [512, 0])
    def test_hellmann_feynman_gradients_match_finite_differences(self, dense_threshold):
        jax = pytest.importorskip("jax", reason="jax optional extra not installed")
        jnp = jax.numpy
        from pyEPR.solvers.jax_solver import epr_value_and_grad

        freqs = np.array([4.9, 6.4])
        ljs = np.array([10e-9])
        phi_zpf = np.array([[0.18], [0.025]])

        def objective(f_hz, chi_mhz):
            return (f_hz[0] * 1e-9) ** 2 + 0.01 * (chi_mhz[0, 0] + 5.0 * chi_mhz[0, 1])

        val, grads, _ = epr_value_and_grad(
            freqs,
            ljs,
            phi_zpf,
            loss_fn=objective,
            fock_trunc=(8, 4),
            use_full_cos=True,
            dense_threshold=dense_threshold,
        )

        def eval_scalar(fg, lj, pz):
            f_hz, chi_mhz = dvr_numerical_diagonalization(
                fg, lj, pz, fock_trunc=(8, 4), use_full_cos=True
            )
            return float((f_hz[0] * 1e-9) ** 2 + 0.01 * (chi_mhz[0, 0] + 5.0 * chi_mhz[0, 1]))

        assert np.isfinite(val)
        # Finite differences for freqs, Ljs, phi_zpf
        for idx, step in [(0, 1e-5), (1, 1e-5)]:
            fp, fm = freqs.copy(), freqs.copy()
            fp[idx] += step
            fm[idx] -= step
            fd = (eval_scalar(fp, ljs, phi_zpf) - eval_scalar(fm, ljs, phi_zpf)) / (2 * step)
            np.testing.assert_allclose(grads["freqs"][idx], fd, rtol=1e-4, atol=1e-4)

        step_lj = 1e-14
        fd_lj = (
            eval_scalar(freqs, ljs + step_lj, phi_zpf)
            - eval_scalar(freqs, ljs - step_lj, phi_zpf)
        ) / (2 * step_lj)
        np.testing.assert_allclose(grads["Ljs"][0], fd_lj, rtol=1e-4)

        for idx, step in [(0, 1e-5), (1, 1e-5)]:
            pp, pm = phi_zpf.copy(), phi_zpf.copy()
            pp[idx, 0] += step
            pm[idx, 0] -= step
            fd = (eval_scalar(freqs, ljs, pp) - eval_scalar(freqs, ljs, pm)) / (2 * step)
            np.testing.assert_allclose(grads["phi_zpf"][idx, 0], fd, rtol=1e-4, atol=1e-4)

    def test_optimize_epr_parameters_hits_target_frequency_and_chi(self):
        pytest.importorskip("jax", reason="jax optional extra not installed")
        from pyEPR.solvers.jax_solver import optimize_epr_parameters

        target_f0_ghz = 5.05
        target_alpha_mhz = 150.0

        def loss(f_hz, chi_mhz):
            return (f_hz[0] * 1e-9 - target_f0_ghz) ** 2 + (
                (chi_mhz[0, 0] - target_alpha_mhz) * 0.01
            ) ** 2

        opt = optimize_epr_parameters(
            freqs_init=[4.9, 6.5],
            Ljs_init=[11e-9],
            phi_zpf_init=[[0.35], [0.02]],
            loss_fn=loss,
            optimize_params=("freqs", "Ljs"),
            bounds={
                "freqs": (np.array([4.0, 6.0]), np.array([6.0, 7.0])),
                "Ljs": (np.array([5e-9]), np.array([25e-9])),
            },
            fock_trunc=(8, 4),
            use_full_cos=True,
            maxiter=35,
        )
        assert opt["loss"] < 1e-6
        assert opt["f_ND"][0] * 1e-9 == pytest.approx(target_f0_ghz, abs=1e-3)
        assert opt["chi_ND"][0, 0] == pytest.approx(target_alpha_mhz, abs=0.5)


@pytest.mark.gpu
def test_cupy_gpu_dvr_parity():
    """Live GPU CuPy parity check against CPU DVR (runs on CUDA/ROCm machines)."""
    cp = pytest.importorskip("cupy", reason="cupy not installed")
    if cp.cuda.runtime.getDeviceCount() < 1:
        pytest.skip("No GPU device available")
    freqs = np.array([4.9, 6.4, 7.2])
    ljs = np.array([10e-9, 13e-9])
    phi_zpf = np.array([[0.19, 0.02], [0.02, 0.17], [0.015, 0.02]])
    f_ref, chi_ref = dvr_numerical_diagonalization(
        freqs, ljs, phi_zpf, fock_trunc=8, use_full_cos=True
    )
    f_cp, chi_cp = solve_epr(
        freqs, ljs, phi_zpf, solver="cupy", fock_trunc=8, use_full_cos=True, dense_threshold=0
    )
    np.testing.assert_allclose(f_cp, f_ref, rtol=1e-10)
    np.testing.assert_allclose(chi_cp, chi_ref, rtol=1e-6, atol=1e-6)
