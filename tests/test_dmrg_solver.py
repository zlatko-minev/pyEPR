"""
Tests for the exact real FP64 MPO and Two-Site DMRG solver (`pyEPR.solvers.dmrg`).
"""
# pylint: disable=invalid-name

import numpy as np
import pytest

from pyEPR.calcs.back_box_numeric import epr_numerical_diagonalization
from pyEPR.calcs.dvr_solver import DVRHamiltonian, dvr_numerical_diagonalization
from pyEPR.solvers.dmrg import (
    build_epr_mpo,
    dmrg_numerical_diagonalization,
    harmonics_nl_potential,
    mpo_to_dense,
)


class TestExactEPRMPO:
    """Validate exact MPO construction and bond-dimension bounds vs dense DVR."""

    @pytest.mark.parametrize(
        "freqs,ljs,phi_zpf,dims,use_full_cos,cos_trunc",
        [
            ([5.2], [11e-9], [[0.28]], 9, True, 8),
            ([4.9, 6.4], [10e-9], [[0.22], [-0.04]], (8, 5), True, 8),
            (
                [4.5, 5.8, 7.2],
                [10e-9, 13e-9],
                [[0.20, 0.02], [-0.03, 0.19], [0.01, -0.02]],
                (6, 6, 5),
                True,
                8,
            ),
            (
                [4.2, 5.5, 6.8, 8.1],
                [10e-9, 12e-9],
                [[0.18, 0.01], [-0.02, 0.16], [0.03, -0.02], [-0.01, 0.02]],
                (4, 4, 4, 4),
                True,
                8,
            ),
            (
                [4.5, 5.8, 7.2],
                [10e-9, 13e-9],
                [[0.20, 0.02], [-0.03, 0.19], [0.01, -0.02]],
                (5, 5, 5),
                False,
                6,
            ),
        ],
    )
    def test_mpo_to_dense_matches_dvr_machine_precision(
        self, freqs, ljs, phi_zpf, dims, use_full_cos, cos_trunc
    ):
        dvr = DVRHamiltonian(
            np.asarray(freqs) * 1e9,
            np.asarray(ljs),
            np.asarray(phi_zpf),
            fock_trunc=dims,
            cos_trunc=cos_trunc,
            use_full_cos=use_full_cos,
        )
        H_ref = dvr.to_dense()
        mpo = build_epr_mpo(
            freqs,
            ljs,
            phi_zpf,
            fock_trunc=dims,
            use_full_cos=use_full_cos,
            cos_trunc=cos_trunc,
        )
        H_mpo = mpo_to_dense(mpo)
        np.testing.assert_allclose(H_mpo, H_ref, rtol=1e-12, atol=1e-3)

        if use_full_cos:
            m = len(freqs)
            j = len(ljs)
            max_bond = max((w.shape[3] for w in mpo[:-1]), default=1)
            if m > 1:
                assert max_bond <= 2 + min(m, j) + 2 * j
            else:
                assert max_bond == 1

    def test_mpo_harmonics_and_flux_bias_exact(self):
        freqs = [4.8, 6.3]
        ljs = [11e-9]
        phi_zpf = [[0.25], [-0.035]]
        dims = (7, 5)
        harms = [(1, 1.0), (2, -0.25), (3, 0.08)]
        phi0 = 0.35

        nl = [harmonics_nl_potential(phi_ext=phi0, harmonics=harms)]
        dvr = DVRHamiltonian(
            np.asarray(freqs) * 1e9,
            np.asarray(ljs),
            np.asarray(phi_zpf),
            fock_trunc=dims,
            use_full_cos=True,
            non_linear_potential=nl,
        )
        H_ref = dvr.to_dense()
        mpo = build_epr_mpo(
            freqs,
            ljs,
            phi_zpf,
            fock_trunc=dims,
            use_full_cos=True,
            phi_ext=[phi0],
            harmonics=[harms],
        )
        H_mpo = mpo_to_dense(mpo)
        np.testing.assert_allclose(H_mpo, H_ref, rtol=1e-12, atol=1e-3)
        assert max(w.shape[3] for w in mpo[:-1]) <= 2 + min(2, 1) + 2 * len(harms)


class TestDMRGEigensolver:
    """Validate two-site DMRG spectrum extraction, routing, and 8-mode scaling."""

    def test_dmrg_matches_dvr_2mode_and_chi_prime(self):
        freqs = np.array([4.9, 6.4])
        ljs = np.array([10e-9])
        phi_zpf = np.array([[0.22], [-0.04]])
        dims = (9, 6)

        f_ref, chi_ref, chip_ref = dvr_numerical_diagonalization(
            freqs, ljs, phi_zpf, fock_trunc=dims, use_full_cos=True, chi_prime=True
        )
        f_d, chi_d, chip_d = dmrg_numerical_diagonalization(
            freqs,
            ljs,
            phi_zpf,
            fock_trunc=dims,
            use_full_cos=True,
            chi_prime=True,
            chi_max=24,
            n_sweeps=4,
        )
        np.testing.assert_allclose(f_d, f_ref, rtol=1e-10, atol=1.0)
        np.testing.assert_allclose(chi_d, chi_ref, rtol=1e-8, atol=1e-6)
        np.testing.assert_allclose(chip_d, chip_ref, rtol=1e-7, atol=1e-5)

    def test_dmrg_matches_dvr_3mode_strong_hybridization(self):
        freqs = np.array([4.8, 5.1, 6.7])
        ljs = np.array([10e-9])
        phi_zpf = np.array([[0.24], [0.14], [-0.02]])
        dims = (7, 7, 5)

        f_ref, chi_ref = dvr_numerical_diagonalization(
            freqs, ljs, phi_zpf, fock_trunc=dims, use_full_cos=True
        )
        f_d, chi_d = dmrg_numerical_diagonalization(
            freqs, ljs, phi_zpf, fock_trunc=dims, use_full_cos=True, chi_max=16, n_sweeps=4
        )
        np.testing.assert_allclose(f_d, f_ref, rtol=1e-9, atol=10.0)
        np.testing.assert_allclose(chi_d, chi_ref, rtol=1e-7, atol=1e-5)

    def test_epr_numerical_diagonalization_routes_dmrg(self):
        freqs = np.array([5.0, 6.5])
        ljs = np.array([10e-9])
        phi_zpf = np.array([[0.18], [0.02]])

        f_dvr, chi_dvr = epr_numerical_diagonalization(
            freqs, ljs, phi_zpf, fock_trunc=7, use_full_cos=True, solver="dvr"
        )
        f_dmrg, chi_dmrg = epr_numerical_diagonalization(
            freqs,
            ljs,
            phi_zpf,
            fock_trunc=7,
            use_full_cos=True,
            solver="dmrg",
            chi_max=16,
            n_sweeps=3,
        )
        np.testing.assert_allclose(f_dmrg, f_dvr, rtol=1e-9, atol=10.0)
        np.testing.assert_allclose(chi_dmrg, chi_dvr, rtol=1e-7, atol=1e-5)

    def test_missing_cuquantum_raises_helpful_importerror(self):
        try:
            import cuquantum  # noqa: F401
            pytest.skip("cuquantum is installed in this environment")
        except ImportError:
            pass
        with pytest.raises(ImportError, match="cuQuantum|CuPy"):
            dmrg_numerical_diagonalization(
                [5.0, 6.5], [10e-9], [[0.15], [0.02]], fock_trunc=4, backend="cuquantum"
            )

    def test_8mode_circuit_scales_without_dense_vector(self):
        # 5^8 = 390,625 states — solved directly in compressed MPO/MPS form
        freqs = np.linspace(4.2, 8.4, 8)
        ljs = np.array([10e-9, 12e-9])
        pz = np.zeros((8, 2), dtype=np.float64)
        pz[0, 0] = 0.20
        pz[1, 0] = 0.02
        pz[4, 1] = 0.19
        pz[5, 1] = -0.02
        pz[3, 0] = 0.01
        pz[3, 1] = 0.01

        f_d, chi_d = dmrg_numerical_diagonalization(
            freqs, ljs, pz, fock_trunc=5, use_full_cos=True, chi_max=8, n_sweeps=2
        )
        assert f_d.shape == (8,)
        assert chi_d.shape == (8, 8)
        # Qubits mode 0 (~4.2 GHz) and mode 4 (~6.6 GHz) show positive self-anharmonicity
        assert chi_d[0, 0] > 10.0
        assert chi_d[4, 4] > 5.0
        # Cross-Kerr between mode 0 and mode 1 is strictly positive and physical
        assert chi_d[0, 1] > 0.01
        assert np.all(np.isfinite(f_d))
        assert np.all(np.isfinite(chi_d))
