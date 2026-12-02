"""
Tests for the Simultaneous Hermite-DVR and Matrix-Free Block-Davidson solver
in pyEPR.calcs.dvr_solver.

Verifies algebraic parity against QuTiP's black_box_hamiltonian, matrix-free
Block-Davidson convergence, heterogeneous per-mode Fock truncations, spectral
window tracking for fluxonium+resonator systems, and Hungarian state labeling.
All tests run offline without Ansys HFSS.
"""
import logging

import numpy as np
import pytest

from pyEPR.calcs.back_box_numeric import (
    black_box_hamiltonian,
    cos_full_correction,
    epr_numerical_diagonalization,
    make_nonlinear_potential,
)
from pyEPR.calcs.constants import fluxQ
from pyEPR.calcs.dvr_solver import (
    DVRHamiltonian,
    block_davidson,
    dvr_numerical_diagonalization,
    identify_dressed_states,
)

qutip = pytest.importorskip("qutip", reason="qutip required for DVR-vs-QuTiP parity checks")


class TestDVRMatrixParity:
    """DVRHamiltonian.to_dense() must match QuTiP black_box_hamiltonian to machine precision."""

    def test_1mode_transmon_taylor_parity(self):
        freqs = np.array([5.0])
        ljs = np.array([10e-9])
        phi_zpf = np.array([[0.18]])
        op = DVRHamiltonian(freqs * 1e9, ljs, phi_zpf, fock_trunc=12, cos_trunc=8)
        H_qt = black_box_hamiltonian(
            freqs * 1e9, ljs, phi_zpf * fluxQ, cos_trunc=8, fock_trunc=12
        )
        np.testing.assert_allclose(op.to_dense(), H_qt.full().real, atol=1e-3, rtol=1e-12)

    def test_1mode_fluxonium_full_cos_parity(self):
        freqs = np.array([0.5])
        ljs = np.array([450e-9])
        phi_zpf = np.array([[2.0]])
        op = DVRHamiltonian(
            freqs * 1e9, ljs, phi_zpf, fock_trunc=22, use_full_cos=True
        )
        H_qt = black_box_hamiltonian(
            freqs * 1e9,
            ljs,
            phi_zpf * fluxQ,
            fock_trunc=22,
            non_linear_potential=cos_full_correction,
        )
        np.testing.assert_allclose(op.to_dense(), H_qt.full().real, atol=1.0, rtol=1e-11)

    def test_3mode_2junction_mixed_signs_parity(self):
        freqs = np.array([4.8, 5.4, 7.1])
        ljs = np.array([11e-9, 14e-9])
        phi_zpf = np.array(
            [
                [0.21, -0.04],
                [-0.03, 0.19],
                [0.02, 0.03],
            ]
        )
        op = DVRHamiltonian(
            freqs * 1e9, ljs, phi_zpf, fock_trunc=(6, 5, 4), use_full_cos=True
        )
        H_qt = black_box_hamiltonian(
            freqs * 1e9,
            ljs,
            phi_zpf * fluxQ,
            fock_trunc=(6, 5, 4),
            non_linear_potential=cos_full_correction,
        )
        np.testing.assert_allclose(op.to_dense(), H_qt.full().real, atol=1.0, rtol=1e-11)
        np.testing.assert_allclose(
            op.exact_diagonal(), np.diag(op.to_dense()), rtol=1e-12, atol=1.0
        )

    def test_custom_asymmetric_squid_potential_parity(self):
        phi_ext, d = 0.4, 0.12

        def V_squid(phi):
            return np.cos(phi) * np.cos(phi_ext) + d * np.sin(phi) * np.sin(phi_ext)

        phi_min = float(np.arctan(-d * np.tan(phi_ext)))
        nl = make_nonlinear_potential(V_squid, phi_min=phi_min)

        freqs = np.array([4.3, 6.8])
        ljs = np.array([13e-9])
        phi_zpf = np.array([[0.24], [0.02]])

        f_dvr, chi_dvr = epr_numerical_diagonalization(
            freqs, ljs, phi_zpf, fock_trunc=(12, 5), non_linear_potential=nl, solver="dvr"
        )
        f_qt, chi_qt = epr_numerical_diagonalization(
            freqs, ljs, phi_zpf, fock_trunc=(12, 5), non_linear_potential=nl, solver="qutip"
        )
        np.testing.assert_allclose(f_dvr, np.real(f_qt), rtol=1e-11)
        np.testing.assert_allclose(chi_dvr, np.real(chi_qt), rtol=1e-6, atol=1e-8)

    def test_per_junction_heterogeneous_potentials(self):
        phi_ext = 0.35
        nl_biased = make_nonlinear_potential(
            lambda phi: np.cos(phi - phi_ext), phi_min=phi_ext
        )
        freqs = np.array([4.7, 5.2])
        ljs = np.array([10e-9, 12e-9])
        phi_zpf = np.array([[0.20, 0.02], [0.03, 0.18]])
        potentials = [nl_biased, cos_full_correction]

        f_dvr, chi_dvr = epr_numerical_diagonalization(
            freqs, ljs, phi_zpf, fock_trunc=8, non_linear_potential=potentials, solver="dvr"
        )
        f_qt, chi_qt = epr_numerical_diagonalization(
            freqs, ljs, phi_zpf, fock_trunc=8, non_linear_potential=potentials, solver="qutip"
        )
        np.testing.assert_allclose(f_dvr, np.real(f_qt), rtol=1e-11)
        np.testing.assert_allclose(chi_dvr, np.real(chi_qt), rtol=1e-6, atol=1e-8)


class TestMatrixFreeBlockDavidson:
    """Verify matrix-free Block-Davidson against dense eigh and across large spaces."""

    def test_davidson_matches_dense_3mode_729(self):
        freqs = np.array([4.9, 5.6, 7.0])
        ljs = np.array([11e-9, 15e-9])
        phi_zpf = np.array([[0.19, 0.02], [0.02, 0.17], [0.015, 0.02]])

        op = DVRHamiltonian(
            freqs * 1e9, ljs, phi_zpf, fock_trunc=9, use_full_cos=True
        )
        evals_dense, _ = np.linalg.eigh(op.to_dense())
        evals_dav, evecs_dav = block_davidson(op, k=20, tol=1e-12)

        np.testing.assert_allclose(evals_dav, evals_dense[:20], rtol=1e-11)
        # Orthonormality check
        np.testing.assert_allclose(
            evecs_dav.T @ evecs_dav, np.eye(20), atol=1e-11
        )

    def test_forced_matrix_free_4mode_2401_matches_dense(self):
        freqs = np.array([4.5, 5.1, 6.3, 7.2])
        ljs = np.array([12e-9, 14e-9])
        phi_zpf = np.array(
            [
                [0.18, 0.01],
                [0.01, 0.16],
                [0.02, 0.015],
                [0.01, 0.02],
            ]
        )
        f_mf, chi_mf = dvr_numerical_diagonalization(
            freqs, ljs, phi_zpf, fock_trunc=7, use_full_cos=True, dense_threshold=0
        )
        f_dense, chi_dense = dvr_numerical_diagonalization(
            freqs, ljs, phi_zpf, fock_trunc=7, use_full_cos=True, dense_threshold=5000
        )
        np.testing.assert_allclose(f_mf, f_dense, rtol=1e-10)
        np.testing.assert_allclose(chi_mf, chi_dense, rtol=1e-7, atol=1e-6)

    def test_fluxonium_plus_high_resonator_spectral_window(self):
        """High-frequency resonator |0,1> sits above many low-energy fluxonium levels."""
        freqs = np.array([0.45, 7.8])
        ljs = np.array([450e-9])
        phi_zpf = np.array([[1.8], [0.025]])

        f_mf, chi_mf = dvr_numerical_diagonalization(
            freqs,
            ljs,
            phi_zpf,
            fock_trunc=(22, 5),
            use_full_cos=True,
            dense_threshold=0,
        )
        f_qt, chi_qt = epr_numerical_diagonalization(
            freqs,
            ljs,
            phi_zpf,
            fock_trunc=(22, 5),
            use_full_cos=True,
            solver="qutip",
        )
        np.testing.assert_allclose(f_mf, np.real(f_qt), rtol=1e-10)
        np.testing.assert_allclose(chi_mf, np.real(chi_qt), rtol=1e-7)

    def test_5mode_heterogeneous_matrix_free(self):
        """5 modes with heterogeneous Fock truncation (D=3840) runs quickly matrix-free."""
        freqs = np.array([4.6, 5.1, 6.2, 6.9, 7.5])
        ljs = np.array([11e-9, 13e-9])
        phi_zpf = np.array(
            [
                [0.18, 0.01],
                [0.01, 0.17],
                [0.02, 0.01],
                [0.01, 0.02],
                [0.008, 0.008],
            ]
        )
        f_nd, chi_nd, diag = dvr_numerical_diagonalization(
            freqs,
            ljs,
            phi_zpf,
            fock_trunc=(8, 6, 5, 4, 4),
            use_full_cos=True,
            dense_threshold=0,
            return_diagnostics=True,
        )
        assert diag["dim"] == 3840
        assert f_nd.shape == (5,)
        assert chi_nd.shape == (5, 5)
        np.testing.assert_allclose(chi_nd, chi_nd.T, atol=1e-10)
        assert np.all(np.isfinite(f_nd))
        assert np.all(chi_nd.diagonal()[:2] > 1.0)


class TestHungarianAssignmentAndChiPrime:
    """Verify optimal assignment avoids collisions and chi_prime matches QuTiP."""

    def test_hungarian_prevents_collision_on_hybridized_doublet(self, caplog):
        # Construct an exact 2-mode system where |1,0> and |0,1> strongly hybridize
        # slightly more than 50/50 so greedy argmax collides both onto the same eigenstate.
        dims = (3, 3)
        D = 9
        evals = np.array([0.0, 4.95e9, 5.05e9, 9.90e9, 10.0e9, 10.1e9, 15.0e9, 15.1e9, 15.2e9])
        evecs = np.eye(D, dtype=np.float64)

        # Bare indices: |0,1>=1, |1,0>=3
        # Make eigenstate 1 dominate BOTH |0,1> and |1,0> so greedy argmax collides.
        v1 = np.array([0.64, 0.72, 0.2683281572999748])  # ||v1||=1
        v2 = np.array([0.62, -0.35, -0.70])
        v2 /= np.linalg.norm(v2)
        v2 = v2 - np.dot(v1, v2) * v1
        v2 /= np.linalg.norm(v2)
        v3 = np.cross(v1, v2)
        M3 = np.column_stack([v1, v2, v3])
        for r_idx, row_i in enumerate([1, 3, 2]):
            for c_idx, col_j in enumerate([1, 2, 3]):
                evecs[row_i, col_j] = M3[r_idx, c_idx]

        with caplog.at_level(logging.WARNING):
            f_greedy, _, _, diag_greedy = identify_dressed_states(
                evals, evecs, dims, assignment="greedy", overlap_warn_threshold=0.5
            )
            f_hung, _, _, diag_hung = identify_dressed_states(
                evals, evecs, dims, assignment="hungarian", overlap_warn_threshold=0.5
            )

        # Greedy collides if both picked same eigenstate; Hungarian assigns distinct eigenstates
        assigned_1p = [diag_hung["assigned_eigenstates"][1], diag_hung["assigned_eigenstates"][3]]
        assert len(set(assigned_1p)) == 2
        assert f_hung[0] != f_hung[1]
        assert any("hybridization" in rec.message.lower() for rec in caplog.records)
        assert diag_greedy["min_overlap"] < 0.8

    def test_chi_prime_matches_qutip(self):
        freqs = np.array([5.0, 6.4])
        ljs = np.array([10e-9])
        phi_zpf = np.array([[0.15], [0.02]])
        f_d, chi_d, chip_d = epr_numerical_diagonalization(
            freqs, ljs, phi_zpf, cos_trunc=6, fock_trunc=8, chi_prime=True, solver="dvr"
        )
        f_q, chi_q, chip_q = epr_numerical_diagonalization(
            freqs, ljs, phi_zpf, cos_trunc=6, fock_trunc=8, chi_prime=True, solver="qutip"
        )
        np.testing.assert_allclose(f_d, np.real(f_q), rtol=1e-11)
        np.testing.assert_allclose(chi_d, np.real(chi_q), rtol=1e-6, atol=1e-8)
        np.testing.assert_allclose(chip_d, np.real(chip_q), rtol=1e-5, atol=1e-7)
