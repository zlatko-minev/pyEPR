"""
Tensor-network and specialized eigensolver backends for pyEPR.
"""

from .dmrg import (
    build_epr_mpo,
    dmrg_numerical_diagonalization,
    harmonics_nl_potential,
    mpo_to_dense,
)

__all__ = [
    "build_epr_mpo",
    "dmrg_numerical_diagonalization",
    "harmonics_nl_potential",
    "mpo_to_dense",
]
