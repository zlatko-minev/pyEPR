.. _tensor-network-solver:

Tensor-Network MPO / Two-Site DMRG Solver
=========================================

.. contents:: On this page
   :local:
   :depth: 2

For superconducting chips with many coupled eigenmodes (:math:`M \gtrsim 8`),
full tensor-product Fock diagonalization requires :math:`N^M` memory and FLOPs.
:mod:`pyEPR.solvers.dmrg` eliminates exponential scaling by representing the
entire multi-mode Josephson EPR Hamiltonian as an **exact real FP64 Matrix
Product Operator (MPO)**.

Exact Low-Rank Cosine MPO
-------------------------

* Every junction cosine harmonic :math:`\cos(r(\hat{\varphi}_j - \phi_{\mathrm{ext},j}))`
  factors as an exact :math:`2\times 2` real rotation MPO (bond dimension 2 per harmonic).
* Cross-mode quadratic subtraction :math:`\sum_j w_j \hat{\varphi}_j^2` is
  eigendecomposed/SVD-compressed to rank :math:`r_K \le \min(M, J)`.
* Total MPO bond dimension for exact full-cosine circuits is bounded by
  :math:`2 + \min(M, J) + 2\sum_j R_j` regardless of mode count :math:`M`.
* Finite ``cos_trunc`` Taylor expansions are supported via an exact binomial
  accumulator MPO matching :class:`~pyEPR.calcs.dvr_solver.DVRHamiltonian`.

Quick Example
-------------

.. code-block:: python

   from pyEPR.calcs.back_box_numeric import epr_numerical_diagonalization

   f_ND, chi_ND = epr_numerical_diagonalization(
       freqs_ghz,
       Ljs_H,
       phi_zpf,
       fock_trunc=7,
       use_full_cos=True,
       solver="dmrg",
       chi_max=24,
       n_sweeps=4,
   )

Tensor Contraction Backends
---------------------------

``dmrg_numerical_diagonalization`` supports ``backend="numpy"`` (default),
``"jax"``, ``"cupy"``, and optional ``"cuquantum"`` (install via
``pip install "pyEPR-quantum[tn]"`` or ``cupy-cuda13x cuquantum-cu13`` on
CUDA 13 GPUs).
