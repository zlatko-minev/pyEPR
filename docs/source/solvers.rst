.. _solvers:

Accelerated, Multi-Device & Differentiable Solvers
==================================================

``pyEPR`` ships an optional :mod:`pyEPR.solvers` subpackage providing
hardware-agnostic acceleration, batch sweep execution, exact Hellmann-Feynman
differentiation, and high-order Schrieffer-Wolff perturbation theory on top of
the core Simultaneous Hermite-DVR engine.

All extras are imported lazily — ``import pyEPR`` works cleanly on any platform
with only the standard NumPy/SciPy CPU dependencies.

Installation
------------

Choose the backend matching your hardware environment:

.. tab-set::

   .. tab-item:: JAX (CPU / CUDA / ROCm)

      .. code-block:: bash

         # CPU-only
         pip install "pyEPR-quantum[jax]"

         # NVIDIA CUDA 13+ GPUs
         pip install "pyEPR-quantum[jax]" "jax[cuda13]"

   .. tab-item:: CuPy (CUDA / ROCm)

      .. code-block:: bash

         pip install "pyEPR-quantum[cupy]"

   .. tab-item:: Schrieffer-Wolff (pymablock)

      .. code-block:: bash

         pip install "pyEPR-quantum[pt]"

Solver Selection
----------------

Pass ``solver=...`` directly to
:func:`~pyEPR.calcs.back_box_numeric.epr_numerical_diagonalization` or
:meth:`~pyEPR.core_quantum_analysis.QuantumAnalysis.analyze_variation`:

* ``"auto"`` (default): Pure-CPU matrix-free Simultaneous Hermite-DVR (FP64).
* ``"jax"``: JAX FP64 Hermite-DVR with automatic ``jax.sharding`` across
  multiple GPUs when available.
* ``"cupy"``: CuPy FP64 Hermite-DVR for CUDA/ROCm GPUs.
* ``"schrieffer_wolff"``: Fast excitation-shell Schrieffer-Wolff perturbation
  theory (``pymablock`` or built-in SciPy 2nd-order engine) scaling cleanly to
  10–50+ weakly anharmonic modes.

Differentiable EPR & Inverse Design
-----------------------------------

:func:`~pyEPR.solvers.jax_solver.epr_value_and_grad` uses ``jax.custom_vjp``
and the Hellmann-Feynman theorem to compute exact ``float64`` derivatives of
dressed frequencies and cross-Kerr matrices with respect to ``freqs``, ``Ljs``,
and ``phi_zpf``:

.. code-block:: python

   import jax.numpy as jnp
   from pyEPR.solvers.jax_solver import epr_value_and_grad, optimize_epr_parameters

   def objective(f_hz, chi_mhz):
       return (f_hz[0] * 1e-9 - 5.0) ** 2 + (chi_mhz[0, 0] - 200.0) ** 2

   val, grads, (f_nd, chi_nd) = epr_value_and_grad(
       freqs, Ljs, phi_zpf, loss_fn=objective, fock_trunc=10, use_full_cos=True
   )
   opt = optimize_epr_parameters(freqs, Ljs, phi_zpf, loss_fn=objective, fock_trunc=10)
