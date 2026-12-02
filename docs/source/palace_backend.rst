.. _palace-backend:

AWS Palace FEM Eigenmode Backend (License-Free)
===============================================

.. contents:: On this page
   :local:
   :depth: 2

`AWS Palace <https://awslabs.github.io/palace/>`_ is an open-source, parallel
finite-element electromagnetic solver built on MFEM that natively computes
eigenmodes, lumped-port Energy-Participation Ratios (``port-EPR.csv``),
complex lumped-port voltages and currents (``port-V.csv``, ``port-I.csv``),
external quality factors (``port-Q.csv``), domain energies (``domain-E.csv``),
and dielectric surface participation / loss (``surface-Q.csv``).

:mod:`pyEPR.palace` bridges Palace directly into :class:`~pyEPR.QuantumAnalysis`
without Ansys HFSS or COM dependencies.

Key Capabilities
----------------

* **Native Palace CSV/JSONC parsing** — reads ``eig.csv``, ``port-EPR.csv``,
  ``port-V.csv``, ``port-I.csv``, ``port-Q.csv``, ``domain-E.csv``,
  ``surface-Q.csv``, and ``error-indicators.csv``, including Adaptive Mesh
  Refinement (AMR) ``iterationN/`` folders.
* **Non-negative participations & gauge-fixed signs** — enforces :math:`p_{mj} \ge 0`
  in ``Pm`` and extracts gauge-invariant multi-junction relative signs ``Sm``
  from complex port phasors by aligning every eigenmode to its dominant port.
* **Drop-in QuantumAnalysis handoff** — :class:`~pyEPR.PalaceDistributedAnalysis`
  writes the exact archive layout expected by :class:`~pyEPR.QuantumAnalysis`, and
  :func:`~pyEPR.from_palace_output` completes extraction and diagonalization in
  one call.

Quick Example
-------------

.. code-block:: python

   import pyEPR as epr

   # One-line quantization from an existing Palace output directory
   qa = epr.from_palace_output(
       "postpro/transmon",
       config_path="transmon_amr.json",
       cos_trunc=8,
       fock_trunc=11,
   )
   print(qa.get_frequencies_ND())
   print(qa.get_chi_ND())

Or run Palace and step through extraction explicitly across a parametric sweep:

.. code-block:: python

   from pyEPR.palace import PalaceDistributedAnalysis, run_palace

   out_dir = run_palace("transmon_amr.json", n_procs=8)
   pda = PalaceDistributedAnalysis(
       {"10nH": "postpro/lj10", "14nH": "postpro/lj14"},
       config_path={"10nH": "cfg10.json", "14nH": "cfg14.json"},
       variation_variables={"10nH": {"Lj": "10nH"}, "14nH": {"Lj": "14nH"}},
   )
   pda.do_EPR_analysis()
   qa = pda.to_quantum_analysis()
   qa.analyze_all_variations(cos_trunc=8, fock_trunc=11)
