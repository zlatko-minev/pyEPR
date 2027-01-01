.. _without-hfss:

Using pyEPR without Ansys HFSS
===============================

.. contents:: On this page
   :local:
   :depth: 2

pyEPR has two independent functional layers.  The **quantum analysis layer**
(``DistributedAnalysis``, ``QuantumAnalysis``) requires only eigenfrequencies
and energy-participation ratios as inputs — it does **not** need a live Ansys
HFSS connection or even an Ansys installation.

This page explains the three main ways to use pyEPR's quantum analysis
without HFSS:

1. :ref:`load-saved-hdf5` — re-run quantum analysis on a previously saved dataset.
2. :ref:`bring-your-own-data` — supply participation ratios from any solver.
3. :ref:`future-solvers` — upcoming and third-party solver integrations.


.. _load-saved-hdf5:

Re-loading saved HDF5 data
---------------------------

After ``DistributedAnalysis.do_EPR_analysis()`` completes, pyEPR saves all
field-integral results to an HDF5 file.  This file is fully self-contained:
you can close HFSS, move to another machine, and run the quantum analysis at
any time.

.. code-block:: python

   import pyEPR as epr

   # Path to the HDF5 file written by do_EPR_analysis()
   data_file = r'C:\sim_results\my_device.hdf5'   # Windows path
   # data_file = '/home/user/sim_results/my_device.hdf5'  # Linux/macOS

   epra = epr.QuantumAnalysis(data_file)
   epra.analyze_all_variations(cos_trunc=8, fock_trunc=7)
   epra.report_results(numeric=True)
   epra.plot_hamiltonian_results()

This is the recommended workflow for:

* Sweeping ``cos_trunc`` / ``fock_trunc`` (including heterogeneous per-mode tuples such as ``fock_trunc=(20, 6, 4)`` via the matrix-free Simultaneous Hermite-DVR solver) without re-running simulations.
* Sharing results with collaborators who do not have HFSS.
* Running the quantum analysis on macOS or Linux.
* Archiving simulation results for reproducibility.


.. _bring-your-own-data:

Bring your own participation ratios
-------------------------------------

If you have eigenfrequencies and participation ratios from another source
(a different FEM solver, an analytic calculation, or a circuit model), you
can pass them to :meth:`pyEPR.QuantumAnalysis.from_arrays` (pyEPR 1.1.0 or
newer). No file or Ansys session is needed.

The main arguments are:

.. list-table::
   :widths: 30 70
   :header-rows: 1

   * - Quantity
     - Description
   * - ``freqs_GHz``
     - Linearized eigenfrequencies in GHz (one per mode)
   * - ``Ljs_H``
     - Junction inductances in Henries (one per junction)
   * - ``p_signed``
     - Inductive participation ratios times their sign ±1: rows = modes, columns = junctions
   * - ``Qs``, ``Cjs_F``
     - Optional quality factors (default ``np.inf``) and junction capacitances in Farads (default ``0``)
   * - ``energies``
     - Optional total field energies per mode, used to rescale the participations as for HFSS

Below is a minimal worked example for a single transmon qubit coupled to a
readout cavity:

.. code-block:: python

   import numpy as np
   import pyEPR as epr

   qa = epr.QuantumAnalysis.from_arrays(
       freqs_GHz=[5.0, 7.2],         # qubit, cavity
       Ljs_H=[10e-9],                # one junction, 10 nH
       p_signed=[[0.95], [0.02]],    # rows = modes, columns = junctions
       renorm_pj=False,              # use the participations as given
   )
   res = qa.analyze_variation("0", cos_trunc=8, fock_trunc=10)

   print(np.real(res["f_ND"]))     # dressed frequencies (MHz)
   print(np.real(res["chi_ND"]))   # diagonal = anharmonicity, off-diagonal = cross-Kerr (MHz)

`Tutorial 6 <_tutorial_notebooks/Tutorial 6. EPR without HFSS — purely numerical workflow.html>`__
walks through the same call.

.. note::

   The sign convention for ``p_signed`` follows the current orientation of the
   polyline defined in HFSS.  For custom data, a consistent choice of ``+1``
   is fine unless you need to track relative phase between junctions.


.. _future-solvers:

Third-party and future solver integrations
------------------------------------------

pyEPR's quantum analysis layer is deliberately solver-agnostic.  The only
hard requirement is a set of eigenfrequencies and field-energy integrals.
Below is the current status of integrations beyond Ansys HFSS.

**PyAEDT** (`github.com/ansys/pyaedt <https://github.com/ansys/pyaedt>`_)
   Ansys's official cross-platform Python scripting library for AEDT.
   pyEPR can extract participations through it over gRPC, without COM. See
   :ref:`pyaedt-backend`.

**Palace** (`github.com/awslabs/palace <https://github.com/awslabs/palace>`_)
   AWS open-source, GPU-accelerated FEM solver with an eigenmode solver.
   Palace outputs field data in a format that can be post-processed to yield
   participation ratios.  A pyEPR–Palace bridge is a natural future
   contribution; the :ref:`bring-your-own-data` approach above is the
   recommended path in the meantime.

**Qiskit Metal**
   Metal uses pyEPR internally.  If you are using Metal's EPR analysis
   renderer, the data flows through pyEPR automatically.

**Custom / analytic**
   For simple geometries (e.g. lumped transmon estimates), you can compute
   participation ratios analytically and pass them to
   ``QuantumAnalysis.from_arrays`` as shown in :ref:`bring-your-own-data`.

.. tip::

   If you have added a solver integration or have working Palace / OpenEMS /
   COMSOL scripts that produce pyEPR-compatible output, please open a pull
   request or issue at
   `github.com/zlatko-minev/pyEPR <https://github.com/zlatko-minev/pyEPR/issues>`_.
   The core maintainers are happy to help integrate and document new solver
   backends.
