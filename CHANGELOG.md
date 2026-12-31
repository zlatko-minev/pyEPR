# Changelog

All notable changes to pyEPR are documented here.
Versions follow [Semantic Versioning](https://semver.org/).

---

## [Unreleased]

### Behavior changes

- **The junction capacitance is the one you give, or 0.** The COM backend always
  used 2 fF, and the PyAEDT backend read only `Cj_farads`. Now both backends use
  `Cj_farads` (in farads) if it is set, otherwise the HFSS variable `Cj_variable`,
  otherwise 0. For transmons without a junction capacitor in HFSS, `Pm` went up by
  about 0.01 to 0.02 and chi changed by less than 0.1 MHz. For the previous numbers,
  set `Cj_farads` to `2e-15`. A `Cj_variable` that HFSS does not have is now an
  error.
- **The PyAEDT (gRPC) backend now rescales participations as the COM backend
  does.** `PyaedtDistributedAnalysis` did not read the magnetic field energy, so
  `analyze()` and `epr_zpf()` skipped the default rescaling
  (`config.epr.renorm_pj = 2`) and could give a different anharmonicity than the
  COM backend for the same solution. The formulas and defaults are unchanged.
  `PJ` is still the participation before rescaling, as `Pm` is on the COM path.
  For the previous numbers, set `config.epr.renorm_pj = False`.

### New features

- **AWS Palace backend** (by @midhatn). `from_palace_output` and
  `PalaceDistributedAnalysis` read a Palace eigenmode run, including adaptive
  mesh refinement, into `QuantumAnalysis`, so EPR analysis works without an
  Ansys license. Every lumped port with `L > 0` counts as a junction; use
  `junctions=` if some are linear inductors. See the Palace page in the docs and
  Tutorial 8.

- **`PyaedtDistributedAnalysis.to_quantum_analysis()`** returns a
  `QuantumAnalysis`, with sweeps, reports and plots, from a gRPC extraction. The
  class also has `energies`, `Qs`, `Cjs` and `PJ_cap` now. After
  `do_EPR_analysis(modes=[2, 4])` the modes are numbered 2 and 4, as on the COM
  path; `QuantumAnalysis.from_arrays` has a new `modes` argument for this.
- **The PyAEDT backend calculates `Qsurf_*`** for `dielectric_surfaces`, as the
  COM backend does. It logs a warning for `seams` and `dielectrics_bulk`, which it
  does not calculate.

### Bug fixes

- **`plot_hamiltonian_results` and `vs_variations` dropped variations or raised
  `KeyError` on multi-variable sweeps** (#56). `vs_variations` now raises a
  `ValueError` suggesting `fixed_variables` when a sweep variable has duplicate
  values (instead of silently overwriting points), performs unit-aware Pint
  comparisons and base-SI conversion for mixed-unit sweeps, and accepts
  `fixed_variables` to select a 1D slice. `plot_hamiltonian_results` groups
  secondary swept variables automatically while forwarding `variations` to
  `get_quality_factors` (fixing `KeyError` when passing both `variations` and a
  non-default `swp_variable`). `get_participations` also now forwards
  `variations` and `fixed_variables`.
- **Analysis of selected modes** (#227, by @joeyyaker). After
  `do_EPR_analysis(modes=...)`, `QuantumAnalysis` raised a `KeyError` or paired
  modes with the wrong frequencies unless they were the first N modes.
- **PyAEDT backend: `do_EPR_analysis(variation=...)` mixed two variations.** The
  frequencies were those of `variation`, but the fields and `Lj` were those of the
  design's current variation.
- **PyAEDT backend: wrong participations with more than 10 modes.** Modes above 10
  could stay excited while another mode was evaluated.
- **Designs without junctions** work in the PyAEDT backend and in
  `QuantumAnalysis.from_arrays`. The PyAEDT backend now reads the junctions when
  it analyzes, as the COM backend does, not when the object is created.

---

## [1.1.0] — 2026-12-29

Solver-neutral `QuantumAnalysis.from_arrays`, AEDT Student Edition support, and
bug fixes.

### New features

- **Solver-neutral `QuantumAnalysis.from_arrays` entry point.**
  Allows any electromagnetic backend (e.g. AWS Palace, `scikit-fem`, ElmerFEM,
  or analytic circuit models) to hand bare eigenmode frequencies, junction
  inductances, signed participations, and optional per-mode `energies`
  directly to `QuantumAnalysis` without an Ansys session or on-disk pickle
  files. When `energies` is omitted while `renorm_pj` is enabled, unit-ratio
  defaults are used (so rescaling is a no-op) and an informational message is
  logged. Also adds the optional `com` extra (`pywin32` on Windows).
- **PyAEDT backend: `student_version` option.**
  `PyaedtDistributedAnalysis(..., student_version=True)` connects to an AEDT
  Student Edition install. The flag was previously hard-coded to `False`, so
  the gRPC backend could not attach to Student installs, which also can't be
  reached through COM (qiskit-community/qiskit-metal#1181). The flag is
  forwarded both to the running-session search and to `Hfss()`, on the attach
  and launch paths. It defaults to `False`, so existing callers are unchanged.
  Tested offline with fake PyAEDT objects (`tests/test_ansys_pyaedt.py`).

### Bug fixes

- **`QuantumAnalysis.analyze_variation` with `renorm_pj=False` raised
  `TypeError: 'int' object is not subscriptable`.**
  `_get_participation_normalized` returned scalar `1` instead of a
  `pandas.Series` for `Pm_norm` and `Pm_cap_norm`, which failed when indexed
  by `modes`. It now returns unit-valued `pandas.Series` indexed by mode.
- **Guarded optional Windows COM imports in `pyEPR.ansys`.**
  `COMWrapper.release()` and the `atexit` `ansys.release()` handler no longer
  raise `NameError` when `pywin32` (`pythoncom` / `CDispatch`) is not
  installed.
- **`QuantumAnalysis.get_epr_base_matrices`: `n_zpf` now uses capacitive
  participation `PJ_cap`.** Previously it passed the inductive participation
  matrix `PJ` to `CalcsBasic.epr_cap_to_nzpf`, overestimating junction charge
  zero-point fluctuations (`n_zpf`) when `PJ_cap` differs from `PJ`.
- **`DistributedAnalysis.calc_p_junction`: `I_peak` and `V_peak` now return all
  junctions instead of only the last.** Previously the loop returned the last
  iteration's scalar `I_peak` / `V_peak` rather than the accumulated
  per-junction dictionaries (`I_peak_` / `V_peak_`). Note that for
  multi-junction designs this changes the shape of the returned `I_peak` and
  `V_peak` `pandas.Series` from length 1 to length `n_junctions` (indexed by
  junction name).
- **`QuantumAnalysis.analyze_variation`: fixed `PJ_cap` mode slicing and
  `use_full_cos=True` with `cos_trunc=None`.** Mode-subset selection now slices
  rows (`PJ_cap[modes, :]`) instead of columns (`PJ_cap[:, junctions]`), and
  full-cosine diagonalization runs when `use_full_cos=True` and
  `cos_trunc=None` (provided `fock_trunc` is set).
- **`QuantumAnalysis.print_variation`:** replaced `variation is int` with
  `isinstance(variation, int)` so integer variation indices are converted to
  strings.
- **`DistributedAnalysis.calc_current_using_line_voltage`:** cached `v_calc_real.evaluate(lv=lv)`
  so the real voltage line integral is evaluated once instead of twice.
- **`Convert` SI units:** added the missing comma between `"Wb"` and
  `"J"` (previously concatenated into `"WbJ"`).
- **`hfss_report_f_convergence` did not set the line width** on AEDT 2022 R2
  and later (#190). AEDT's curve names include the variation, so the names
  now come from AEDT, and a failure is logged instead of ignored.
- **`do_EPR_analysis` raised `AttributeError` when `dielectric_surfaces` was a
  list of names**, the form `ProjectInfo` documents. Each name now gets the
  default properties.
- **Field-calculator calls failed on a design with no variables** (#32).
  `_parse_listvariations("")` now returns `[]` instead of `[""]`.

### Documentation

- `f_ND` from `epr_numerical_diagonalization` and
  `PyaedtDistributedAnalysis.analyze` is in Hz, not GHz. Fixed in the
  docstrings and Tutorials 5 and 6.
- The Key Classes example loads `QuantumAnalysis` from the COM backend only;
  the gRPC backend has no `data_filename`.
- The Key Classes page imported a transmon function that does not exist; it now
  imports `CalcsTransmon`.

---

## [1.0.2] — 2026-09-27

NumPy 2 and pandas 3 compatibility fixes.

### Bug fixes

- **NumPy 2: `print_matrix`, `df_interpolate_value` and `df_find_index`
  raised `AttributeError`.** They used `np.mat` and `np.NaN`, which NumPy 2.0
  removed. `print_matrix` runs at the end of every
  `QuantumAnalysis.analyze_variation()` with `print_result=True`, the default,
  so a default EPR analysis stopped at its report under NumPy 2.
  `print_matrix` now uses a 2-D array (not `numpy.matrix`, which NumPy is
  deprecating) and the other two use `np.nan`; both work with NumPy 1.x too.
  A new test (`tests/test_numpy2_compat.py`) runs the three helpers and fails
  if any removed NumPy name appears in the package source.
- **pandas 3: reading a Q3D matrix export raised `TypeError`.**
  `AnsysQ3DSetup.load_q3d_matrix` (through `_readin_Q3D_matrix`) called
  `pd.read_csv(delim_whitespace=True)`, deprecated in pandas 2.2 and removed
  in 3.0. It now uses `sep=r"\s+"`, the same parsing. Tested on the sample
  export from the docstring (`tests/test_q3d_matrix_reader.py`), with pandas
  2.3 and 3.0.
- **`df_find_index` compared the target with the index, not the values.** It
  finds the index (e.g. Lj) that gives a target value (e.g. a frequency), but
  chose between interpolating and extrapolating by checking the target against
  the index range, so a target inside the value range could be extrapolated
  (with a degree-2 fit through the points) instead of interpolated.

### Documentation

- The docs build with 0 warnings: `conf.py` assigned `exclude_patterns` a
  second time (empty), which discarded the first; README notes beside the
  tutorial notebooks are now excluded.

## [1.0.1] — 2026-07-14

### Bug fixes

- **Variation indexing (`DistributedAnalysis`)** — replaced the
  `self._list_variations[ureg(variation)]` pattern with a new
  `_variation_index()` helper. Passing `ureg()` (pint's unit registry) an
  index label is incorrect: depending on the input type and installed pint
  version, `ureg(variation)` could return a `pint.Quantity` instead of an
  `int`, and indexing the `_list_variations` tuple with a `Quantity` raised
  `TypeError: tuple indices must be integers or slices, not Quantity`. This
  surfaced downstream as a crash in `plot_convergence()` / `get_convergence()`
  (reported in qiskit-metal#1127). `_variation_index()` resolves an `int`, a
  digit-string (`"0"`), or a full variation descriptor string
  (`"Cj='2fF' Lj='12nH'"`) to a plain integer index without touching pint, and
  raises a clear `ValueError` for an unknown label. Applied to all four call
  sites (previously lines 370, 429, 1607, 1629) and removed the unguarded
  `ureg(variation)` from the debug-log line that could raise
  `UndefinedUnitError` on non-numeric labels.

## [1.0.0] — 2026-06-27

### New features

- **PyAEDT (gRPC) HFSS backend** (`pyEPR.ansys_pyaedt.PyaedtDistributedAnalysis`).
  Contributed by [Joey Yaker](https://github.com/joeyyaker).
  Runs the same Energy-Participation-Ratio field extraction as
  `DistributedAnalysis`, but through Ansys's official PyAEDT library
  (`pyaedt`) entirely over gRPC — no COM / `pywin32`. PyAEDT can attach
  to an already-running AEDT session that owns the project (via its `.aedt.lock`),
  avoiding stale-session and project-locked errors common with COM. The extracted
  participations feed pyEPR's own physics (`epr_to_zpf`,
  `epr_numerical_diagonalization`, `QuantumAnalysis`) unchanged; validated
  digit-for-digit against the COM path (`p_mj = 0.9755` on a demo transmon).
  PyAEDT is imported lazily behind the new `[pyaedt]` optional-dependency extra,
  so `import pyEPR` never requires it. See `_tutorial_notebooks/` and the new
  docs page.

## [0.9.5] — 2026-05-17

### New features

- **Exact cosine diagonalization** (`use_full_cos=True` in `epr_numerical_diagonalization` and `analyze_variation`).
  For strongly anharmonic circuits such as fluxonium (φ_zpf ≳ 1) the truncated Taylor series diverges;
  the new path evaluates cos(φ) − 1 + φ²/2 exactly via matrix exponential.
  See `MatrixOps.cos_full_correction` and arXiv:2411.15039.

- **Generic junction potential** (`make_nonlinear_potential`).
  Converts any scalar Python function V(φ) — including flux-biased junctions,
  asymmetric SQUIDs, or exotic elements — into the EPR-compatible operator-valued
  correction, automatically expanding around the bias minimum and normalising by |V′′(φ₀)|.
  Also adds `MatrixOps.apply_scalar_function` for evaluating arbitrary scalar functions
  on Hermitian operators via eigendecomposition.

- **Public Q3D convergence plot API.**
  `pyEPR.reports.plot_q3d_convergence_main` and `plot_q3d_convergence_chi_f`
  are now public, documented functions. The old underscore names remain as
  backward-compatible aliases.

- **Tutorial 5** — *Generic junction potential and fluxonium EPR* (`_tutorial_notebooks/`):
  transmon vs. exact-cosine convergence, fluxonium regime, flux-biased and asymmetric-SQUID
  examples, potential visualisation. Fully self-contained (no HFSS required).

### Improvements

- **Numerical sort for >9 variations** (`sort_df_col`, `sort_Series_idx`):
  fixed long-standing bug where variation "10" sorted before "2" (lexicographic order).
  Now uses `pd.to_numeric` for correct numeric ordering.

- **Float sweep variable sort** (`plot_hamiltonian_results`):
  the old `x.astype(int)` sort key truncated all small floats (e.g., Lj = 1.4e-8) to 0,
  making the sort degenerate. Fixed with `pd.to_numeric(..., errors='coerce')`.

- **DeprecationWarnings on legacy aliases.**
  `pyEPR.Project_Info`, `pyEPR.pyEPR_HFSSAnalysis`, `pyEPR.pyEPR_Analysis` now emit
  `DeprecationWarning` on first access (PEP 562 module-level `__getattr__`).
  The aliases themselves continue to work for backward compatibility.

- **Logger replaces print.**
  28 `print()` calls in `DistributedAnalysis` and 12 in `QuantumAnalysis` replaced
  with structured `logger.info/debug/warning/error` calls. Downstream code can now
  control pyEPR verbosity via the standard Python logging hierarchy.

- **NumPy-style docstrings** added to `QuantumAnalysis`, `DistributedAnalysis`,
  `ProjectInfo`, `get_frequencies`, `get_chis`, `get_quality_factors`,
  `get_participations`, `analyze_variation`, `analyze_all_variations`,
  `plot_hamiltonian_results`, `epr_numerical_diagonalization`, `black_box_hamiltonian`,
  `make_nonlinear_potential`, and all new `MatrixOps` methods.

### Bug fixes

- Rebase conflict in 0.9.5 docstring pass restored missing `QuantumAnalysis`-level
  docstrings that were dropped when cherry-picking onto master.

### Upgrading from 0.9.4

No breaking changes. All existing call signatures are unchanged.

- `epr_numerical_diagonalization` and `analyze_variation` accept a new
  `use_full_cos=False` keyword; old callers are unaffected.
- `make_nonlinear_potential` and `cos_full_correction` are new additions to
  `pyEPR.calcs.back_box_numeric`.
- `Project_Info`, `pyEPR_HFSSAnalysis`, `pyEPR_Analysis` now emit
  `DeprecationWarning`. They still work — update to `ProjectInfo`,
  `DistributedAnalysis`, `QuantumAnalysis` at your convenience.
- `_plot_q3d_convergence_main` and `_plot_q3d_convergence_chi_f` remain as
  aliases for the new public names; no caller changes required.

---

## [0.9.4] — 2024

### New features

- `HfssDesign` context manager (`with design:`) for automatic resource cleanup.
- `ProjectInfo.junctions` keyword argument for cleaner junction specification.
- `HfssDesign.get_variable_value()` helper.
- `new_dt_design()` (DrivenTerminal) added alongside existing `new_dm_design()`.

### Bug fixes

- Fix `HfssDesign.new_dm_design()` version check and docstrings (#128, #162, #169, #137).
- Fix assigning Y coordinate to `YAxisZvec` in `create_relative_coordinate_system_both`.
- Fix missing return in `get_excitations`.
- Fix pandas `FutureWarning` and per-curve line-width loop in reports (#140, #141).
- Fix `InsertDesign` / `SetSolutionType` for AEDT 2024.1 hybrid-modal default (#182).

---

## [0.9.3] — 2023

- Bump for PyPI compatibility fixes (`pyproject.toml` license field).
- CI: opt into Node.js 24 for GitHub Actions.
- Remove stale `.gitmodules` submodule entry.

---

## [0.9.2] and earlier

See the [GitHub commit history](https://github.com/zlatko-minev/pyEPR/commits/master)
for changes prior to 0.9.3.
