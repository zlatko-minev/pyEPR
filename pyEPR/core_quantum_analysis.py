"""
Main interface module to use pyEPR.

Contains code that works on the analysis after hfss, ansys, etc. These can now be closed.

Copyright Zlatko Minev, Zaki Leghtas, and the pyEPR team
2015, 2016, 2017, 2018, 2019, 2020
"""
# pylint: disable=invalid-name
# todo remove this pylint hack later

from __future__ import print_function  # Python 2.7 and 3 compatibility

from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union
import os
import pickle
import sys
import tempfile
import time
from collections import OrderedDict
from pathlib import Path
from .calcs.convert import Convert

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from IPython.display import Markdown, display
from numpy.linalg import inv

# pyEPR custom imports
from . import Dict, config, logger
from .ansys import ureg
from .calcs.back_box_numeric import epr_numerical_diagonalization
from .calcs.basic import CalcsBasic
from .calcs.constants import Planck, fluxQ
from .core_distributed_analysis import DistributedAnalysis
from .toolbox.plotting import cmap_discrete, legend_translucent
from .toolbox.pythonic import (
    DataFrame_col_diff,
    divide_diagonal_by_2,
    print_color,
    print_matrix,
    sort_df_col,
    sort_Series_idx,
    df_find_index,
    series_of_1D_dict_to_multi_df,
)

from .reports import plot_convergence_max_df, plot_convergence_solved_elem


class HamiltonianResultsContainer(OrderedDict):
    """
    The user should only use the QuantumAnalysis class interface.

    This class is largely for internal use.

    It is a dictionary based class to contain the results stored.
    """

    file_name_extra = " HamiltonianResultsContainer.npz"

    def __init__(self, dict_file=None, data_dir=None, in_memory: bool = False):
        """input:
        dict file - 1. either None to create an empty results hamiltonian as
                    as was done in the original code

                    2. or a string with the name of the file where the file of the
                    previously saved HamiltonianResultsContainer instance we wish
                    to load

                    3. or an existing instance of a dict class which will be
                    upgraded to the HamiltonianResultsContainer class

         data_dir -  the directory in which the file is to be saved or loaded
                     from, defaults to the config.root_dir
         in_memory - if True and dict_file is None, avoid touching disk on
                     construction or automatic internal save() calls unless an
                     explicit filename is supplied to save(filename=...).
        """

        super().__init__()

        self.sort_index = True  # for retrieval
        self._in_memory = bool(in_memory)

        if data_dir is None:
            base_root = Path(tempfile.gettempdir()) / "pyEPR" if self._in_memory else Path(config.root_dir)
            data_dir = (
                base_root
                / "temp"
                / time.strftime("%Y-%m-%d %H-%M-%S", time.localtime())
            )

        data_dir = Path(data_dir).resolve()
        file_name = data_dir.stem
        directory = data_dir.parents[0]
        if not self._in_memory and not directory.is_dir():
            directory.mkdir(parents=True, exist_ok=True)

        if dict_file is None:
            self.file_name = str(directory / (str(file_name) + self.file_name_extra))
            # logger.info(f'Filename hamiltonian params to {self.file_name }')

        elif isinstance(dict_file, str):
            try:
                self.file_name = str(data_dir) + "\\" + dict_file
                self.load()
            except:
                self.file_name = dict_file
                self.load()

        elif isinstance(dict_file, dict):
            # Depreciated
            self._inject_dic(dict_file)
            self.file_name = str(data_dir) + self.file_name_extra

        else:
            raise ValueError("type dict_file is of type {}".format(type(dict_file)))
            # load file

    def save(self, filename: str = None):
        """
        Uses numpy npz file.
        """

        if filename is None:
            if getattr(self, "_in_memory", False):
                return None
            filename = self.file_name

        Path(filename).parent.mkdir(parents=True, exist_ok=True)
        np.savez(filename, Res_Hamil=dict(self))
        return filename

    def load(self, filename=None):
        """
        Uses numpy npz file.
        """
        if filename is None:
            filename = self.file_name

        self._inject_dic(extract_dic(file_name=filename)[0])
        return filename

    def _inject_dic(self, add_dic):
        Init_number_of_keys = len(self.keys())
        for key, val in add_dic.items():
            # TODO remove all copies of same data
            #  if key in self.keys():
            # raise ValueError('trying to overwrite an existing variation')
            self[str(int(key) + Init_number_of_keys)] = val
        return 1

    @staticmethod
    def _do_sort_index(z: pd.DataFrame):
        """Overwrite to sort by custom function

        Arguments:
            z {pd.DataFrame} -- Input

        Returns:
            Sorted DataFrame
        """
        if isinstance(z, pd.DataFrame):
            return z.sort_index(axis=1)
        else:
            return z

    @staticmethod
    def _lookup_var_value(hfss_vars, var_name: str):
        """Fetch variable value from ``hfss_variables`` checking both ``_name`` and ``name``."""
        if f"_{var_name}" in hfss_vars:
            return hfss_vars[f"_{var_name}"]
        if var_name in hfss_vars:
            return hfss_vars[var_name]
        raise KeyError(f"Sweep variable {var_name!r} not found in hfss_variables.")

    @staticmethod
    def _parse_var_quantity(raw_val):
        """Parse an HFSS variable value into a Pint Quantity when possible.

        Returns ``None`` for booleans, ``None``, or non-numeric strings (including
        bare alphabetic tokens that happen to share a name with a Pint unit).
        """
        if raw_val is None or isinstance(raw_val, bool):
            return None
        if isinstance(raw_val, ureg.Quantity):
            return raw_val
        if isinstance(raw_val, (int, float, np.integer, np.floating)):
            return ureg.Quantity(float(raw_val))
        if isinstance(raw_val, str):
            s = raw_val.strip()
            if not s or not any(ch.isdigit() for ch in s):
                return None
        try:
            return ureg.Quantity(raw_val)
        except Exception:
            return None

    @classmethod
    def _var_values_equal(cls, raw_val, target_val) -> bool:
        """Compare two variable values with Pint unit-aware equality when possible."""
        q_raw = cls._parse_var_quantity(raw_val)
        q_tgt = cls._parse_var_quantity(target_val)
        if q_raw is not None and q_tgt is not None:
            if not q_raw.is_compatible_with(q_tgt):
                return False
            v_raw = float(q_raw.to(q_tgt.units).magnitude)
            v_tgt = float(q_tgt.magnitude)
            return bool(
                np.isclose(
                    v_raw, v_tgt, rtol=1e-9, atol=1e-12 if v_tgt == 0.0 else 0.0
                )
            )
        if q_raw is None and q_tgt is None:
            return str(raw_val).strip() == str(target_val).strip()
        return False

    def _resolve_sweep_keys(self, variations: list, vs: str) -> Tuple[list, bool]:
        """Resolve unit-consistent numeric or string sweep keys for ``variations``.

        When all values of ``vs`` parse as Pint quantities with compatible
        dimensions:
        - If every variation in the container uses the same unit, values are
          returned as floats in that unit (preserving e.g. ``10.0`` for ``"10nH"``).
        - If units are mixed (e.g. ``"500nm"`` and ``"1um"``), values are
          converted to base SI units (e.g. meters) so ordering and duplicate
          detection are physically consistent across all slices.

        Returns ``(keys, all_numeric)``.
        """
        raw_vals = [
            self._lookup_var_value(self[k]["hfss_variables"], vs) for k in variations
        ]
        parsed = [self._parse_var_quantity(v) for v in raw_vals]
        if all(q is not None for q in parsed):
            ref = parsed[0]
            for q in parsed[1:]:
                if not q.is_compatible_with(ref):
                    raise ValueError(
                        f"Sweep variable {vs!r} mixes incompatible units: "
                        f"{ref.units} and {q.units}."
                    )
            all_units = set()
            for v_key in self.keys():
                try:
                    rv = self._lookup_var_value(self[v_key]["hfss_variables"], vs)
                except KeyError:
                    continue
                qv = self._parse_var_quantity(rv)
                if qv is not None and qv.is_compatible_with(ref):
                    all_units.add(qv.units)
            if len(all_units) <= 1:
                target_unit = ref.units
                keys = [float(q.to(target_unit).magnitude) for q in parsed]
            else:
                keys = [float(q.to_base_units().magnitude) for q in parsed]
            return keys, True

        return [str(v).strip() for v in raw_vals], False

    def _filter_variations_by_fixed(
        self, variations: list, fixed_variables: Optional[Dict]
    ) -> list:
        """Filter ``variations`` keeping only entries matching ``fixed_variables``."""
        if not fixed_variables:
            return list(variations)
        matched = []
        for v_key in variations:
            hvars = self[v_key]["hfss_variables"]
            ok = True
            for fname, fval in fixed_variables.items():
                try:
                    raw = self._lookup_var_value(hvars, fname)
                except KeyError:
                    ok = False
                    break
                if not self._var_values_equal(raw, fval):
                    ok = False
                    break
            if ok:
                matched.append(v_key)
        return matched

    def vs_variations(
        self,
        quantity: str,
        variations: list = None,
        vs="variation",
        to_dataframe=False,
        fixed_variables: Optional[Dict] = None,
    ):
        """

        QUANTITIES:
            `f_0`  : HFSS Frequencies
            `f_1`  : Analytical first order PT on the p=4 term of the cosine
            `f_ND` : Numerically diagonalized
            `chi_O1`: chi matrix from 1st order PT

        Arguments:
            quantity {[type]} -- [description]

        Keyword Arguments:
            variations {list of strings} -- Variations (default: {None} -- means all)
            vs {str} -- Swept against (default: {'variation'})
            to_dataframe {bool} -- convert or not the result to dataframe.
                         Make sure to call only if it can be converted to a DataFrame or can
                         be concatenated into a multi-index DataFrame
            fixed_variables {dict} -- Optional variable filter for multi-variable sweeps,
                         e.g. ``{'gap': '20um'}``.

        Raises:
            ValueError: If ``fixed_variables`` matches no variations, if ``vs`` mixes
                incompatible physical units, or if multiple variations share the same
                value of ``vs`` (suggesting ``fixed_variables=...``).

        Returns:
            [type] -- [description]
        """
        variations = list(self.keys()) if variations is None else list(variations)
        if fixed_variables:
            variations = self._filter_variations_by_fixed(variations, fixed_variables)
            if not variations:
                raise ValueError(
                    f"No variations match fixed_variables={fixed_variables!r}."
                )

        res = OrderedDict()
        if vs == "variation":
            for key in variations:
                res[key] = self[key][quantity]
        else:
            sweep_keys, all_numeric = self._resolve_sweep_keys(variations, vs)
            seen_entries = []
            items = []
            for v_key, key_new in zip(variations, sweep_keys):
                raw_v = self._lookup_var_value(self[v_key]["hfss_variables"], vs)
                dup_var = None
                for prev_k, prev_var in seen_entries:
                    if all_numeric:
                        if np.isclose(
                            key_new,
                            prev_k,
                            rtol=1e-9,
                            atol=1e-12 if prev_k == 0.0 else 0.0,
                        ):
                            dup_var = prev_var
                            break
                    elif key_new == prev_k:
                        dup_var = prev_var
                        break
                if dup_var is not None:
                    raise ValueError(
                        f"Duplicate values for sweep variable {vs!r} "
                        f"({raw_v!r} in variation {v_key!r} matches variation "
                        f"{dup_var!r}); pass `fixed_variables=...` or a subset of "
                        f"`variations` to select a single 1D slice."
                    )
                seen_entries.append((key_new, v_key))
                items.append((key_new, self[v_key][quantity]))

            if all_numeric:
                items.sort(key=lambda pair: pair[0])
            for key_new, val in items:
                res[key_new] = val

        # Convert to dataframe
        z = res
        if to_dataframe:  # only call if z can be converted to a dataframe
            z = sort_df_col(pd.DataFrame(z))
            if self.sort_index:
                z = self._do_sort_index(z)
            # z.index.name = 'eigenmode'
            z.columns.name = vs

        return z

    # Quick lookup function

    def get_frequencies_HFSS(
        self,
        variations: list = None,
        vs="variation",
        fixed_variables: Optional[Dict] = None,
    ):
        """See help for `vs_variations`"""
        return self.vs_variations(
            "f_0",
            variations=variations,
            vs=vs,
            to_dataframe=True,
            fixed_variables=fixed_variables,
        )

    def get_frequencies_O1(
        self,
        variations: list = None,
        vs="variation",
        fixed_variables: Optional[Dict] = None,
    ):
        """See help for `vs_variations`"""
        return self.vs_variations(
            "f_1",
            variations=variations,
            vs=vs,
            to_dataframe=True,
            fixed_variables=fixed_variables,
        )

    def get_frequencies_ND(
        self,
        variations: list = None,
        vs="variation",
        fixed_variables: Optional[Dict] = None,
    ):
        """See help for `vs_variations`"""
        return self.vs_variations(
            "f_ND",
            variations=variations,
            vs=vs,
            to_dataframe=True,
            fixed_variables=fixed_variables,
        )

    def get_chi_O1(
        self,
        variations: list = None,
        vs="variation",
        fixed_variables: Optional[Dict] = None,
    ):
        return self.vs_variations(
            "chi_O1",
            variations=variations,
            vs=vs,
            fixed_variables=fixed_variables,
        )

    def get_chi_ND(
        self,
        variations: list = None,
        vs="variation",
        fixed_variables: Optional[Dict] = None,
    ):
        return self.vs_variations(
            "chi_ND",
            variations=variations,
            vs=vs,
            fixed_variables=fixed_variables,
        )


class QuantumAnalysis(object):
    """Quantum Hamiltonian analysis from saved EPR data.

    Loads the HDF5/pickle data file written by
    :meth:`~pyEPR.DistributedAnalysis.do_EPR_analysis`, computes dressed
    eigenmode frequencies, anharmonicities, and cross-Kerr couplings using
    first-order perturbation theory and/or numerical diagonalization (via QuTiP).

    Typical workflow
    ----------------
    .. code-block:: python

        epra = epr.QuantumAnalysis(eprd.data_filename)
        epra.analyze_all_variations(cos_trunc=8, fock_trunc=7)
        epra.plot_hamiltonian_results()

    Parameters
    ----------
    data_filename : str or Path
        Path to the ``.hdf5`` data file produced by :class:`DistributedAnalysis`.
    variations : list of str, optional
        Subset of variation labels to load (e.g. ``['0', '2']``).
        Defaults to all variations present in the file.
    do_print_info : bool, optional
        Print a summary of loaded data on construction.  Defaults to ``True``.
    Res_hamil_filename : str or Path, optional
        Path to a previously saved :class:`HamiltonianResultsContainer` ``.npz``
        file.  Allows resuming a partially completed analysis.
    """

    def __init__(
        self,
        data_filename,
        variations: list = None,
        do_print_info=True,
        Res_hamil_filename=None,
    ):
        with open(str(data_filename), "rb") as handle:
            # Contain everything: project_info and results
            data = Dict(pickle.load(handle))

        self._populate_from_data(
            data=data,
            data_filename=data_filename,
            variations=variations,
            do_print_info=do_print_info,
            Res_hamil_filename=Res_hamil_filename,
            in_memory=False,
        )

    def _populate_from_data(
        self,
        data: Dict,
        data_filename=None,
        variations: list = None,
        do_print_info: bool = True,
        Res_hamil_filename=None,
        in_memory: bool = False,
        renorm_pj: Any = None,
    ):
        """Initialize QuantumAnalysis attributes from an in-memory ``data`` mapping."""
        self.data_filename = data_filename
        self.results = HamiltonianResultsContainer(
            dict_file=Res_hamil_filename,
            data_dir=data_filename,
            in_memory=in_memory and (Res_hamil_filename is None) and (data_filename is None),
        )
        self.data = data if isinstance(data, Dict) else Dict(data)

        # Reverse from variations on outside to on inside
        results = DistributedAnalysis.results_variations_on_inside(self.data.results)

        # Convenience functions
        self.variations = [str(v) for v in variations] if variations is not None else list(self.data.results.keys())
        self._hfss_variables = results["hfss_variables"]
        self.freqs_hfss = results["freqs_hfss_GHz"]
        self.Qs = results["Qs"]
        self.Qm_coupling = results["Qm_coupling"]
        self.Ljs = results["Ljs"]  # DataFrame
        self.Cjs = results["Cjs"]  # DataFrame
        self.OM = results["Om"]  # dict of dataframes
        self.PM = results["Pm"]  # participation matrices - raw, unnormed here
        # participation matrices for capacitive elements
        self.PM_cap = results["Pm_cap"]
        self.SM = results["Sm"]  # sign matrices
        self.I_peak = results["I_peak"]
        self.V_peak = results["V_peak"]
        self.modes = results["modes"]

        self.sols = results["sols"]
        self.ansys_energies = results.get("ansys_energies", {})

        self.mesh_stats = results["mesh"]
        self.convergence = results["convergence"]
        self.convergence_f_pass = results["convergence_f_pass"]

        self.n_modes = len(self.modes[self.variations[0]])
        self._renorm_pj = config.epr.renorm_pj if renorm_pj is None else renorm_pj

        # Unique variation params -- make a get function
        dum = DataFrame_col_diff(self._hfss_variables)
        self.hfss_vars_diff_idx = dum if not (dum.any() == False) else []
        try:
            self.Num_hfss_vars_diff_idx = len(
                self.hfss_vars_diff_idx[self.hfss_vars_diff_idx == True]
            )
        except Exception:
            self.Num_hfss_vars_diff_idx = 0

        if do_print_info:
            self.print_info()

    @classmethod
    def from_arrays(
        cls,
        freqs_GHz: Optional[Sequence[float]] = None,
        Ljs_H: Optional[Any] = None,
        p_signed: Optional[Any] = None,
        *,
        Qs: Optional[Sequence[float]] = None,
        Cjs_F: Optional[Any] = None,
        p_cap: Optional[Any] = None,
        junction_names: Optional[Sequence[str]] = None,
        mode_names: Optional[Sequence[Any]] = None,
        variables: Optional[Mapping[str, Any]] = None,
        variation: str = "0",
        Qm_coupling: Optional[Any] = None,
        dissipatives: Optional[Mapping[str, Sequence[float]]] = None,
        energies: Optional[Mapping[int, Mapping[str, float]]] = None,
        ansys_energies: Optional[Mapping[int, Mapping[str, float]]] = None,
        sols: Optional[Mapping[int, Mapping[str, float]]] = None,
        mesh=None,
        convergence=None,
        convergence_f_pass=None,
        project_name: str = "pyepr_arrays",
        design_name: str = "pyepr_design",
        method_name: str = "from_arrays",
        renorm_pj: Any = None,
        do_print_info: bool = False,
        data_filename: Optional[Union[str, os.PathLike]] = None,
        Res_hamil_filename: Optional[Union[str, os.PathLike]] = None,
        variations_data: Optional[Mapping[str, Mapping[str, Any]]] = None,
    ) -> "QuantumAnalysis":
        """Construct a :class:`QuantumAnalysis` directly from solver-neutral arrays.

        Accepts eigenmode frequencies, Josephson inductances, signed energy
        participation ratios ``p_signed`` (plus optional quality factors,
        junction capacitances, external Qs, and sweep variables) from any
        electromagnetic backend — such as AWS Palace, ``scikit-fem``,
        ElmerFEM, or analytic circuit models — without requiring an Ansys
        session or on-disk intermediate files.

        Parameters
        ----------
        freqs_GHz : sequence of float, optional
            Bare linearized eigenmode frequencies in GHz, shape ``(M,)``.
            Required unless ``variations_data`` is supplied.
        Ljs_H : sequence of float or mapping, optional
            Josephson junction inductances in henries, shape ``(J,)`` or
            ``{junction_name: Lj_H}``.
        p_signed : array_like, optional
            Signed inductive participation matrix ``s_mj * p_mj``, shape
            ``(M, J)`` (or ``(M,)`` when ``J == 1``).  Magnitudes are stored
            in ``PM`` and signs in ``SM``.
        Qs : sequence of float, optional
            Total quality factors per mode, shape ``(M,)``.  Defaults to
            ``np.inf`` (lossless).
        Cjs_F : sequence of float, mapping, or float, optional
            Junction capacitances in farads, shape ``(J,)``.  Defaults to 0.
        p_cap : array_like, optional
            Capacitive junction participation matrix, shape ``(M, J)``.
            Defaults to 0.
        junction_names : sequence of str, optional
            Junction labels of length ``J``.  Inferred from ``Ljs_H`` keys if
            a mapping, or defaulted to ``['jj_0', ...]``.
        mode_names : sequence, optional
            Optional human-readable mode labels stored in ``project_info``.
        variables : mapping, optional
            Design/sweep variables for this variation (stored as
            ``hfss_variables`` so ``get_frequencies(swp_variable=...)`` and
            ``plot_hamiltonian_results`` work identically to Ansys sweeps).
        variation : str, optional
            Variation key for single-variation construction.  Default ``"0"``.
        Qm_coupling : array_like or mapping, optional
            Per-mode external/coupling quality factors.
        dissipatives : mapping, optional
            Extra per-mode loss columns stored into ``sols``, e.g.
            ``{"p_surf_1": [...], "Q_surf_1": [...]}``.
        energies : mapping, optional
            Per-mode total energy dictionaries ``{mode_idx: {"U_H": ...,
            "U_E": ..., "U_tot_cap": ..., "U_tot_ind": ..., "U_norm": ...}}``
            used by ``renorm_pj`` energy-based participation rescaling.
            By default (``renorm_pj=2``), pyEPR rescales participations above
            ``0.15`` using the solver's total energies.  When ``energies`` is
            not supplied, ``from_arrays`` fills in unit-ratio defaults so that
            the rescaling factor is ``1.0`` (skipping rescaling) and logs an
            informational message when ``renorm_pj`` is enabled.
        ansys_energies : mapping, optional
            Backwards-compatible alias for ``energies``.  Cannot be passed
            together with ``energies``.
        sols : mapping, optional
            Per-mode scalar observables stored into ``results[var]["sols"]``.
            Note: passing ``U_H`` and ``U_E`` through ``sols`` has **no
            effect** on ``renorm_pj`` participation rescaling — pass
            ``energies`` instead.
        renorm_pj : bool or int or None, optional
            Override ``config.epr.renorm_pj`` (for example ``False`` when
            exact pre-normalized participations are supplied and no energy
            rescaling is desired).
        do_print_info : bool, optional
            Print variation summary table.  Default ``False``.
        data_filename : str or path-like, optional
            If supplied, persists the constructed archive via
            :func:`pickle.dump`.
        variations_data : mapping, optional
            Optional ``{variation_label: spec_dict}`` mapping for building a
            multi-variation sweep in one call.  Each ``spec_dict`` may specify
            ``freqs_GHz``, ``Ljs_H``, ``p_signed`` and optionally ``Qs``,
            ``Cjs_F``, ``p_cap``, ``variables``, ``Qm_coupling``,
            ``dissipatives``, ``energies`` (or alias ``ansys_energies``),
            ``sols``, ``mesh``, ``convergence``, ``convergence_f_pass``.
            Missing keys fall back to top-level arguments.

        Returns
        -------
        QuantumAnalysis
            Ready-to-analyze instance supporting ``analyze_variation``,
            ``analyze_all_variations``, ``get_frequencies``, ``get_chis``,
            and ``plot_hamiltonian_results``.
        """
        if energies is not None and ansys_energies is not None:
            raise ValueError(
                "Pass either 'energies' or its alias 'ansys_energies', not both."
            )
        top_energies = energies if energies is not None else ansys_energies
        eff_renorm_pj = config.epr.renorm_pj if renorm_pj is None else renorm_pj

        if variations_data is None:
            if freqs_GHz is None or Ljs_H is None or p_signed is None:
                raise ValueError(
                    "Provide either (freqs_GHz, Ljs_H, p_signed) or variations_data."
                )
            specs_map: "OrderedDict[str, Mapping[str, Any]]" = OrderedDict(
                [
                    (
                        str(variation),
                        {
                            "freqs_GHz": freqs_GHz,
                            "Ljs_H": Ljs_H,
                            "p_signed": p_signed,
                            "Qs": Qs,
                            "Cjs_F": Cjs_F,
                            "p_cap": p_cap,
                            "junction_names": junction_names,
                            "mode_names": mode_names,
                            "variables": variables,
                            "Qm_coupling": Qm_coupling,
                            "dissipatives": dissipatives,
                            "energies": top_energies,
                            "sols": sols,
                            "mesh": mesh,
                            "convergence": convergence,
                            "convergence_f_pass": convergence_f_pass,
                        },
                    )
                ]
            )
        else:
            if not isinstance(variations_data, Mapping) or not variations_data:
                raise ValueError("variations_data must be a non-empty mapping.")
            specs_map = OrderedDict((str(k), v) for k, v in variations_data.items())

        results_all = OrderedDict()
        pinfo_junctions = Dict()
        pinfo_mode_names = None

        for var_key, spec in specs_map.items():
            f_raw = spec.get("freqs_GHz", freqs_GHz)
            l_raw = spec.get("Ljs_H", Ljs_H)
            p_raw = spec.get("p_signed", p_signed)
            if f_raw is None or l_raw is None or p_raw is None:
                raise ValueError(
                    f"Variation {var_key!r} is missing freqs_GHz, Ljs_H, or p_signed."
                )

            freqs_arr = np.asarray(f_raw, dtype=np.float64).ravel()
            if freqs_arr.size == 0 or not np.all(np.isfinite(freqs_arr)) or np.any(freqs_arr <= 0.0):
                raise ValueError(
                    f"Variation {var_key!r}: freqs_GHz must be finite and strictly positive."
                )
            n_modes = int(freqs_arr.size)

            jnames_spec = spec.get("junction_names", junction_names)
            if isinstance(l_raw, Mapping):
                l_keys = [str(k) for k in l_raw.keys()]
                l_arr = np.asarray([float(l_raw[k]) for k in l_raw.keys()], dtype=np.float64)
                jnames = list(jnames_spec) if jnames_spec is not None else l_keys
            else:
                l_arr = np.atleast_1d(np.asarray(l_raw, dtype=np.float64)).ravel()
                jnames = (
                    [str(x) for x in jnames_spec]
                    if jnames_spec is not None
                    else [f"jj_{j}" for j in range(l_arr.size)]
                )

            n_juncs = int(l_arr.size)
            if n_juncs == 0 or not np.all(np.isfinite(l_arr)) or np.any(l_arr <= 0.0):
                raise ValueError(
                    f"Variation {var_key!r}: Ljs_H must be finite and strictly positive."
                )
            if len(jnames) != n_juncs:
                raise ValueError(
                    f"Variation {var_key!r}: len(junction_names)={len(jnames)} != len(Ljs_H)={n_juncs}."
                )

            p_arr = np.asarray(p_raw, dtype=np.float64)
            if p_arr.ndim == 1 and n_juncs == 1 and p_arr.size == n_modes:
                p_arr = p_arr.reshape(n_modes, 1)
            if p_arr.shape != (n_modes, n_juncs) or not np.all(np.isfinite(p_arr)):
                raise ValueError(
                    f"Variation {var_key!r}: p_signed must have finite shape {(n_modes, n_juncs)}, got {p_arr.shape}."
                )

            q_raw = spec.get("Qs", Qs)
            if q_raw is None:
                q_arr = np.full(n_modes, np.inf, dtype=np.float64)
            else:
                q_arr = np.asarray(q_raw, dtype=np.float64).ravel()
                if q_arr.shape != (n_modes,):
                    raise ValueError(
                        f"Variation {var_key!r}: Qs must have shape {(n_modes,)}, got {q_arr.shape}."
                    )

            c_raw = spec.get("Cjs_F", Cjs_F)
            if c_raw is None:
                c_arr = np.zeros(n_juncs, dtype=np.float64)
            elif isinstance(c_raw, Mapping):
                c_arr = np.asarray([float(c_raw.get(jn, 0.0)) for jn in jnames], dtype=np.float64)
            else:
                c_tmp = np.asarray(c_raw, dtype=np.float64)
                if c_tmp.ndim == 0:
                    c_arr = np.full(n_juncs, float(c_tmp), dtype=np.float64)
                else:
                    c_arr = c_tmp.ravel()
            if c_arr.shape != (n_juncs,) or not np.all(np.isfinite(c_arr)) or np.any(c_arr < 0.0):
                raise ValueError(
                    f"Variation {var_key!r}: Cjs_F must be non-negative and finite with shape {(n_juncs,)}."
                )

            pcap_raw = spec.get("p_cap", p_cap)
            if pcap_raw is None:
                pcap_arr = np.zeros((n_modes, n_juncs), dtype=np.float64)
            else:
                pcap_arr = np.asarray(pcap_raw, dtype=np.float64)
                if pcap_arr.ndim == 1 and n_juncs == 1 and pcap_arr.size == n_modes:
                    pcap_arr = pcap_arr.reshape(n_modes, 1)
                if pcap_arr.shape != (n_modes, n_juncs) or not np.all(np.isfinite(pcap_arr)):
                    raise ValueError(
                        f"Variation {var_key!r}: p_cap must have shape {(n_modes, n_juncs)}, got {pcap_arr.shape}."
                    )

            pm_abs = np.abs(p_arr)
            sm_arr = np.where(p_arr < 0.0, -1, 1).astype(np.int64)
            pcap_abs = np.abs(pcap_arr)

            if not pinfo_junctions:
                for j, jn in enumerate(jnames):
                    pinfo_junctions[jn] = Dict(Lj_henries=float(l_arr[j]), Cj_farads=float(c_arr[j]))
            if pinfo_mode_names is None and spec.get("mode_names", mode_names) is not None:
                pinfo_mode_names = list(spec.get("mode_names", mode_names))

            Ljs_s = pd.Series({jn: float(l_arr[j]) for j, jn in enumerate(jnames)}, dtype="float64")
            Cjs_s = pd.Series({jn: float(c_arr[j]) for j, jn in enumerate(jnames)}, dtype="float64")
            freqs_s = pd.Series({m: float(freqs_arr[m]) for m in range(n_modes)}, dtype="float64")
            Qs_s = pd.Series({m: float(q_arr[m]) for m in range(n_modes)}, dtype="float64")

            qm_raw = spec.get("Qm_coupling", Qm_coupling)
            diss_raw = spec.get("dissipatives", dissipatives) or {}
            spec_has_e = "energies" in spec and spec["energies"] is not None
            spec_has_ae = (
                "ansys_energies" in spec and spec["ansys_energies"] is not None
            )
            if spec_has_e and spec_has_ae:
                raise ValueError(
                    f"Variation {var_key!r}: pass either 'energies' or "
                    "'ansys_energies', not both."
                )
            if spec_has_e:
                energies_raw = spec["energies"]
            elif spec_has_ae:
                energies_raw = spec["ansys_energies"]
            else:
                energies_raw = top_energies or {}
            sols_raw = spec.get("sols", sols) or {}
            missing_energy_modes: List[int] = []

            Om = OrderedDict()
            Pm = OrderedDict()
            Pm_cap = OrderedDict()
            Sm = OrderedDict()
            Qm_coup = OrderedDict()
            SOL = OrderedDict()
            I_peak = OrderedDict()
            V_peak = OrderedDict()
            energies_out = OrderedDict()

            for m in range(n_modes):
                omega = 2.0 * np.pi * float(freqs_arr[m]) * 1e9
                Om[m] = pd.Series({"freq_GHz": float(freqs_arr[m])}, dtype="float64")
                Pm[m] = pd.Series({jn: float(pm_abs[m, j]) for j, jn in enumerate(jnames)}, dtype="float64")
                Pm_cap[m] = pd.Series({jn: float(pcap_abs[m, j]) for j, jn in enumerate(jnames)}, dtype="float64")
                Sm[m] = pd.Series({f"s_{jn}": int(sm_arr[m, j]) for j, jn in enumerate(jnames)}, dtype="int64")

                # Reconstruct gauge-consistent peak junction current & voltage for 1 J normalization
                i_row, v_row = OrderedDict(), OrderedDict()
                for j, jn in enumerate(jnames):
                    sgn = float(sm_arr[m, j])
                    i_mag = float(np.sqrt(2.0 * pm_abs[m, j] / l_arr[j]))
                    i_row[jn] = sgn * i_mag
                    v_row[jn] = sgn * omega * l_arr[j] * i_mag
                I_peak[m] = pd.Series(i_row, dtype="float64")
                V_peak[m] = pd.Series(v_row, dtype="float64")

                qc_row = OrderedDict()
                if isinstance(qm_raw, Mapping):
                    for qk, qv in qm_raw.items():
                        arr_q = np.asarray(qv, dtype=np.float64).ravel()
                        qc_row[str(qk)] = float(arr_q[m])
                elif qm_raw is not None:
                    q_mat = np.atleast_2d(np.asarray(qm_raw, dtype=np.float64))
                    for j, jn in enumerate(jnames):
                        col_idx = min(j, q_mat.shape[1] - 1)
                        qc_row[f"Q_coupling_{jn}"] = float(q_mat[m, col_idx])
                else:
                    for jn in jnames:
                        qc_row[f"Q_coupling_{jn}"] = float(q_arr[m])
                Qm_coup[m] = pd.Series(qc_row, dtype="float64")

                if m in energies_raw:
                    energies_out[m] = dict(energies_raw[m])
                    u_h = float(energies_out[m].get("U_H", max(1.0 - float(np.sum(pm_abs[m])), 0.0)))
                    u_e = float(energies_out[m].get("U_E", max(1.0 - float(np.sum(pcap_abs[m])), 0.0)))
                else:
                    missing_energy_modes.append(m)
                    u_h = float(max(1.0 - float(np.sum(pm_abs[m])), 0.0))
                    u_e = float(max(1.0 - float(np.sum(pcap_abs[m])), 0.0))
                    energies_out[m] = {
                        "U_E": u_e,
                        "U_H": u_h,
                        "U_tot_cap": 1.0,
                        "U_tot_ind": 1.0,
                        "U_norm": 1.0,
                    }

                sol_dict = {"U_H": u_h, "U_E": u_e}
                if m in sols_raw:
                    sol_dict.update({str(k): float(v) for k, v in sols_raw[m].items()})
                for dk, dv in diss_raw.items():
                    arr_d = np.asarray(dv, dtype=np.float64).ravel()
                    sol_dict[str(dk)] = float(arr_d[m])
                SOL[m] = pd.Series(sol_dict, dtype="float64")

            if missing_energy_modes and eff_renorm_pj:
                logger.info(
                    "QuantumAnalysis.from_arrays: no `energies` provided for "
                    "variation %r (modes %s); filling unit-ratio defaults so "
                    "renorm_pj=%r participation rescaling is a no-op. Pass "
                    "`energies` to enable energy-based rescaling (passing "
                    "U_H/U_E via `sols` does not affect rescaling), or pass "
                    "`renorm_pj=False` to disable it explicitly.",
                    var_key,
                    missing_energy_modes,
                    eff_renorm_pj,
                )

            vars_spec = spec.get("variables", variables) or {}
            hfss_vars = pd.Series(
                {
                    (str(k) if str(k).startswith("_") else f"_{k}"): v
                    for k, v in vars_spec.items()
                },
                dtype="object",
            )
            if hfss_vars.empty and len(specs_map) > 1:
                hfss_vars = pd.Series({"_variation": var_key}, dtype="object")

            var_res = Dict()
            var_res["Pm"] = pd.DataFrame(Pm).transpose()
            var_res["Pm_cap"] = pd.DataFrame(Pm_cap).transpose()
            var_res["Sm"] = pd.DataFrame(Sm).transpose()
            var_res["Om"] = pd.DataFrame(Om)
            var_res["sols"] = pd.DataFrame(SOL).transpose()
            var_res["Qm_coupling"] = pd.DataFrame(Qm_coup).transpose()
            var_res["Ljs"] = Ljs_s
            var_res["Cjs"] = Cjs_s
            var_res["Qs"] = Qs_s
            var_res["freqs_hfss_GHz"] = freqs_s
            var_res["hfss_variables"] = hfss_vars
            var_res["modes"] = list(range(n_modes))
            var_res["I_peak"] = pd.Series(I_peak)
            var_res["V_peak"] = pd.Series(V_peak)
            var_res["ansys_energies"] = energies_out
            var_res["mesh"] = spec.get("mesh", mesh)
            var_res["convergence"] = spec.get("convergence", convergence)
            var_res["convergence_f_pass"] = spec.get("convergence_f_pass", convergence_f_pass)
            results_all[var_key] = var_res

        pinfo = Dict(
            project_name=project_name,
            design_name=design_name,
            junctions=pinfo_junctions,
            ports=Dict(),
            mode_names=pinfo_mode_names,
            options=Dict(method_calc_P_mj=method_name),
        )
        data = Dict(project_info=pinfo, results=results_all)

        saved_path = None
        if data_filename is not None:
            saved_path = str(Path(data_filename))
            Path(saved_path).parent.mkdir(parents=True, exist_ok=True)
            with open(saved_path, "wb") as handle:
                pickle.dump(dict(project_info=dict(pinfo), results=dict(results_all)), handle)

        obj = cls.__new__(cls)
        obj._populate_from_data(
            data=data,
            data_filename=saved_path,
            variations=list(results_all.keys()),
            do_print_info=do_print_info,
            Res_hamil_filename=Res_hamil_filename,
            in_memory=(saved_path is None),
            renorm_pj=renorm_pj,
        )
        return obj

    @property
    def project_info(self):
        return self.data.project_info

    def print_info(self):
        logger.info("\t Differences in variations:")
        if len(self.hfss_vars_diff_idx) > 0:
            display(self._hfss_variables[self.hfss_vars_diff_idx])
        logger.info("")

    def get_vs_variable(self, swp_var, attr: str):
        """
        Convert the index of a dictionary that is stored here from
        variation number to variable value.

        Args:
            swp_var (str) :name of sweep variable in ansys
            attr: name of local attribute, eg.., 'ansys_energies'
        """
        # from collections import OrderedDict
        variable = self.get_variable_vs(swp_var)
        return OrderedDict(
            [
                (variable[variation], val)
                for variation, val in getattr(self, attr).items()
            ]
        )

    def get_variable_vs(self, swpvar, lv=None):
        """lv is list of variations (example ['0', '1']), if None it takes all variations
        swpvar is the variable by which to organize

        return:
        ordered dictionary of key which is the variation number and the magnitude
        of swaver as the item
        """
        ret = OrderedDict()
        if lv is None:
            for key, varz in self._hfss_variables.items():
                ret[key] = ureg.Quantity(varz["_" + swpvar]).magnitude
        else:
            try:
                for key in lv:
                    ret[key] = ureg.Quantity(
                        self._hfss_variables[key]["_" + swpvar]
                    ).magnitude
            except:
                logger.error("No such variation as %s", key)
        return ret

    def get_variable_value(self, swpvar, lv=None):

        var = self.get_variable_vs(swpvar, lv=lv)
        return [var[key] for key in var.keys()]

    def get_variations_of_variable_value(self, swpvar, value, lv=None):
        """A function to return all the variations in which one of the variables
        has a specific value lv is list of variations (example ['0', '1']),
        if None it takes all variations
        swpvar is a string and the name of the variable we wish to filter
        value is the value of swapvr in which we are interested

        returns lv - a list of the variations for which swavr==value
        """

        if lv is None:
            lv = self.variations

        ret = self.get_variable_vs(swpvar, lv=lv)

        lv = np.array(list(ret.keys()))[np.array(list(ret.values())) == value]

        # lv = lv_temp if not len(lv_temp) else lv
        if not (len(lv)):
            raise ValueError(
                "No variations have the variable-" + swpvar + "= {}".format(value)
            )

        return list(lv)

    def get_variation_of_multiple_variables_value(self, Var_dic, lv=None):
        """Filter variations by multiple variable values.

        See also ``get_variations_of_variable_value``.

        Args:
            Var_dic (dict): variable name → value to filter on.
            lv (list, optional): list of variations to search; defaults to all.

        Returns:
            tuple: (filtered_variations, description_string)
        """

        if lv is None:
            lv = self.variations

        var_str = None
        for key, var in Var_dic.items():
            lv = self.get_variations_of_variable_value(key, var, lv)
            if var_str is None:
                var_str = key + "= {}".format(var)
            else:
                var_str = var_str + " & " + key + "= {}".format(var)
        return lv, var_str

    def get_convergences_max_tets(self):
        """Index([u'Pass Number', u'Solved Elements', u'Max Delta Freq. %' ])"""
        ret = OrderedDict()
        for key, df in self.convergence.items():
            ret[key] = df["Solved Elements"].iloc[-1]
        return ret

    def get_convergences_tets_vs_pass(self, as_dataframe=True):
        """Index([u'Pass Number', u'Solved Elements', u'Max Delta Freq. %' ])"""
        ret = OrderedDict()
        for key, df in self.convergence.items():
            s = df["Solved Elements"]
            s = s.reset_index().dropna().set_index("Pass Number")
            # s.index = df['Pass Number']
            ret[key] = s

        if as_dataframe:
            ret = pd.concat(ret)
            ret = ret.unstack(0)["Solved Elements"]

        return ret

    def get_convergences_max_delta_freq_vs_pass(self, as_dataframe=True):
        """Index([u'Pass Number', u'Solved Elements', u'Max Delta Freq. %' ])"""
        KEY = "Max Delta Freq. %"

        ret = OrderedDict()
        for key, df in self.convergence.items():
            s = df[KEY]
            s = s.reset_index().dropna().set_index("Pass Number")
            # s.index = df['Pass Number']
            ret[key] = s

        if as_dataframe:
            ret = pd.concat(ret)
            ret = ret.unstack(0)[KEY]

        return ret

    def get_mesh_tot(self):
        ret = OrderedDict()
        for key, m in self.mesh_stats.items():
            ret[key] = m["Num Tets  "].sum()
        return ret

    def get_Ejs(self, variation):
        """EJs in GHz
        See calcs.convert
        """
        Ljs = self.Ljs[variation]
        Ejs = fluxQ**2 / Ljs / Planck * 10**-9
        return Ejs

    def get_Ecs(self, variation):
        """ECs in GHz
        Returns as pandas series
        """
        Cs = self.Cjs[variation]
        return Convert.Ec_from_Cs(Cs, units_in="F", units_out="GHz")

    def analyze_all_variations(
        self,
        variations: List[str] = None,
        analyze_previous: bool = False,
        batch: bool = False,
        **kwargs,
    ):
        """Run :meth:`analyze_variation` for every variation and save results.

        Parameters
        ----------
        variations : list of str, optional
            Variation labels to analyse (e.g. ``['0', '1', '3']``).
            Defaults to all variations loaded from the data file.
        analyze_previous : bool, optional
            If ``False`` (default), skip variations whose results are already
            stored in ``self.results``.  Set to ``True`` to recompute everything.
        batch : bool, optional
            If ``True``, run all variations in a single batched accelerator
            call (using ``solver="jax"`` by default or ``solver="cupy"`` if
            specified) via :mod:`pyEPR.solvers` before storing each variation.
            Default ``False``.
        ``**kwargs``
            Forwarded directly to :meth:`analyze_variation` — e.g.
            ``cos_trunc``, ``fock_trunc``, ``modes``, ``junctions``,
            ``use_full_cos``, ``solver``.

        Returns
        -------
        OrderedDict
            Mapping of variation label → result dict (same structure as the
            return value of :meth:`analyze_variation`).

        Note
        ----
        Results are automatically saved to disk after all variations are
        processed via :meth:`HamiltonianResultsContainer.save`.
        """

        result = OrderedDict()

        if variations is None:
            variations = self.variations

        if batch:
            to_run = [
                v for v in variations
                if analyze_previous or (v not in self.results.keys())
            ]
            for v in variations:
                if v not in to_run:
                    result[v] = self.results[v]
            if to_run:
                solver_name = kwargs.get("solver", "jax")
                if solver_name == "auto":
                    solver_name = "jax"
                fock_trunc = kwargs.get("fock_trunc")
                cos_trunc = kwargs.get("cos_trunc")
                use_full_cos = kwargs.get("use_full_cos", False)
                modes = kwargs.get("modes")
                junctions = kwargs.get("junctions")
                print_result = kwargs.get("print_result", False)
                junc_arg = (junctions,) if isinstance(junctions, int) else junctions

                freqs_b, ljs_b, phi_b, pre_meta = [], [], [], []
                for v in to_run:
                    mode_sel = list(range(self.n_modes)) if modes is None else modes
                    PJ, _, Om, EJ, PHI_zpf, PJ_cap, _ = self.get_epr_base_matrices(v)
                    fv = self.freqs_hfss[v].values[mode_sel]
                    ljv = self.Ljs[v].values
                    if junc_arg is not None:
                        ljv = ljv[junc_arg,]
                        PJ = PJ[:, junc_arg]
                        EJ = EJ[:, junc_arg][junc_arg, :]
                        PHI_zpf = PHI_zpf[:, junc_arg]
                        PJ_cap = PJ_cap[:, junc_arg]
                    if modes is not None:
                        PJ = PJ[mode_sel, :]
                        Om = Om[mode_sel, :][:, mode_sel]
                        PHI_zpf = PHI_zpf[mode_sel, :]
                        PJ_cap = PJ_cap[mode_sel, :]
                    chi_o1 = 0.25 * Om @ PJ @ inv(EJ) @ PJ.T @ Om * 1000.0
                    f1s = np.diag(Om) - 0.5 * np.asarray(chi_o1.sum(1)).ravel() / 1000.0
                    chi_o1 = divide_diagonal_by_2(chi_o1)
                    freqs_b.append(fv)
                    ljs_b.append(ljv.astype(float))
                    phi_b.append(PHI_zpf)
                    pre_meta.append((v, mode_sel, PJ, PHI_zpf, chi_o1, f1s))

                run_nd = fock_trunc is not None and (
                    cos_trunc is not None or use_full_cos
                )
                if run_nd:
                    if solver_name == "jax":
                        from .solvers.jax_solver import batch_epr_diagonalization

                        f_nd_b, chi_nd_b = batch_epr_diagonalization(
                            freqs_b,
                            ljs_b,
                            phi_b,
                            cos_trunc=cos_trunc if cos_trunc is not None else 8,
                            fock_trunc=fock_trunc,
                            use_full_cos=use_full_cos,
                        )
                    elif solver_name == "cupy":
                        from .solvers.cupy_solver import batch_cupy_epr_diagonalization

                        f_nd_b, chi_nd_b = batch_cupy_epr_diagonalization(
                            freqs_b,
                            ljs_b,
                            phi_b,
                            cos_trunc=cos_trunc if cos_trunc is not None else 8,
                            fock_trunc=fock_trunc,
                            use_full_cos=use_full_cos,
                        )
                    else:
                        raise ValueError(
                            f"batch=True supports solver='jax' or 'cupy'; got {solver_name!r}."
                        )
                else:
                    f_nd_b = [None] * len(to_run)
                    chi_nd_b = [None] * len(to_run)

                for idx_v, (v, mode_sel, PJ, PHI_zpf, chi_o1, f1s) in enumerate(pre_meta):
                    res_v = OrderedDict()
                    res_v["f_0"] = self.freqs_hfss[v][mode_sel] * 1e3
                    res_v["f_1"] = pd.Series(f1s) * 1e3
                    res_v["f_ND"] = pd.Series(f_nd_b[idx_v]) * 1e-6 if f_nd_b[idx_v] is not None else pd.Series(dtype="float64")
                    res_v["chi_O1"] = pd.DataFrame(chi_o1)
                    res_v["chi_ND"] = pd.DataFrame(chi_nd_b[idx_v])
                    res_v["ZPF"] = PHI_zpf
                    res_v["Pm_normed"] = PJ
                    res_v["Pm_raw"] = self.PM[v]
                    _temp = self._get_participation_normalized(
                        v, _renorm_pj=self._renorm_pj, print_=print_result
                    )
                    res_v["_Pm_norm"] = _temp["Pm_norm"][mode_sel]
                    res_v["_Pm_cap_norm"] = _temp["Pm_cap_norm"][mode_sel]
                    res_v["hfss_variables"] = self._hfss_variables[v]
                    res_v["Ljs"] = self.Ljs[v]
                    res_v["Cjs"] = self.Cjs[v]
                    res_v["Q_coupling"] = self.Qm_coupling[v]
                    res_v["Qs"] = self.Qs[v][mode_sel] if hasattr(self.Qs[v], "__getitem__") else self.Qs[v]
                    res_v["sol"] = self.sols[v]
                    res_v["fock_trunc"] = fock_trunc
                    res_v["cos_trunc"] = cos_trunc
                    self.results[v] = res_v
                    result[v] = res_v
                    if print_result:
                        self.print_variation(v)
                        self.print_result(res_v)
            self.results.save()
            return result

        for variation in variations:
            if (not analyze_previous) and (variation in self.results.keys()):
                result[variation] = self.results[variation]
            else:
                result[variation] = self.analyze_variation(variation, **kwargs)

        self.results.save()

        return result

    def _get_ansys_total_energies(self, variation):
        res = {}
        for getkey in ["U_tot_cap", "U_tot_ind", "U_H", "U_E", "U_norm"]:
            res[getkey] = pd.Series(
                {
                    mode: self.ansys_energies[variation][mode][getkey]
                    for mode in self.ansys_energies[variation]
                }
            )
        df = pd.DataFrame(res)
        df.index.name = "modes"
        return df

    def _get_participation_normalized(self, variation, _renorm_pj=None, print_=False):
        """
        Get normalized Pmj Matrix

        Return DataFrame object for PJ
        """
        if _renorm_pj is None:
            _renorm_pj = self._renorm_pj

        # Columns are junctions; rows are modes
        Pm = self.PM[variation].copy()  # EPR matrix DataFrame

        # EPR matrix for capacitor DataFrame
        Pm_cap = self.PM_cap[variation].copy()

        if _renorm_pj:  # just non False

            # Renormalize
            # Should we still do this when Pm_glb_sum is very small
            # s = self.sols[variation]
            # sum of participation energies as calculated by global UH and UE
            # U_mode = s['U_E'] # peak mode energy; or U bar as i denote it sometimes
            # We need to add the capacitor here, and maybe take the mean of that

            energies = self._get_ansys_total_energies(variation)

            U_mode = (energies["U_tot_cap"] + energies["U_tot_ind"]) / 2.0
            U_diff = abs(energies["U_tot_cap"] - energies["U_tot_ind"]) / U_mode
            if np.any(U_diff > 0.15):
                logger.error(
                    f"WARNING: U_tot_cap-U_tot_ind / mean = {np.max(np.abs(U_diff))*100:.1f}% is > 15%. \
                    \nIs the simulation converged? Proceed with caution"
                )

            # global sums of participations
            Pm_glb_sum = abs((U_mode - energies["U_H"]) / U_mode)
            Pm_cap_glb_sum = abs((U_mode - energies["U_E"]) / U_mode)

            # norms
            Pm_norm = Pm_glb_sum / Pm.sum(axis=1)
            Pm_cap_norm = Pm_cap_glb_sum / Pm_cap.sum(axis=1)
            # this is not the correct scaling yet! WARNING. Factors of 2 laying around too
            # these numbers are a bit all over the place for now. very small

            if _renorm_pj == True or _renorm_pj == 1:
                idx = Pm > -1e6  # everywhere scale
                idx_cap = Pm_cap > -1e6
            elif _renorm_pj == 2:
                idx = Pm > 0.15  # Mask for where to scale
                idx_cap = Pm_cap > 0.15
            else:
                raise NotImplementedError(
                    "Unknown _renorm_pj argument or config values!"
                )

            if print_:
                logger.debug("Pm_norm=\n%s\n", Pm_norm)
                logger.debug("Pm_norm idx =\n%s", idx)

            Pm[idx] = Pm[idx].mul(Pm_norm, axis=0)
            Pm_cap[idx_cap] = Pm_cap[idx_cap].mul(Pm_cap_norm, axis=0)
            # Pm = Pm.mul(Pm_norm, axis=0)
            # Pm_cap = Pm_cap.mul(Pm_cap_norm, axis=0)

        else:
            Pm_norm = pd.Series(1.0, index=Pm.index, dtype="float64")
            Pm_cap_norm = pd.Series(1.0, index=Pm_cap.index, dtype="float64")
            idx = None
            idx_cap = None
            if print_:
                logger.debug("NO renorm!")

        if np.any(Pm < 0.0):
            print_color(
                "  ! Warning:  Some p_mj was found <= 0. This is probably a numerical error,'\
                'or a super low-Q mode.  We will take the abs value.  Otherwise, rerun with more precision,'\
                'inspect, and do due diligence.)"
            )
            logger.warning("Participation matrix with negative values:\n%s", Pm)
            Pm = np.abs(Pm)

        return {
            "PJ": Pm,
            "Pm_norm": Pm_norm,
            "PJ_cap": Pm_cap,
            "Pm_cap_norm": Pm_cap_norm,
            "idx": idx,
            "idx_cap": idx_cap,
        }

    def get_epr_base_matrices(self, variation, _renorm_pj=None, print_=False):
        r"""
        Return the key matrices used in the EPR method for analytic calculations.

        All as matrices
            :PJ: Participation matrix, p_mj
            :SJ: Sign matrix, s_mj
            :Om: Omega_mm matrix (in GHz) (\hbar = 1) Not radians.
            :EJ: E_jj matrix of Josephson energies (in same units as hbar omega matrix)
            :PHI_zpf: ZPFs in units of \phi_0 reduced flux quantum
            :PJ_cap: capacitive participation matrix

            Return all as *np.array*
                PM, SIGN, Om, EJ, Phi_ZPF
        """
        # TODO: supersede by Convert.ZPF_from_EPR

        res = self._get_participation_normalized(
            variation, _renorm_pj=_renorm_pj, print_=print_
        )

        PJ = np.array(res["PJ"])
        PJ_cap = np.array(res["PJ_cap"])

        # Sign bits
        SJ = np.array(self.SM[variation])  # DataFrame
        #  Frequencies of HFSS linear modes.
        #  Input in dataframe but of one line. Output nd array
        Om = np.diagflat(self.OM[variation].values)  # GHz
        # Junction energies
        EJ = np.diagflat(self.get_Ejs(variation).values)  # GHz
        Ec = np.diagflat(self.get_Ecs(variation).values)  # GHz

        for x in ("PJ", "SJ", "Om", "EJ"):
            logger.debug(f"{x}=")
            logger.debug(locals()[x])

        PHI_zpf = CalcsBasic.epr_to_zpf(PJ, SJ, Om, EJ)
        n_zpf = CalcsBasic.epr_cap_to_nzpf(PJ_cap, SJ, Om, Ec)

        return PJ, SJ, Om, EJ, PHI_zpf, PJ_cap, n_zpf  # All as np.array

    def analyze_variation(
        self,
        variation: str,
        cos_trunc: int = None,
        fock_trunc=None,
        print_result: bool = True,
        junctions: List = None,
        modes: List = None,
        use_full_cos: bool = False,
        solver: str = "auto",
        non_linear_potential=None,
    ):
        """Compute the quantum Hamiltonian parameters for a single variation.

        This is the core analysis method.  It extracts EPR participation matrices
        from the stored data, applies perturbation theory, and optionally performs
        numerical diagonalization.

        Parameters
        ----------
        variation : str
            Variation label (e.g. ``'0'``, ``'3'``).
        cos_trunc : int, optional
            Cosine Taylor expansion order for the Josephson nonlinearity.
            Typical values: 4–8.  Must be set together with ``fock_trunc`` to
            enable numerical diagonalization; if either is ``None``, only
            perturbation-theory results are computed.  Ignored when
            ``use_full_cos=True``.
        fock_trunc : int or sequence of int, optional
            Fock space truncation (number of levels per mode, or a per-mode
            sequence of length ``len(modes)``).  Typical values: 5–10.
        print_result : bool, optional
            Print a formatted summary table of results.  Defaults to ``True``.
        junctions : list, optional
            Subset of junction indices or labels to include.
            Defaults to all junctions.
        modes : list, optional
            Subset of mode indices to include (e.g. ``[0, 4]`` for modes 0 and 4
            of a 5-mode simulation).  **Must match the indices used in**
            ``do_EPR_analysis`` — the DataFrame index retains the original mode
            numbers, not a zero-based re-index.  Defaults to all modes.
        use_full_cos : bool, optional
            If ``True``, use the exact cosine correction
            ``cos(φ) - 1 + φ²/2`` instead of the truncated Taylor
            series.  Recommended for strongly anharmonic circuits such as
            **fluxonium**, where large zero-point phase fluctuations (φ_zpf ≳ 1)
            make the low-order expansion inaccurate.  Default ``False``.
        solver : {"auto", "dvr", "qutip", "jax", "cupy", "schrieffer_wolff"}, optional
            Eigensolver backend passed to
            :func:`~pyEPR.calcs.back_box_numeric.epr_numerical_diagonalization`.
            Default ``"auto"``.
        non_linear_potential : callable or sequence of callable, optional
            Optional custom nonlinear potential forwarded to
            :func:`~pyEPR.calcs.back_box_numeric.epr_numerical_diagonalization`.

        Returns
        -------
        dict
            Contains at minimum:

            * ``f_0`` — HFSS bare eigenmode frequencies [GHz].
            * ``f_1`` — First-order PT dressed frequencies [MHz].
            * ``f_ND`` — Numerically diagonalized dressed frequencies [MHz];
              ``None`` if ``cos_trunc``/``fock_trunc`` not provided.
            * ``chi_O1`` — Analytic χ matrix [MHz] (diagonal = anharmonicity,
              off-diagonal = cross-Kerr).
            * ``chi_ND`` — Numerically diagonalized χ matrix [MHz]; ``None``
              if numerical diagonalization was not requested.
        """

        # ensuring proper matrix dimensionality when slicing
        junctions = (junctions,) if type(junctions) is int else junctions

        analyzed = self.PM[variation].index  # HFSS mode number of each row
        if modes is None:
            modes = list(analyzed)
        rows = [analyzed.get_loc(m) for m in modes]

        tmp_n_modes = self.n_modes
        tmp_modes = self.modes[variation]
        self.n_modes = len(modes)
        self.modes[variation] = modes

        if (fock_trunc is None) or (
            cos_trunc is None and not use_full_cos and non_linear_potential is None
        ):
            fock_trunc = cos_trunc = None

        if print_result:
            logger.info(". " * 40)
            logger.info("Variation %s", variation)
        else:
            logger.info("Variation %s", variation)

        # Get matrices
        PJ, SJ, Om, EJ, PHI_zpf, PJ_cap, n_zpf = self.get_epr_base_matrices(variation)
        freqs_hfss = self.freqs_hfss[variation].values[(modes)]
        Ljs = self.Ljs[variation].values

        # reduce matrices to only include certain modes/junctions
        if junctions is not None:
            Ljs = Ljs[
                junctions,
            ]
            PJ = PJ[:, junctions]
            SJ = SJ[:, junctions]
            EJ = EJ[:, junctions][junctions, :]
            PHI_zpf = PHI_zpf[:, junctions]
            PJ_cap = PJ_cap[:, junctions]

        PJ = PJ[rows, :]
        SJ = SJ[rows, :]
        Om = Om[rows, :][:, rows]
        PHI_zpf = PHI_zpf[rows, :]
        PJ_cap = PJ_cap[rows, :]

        # Analytic 4-th order
        CHI_O1 = 0.25 * Om @ PJ @ inv(EJ) @ PJ.T @ Om * 1000.0  # MHz
        f1s = (
            np.diag(Om) - 0.5 * np.ndarray.flatten(np.array(CHI_O1.sum(1))) / 1000.0
        )  # 1st order PT expect freq to be dressed down by alpha
        CHI_O1 = divide_diagonal_by_2(CHI_O1)  # Make the diagonals alpha

        # Numerical diag
        if fock_trunc is not None and (
            cos_trunc is not None or use_full_cos or non_linear_potential is not None
        ):
            f1_ND, CHI_ND = epr_numerical_diagonalization(
                freqs_hfss,
                Ljs,
                PHI_zpf,
                cos_trunc=cos_trunc,
                fock_trunc=fock_trunc,
                use_full_cos=use_full_cos,
                non_linear_potential=non_linear_potential,
                solver=solver,
            )
        else:
            f1_ND, CHI_ND = None, None

        result = OrderedDict()
        result["f_0"] = (
            self.freqs_hfss[variation][modes] * 1e3
        )  # MHz - obtained directly from HFSS
        result["f_1"] = pd.Series(f1s) * 1e3  # MHz
        result["f_ND"] = pd.Series(f1_ND) * 1e-6  # MHz
        result["chi_O1"] = pd.DataFrame(CHI_O1)
        result["chi_ND"] = pd.DataFrame(CHI_ND)  # why dataframe?
        result["ZPF"] = PHI_zpf
        result["Pm_normed"] = PJ
        try:
            result["Pm_raw"] = self.PM[variation][self.PM[variation].columns[0]][
                modes
            ]  # TODO change the columns to junctions
        except:
            result["Pm_raw"] = self.PM[variation]
        _temp = self._get_participation_normalized(
            variation, _renorm_pj=self._renorm_pj, print_=print_result
        )
        result["_Pm_norm"] = _temp["Pm_norm"][modes]
        result["_Pm_cap_norm"] = _temp["Pm_cap_norm"][modes]

        # just propagate
        result["hfss_variables"] = self._hfss_variables[variation]
        result["Ljs"] = self.Ljs[variation]
        result["Cjs"] = self.Cjs[variation]
        try:
            _qm = self.Qm_coupling[variation]
            result["Q_coupling"] = _qm.loc[
                modes, _qm.columns[junctions]
            ]  # TODO change the columns to junctions
        except:
            result["Q_coupling"] = self.Qm_coupling[variation]

        try:
            _qs_cols = self.PM[variation].columns[junctions]
            result["Qs"] = self.Qs[variation].loc[
                modes, _qs_cols
            ]  # TODO change the columns to junctions
        except:
            result["Qs"] = self.Qs[variation][modes]

        result["sol"] = self.sols[variation]

        result["fock_trunc"] = fock_trunc
        result["cos_trunc"] = cos_trunc

        self.results[variation] = result
        self.results.save()

        if print_result:
            self.print_variation(variation)
            self.print_result(result)

        self.n_modes = tmp_n_modes  # TODO is this smart should consider defining the modes of interest in the initialisation of the quantum object
        self.modes[variation] = tmp_modes
        return result

    def full_report_variations(self, var_list: list = None):
        """see full_variation_report"""
        if var_list is None:
            var_list = self.variations
        for variation in var_list:
            self.full_variation_report(variation)

    def full_variation_report(self, variation):
        """
        prints the results and parameters of a specific variation

        Parameters
        ----------
        variation : int or str
            the variation to be printed .

        Returns
        -------
        None.

        """
        self.print_variation(variation)

        self.print_result(variation)

    def print_variation(self, variation):
        """
        Utility reporting function
        """
        if isinstance(variation, int):
            variation = str(variation)

        if len(self.hfss_vars_diff_idx) > 0:
            logger.info("*** Different parameters")
            display(self._hfss_variables[self.hfss_vars_diff_idx][variation])

        logger.info("*** P (participation matrix, not normlz.)\n%s", self.PM[variation])
        logger.info("*** S (sign-bit matrix)\n%s", self.SM[variation])

    def print_result(self, result):
        """
        Utility reporting function
        """
        if type(result) is str or type(result) is int:
            result = self.results[str(result)]

        pritm = lambda x, frmt="{:9.2g}": print_matrix(x, frmt=frmt)

        logger.info("*** P (participation matrix, normalized.)\n%s", pritm(result["Pm_normed"]))
        logger.info(
            "*** Chi matrix O1 PT (MHz) — diag: anharmonicity, off-diag: cross-Kerr\n%s",
            pritm(result["chi_O1"], "{:9.3g}"),
        )
        logger.info("*** Chi matrix ND (MHz)\n%s", pritm(result["chi_ND"], "{:9.3g}"))
        logger.info("*** Frequencies O1 PT (MHz)\n%s", result["f_1"])
        logger.info("*** Frequencies ND (MHz)\n%s", result["f_ND"])
        logger.info("*** Q_coupling\n%s", result["Q_coupling"])

    def plotting_dic_x(self, Var_dic, var_name):
        dic = {}

        if (len(Var_dic.keys()) + 1) == self.Num_hfss_vars_diff_idx:
            lv, lv_str = self.get_variation_of_multiple_variables_value(Var_dic)
            dic["label"] = lv_str
            dic["x_label"] = var_name
            dic["x"] = self.get_variable_value(var_name, lv=lv)
        else:
            raise ValueError("more than one hfss variable changes each time")

        return lv, dic

    # Does not seem used. What is Var_dic and var_name going to?
    # def plotting_dic_data(self, Var_dic, var_name, data_name):
    #   lv, dic = self.plotting_dic_x()
    #    dic['y_label'] = data_name

    def plot_results(self, result, Y_label, variable, X_label, variations: list = None):
        # TODO?
        pass

    def plot_hamiltonian_results(
        self,
        swp_variable: str = "variation",
        variations: list = None,
        fig=None,
        x_label: str = None,
        fixed_variables: Optional[Dict] = None,
    ):
        """Plot Hamiltonian parameters (frequencies, anharmonicities, χ) versus a sweep variable.

        Produces a 2×2 grid of subplots: bare and dressed frequencies, χ matrix,
        and quality factors.  Supports multi-variable HFSS sweeps via
        ``fixed_variables`` filtering or automatic grouping by secondary swept
        parameters.

        Parameters
        ----------
        swp_variable : str, optional
            Name of the HFSS variable swept (e.g. ``'Lj_alice'``).  Use
            ``'variation'`` (default) to plot against the variation index.
        variations : list of str, optional
            Subset of variations to include.  Defaults to all analyzed variations.
        fig : matplotlib.figure.Figure, optional
            Existing figure to draw into.  If ``None``, a new figure is created.
        x_label : str, optional
            X-axis label.  Defaults to ``swp_variable``.
        fixed_variables : dict, optional
            Pin secondary sweep variables to specific values when plotting a
            multi-variable sweep, e.g. ``{'gap': '20um'}``.

        Returns
        -------
        tuple
            ``(fig, axs)`` — the matplotlib Figure and 2×2 array of Axes.
        """
        x_label = x_label or swp_variable

        # Create figure and axes
        if not fig:
            fig, axs = plt.subplots(2, 2, figsize=(10, 6))
        else:
            axs = fig.axs

        ############################################################################
        # Axis: Frequencies
        def _sort_numeric(df):
            numeric = pd.to_numeric(df.index, errors="coerce")
            if numeric.notna().all():
                return df.iloc[np.argsort(numeric)]
            return df.sort_index()

        # Resolve variations filter and check for secondary swept variables (Issue #56)
        base_vars = list(self.results.keys()) if variations is None else list(variations)
        if fixed_variables:
            base_vars = self.results._filter_variations_by_fixed(
                base_vars, fixed_variables
            )
            if not base_vars:
                raise ValueError(
                    f"No variations match fixed_variables={fixed_variables!r}."
                )

        var_slices = [(None, base_vars)]
        if swp_variable != "variation" and len(base_vars) > 1:
            # Check if swp_variable takes duplicate physical values across base_vars
            swp_keys, swp_numeric = self.results._resolve_sweep_keys(
                base_vars, swp_variable
            )
            has_dups = False
            for i, k_i in enumerate(swp_keys):
                for k_j in swp_keys[:i]:
                    if swp_numeric:
                        if np.isclose(
                            k_i, k_j, rtol=1e-9, atol=1e-12 if k_j == 0.0 else 0.0
                        ):
                            has_dups = True
                            break
                    elif k_i == k_j:
                        has_dups = True
                        break
                if has_dups:
                    break
            if has_dups:
                # Group by remaining varying HFSS variables (unit-aware so
                # equivalent values like "20um" and "0.02mm" share a slice).
                all_hvar_keys = (
                    list(self._hfss_variables.index)
                    if hasattr(self._hfss_variables, "index")
                    else list(self.results[base_vars[0]]["hfss_variables"].keys())
                )
                other_canonical = {}
                for k in all_hvar_keys:
                    if k.lstrip("_") == swp_variable:
                        continue
                    reps = []
                    per_var_label = {}
                    for v in base_vars:
                        rv = self.results[v]["hfss_variables"].get(k, "")
                        matched_lbl = None
                        for rep_val, rep_lbl in reps:
                            if self.results._var_values_equal(rv, rep_val):
                                matched_lbl = rep_lbl
                                break
                        if matched_lbl is None:
                            matched_lbl = str(rv)
                            reps.append((rv, matched_lbl))
                        per_var_label[v] = matched_lbl
                    if len(reps) > 1:
                        other_canonical[k] = per_var_label

                grouped: "OrderedDict[Tuple, List[str]]" = OrderedDict()
                for v in base_vars:
                    sig = tuple(
                        (ok.lstrip("_"), per_var[v])
                        for ok, per_var in other_canonical.items()
                    )
                    grouped.setdefault(sig, []).append(v)
                var_slices = [
                    (
                        ", ".join(f"{k}={val}" for k, val in sig) if sig else None,
                        sub_vars,
                    )
                    for sig, sub_vars in grouped.items()
                ]

        first_slice = True
        for slice_label, slice_vars in var_slices:
            f0 = _sort_numeric(
                self.results.get_frequencies_HFSS(
                    variations=slice_vars, vs=swp_variable
                ).transpose()
            )
            f1 = _sort_numeric(
                self.results.get_frequencies_O1(
                    variations=slice_vars, vs=swp_variable
                ).transpose()
            )
            f_ND = _sort_numeric(
                self.results.get_frequencies_ND(
                    variations=slice_vars, vs=swp_variable
                ).transpose()
            )
            # changed by Asaf from f0 as not all modes are always analyzed
            mode_idx = list(f1.columns)
            n_modes = len(mode_idx)

            ax = axs[0, 0]
            if first_slice:
                ax.set_title("Modal frequencies (MHz)")

            # TODO: should move these kwargs to the config
            cmap = cmap_discrete(n_modes)
            kw = dict(ax=ax, color=cmap, legend=False, lw=0, ms=0)

            # Choose which freq should have the solid line drawn with it. ND if present, else f1
            if f_ND.empty:
                plt_me_line = f1
                markerf1 = "o"
            else:
                plt_me_line = f_ND
                markerf1 = "."

                # plot the ND as points if present
                f_ND.plot(**{**kw, **dict(marker="o", ms=4, zorder=30)})

            f0.plot(**{**kw, **dict(marker="x", ms=2, zorder=10)})
            f1.plot(**{**kw, **dict(marker=markerf1, ms=4, zorder=20)})
            plt_me_line.plot(**{**kw, **dict(lw=1, alpha=0.6, color="grey")})

            ########################################################################
            # Axis: Quality factors
            Qs = self.get_quality_factors(
                swp_variable=swp_variable, variations=slice_vars
            )
            Qs = _sort_numeric(Qs.transpose())

            ax = axs[1, 0]
            if first_slice:
                ax.set_title("Quality factors")
            Qs.plot(
                ax=ax,
                lw=0,
                marker=markerf1,
                ms=4,
                legend=first_slice,
                zorder=20,
                color=cmap,
            )
            Qs.plot(ax=ax, lw=1, alpha=0.2, color="grey", legend=False)

            Qs_val = np.isinf(Qs.to_numpy())
            Qs_inf = Qs_val.sum()
            if not (len(Qs) == 0 or Qs_inf > 0):
                ax.set_yscale("log")

            ########################################################################
            # Axis: Alpha and chi
            if first_slice:
                axs[0][1].set_title("Anharmonicities (MHz)")
                axs[1][1].set_title("Cross-Kerr frequencies (MHz)")

            def plot_chi_alpha(chi, primary, _label=slice_label, _mode_idx=mode_idx, _cmap=cmap):
                """Plot diagonal anharmonicities and off-diagonal cross-Kerr elements."""
                idx = pd.IndexSlice
                kw1 = dict(lw=0, ms=4, marker="o" if primary else "x")
                kw2 = dict(lw=1, alpha=0.2, color="grey", label="_nolegend_")
                # ------------------------
                # Plot anharmonicity
                ax_a = axs[0, 1]
                for i, mode in enumerate(_mode_idx):
                    alpha = _sort_numeric(chi.loc[idx[:, mode], mode].unstack(1)).iloc[
                        :, 0
                    ]
                    lbl = (
                        f"{mode} ({_label})"
                        if (_label and primary)
                        else (str(mode) if primary else "_nolegend_")
                    )
                    alpha.plot(ax=ax_a, label=lbl, color=_cmap[i], **kw1)
                    if primary:
                        alpha.plot(ax=ax_a, **kw2)

                # ------------------------
                # Plot chi
                ax_c = axs[1, 1]
                for mode in _mode_idx:
                    for i, mode2 in enumerate(_mode_idx):
                        if int(mode2) > int(mode):
                            chi_element = _sort_numeric(
                                chi.loc[idx[:, mode], mode2].unstack(1)
                            ).iloc[:, 0]
                            lbl = f"{mode},{mode2}" + (
                                f" ({_label})" if _label else ""
                            )
                            chi_element.plot(
                                ax=ax_c,
                                label=lbl if primary else "_nolegend_",
                                color=_cmap[i],
                                **kw1,
                            )
                            if primary:
                                chi_element.plot(ax=ax_c, **kw2)

            chiO1 = self.get_chis(
                variations=slice_vars, swp_variable=swp_variable, numeric=False
            )
            chiND = self.get_chis(
                variations=slice_vars, swp_variable=swp_variable, numeric=True
            )

            use_ND = not np.any(
                [self.results[k]["fock_trunc"] is None for k in slice_vars]
            )
            if use_ND:
                plot_chi_alpha(chiND, True)
                plot_chi_alpha(chiO1, False)
            else:
                plot_chi_alpha(chiO1, True)

            first_slice = False

        legend_translucent(axs[0][1], leg_kw=dict(fontsize=7, title="Mode"))
        legend_translucent(axs[1][1], leg_kw=dict(fontsize=7))

        for ax1 in axs:
            for ax in ax1:
                ax.set_xlabel(x_label)

        # Wrap up
        fig.tight_layout()

        return fig, axs

    # Below are functions introduced in v0.8 and newer

    def report_results(self, swp_variable="variation", numeric=True):
        """
        Report in table form the results in a markdown friendly way in Jupyter notebook
        using the pandas interface.
        """

        with pd.option_context("display.precision", 2):
            display(Markdown(("#### Mode frequencies (MHz)")))
            display(Markdown(("###### Numerical diagonalization")))
            display(self.get_frequencies(swp_variable=swp_variable, numeric=numeric))

            display(Markdown(("#### Kerr Non-linear coefficient table (MHz)")))
            display(Markdown(("###### Numerical diagonalization")))
            display(self.get_chis(swp_variable=swp_variable, numeric=numeric))

    def get_chis(
        self,
        swp_variable="variation",
        numeric=True,
        variations: list = None,
        m=None,
        n=None,
        fixed_variables: Optional[Dict] = None,
    ):
        """Return the chi (Kerr / cross-Kerr) matrix as a multi-index DataFrame.

        The diagonal entries are anharmonicities (self-Kerr); the off-diagonal
        entries are cross-Kerr couplings between mode pairs.

        Parameters
        ----------
        swp_variable : str, optional
            Sweep variable for the outer index (default: ``"variation"``).
        numeric : bool, optional
            If ``True`` (default) use numerically diagonalized chi (``chi_ND``);
            if ``False`` use first-order perturbation theory (``chi_O1``).
        variations : list of str, optional
            Subset of variation keys. ``None`` returns all.
        m : int or str, optional
            Row mode label. If both *m* and *n* are given, return only the
            chi element between modes *m* and *n* as a Series vs sweep variable.
        n : int or str, optional
            Column mode label. See *m*.
        fixed_variables : dict, optional
            Pin secondary sweep variables when slicing a multi-variable sweep.

        Returns
        -------
        pandas.DataFrame or pandas.Series
            Multi-index DataFrame ``(swp_variable, mode_row) × mode_col`` when
            *m* and *n* are ``None``; a 1-D Series vs sweep variable when both
            are specified.

        Examples
        --------
        >>> chi = epra.get_chis()                     # full matrix, all variations
        >>> chi_01 = epra.get_chis(m=0, n=1)          # mode-0 / mode-1 cross-Kerr
        >>> chi_Lj = epra.get_chis(swp_variable='Lj') # sweep over Lj
        """
        label = "chi_ND" if numeric else "chi_O1"
        df = pd.concat(
            self.results.vs_variations(
                label,
                vs=swp_variable,
                variations=variations,
                fixed_variables=fixed_variables,
            ),
            names=[swp_variable],
        )

        if m is None and n is None:
            return df
        else:
            s = df.loc[pd.IndexSlice[:, m], n].unstack(1)[m]
            return s

    def get_frequencies(
        self,
        swp_variable="variation",
        numeric=True,
        variations: list = None,
        fixed_variables: Optional[Dict] = None,
    ):
        """Return mode frequencies as a DataFrame indexed by mode, columns by sweep variable.

        Parameters
        ----------
        swp_variable : str, optional
            Name of the sweep variable to use as column labels. ``"variation"``
            (default) uses the integer variation index; any HFSS variable name
            (e.g. ``"Lj"``) converts the index to that variable's magnitude.
        numeric : bool, optional
            If ``True`` (default) return numerically diagonalized frequencies
            (``f_ND``); if ``False`` return first-order perturbation theory
            frequencies (``f_1``).
        variations : list of str, optional
            Subset of variation keys to include. ``None`` returns all variations.
        fixed_variables : dict, optional
            Pin secondary sweep variables when slicing a multi-variable sweep.

        Returns
        -------
        pandas.DataFrame
            Rows are eigenmode labels, columns are sweep-variable values.
        """
        label = "f_ND" if numeric else "f_1"
        return self.results.vs_variations(
            label,
            vs=swp_variable,
            to_dataframe=True,
            variations=variations,
            fixed_variables=fixed_variables,
        )

    def get_quality_factors(
        self,
        swp_variable="variation",
        variations: list = None,
        fixed_variables: Optional[Dict] = None,
    ):
        """Return mode quality factors as a DataFrame indexed by mode, columns by sweep variable.

        Parameters
        ----------
        swp_variable : str, optional
            Sweep variable for column labels (default: ``"variation"``).
        variations : list of str, optional
            Subset of variation keys to include. ``None`` returns all.
        fixed_variables : dict, optional
            Pin secondary sweep variables when slicing a multi-variable sweep.

        Returns
        -------
        pandas.DataFrame
            Rows are eigenmode labels, columns are sweep-variable values.
            Infinite Q is stored as ``np.inf`` for lossless modes.
        """
        return self.results.vs_variations(
            "Qs",
            vs=swp_variable,
            to_dataframe=True,
            variations=variations,
            fixed_variables=fixed_variables,
        )

    def get_participations(
        self,
        swp_variable="variation",
        variations: list = None,
        inductive=True,
        _normed=True,
        fixed_variables: Optional[Dict] = None,
    ):
        """Return energy participation ratios (EPR) as a multi-index DataFrame.

        Parameters
        ----------
        swp_variable : str, optional
            Sweep variable for the outermost index level (default: ``"variation"``).
        variations : list of str, optional
            Subset of variation keys. ``None`` returns all.
        inductive : bool, optional
            If ``True`` (default) return inductive (junction) participation ratios;
            if ``False`` return capacitive participation ratios.
        _normed : bool, optional
            Return normalised participation ratios (default ``True``). Setting
            ``False`` returns raw un-normalised values. Only valid when
            *inductive* is ``True``; ``inductive=False, _normed=False`` raises
            ``NotImplementedError``.
        fixed_variables : dict, optional
            Pin secondary sweep variables when slicing a multi-variable sweep.

        Returns
        -------
        pandas.DataFrame
            Multi-index DataFrame with levels ``[swp_variable, mode]`` as the
            index and junction index as columns.

        Examples
        --------
        Plot junction-0 participation for mode 0 vs a sweep of Lj:

        .. code-block:: python

            df = epra.get_participations(swp_variable='Lj')
            df.loc[pd.IndexSlice[:, 0], 0].unstack(1).plot(marker='o')
        """

        if inductive:
            if _normed:
                getme = "Pm_normed"
            else:
                getme = "Pm_raw"
        else:
            if _normed:
                getme = "Pm_cap"
            else:
                raise NotImplementedError(
                    "not inductive and not _normed not implemented"
                )

        participations = self.results.vs_variations(
            getme,
            vs=swp_variable,
            variations=variations,
            fixed_variables=fixed_variables,
        )

        p2 = OrderedDict()
        for key, val in participations.items():
            df = pd.DataFrame(val)
            df.index.name = "mode"
            df.columns.name = "junc_idx"
            p2[key] = df

        participations = pd.concat(p2, names=[swp_variable])

        return participations

    def _get_PM_as_DataFrame(self):
        """
        Pm = epra._get_PM_as_DataFrame()
        Pm.unstack(1).groupby(axis=1,level=1).plot()
        """
        Pm = pd.concat(self.PM)
        Pm.index.set_names(["variation", "mode"], inplace=True)
        Pm.columns.set_names(["junction"], inplace=True)
        return Pm

    def get_ansys_energies(self, swp_var="variation"):
        """
        Return a multi-index dataframe of ansys energies vs swep_variable

        Args:
            swp_var (str) :
        """
        if swp_var == "variation":
            energies = self.ansys_energies
        else:
            energies = self.get_vs_variable(swp_var, "ansys_energies")

        df = pd.concat({k: pd.DataFrame(v).transpose() for k, v in energies.items()})
        df.index.set_names([swp_var, "mode"], inplace=True)

        return df

    def quick_plot_participation(
        self, mode, junction, swp_variable="variation", ax=None, kw=None
    ):
        """Quick plot participation for one mode

        kw : extra plot arguments
        """
        df = self.get_participations(swp_variable=swp_variable)
        kw = kw or {}
        ax = ax or plt.gca()
        df.loc[pd.IndexSlice[:, mode], junction].unstack(1).plot(
            marker="o", ax=ax, **kw
        )
        ax.set_ylabel(f"p_({mode},{junction})")

    def quick_plot_frequencies(
        self, mode, swp_variable="variation", ax=None, kw=None, numeric=False
    ):
        """Quick plot freq for one mode

        kw : extra plot arguments
        """
        kw = kw or {}
        ax = ax or plt.gca()

        s = self.get_frequencies(
            numeric=numeric, swp_variable=swp_variable
        ).transpose()[mode]
        s.plot(marker="o", ax=ax, **kw)

        ax.set_ylabel(f"$\\omega_{mode}$ (MHz)")

    def quick_plot_chi_alpha(
        self, mode1, mode2, swp_variable="variation", ax=None, kw=None, numeric=False
    ):
        """Quick plot chi between mode 1 and mode 2.

        If you select mode1=mode2, then you will plot the alpha

            kw : extra plot arguments
        """
        kw = kw or {}
        ax = ax or plt.gca()

        s = (
            self.get_chis(swp_variable=swp_variable, numeric=numeric)
            .loc[pd.IndexSlice[:, mode1], mode2]
            .unstack(1)
        )
        s.plot(marker="o", ax=ax, **kw)

        if mode1 == mode2:
            ax.set_ylabel(f"$\\alpha$({mode1}) (MHz) [anharmonicity]")
        else:
            ax.set_ylabel(f"$\\chi$({mode1,mode2}) (MHz) [total split]")

    def quick_plot_mode(
        self,
        mode,
        junction,
        mode1=None,
        swp_variable="variation",
        numeric=False,
        sharex=True,
    ):
        r"""Create a quick report to see mode parameters for only a single mode and a
        cross-kerr coupling to another mode.
        Plots the participation and cross participation
        Plots the frequencie
        plots the anharmonicity

        The values are either for the numeric or the non-numeric results, set by `numeric`
        """

        fig, axs = plt.subplots(2, 2, figsize=(12 * 0.9, 7 * 0.9))
        self.quick_plot_frequencies(
            mode, swp_variable=swp_variable, numeric=numeric, ax=axs[0, 1]
        )
        self.quick_plot_participation(
            mode, junction, swp_variable=swp_variable, ax=axs[0, 0]
        )
        self.quick_plot_chi_alpha(
            mode,
            mode,
            numeric=numeric,
            swp_variable=swp_variable,
            ax=axs[1, 0],
            kw=dict(sharex=sharex),
        )
        if mode1:
            self.quick_plot_chi_alpha(
                mode, mode1, numeric=numeric, swp_variable=swp_variable, ax=axs[1, 1]
            )
            twinax = axs[0, 0].twinx()
            self.quick_plot_participation(
                mode1,
                junction,
                swp_variable=swp_variable,
                ax=twinax,
                kw=dict(alpha=0.7, color="maroon", sharex=sharex),
            )

        for ax in np.ndarray.flatten(axs):
            ax.grid(alpha=0.2)

        axs[0, 1].set_title("Frequency (MHz)")
        axs[0, 0].set_title("Self- and cross-EPR")
        axs[1, 0].set_title("Anharmonicity")
        axs[1, 1].set_title("Cross-Kerr")

        fig.suptitle(f"Mode {mode}", y=1.025)
        fig.tight_layout()

    def quick_plot_convergence(self, ax=None):
        """
        Plot a report of the Ansys convergence vs pass number ona twin axis
        for the number of tets and the max delta frequency of the eignemode.
        """
        ax = ax or plt.gca()
        ax_t = ax.twinx()

        convergence_tets = self.get_convergences_tets_vs_pass()
        convergence_freq = self.get_convergences_max_delta_freq_vs_pass()

        convergence_freq.name = "Δf"

        plot_convergence_max_df(ax, convergence_freq)
        plot_convergence_solved_elem(ax_t, convergence_tets)


def extract_dic(name=None, file_name=None):
    """#name is the name of the dictionary as saved in the npz file if it is None,
    the function will return a list of all dictionaries in the npz file
    file name is the name of the npz file"""
    with np.load(file_name, allow_pickle=True) as f:
        if name is None:
            return [f[i][()] for i in f.keys()]
        return [f[name][()]]
