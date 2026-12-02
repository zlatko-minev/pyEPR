"""
License-free open-source AWS Palace FEM eigenmode backend for pyEPR.

Parses AWS `Palace <https://awslabs.github.io/palace/>`_ JSON/JSONC
configuration files and eigenmode CSV outputs (``eig.csv``, ``port-EPR.csv``,
``port-V.csv``, ``port-I.csv``, ``port-Q.csv``, ``domain-E.csv``, optional
``surface-Q.csv`` and ``error-indicators.csv``, including Adaptive Mesh
Refinement ``iterationN/`` subdirectories) and adapts them directly into
:class:`~pyEPR.QuantumAnalysis`.

No new required dependencies are introduced — only the Python standard library,
NumPy, and pandas are used.
"""
# pylint: disable=invalid-name

from __future__ import annotations

import json
import os
import pickle
import re
import subprocess
import tempfile
from collections import OrderedDict
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from addict import Dict as AddictDict

from . import config, logger

__all__ = [
    "PalaceDistributedAnalysis",
    "from_palace_output",
    "parse_palace_config",
    "parse_palace_output",
    "run_palace",
]

_PORT_EPR_RE = re.compile(r"^p\[(\d+)\](?:\[\d+\])?$")
_PORT_RE_V_RE = re.compile(r"^Re\{V\[(\d+)\]\}")
_PORT_IM_V_RE = re.compile(r"^Im\{V\[(\d+)\]\}")
_PORT_RE_I_RE = re.compile(r"^Re\{I\[(\d+)\]\}")
_PORT_IM_I_RE = re.compile(r"^Im\{I\[(\d+)\]\}")
_PORT_Q_EXT_RE = re.compile(r"^Q_ext\[(\d+)\]$")
_PORT_KAPPA_RE = re.compile(r"^(?:κ_ext|kappa_ext)\[(\d+)\]")
_DOM_P_ELEC_RE = re.compile(r"^p_elec\[(\d+)\]$")
_DOM_P_MAG_RE = re.compile(r"^p_mag\[(\d+)\]$")
_SURF_P_RE = re.compile(r"^p_surf\[(\d+)\](?:\[\d+\])?$")
_SURF_Q_RE = re.compile(r"^Q_surf\[(\d+)\](?:\[\d+\])?$")
_ITER_DIR_RE = re.compile(r"^iteration(\d+)$", re.IGNORECASE)


def _strip_json_comments(text: str) -> str:
    """Strip C/C++ style ``//`` and ``/* ... */`` comments from JSONC text."""
    out: List[str] = []
    i = 0
    n = len(text)
    in_string = False
    escaped = False
    while i < n:
        ch = text[i]
        if in_string:
            out.append(ch)
            if escaped:
                escaped = False
            elif ch == "\\":
                escaped = True
            elif ch == '"':
                in_string = False
            i += 1
            continue

        if ch == '"':
            in_string = True
            out.append(ch)
            i += 1
        elif ch == "/" and i + 1 < n and text[i + 1] == "/":
            i += 2
            while i < n and text[i] != "\n":
                i += 1
        elif ch == "/" and i + 1 < n and text[i + 1] == "*":
            i += 2
            while i + 1 < n and not (text[i] == "*" and text[i + 1] == "/"):
                i += 1
            i += 2
        else:
            out.append(ch)
            i += 1
    return "".join(out)


def _read_palace_csv(csv_path: Path) -> Optional[pd.DataFrame]:
    """Load a Palace CSV file and strip whitespace from all column names."""
    if not csv_path.is_file():
        return None
    df = pd.read_csv(csv_path, comment="#", skipinitialspace=True)
    df.columns = [str(col).strip() for col in df.columns]
    if df.empty:
        return None
    return df


def _find_amr_iterations(output_dir: Path) -> List[Tuple[int, Path]]:
    """Return sorted ``(iter_num, iter_path)`` pairs for Palace AMR outputs."""
    found: List[Tuple[int, Path]] = []
    if not output_dir.is_dir():
        return found
    for child in output_dir.iterdir():
        if child.is_dir():
            match = _ITER_DIR_RE.match(child.name)
            if match:
                found.append((int(match.group(1)), child))
    found.sort(key=lambda item: item[0])
    return found


def parse_palace_config(
    config_or_path: Union[str, os.PathLike, Mapping[str, Any]],
) -> Dict[str, Any]:
    """Parse an AWS Palace eigenmode JSON/JSONC configuration file or mapping.

    Parameters
    ----------
    config_or_path : str, path-like, or mapping
        Path to a Palace ``config.json`` file or an already-loaded dictionary.

    Returns
    -------
    dict
        Normalized metadata with keys ``"raw"``, ``"output_dir"``,
        ``"lumped_ports"``, ``"junction_ports"``, ``"coupling_ports"``,
        ``"eigenmode"``, ``"amr"``, ``"model"``, and ``"order"``.
    """
    if isinstance(config_or_path, Mapping):
        raw = dict(config_or_path)
        base_dir = Path.cwd()
    else:
        cfg_path = Path(config_or_path)
        raw_text = cfg_path.read_text(encoding="utf-8")
        raw = json.loads(_strip_json_comments(raw_text))
        base_dir = cfg_path.parent

    problem = dict(raw.get("Problem", {}))
    out_raw = problem.get("Output")
    output_dir = None
    if out_raw:
        p = Path(str(out_raw))
        output_dir = p if p.is_absolute() else (base_dir / p).resolve()

    lumped_ports: Dict[int, Dict[str, Any]] = OrderedDict()
    junction_ports: Dict[int, Dict[str, Any]] = OrderedDict()
    coupling_ports: Dict[int, Dict[str, Any]] = OrderedDict()

    boundaries = raw.get("Boundaries", {})
    for entry in boundaries.get("LumpedPort", []) or []:
        idx = int(entry["Index"])
        port = dict(entry)
        port["Index"] = idx
        lumped_ports[idx] = port
        has_L = "L" in port and port["L"] is not None and float(port["L"]) > 0.0
        has_R = "R" in port and port["R"] is not None and float(port["R"]) > 0.0
        if has_L:
            junction_ports[idx] = port
        elif has_R:
            coupling_ports[idx] = port

    solver = raw.get("Solver", {})
    return {
        "raw": raw,
        "output_dir": output_dir,
        "lumped_ports": lumped_ports,
        "junction_ports": junction_ports,
        "coupling_ports": coupling_ports,
        "eigenmode": dict(solver.get("Eigenmode", {})),
        "amr": dict(solver.get("AMR", {})),
        "model": dict(raw.get("Model", {})),
        "order": solver.get("Order"),
        "problem": problem,
    }


def _resolve_junction_specs(
    parsed_cfg: Optional[Dict[str, Any]],
    junctions: Optional[Union[Mapping[str, Mapping[str, Any]], Sequence[Mapping[str, Any]]]],
    epr_port_indices: Sequence[int],
) -> "OrderedDict[str, Dict[str, Any]]":
    """Build ordered mapping ``junction_name -> {'port_index', 'Lj_henries', 'Cj_farads'}``."""
    specs: "OrderedDict[str, Dict[str, Any]]" = OrderedDict()
    cfg_jports = parsed_cfg["junction_ports"] if parsed_cfg else {}
    cfg_lports = parsed_cfg["lumped_ports"] if parsed_cfg else {}

    if junctions is not None:
        items = (
            list(junctions.items())
            if isinstance(junctions, Mapping)
            else [(str(j.get("name", f"j_{k}")), j) for k, j in enumerate(junctions)]
        )
        for name, spec in items:
            port_idx = spec.get("port_index", spec.get("Index"))
            if port_idx is None:
                raise ValueError(
                    f"Junction specification {name!r} must include 'port_index'."
                )
            port_idx_i = int(port_idx)
            cfg_entry = cfg_lports.get(port_idx_i, {})
            lj_val = spec.get("Lj_henries", spec.get("L", cfg_entry.get("L")))
            if lj_val is None:
                raise ValueError(
                    f"Junction {name!r} (port {port_idx_i}) is missing 'Lj_henries' (or 'L' in config)."
                )
            cj_val = spec.get("Cj_farads", spec.get("C", cfg_entry.get("C", 0.0)))
            specs[str(name)] = {
                "port_index": port_idx_i,
                "Lj_henries": float(lj_val),
                "Cj_farads": float(cj_val or 0.0),
                "line": f"LumpedPort[{port_idx_i}]",
                "rect": f"LumpedPort[{port_idx_i}]",
                "Lj_variable": f"Lj_{name}",
                "Cj_variable": f"Cj_{name}" if cj_val else None,
            }
        return specs

    if cfg_jports:
        for port_idx, entry in cfg_jports.items():
            name = str(entry.get("Name") or f"j_{port_idx}")
            cj_val = float(entry.get("C", 0.0) or 0.0)
            specs[name] = {
                "port_index": int(port_idx),
                "Lj_henries": float(entry["L"]),
                "Cj_farads": cj_val,
                "line": f"LumpedPort[{port_idx}]",
                "rect": f"LumpedPort[{port_idx}]",
                "Lj_variable": f"Lj_{name}",
                "Cj_variable": f"Cj_{name}" if cj_val else None,
            }
        return specs

    raise ValueError(
        "Could not infer Josephson junction parameters: provide either `config_path` "
        "with LumpedPort 'L' entries or explicit `junctions={'j1': {'port_index': ..., 'Lj_henries': ...}}`. "
        f"Discovered EPR port indices: {list(epr_port_indices)}."
    )


def _extract_junction_signs_and_phasors(
    v_mat: np.ndarray,
    i_mat: np.ndarray,
    p_raw_mat: np.ndarray,
    has_v: bool,
    has_i: bool,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute gauge-invariant relative signs ``Sm`` and signed peak V/I per mode.

    Multi-junction eigenmode vectors in Palace may carry an arbitrary complex
    eigenvector phase :math:`e^{i\\theta_m}`.  For every mode :math:`m`, we pick
    the dominant junction :math:`j^* = \\arg\\max_j |V_{m,j}|` (falling back
    to :math:`|I_{m,j}|` or :math:`|p_{m,j}|`) as the gauge reference so that
    its sign is fixed to ``+1`` and all other junctions take exact relative
    signs from :math:`\\operatorname{Re}(V_{m,j} u_{j^*}^*)`.
    """
    n_modes, n_juncs = p_raw_mat.shape
    signs = np.ones((n_modes, n_juncs), dtype=int)
    v_signed = np.zeros((n_modes, n_juncs), dtype=np.float64)
    i_signed = np.zeros((n_modes, n_juncs), dtype=np.float64)

    for m in range(n_modes):
        v_abs = np.abs(v_mat[m])
        i_abs = np.abs(i_mat[m])
        if has_v and np.any(v_abs > 0.0):
            j_ref = int(np.argmax(v_abs))
            u_v = v_mat[m, j_ref] / v_abs[j_ref]
            v_aligned = np.real(v_mat[m] * np.conj(u_v))
            mode_signs = np.where(v_aligned >= 0.0, 1, -1)
        elif has_i and np.any(i_abs > 0.0):
            j_ref = int(np.argmax(i_abs))
            u_i = i_mat[m, j_ref] / i_abs[j_ref]
            i_aligned = np.real(i_mat[m] * np.conj(u_i))
            mode_signs = np.where(i_aligned >= 0.0, 1, -1)
        else:
            j_ref = int(np.argmax(np.abs(p_raw_mat[m]))) if n_juncs > 0 else 0
            ref_sign = 1.0 if (n_juncs == 0 or p_raw_mat[m, j_ref] >= 0.0) else -1.0
            mode_signs = np.where((p_raw_mat[m] * ref_sign) >= 0.0, 1, -1)

        signs[m, :] = mode_signs
        v_signed[m, :] = mode_signs * v_abs
        i_signed[m, :] = mode_signs * i_abs

    return signs, v_signed, i_signed


def _parse_single_palace_csv_dir(
    data_dir: Path,
    parsed_cfg: Optional[Dict[str, Any]],
    junctions: Optional[Union[Mapping[str, Mapping[str, Any]], Sequence[Mapping[str, Any]]]],
) -> Dict[str, Any]:
    """Parse a single Palace CSV directory (root output or one ``iterationN`` dir)."""
    eig_df = _read_palace_csv(data_dir / "eig.csv")
    if eig_df is None:
        raise FileNotFoundError(
            f"Expected non-empty 'eig.csv' inside Palace output directory {str(data_dir)!r}."
        )

    m_col = "m" if "m" in eig_df.columns else eig_df.columns[0]
    mode_order = np.argsort(pd.to_numeric(eig_df[m_col], errors="coerce").to_numpy())
    eig_df = eig_df.iloc[mode_order].reset_index(drop=True)
    n_modes = len(eig_df)

    freqs_ghz = pd.to_numeric(eig_df["Re{f} (GHz)"], errors="coerce").to_numpy(dtype=np.float64)
    if "Im{f} (GHz)" in eig_df.columns:
        freqs_im_ghz = pd.to_numeric(eig_df["Im{f} (GHz)"], errors="coerce").to_numpy(dtype=np.float64)
    else:
        freqs_im_ghz = np.zeros(n_modes, dtype=np.float64)
    if "Q" in eig_df.columns:
        qs = pd.to_numeric(eig_df["Q"], errors="coerce").to_numpy(dtype=np.float64)
    else:
        qs = np.full(n_modes, np.inf, dtype=np.float64)

    epr_df = _read_palace_csv(data_dir / "port-EPR.csv")
    epr_ports: Dict[int, np.ndarray] = OrderedDict()
    if epr_df is not None:
        m_epr = "m" if "m" in epr_df.columns else epr_df.columns[0]
        epr_df = epr_df.iloc[
            np.argsort(pd.to_numeric(epr_df[m_epr], errors="coerce").to_numpy())
        ].reset_index(drop=True)
        for col in epr_df.columns:
            match = _PORT_EPR_RE.match(col)
            if match:
                idx = int(match.group(1))
                epr_ports[idx] = pd.to_numeric(epr_df[col], errors="coerce").to_numpy(
                    dtype=np.float64
                )

    v_df = _read_palace_csv(data_dir / "port-V.csv")
    v_ports: Dict[int, np.ndarray] = {}
    if v_df is not None:
        m_v = "m" if "m" in v_df.columns else v_df.columns[0]
        v_df = v_df.iloc[
            np.argsort(pd.to_numeric(v_df[m_v], errors="coerce").to_numpy())
        ].reset_index(drop=True)
        re_v, im_v = {}, {}
        for col in v_df.columns:
            mr = _PORT_RE_V_RE.match(col)
            mi = _PORT_IM_V_RE.match(col)
            if mr:
                re_v[int(mr.group(1))] = pd.to_numeric(v_df[col], errors="coerce").to_numpy(
                    dtype=np.float64
                )
            elif mi:
                im_v[int(mi.group(1))] = pd.to_numeric(v_df[col], errors="coerce").to_numpy(
                    dtype=np.float64
                )
        for idx, vr in re_v.items():
            vi = im_v.get(idx, np.zeros_like(vr))
            v_ports[idx] = vr.astype(np.complex128) + 1j * vi.astype(np.complex128)

    i_df = _read_palace_csv(data_dir / "port-I.csv")
    i_ports: Dict[int, np.ndarray] = {}
    if i_df is not None:
        m_i = "m" if "m" in i_df.columns else i_df.columns[0]
        i_df = i_df.iloc[
            np.argsort(pd.to_numeric(i_df[m_i], errors="coerce").to_numpy())
        ].reset_index(drop=True)
        re_i, im_i = {}, {}
        for col in i_df.columns:
            mr = _PORT_RE_I_RE.match(col)
            mi = _PORT_IM_I_RE.match(col)
            if mr:
                re_i[int(mr.group(1))] = pd.to_numeric(i_df[col], errors="coerce").to_numpy(
                    dtype=np.float64
                )
            elif mi:
                im_i[int(mi.group(1))] = pd.to_numeric(i_df[col], errors="coerce").to_numpy(
                    dtype=np.float64
                )
        for idx, ir in re_i.items():
            ii = im_i.get(idx, np.zeros_like(ir))
            i_ports[idx] = ir.astype(np.complex128) + 1j * ii.astype(np.complex128)

    qext_df = _read_palace_csv(data_dir / "port-Q.csv")
    port_q_ext: Dict[int, np.ndarray] = OrderedDict()
    port_kappa_ghz: Dict[int, np.ndarray] = OrderedDict()
    if qext_df is not None:
        m_q = "m" if "m" in qext_df.columns else qext_df.columns[0]
        qext_df = qext_df.iloc[
            np.argsort(pd.to_numeric(qext_df[m_q], errors="coerce").to_numpy())
        ].reset_index(drop=True)
        for col in qext_df.columns:
            mq = _PORT_Q_EXT_RE.match(col)
            mk = _PORT_KAPPA_RE.match(col)
            if mq:
                port_q_ext[int(mq.group(1))] = pd.to_numeric(
                    qext_df[col], errors="coerce"
                ).to_numpy(dtype=np.float64)
            elif mk:
                port_kappa_ghz[int(mk.group(1))] = pd.to_numeric(
                    qext_df[col], errors="coerce"
                ).to_numpy(dtype=np.float64)

    dom_df = _read_palace_csv(data_dir / "domain-E.csv")
    domain_energies: Dict[str, Any] = {}
    if dom_df is not None:
        m_d = "m" if "m" in dom_df.columns else dom_df.columns[0]
        dom_df = dom_df.iloc[
            np.argsort(pd.to_numeric(dom_df[m_d], errors="coerce").to_numpy())
        ].reset_index(drop=True)
        for key in ("E_elec (J)", "E_mag (J)", "E_cap (J)", "E_ind (J)"):
            if key in dom_df.columns:
                short = key.split(" ", 1)[0]
                domain_energies[short] = pd.to_numeric(
                    dom_df[key], errors="coerce"
                ).to_numpy(dtype=np.float64)
        p_elec_dom, p_mag_dom = OrderedDict(), OrderedDict()
        for col in dom_df.columns:
            mpe = _DOM_P_ELEC_RE.match(col)
            mpm = _DOM_P_MAG_RE.match(col)
            if mpe:
                p_elec_dom[int(mpe.group(1))] = pd.to_numeric(
                    dom_df[col], errors="coerce"
                ).to_numpy(dtype=np.float64)
            elif mpm:
                p_mag_dom[int(mpm.group(1))] = pd.to_numeric(
                    dom_df[col], errors="coerce"
                ).to_numpy(dtype=np.float64)
        domain_energies["p_elec_domain"] = p_elec_dom
        domain_energies["p_mag_domain"] = p_mag_dom

    surf_df = _read_palace_csv(data_dir / "surface-Q.csv")
    surface_loss: Dict[str, Dict[int, np.ndarray]] = {"p_surf": OrderedDict(), "Q_surf": OrderedDict()}
    if surf_df is not None:
        m_s = "m" if "m" in surf_df.columns else surf_df.columns[0]
        surf_df = surf_df.iloc[
            np.argsort(pd.to_numeric(surf_df[m_s], errors="coerce").to_numpy())
        ].reset_index(drop=True)
        for col in surf_df.columns:
            msp = _SURF_P_RE.match(col)
            msq = _SURF_Q_RE.match(col)
            if msp:
                surface_loss["p_surf"][int(msp.group(1))] = pd.to_numeric(
                    surf_df[col], errors="coerce"
                ).to_numpy(dtype=np.float64)
            elif msq:
                surface_loss["Q_surf"][int(msq.group(1))] = pd.to_numeric(
                    surf_df[col], errors="coerce"
                ).to_numpy(dtype=np.float64)

    err_df = _read_palace_csv(data_dir / "error-indicators.csv")

    junc_specs = _resolve_junction_specs(
        parsed_cfg, junctions, list(epr_ports.keys())
    )
    jnames = list(junc_specs.keys())
    n_juncs = len(jnames)

    p_raw = np.zeros((n_modes, n_juncs), dtype=np.float64)
    p_cap = np.zeros((n_modes, n_juncs), dtype=np.float64)
    v_mat = np.zeros((n_modes, n_juncs), dtype=np.complex128)
    i_mat = np.zeros((n_modes, n_juncs), dtype=np.complex128)
    has_v_any = False
    has_i_any = False

    # AWS Palace domain-E.csv reports volumetric field energies (E_elec, E_mag)
    # separately from lumped element energies (E_cap = sum 1/4 C |V|^2,
    # E_ind = sum 1/4 L |I|^2), with total stored energy equipartition
    # U = E_elec + E_cap = E_mag + E_ind.
    e_elec_arr = domain_energies.get("E_elec")
    e_mag_arr = domain_energies.get("E_mag")
    e_cap_lump = domain_energies.get("E_cap")
    e_ind_lump = domain_energies.get("E_ind")

    if e_mag_arr is not None and e_ind_lump is not None:
        e_ind_tot = e_mag_arr + e_ind_lump
    elif e_ind_lump is not None:
        e_ind_tot = e_ind_lump
    else:
        e_ind_tot = e_mag_arr

    if e_elec_arr is not None and e_cap_lump is not None:
        e_cap_tot = e_elec_arr + e_cap_lump
    elif e_cap_lump is not None:
        e_cap_tot = e_cap_lump
    else:
        e_cap_tot = e_elec_arr

    for j, (jname, spec) in enumerate(junc_specs.items()):
        pidx = int(spec["port_index"])
        lj_h = float(spec["Lj_henries"])
        cj_f = float(spec["Cj_farads"])

        if pidx in v_ports:
            v_mat[:, j] = v_ports[pidx]
            has_v_any = True
        if pidx in i_ports:
            i_mat[:, j] = i_ports[pidx]
            has_i_any = True
        elif has_v_any and pidx in v_ports:
            omega = 2.0 * np.pi * freqs_ghz * 1e9
            i_mat[:, j] = v_ports[pidx] / (1j * omega * lj_h)
            has_i_any = True

        if pidx in epr_ports:
            p_raw[:, j] = epr_ports[pidx]
        elif e_ind_tot is not None and np.any(e_ind_tot > 0.0):
            # Palace stores peak phasors (V, I) and time-averaged energies (1/4 factor).
            # Prefer port voltage V when present: on parallel L||C junctions, V yields
            # exact inductive branch energy 1/4*|V|^2/(omega^2*L), whereas port-I is I_L+I_C.
            if np.any(np.abs(v_mat[:, j]) > 0.0):
                omega = 2.0 * np.pi * freqs_ghz * 1e9
                p_raw[:, j] = (
                    0.25 * (np.abs(v_mat[:, j]) ** 2) / ((omega ** 2) * lj_h)
                ) / e_ind_tot
            elif np.any(np.abs(i_mat[:, j]) > 0.0):
                p_raw[:, j] = (0.25 * lj_h * (np.abs(i_mat[:, j]) ** 2)) / e_ind_tot
        else:
            raise KeyError(
                f"Junction {jname!r} port {pidx} not found in 'port-EPR.csv' and "
                "domain-E.csv energies are unavailable to infer participation."
            )

        if cj_f > 0.0 and e_cap_tot is not None and np.any(e_cap_tot > 0.0):
            v_sq = np.abs(v_mat[:, j]) ** 2
            if not np.any(v_sq > 0.0) and pidx in epr_ports:
                # 1/4*C*V^2 = omega^2 * L * C * (1/4*L*I^2)
                omega = 2.0 * np.pi * freqs_ghz * 1e9
                p_cap[:, j] = np.abs(p_raw[:, j]) * (omega ** 2) * lj_h * cj_f
            else:
                p_cap[:, j] = (0.25 * cj_f * v_sq) / e_cap_tot

    signs, v_signed, i_signed = _extract_junction_signs_and_phasors(
        v_mat, i_mat, p_raw, has_v=has_v_any, has_i=has_i_any
    )
    pm_abs = np.abs(p_raw)

    return {
        "data_dir": data_dir,
        "freqs_GHz": freqs_ghz,
        "freqs_im_GHz": freqs_im_ghz,
        "Qs": qs,
        "Pm": pm_abs,
        "Pm_raw": p_raw,
        "Pm_cap": p_cap,
        "Sm": signs,
        "V_peak": v_signed,
        "I_peak": i_signed,
        "V_complex": v_mat,
        "I_complex": i_mat,
        "junctions": junc_specs,
        "port_Q_ext": port_q_ext,
        "port_kappa_GHz": port_kappa_ghz,
        "domain_energies": domain_energies,
        "surface_loss": surface_loss,
        "error_indicators": err_df,
        "eig_df": eig_df,
    }


def parse_palace_output(
    output_dir: Union[str, os.PathLike],
    config_path: Optional[Union[str, os.PathLike, Mapping[str, Any]]] = None,
    junctions: Optional[Union[Mapping[str, Mapping[str, Any]], Sequence[Mapping[str, Any]]]] = None,
    amr_iteration: Union[str, int] = "latest",
) -> Dict[str, Any]:
    """Parse an AWS Palace eigenmode output directory into EPR quantities.

    Handles both direct CSV directories and adaptive mesh refinement (AMR)
    layouts containing ``iteration1/``, ``iteration2/``, ... subdirectories.

    Parameters
    ----------
    output_dir : str or path-like
        Path to the Palace simulation output directory.
    config_path : str, path-like, or mapping, optional
        Palace configuration JSON/JSONC file or dictionary providing lumped
        port ``L`` / ``C`` values.  Optional if ``junctions`` supplies them.
    junctions : mapping or sequence of mapping, optional
        Explicit junction metadata overriding or replacing config ports, e.g.
        ``{"jQ": {"port_index": 3, "Lj_henries": 14.86e-9}}``.
    amr_iteration : {"latest", "all"} or int, optional
        Which AMR iteration to parse as the primary result when ``iterationN/``
        subdirectories exist.  Default ``"latest"``.

    Returns
    -------
    dict
        Parsed eigenfrequencies, total/coupling Qs, non-negative ``Pm``,
        capacitive ``Pm_cap``, gauge-fixed signs ``Sm``, complex phasors,
        domain energies, surface loss, error indicators, and AMR convergence.
    """
    out_path = Path(output_dir)
    if config_path is None:
        candidates = sorted(out_path.glob("*.json"))
        if len(candidates) == 1:
            config_path = candidates[0]
    parsed_cfg = parse_palace_config(config_path) if config_path is not None else None

    iter_dirs = _find_amr_iterations(out_path)
    amr_history: "OrderedDict[int, Dict[str, Any]]" = OrderedDict()

    if iter_dirs:
        if amr_iteration == "latest":
            selected_iter = iter_dirs[-1][0]
            all_parse_iters = iter_dirs
        elif amr_iteration == "all":
            selected_iter = iter_dirs[-1][0]
            all_parse_iters = iter_dirs
        elif isinstance(amr_iteration, (int, np.integer)):
            selected_iter = int(amr_iteration)
            matched = [pair for pair in iter_dirs if pair[0] == selected_iter]
            if not matched:
                raise FileNotFoundError(
                    f"AMR iteration {selected_iter} not found under {str(out_path)!r}. "
                    f"Available iterations: {[k for k, _ in iter_dirs]}."
                )
            all_parse_iters = iter_dirs
        else:
            raise ValueError(
                f"Invalid amr_iteration={amr_iteration!r}; expected 'latest', 'all', or int."
            )

        for it_num, it_dir in all_parse_iters:
            amr_history[it_num] = _parse_single_palace_csv_dir(
                it_dir, parsed_cfg, junctions
            )
        primary = dict(amr_history[selected_iter])
        primary["selected_amr_iteration"] = selected_iter

        # Build pyEPR convergence summary across AMR passes
        prev_freqs = None
        conv_rows = []
        f_pass_rows = OrderedDict()
        for it_num, item in amr_history.items():
            freqs = item["freqs_GHz"]
            if prev_freqs is None or len(prev_freqs) != len(freqs):
                delta_pct = np.nan
            else:
                delta_pct = float(
                    np.max(np.abs(freqs - prev_freqs) / np.maximum(np.abs(freqs), 1e-12)) * 100.0
                )
            prev_freqs = freqs
            err_df = item.get("error_indicators")
            solved_dofs = np.nan
            if err_df is not None and "Norm" in err_df.columns:
                solved_dofs = float(err_df["Norm"].iloc[-1])
            conv_rows.append(
                {
                    "Pass Number": int(it_num),
                    "Solved Elements": solved_dofs,
                    "Max Delta Freq. %": delta_pct,
                }
            )
            f_pass_rows[it_num] = pd.Series(freqs, index=range(len(freqs)))
        primary["convergence"] = pd.DataFrame(conv_rows)
        primary["convergence_f_pass"] = pd.DataFrame(f_pass_rows).transpose()
        primary["amr_iterations"] = amr_history
    else:
        primary = _parse_single_palace_csv_dir(out_path, parsed_cfg, junctions)
        primary["selected_amr_iteration"] = None
        primary["convergence"] = None
        primary["convergence_f_pass"] = None
        primary["amr_iterations"] = OrderedDict()

    primary["config"] = parsed_cfg
    primary["output_dir"] = out_path
    return primary


class PalaceDistributedAnalysis:
    """AWS Palace equivalent of :class:`~pyEPR.DistributedAnalysis`.

    Adapts one Palace eigenmode run or a parametric sweep of Palace output
    directories into pyEPR's standard variation-indexed results container and
    saves a ``QuantumAnalysis``-compatible data archive.

    Parameters
    ----------
    output_dir : str, path-like, mapping, or sequence
        Either a single Palace output directory (stored as variation ``"0"``),
        a sequence of output directories (labeled ``"0"``, ``"1"``, ...), or a
        mapping ``{variation_label: path_or_spec}``.
    config_path : str, path-like, or mapping, optional
        Default Palace configuration JSON/JSONC file used across variations
        when per-variation configs are not supplied.
    junctions : mapping or sequence, optional
        Optional junction definitions overriding config values.
    project_name, design_name : str, optional
        Metadata labels stored in ``pinfo``.
    amr_iteration : {"latest", "all"} or int, optional
        AMR iteration selector passed to :func:`parse_palace_output`.
    variation_variables : mapping, optional
        Optional ``{variation_label: {var_name: value_or_str}}`` sweep
        parameters recorded into ``hfss_variables`` so ``QuantumAnalysis``
        sweep plotting (``vs_variations``, ``plot_hamiltonian_results``) works
        identically to HFSS parametric sweeps.
    data_filename : str or path-like, optional
        Target path for saved results archive (defaults inside the first
        Palace output directory or a temporary file if read-only).
    """

    def __init__(
        self,
        output_dir: Union[str, os.PathLike, Mapping[str, Any], Sequence[Union[str, os.PathLike]]],
        config_path: Optional[Union[str, os.PathLike, Mapping[str, Any]]] = None,
        junctions: Optional[Union[Mapping[str, Mapping[str, Any]], Sequence[Mapping[str, Any]]]] = None,
        project_name: str = "palace_project",
        design_name: str = "palace_design",
        amr_iteration: Union[str, int] = "latest",
        variation_variables: Optional[Mapping[str, Mapping[str, Any]]] = None,
        data_filename: Optional[Union[str, os.PathLike]] = None,
    ):
        self.default_config_path = config_path
        self.junctions_override = junctions
        self.amr_iteration = amr_iteration
        self.variation_variables = dict(variation_variables or {})
        self.results: "OrderedDict[str, Dict[str, Any]]" = OrderedDict()
        self.parsed: "OrderedDict[str, Dict[str, Any]]" = OrderedDict()

        def _cfg_for_var(var_key: str, default_val):
            if (
                isinstance(config_path, Mapping)
                and "Problem" not in config_path
                and var_key in config_path
            ):
                return config_path[var_key]
            return default_val

        # Normalize variations -> (output_dir, config_path, vars_dict)
        self._variation_specs: "OrderedDict[str, Dict[str, Any]]" = OrderedDict()
        if isinstance(output_dir, Mapping):
            for var, val in output_dir.items():
                var_s = str(var)
                if isinstance(val, Mapping):
                    v_out = Path(val["output_dir"])
                    v_cfg = val.get("config_path", _cfg_for_var(var_s, config_path))
                    v_vars = dict(val.get("variables", self.variation_variables.get(var_s, {})))
                else:
                    v_out = Path(val)
                    v_cfg = _cfg_for_var(var_s, config_path)
                    v_vars = dict(self.variation_variables.get(var_s, {}))
                self._variation_specs[var_s] = {
                    "output_dir": v_out,
                    "config_path": v_cfg,
                    "variables": v_vars,
                }
        elif isinstance(output_dir, (list, tuple)):
            for idx, val in enumerate(output_dir):
                var_s = str(idx)
                self._variation_specs[var_s] = {
                    "output_dir": Path(val),
                    "config_path": _cfg_for_var(var_s, config_path),
                    "variables": dict(self.variation_variables.get(var_s, {})),
                }
        else:
            var_s = "0"
            self._variation_specs[var_s] = {
                "output_dir": Path(output_dir),
                "config_path": _cfg_for_var(var_s, config_path),
                "variables": dict(self.variation_variables.get(var_s, {})),
            }

        self.variations = list(self._variation_specs.keys())
        first_out = self._variation_specs[self.variations[0]]["output_dir"]
        if data_filename is not None:
            self.data_filename = str(Path(data_filename))
        else:
            self.data_filename = str(first_out / f"{project_name}_{design_name}_palace.npz")

        self.pinfo = AddictDict(
            project_name=project_name,
            design_name=design_name,
            junctions=AddictDict(),
            ports=AddictDict(),
            options=AddictDict(method_calc_P_mj="palace_port_epr"),
        )
        self.pinfo.save = lambda: {
            "project_name": project_name,
            "design_name": design_name,
            "junctions": dict(self.pinfo.junctions),
            "ports": dict(self.pinfo.ports),
            "options": dict(self.pinfo.options),
        }

    def do_EPR_analysis(
        self,
        variations: Optional[List[str]] = None,
        modes: Optional[List[int]] = None,
        append_analysis: bool = False,
        save: bool = True,
    ) -> Tuple[str, List[str]]:
        """Populate pyEPR ``results`` from Palace outputs and optionally save.

        Parameters
        ----------
        variations : list of str, optional
            Subset of variation labels to process (defaults to all).
        modes : list of int, optional
            Subset of 0-based eigenmode indices to extract (defaults to all).
        append_analysis : bool, optional
            Preserve previously analyzed variations if already present.
        save : bool, optional
            Persist results to ``self.data_filename`` when finished.

        Returns
        -------
        tuple
            ``(data_filename, analyzed_variations)``.
        """
        target_vars = list(self.variations if variations is None else [str(v) for v in variations])
        if not append_analysis:
            self.results = OrderedDict()

        for var in target_vars:
            if append_analysis and var in self.results:
                continue
            spec = self._variation_specs[var]
            parsed = parse_palace_output(
                spec["output_dir"],
                config_path=spec["config_path"],
                junctions=self.junctions_override,
                amr_iteration=self.amr_iteration,
            )
            self.parsed[var] = parsed

            n_tot_modes = len(parsed["freqs_GHz"])
            sel_modes = list(range(n_tot_modes)) if modes is None else [int(m) for m in modes]
            junc_specs = parsed["junctions"]
            jnames = list(junc_specs.keys())

            if not self.pinfo.junctions:
                for jn, js in junc_specs.items():
                    self.pinfo.junctions[jn] = AddictDict(js)
            if parsed.get("config") and not self.pinfo.ports:
                for pidx in parsed["config"]["coupling_ports"]:
                    self.pinfo.ports[f"port_{pidx}"] = AddictDict(port_index=pidx)

            Ljs = pd.Series(
                {jn: float(junc_specs[jn]["Lj_henries"]) for jn in jnames}, dtype="float64"
            )
            Cjs = pd.Series(
                {jn: float(junc_specs[jn]["Cj_farads"]) for jn in jnames}, dtype="float64"
            )
            freqs_bare_GHz = pd.Series(
                {idx_out: float(parsed["freqs_GHz"][m]) for idx_out, m in enumerate(sel_modes)},
                dtype="float64",
            )
            Qs_bare = pd.Series(
                {idx_out: float(parsed["Qs"][m]) for idx_out, m in enumerate(sel_modes)},
                dtype="float64",
            )

            Om = OrderedDict()
            Pm = OrderedDict()
            Pm_cap = OrderedDict()
            Sm = OrderedDict()
            Qm_coupling = OrderedDict()
            SOL = OrderedDict()
            I_peak = OrderedDict()
            V_peak = OrderedDict()
            ansys_energies = OrderedDict()

            dom_e = parsed["domain_energies"]
            surf_loss = parsed["surface_loss"]
            q_ext = parsed["port_Q_ext"]

            for idx_out, m in enumerate(sel_modes):
                Om[idx_out] = pd.Series(
                    {"freq_GHz": float(parsed["freqs_GHz"][m])}, dtype="float64"
                )
                Pm[idx_out] = pd.Series(
                    {jn: float(parsed["Pm"][m, j]) for j, jn in enumerate(jnames)},
                    dtype="float64",
                )
                Pm_cap[idx_out] = pd.Series(
                    {jn: float(parsed["Pm_cap"][m, j]) for j, jn in enumerate(jnames)},
                    dtype="float64",
                )
                Sm[idx_out] = pd.Series(
                    {f"s_{jn}": int(parsed["Sm"][m, j]) for j, jn in enumerate(jnames)},
                    dtype="int64",
                )
                I_peak[idx_out] = pd.Series(
                    {jn: float(parsed["I_peak"][m, j]) for j, jn in enumerate(jnames)},
                    dtype="float64",
                )
                V_peak[idx_out] = pd.Series(
                    {jn: float(parsed["V_peak"][m, j]) for j, jn in enumerate(jnames)},
                    dtype="float64",
                )

                # Coupling external Qs (external ports or fallback to mode Q)
                qc_row: Dict[Any, float] = OrderedDict()
                if q_ext:
                    for pidx, qarr in q_ext.items():
                        qc_row[f"port_{pidx}"] = float(qarr[m])
                else:
                    for jn in jnames:
                        qc_row[f"Q_coupling_{jn}"] = float(parsed["Qs"][m])
                Qm_coupling[idx_out] = pd.Series(qc_row, dtype="float64")

                u_e = float(dom_e["E_elec"][m]) if "E_elec" in dom_e else float(max(1.0 - np.sum(parsed["Pm_cap"][m]), 0.0))
                u_h = float(dom_e["E_mag"][m]) if "E_mag" in dom_e else float(max(1.0 - np.sum(parsed["Pm"][m]), 0.0))
                e_cap_m = float(dom_e["E_cap"][m]) if "E_cap" in dom_e else 0.0
                e_ind_m = float(dom_e["E_ind"][m]) if "E_ind" in dom_e else 0.0
                u_tot_cap = (u_e + e_cap_m) if ("E_elec" in dom_e or "E_cap" in dom_e) else 1.0
                u_tot_ind = (u_h + e_ind_m) if ("E_mag" in dom_e or "E_ind" in dom_e) else 1.0

                ansys_energies[idx_out] = {
                    "U_E": u_e,
                    "U_H": u_h,
                    "U_tot_cap": u_tot_cap,
                    "U_tot_ind": u_tot_ind,
                    "U_norm": u_tot_cap,
                }

                sol_dict: Dict[str, float] = {"U_H": u_h, "U_E": u_e}
                for dom_id, parr in dom_e.get("p_elec_domain", {}).items():
                    sol_dict[f"p_elec_dom_{dom_id}"] = float(parr[m])
                for dom_id, parr in dom_e.get("p_mag_domain", {}).items():
                    sol_dict[f"p_mag_dom_{dom_id}"] = float(parr[m])
                for sid, parr in surf_loss.get("p_surf", {}).items():
                    sol_dict[f"p_surf_{sid}"] = float(parr[m])
                for sid, qarr in surf_loss.get("Q_surf", {}).items():
                    sol_dict[f"Q_surf_{sid}"] = float(qarr[m])
                SOL[idx_out] = pd.Series(sol_dict, dtype="float64")

            raw_vars = spec["variables"]
            hfss_vars = pd.Series(
                {
                    (k if str(k).startswith("_") else f"_{k}"): v
                    for k, v in raw_vars.items()
                },
                dtype="object",
            )
            if hfss_vars.empty and len(target_vars) > 1:
                hfss_vars = pd.Series({"_variation": var}, dtype="object")

            mode_labels = list(range(len(sel_modes)))
            var_res = AddictDict()
            var_res["Pm"] = pd.DataFrame(Pm).transpose()
            var_res["Pm_cap"] = pd.DataFrame(Pm_cap).transpose()
            var_res["Sm"] = pd.DataFrame(Sm).transpose()
            var_res["Om"] = pd.DataFrame(Om)
            var_res["sols"] = pd.DataFrame(SOL).transpose()
            var_res["Qm_coupling"] = pd.DataFrame(Qm_coupling).transpose()
            var_res["Ljs"] = Ljs
            var_res["Cjs"] = Cjs
            var_res["Qs"] = Qs_bare
            var_res["freqs_hfss_GHz"] = freqs_bare_GHz
            var_res["hfss_variables"] = hfss_vars
            var_res["modes"] = mode_labels
            var_res["I_peak"] = pd.Series(I_peak)
            var_res["V_peak"] = pd.Series(V_peak)
            var_res["ansys_energies"] = ansys_energies
            var_res["mesh"] = None
            var_res["convergence"] = parsed["convergence"]
            var_res["convergence_f_pass"] = parsed["convergence_f_pass"]
            var_res["error_indicators"] = parsed["error_indicators"]
            self.results[var] = var_res

        if save:
            self.save()
        logger.info("Palace EPR extraction complete for variations: %s", list(self.results.keys()))
        return self.data_filename, list(self.results.keys())

    def save(
        self,
        filename: Optional[Union[str, os.PathLike]] = None,
        project_info: Optional[dict] = None,
    ) -> str:
        """Save Palace EPR results in ``QuantumAnalysis`` archive format."""
        if filename is not None:
            self.data_filename = str(filename)
        if project_info is None:
            project_info = self.pinfo.save()

        out_path = Path(self.data_filename)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        to_save = dict(project_info=project_info, results=dict(self.results))
        try:
            with open(out_path, "wb") as handle:
                pickle.dump(to_save, handle)
        except OSError:
            fd, tmp_name = tempfile.mkstemp(suffix=".npz", prefix="pyepr_palace_")
            os.close(fd)
            self.data_filename = tmp_name
            with open(tmp_name, "wb") as handle:
                pickle.dump(to_save, handle)
        return self.data_filename

    def to_quantum_analysis(self, do_print_info: bool = False, save_first: bool = True, **kwargs):
        """Return a :class:`~pyEPR.QuantumAnalysis` bound to these Palace results."""
        from .core_quantum_analysis import QuantumAnalysis  # pylint: disable=import-outside-toplevel

        if not self.results:
            self.do_EPR_analysis(save=save_first)
        elif save_first or not Path(self.data_filename).is_file():
            self.save()
        return QuantumAnalysis(self.data_filename, do_print_info=do_print_info, **kwargs)


def from_palace_output(
    output_dir: Union[str, os.PathLike, Mapping[str, Any], Sequence[Union[str, os.PathLike]]],
    config_path: Optional[Union[str, os.PathLike, Mapping[str, Any]]] = None,
    junctions: Optional[Union[Mapping[str, Mapping[str, Any]], Sequence[Mapping[str, Any]]]] = None,
    *,
    analyze: bool = True,
    cos_trunc: int = 8,
    fock_trunc: Union[int, Sequence[int]] = 9,
    use_full_cos: bool = False,
    amr_iteration: Union[str, int] = "latest",
    variation_variables: Optional[Mapping[str, Mapping[str, Any]]] = None,
    do_print_info: bool = False,
    data_filename: Optional[Union[str, os.PathLike]] = None,
    **analyze_kwargs,
):
    """One-step Palace -> ``QuantumAnalysis`` quantization workflow.

    Parameters
    ----------
    output_dir : str, path-like, mapping, or sequence
        Palace output directory or variation sweep specification.
    config_path : str, path-like, or mapping, optional
        Palace configuration JSON/JSONC file.
    junctions : mapping or sequence, optional
        Explicit junction metadata overriding config lumped ports.
    analyze : bool, optional
        If ``True`` (default), automatically run
        :meth:`~pyEPR.QuantumAnalysis.analyze_all_variations`.
    cos_trunc, fock_trunc, use_full_cos :
        Quantization options passed to ``analyze_all_variations``.
    amr_iteration : {"latest", "all"} or int, optional
        AMR iteration selector.  Default ``"latest"``.
    variation_variables : mapping, optional
        Optional sweep variable mapping per variation.
    do_print_info : bool, optional
        Whether to print summary variation tables.  Default ``False``.
    data_filename : str or path-like, optional
        Archive save path.
    ``**analyze_kwargs``
        Forwarded to :meth:`~pyEPR.QuantumAnalysis.analyze_all_variations`.

    Returns
    -------
    QuantumAnalysis
        Populated analysis object (with ``qa.results`` computed when
        ``analyze=True``).
    """
    pda = PalaceDistributedAnalysis(
        output_dir=output_dir,
        config_path=config_path,
        junctions=junctions,
        amr_iteration=amr_iteration,
        variation_variables=variation_variables,
        data_filename=data_filename,
    )
    pda.do_EPR_analysis(save=True)
    qa = pda.to_quantum_analysis(do_print_info=do_print_info, save_first=False)
    if analyze:
        qa.analyze_all_variations(
            cos_trunc=cos_trunc,
            fock_trunc=fock_trunc,
            use_full_cos=use_full_cos,
            print_result=False,
            **analyze_kwargs,
        )
    return qa


def run_palace(
    config_path: Union[str, os.PathLike],
    output_dir: Optional[Union[str, os.PathLike]] = None,
    *,
    n_procs: int = 1,
    mpiexec: Optional[str] = "mpiexec",
    palace_exe: str = "palace",
    check: bool = True,
    env: Optional[Mapping[str, str]] = None,
    extra_args: Optional[Sequence[str]] = None,
) -> Path:
    """Invoke an AWS Palace simulation subprocess and return its output path.

    Parameters
    ----------
    config_path : str or path-like
        Path to the Palace configuration JSON/JSONC file.
    output_dir : str or path-like, optional
        Expected Palace output directory; inferred from ``Problem.Output`` in
        ``config_path`` when omitted.
    n_procs : int, optional
        MPI rank count passed to ``mpiexec -n``.  Default ``1``.
    mpiexec : str or None, optional
        MPI launcher executable (pass ``None`` or set ``n_procs <= 1`` with
        ``mpiexec=""`` to launch ``palace_exe`` directly).  Default ``"mpiexec"``.
    palace_exe : str, optional
        Palace CLI executable name or full path.  Default ``"palace"``.
    check : bool, optional
        Passed to :func:`subprocess.run`.  Default ``True``.
    env : mapping, optional
        Optional environment variable overrides merged with ``os.environ``.
    extra_args : sequence of str, optional
        Additional CLI flags passed after ``config_path``.

    Returns
    -------
    pathlib.Path
        Resolved output directory path.
    """
    cfg_path = Path(config_path).resolve()
    parsed = parse_palace_config(cfg_path)
    out_path = Path(output_dir) if output_dir is not None else parsed["output_dir"]
    if out_path is None:
        out_path = cfg_path.parent / "postpro"

    cmd: List[str] = []
    if mpiexec and int(n_procs) >= 1:
        cmd.extend([str(mpiexec), "-n", str(int(n_procs)), str(palace_exe)])
    else:
        cmd.append(str(palace_exe))
    cmd.append(str(cfg_path))
    if extra_args:
        cmd.extend([str(a) for a in extra_args])

    run_env = dict(os.environ)
    if env:
        run_env.update({str(k): str(v) for k, v in env.items()})

    try:
        subprocess.run(cmd, check=check, env=run_env, cwd=str(cfg_path.parent))
    except FileNotFoundError as exc:
        raise FileNotFoundError(
            f"Palace or MPI launcher not found when executing {cmd!r}. "
            "Ensure `palace` (and `mpiexec` if used) is installed and on PATH."
        ) from exc

    return out_path.resolve()
