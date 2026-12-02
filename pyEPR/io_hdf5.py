"""
Versioned HDF5 persistence (``schema_version = "2.0"``) for pyEPR datasets.

Replaces raw Python ``pickle`` serialization with portable, self-describing
HDF5 archives (requiring ``h5py`` as an optional ``[hdf5]`` dependency) while
retaining 100% transparent backwards compatibility with legacy ``pickle``
archives via magic-byte detection (:func:`is_hdf5_file`).
"""
# pylint: disable=invalid-name

from __future__ import annotations

import os
from collections import OrderedDict
from pathlib import Path
from typing import Any, Mapping, Union

import numpy as np
import pandas as pd
from addict import Dict as AddictDict

__all__ = [
    "HDF5_MAGIC",
    "SCHEMA_VERSION",
    "is_hdf5_file",
    "load_epr_hdf5",
    "save_epr_hdf5",
]

HDF5_MAGIC = b"\x89HDF\r\n\x1a\n"
SCHEMA_VERSION = "2.0"


def _require_h5py():
    """Import h5py lazily so base ``import pyEPR`` never hard-requires it."""
    try:
        import h5py  # pylint: disable=import-error,import-outside-toplevel

        return h5py
    except Exception as exc:
        raise ImportError(
            "h5py is required for HDF5 persistence. Install it with "
            "`pip install 'pyEPR-quantum[hdf5]'`."
        ) from exc


def is_hdf5_file(filepath: Union[str, os.PathLike]) -> bool:
    """Return ``True`` if ``filepath`` starts with the 8-byte HDF5 signature."""
    p = Path(filepath)
    if not p.is_file():
        return False
    try:
        with open(p, "rb") as fh:
            return fh.read(len(HDF5_MAGIC)) == HDF5_MAGIC
    except OSError:
        return False


def _encode_index(group, key: str, idx: pd.Index, h5py_mod) -> None:
    """Serialize a pandas Index or MultiIndex cleanly into an HDF5 subgroup."""
    sub = group.create_group(key)
    if isinstance(idx, pd.MultiIndex):
        sub.attrs["_type"] = "MultiIndex"
        sub.attrs["nlevels"] = idx.nlevels
        names_arr = np.array(
            ["" if nm is None else str(nm) for nm in idx.names],
            dtype=h5py_mod.string_dtype(encoding="utf-8"),
        )
        sub.create_dataset("names", data=names_arr)
        for lvl in range(idx.nlevels):
            _write_array_or_str(sub, f"level_{lvl}", idx.get_level_values(lvl).to_numpy(), h5py_mod)
    else:
        sub.attrs["_type"] = "Index"
        if idx.name is not None:
            sub.attrs["name"] = str(idx.name)
            sub.attrs["name_type"] = type(idx.name).__name__
        _write_array_or_str(sub, "values", idx.to_numpy(), h5py_mod)


def _decode_index(sub) -> pd.Index:
    """Deserialize an HDF5-stored pandas Index or MultiIndex."""
    itype = str(sub.attrs.get("_type", "Index"))
    if itype == "MultiIndex":
        nlevels = int(sub.attrs["nlevels"])
        names_raw = _decode_array_or_str(sub["names"]).tolist()
        names = [None if s == "" else s for s in names_raw]
        arrays = [_decode_array_or_str(sub[f"level_{lvl}"]) for lvl in range(nlevels)]
        return pd.MultiIndex.from_arrays(arrays, names=names)

    vals = _decode_array_or_str(sub["values"])
    name = sub.attrs.get("name")
    if name is not None:
        name = str(name)
    return pd.Index(vals, name=name)


def _write_array_or_str(group, name: str, arr: np.ndarray, h5py_mod) -> None:
    """Write numeric, boolean, or string/object arrays cleanly to HDF5."""
    arr = np.asarray(arr)
    if arr.dtype == object or arr.dtype.kind in ("U", "S", "O"):
        # Check if object elements are complex Python structures (e.g. Series inside Series)
        if arr.dtype == object and len(arr) > 0 and not all(
            isinstance(x, (str, bytes, np.str_, np.bytes_, int, float, np.integer, np.floating, bool, np.bool_)) or x is None
            for x in arr.ravel()
        ):
            sub = group.create_group(name)
            sub.attrs["_type"] = "object_list"
            sub.attrs["length"] = len(arr)
            for idx, item in enumerate(arr.tolist()):
                _write_node(sub, str(idx), item, h5py_mod)
            return

        str_dt = h5py_mod.string_dtype(encoding="utf-8")
        encoded = np.array(["" if x is None else str(x) for x in arr.ravel()], dtype=str_dt).reshape(arr.shape)
        ds = group.create_dataset(name, data=encoded, dtype=str_dt)
        # Track integer/float kind hint when index consists of numeric strings or ints
        if arr.dtype.kind == "O":
            kinds = {type(x).__name__ for x in arr.ravel() if x is not None}
            if kinds == {"int"} or kinds == {"int64"}:
                ds.attrs["_elem_cast"] = "int"
    else:
        group.create_dataset(name, data=arr)


def _decode_array_or_str(node) -> np.ndarray:
    """Decode numeric or UTF-8 string HDF5 dataset/group back to NumPy."""
    if hasattr(node, "attrs") and str(node.attrs.get("_type", "")) == "object_list":
        length = int(node.attrs["length"])
        arr = np.empty(length, dtype=object)
        for i in range(length):
            arr[i] = _read_node(node[str(i)])
        return arr

    raw = node[()]
    arr = np.asarray(raw)
    if arr.dtype.kind in ("S", "O"):
        decoded = np.array(
            [x.decode("utf-8") if isinstance(x, (bytes, np.bytes_)) else str(x) for x in arr.ravel()],
            dtype=object,
        ).reshape(arr.shape)
        if str(node.attrs.get("_elem_cast", "")) == "int":
            return np.array([int(x) for x in decoded.ravel()], dtype=np.int64).reshape(arr.shape)
        return decoded
    return arr


def _write_node(parent, name: str, obj: Any, h5py_mod) -> None:
    """Recursively serialize any Python / NumPy / pandas object into HDF5."""
    if obj is None:
        grp = parent.create_group(name)
        grp.attrs["_type"] = "none"
        return

    if callable(obj) and not isinstance(obj, (dict, pd.DataFrame, pd.Series, np.ndarray)):
        grp = parent.create_group(name)
        grp.attrs["_type"] = "none"
        return

    if isinstance(obj, pd.DataFrame):
        grp = parent.create_group(name)
        grp.attrs["_type"] = "DataFrame"
        _encode_index(grp, "index", obj.index, h5py_mod)
        _encode_index(grp, "columns", obj.columns, h5py_mod)
        if obj.shape[1] == 0:
            grp.attrs["_empty_cols"] = True
        else:
            vals = obj.to_numpy()
            if vals.dtype == object or any(dt == object for dt in obj.dtypes):
                cols_grp = grp.create_group("cols")
                for col_i in range(obj.shape[1]):
                    _write_array_or_str(cols_grp, str(col_i), obj.iloc[:, col_i].to_numpy(), h5py_mod)
                grp.attrs["_colwise"] = True
            else:
                grp.create_dataset("values", data=vals)
        return

    if isinstance(obj, pd.Series):
        grp = parent.create_group(name)
        grp.attrs["_type"] = "Series"
        _encode_index(grp, "index", obj.index, h5py_mod)
        if obj.name is not None:
            grp.attrs["series_name"] = str(obj.name)
        _write_array_or_str(grp, "values", obj.to_numpy(), h5py_mod)
        return

    if isinstance(obj, Mapping):
        grp = parent.create_group(name)
        grp.attrs["_type"] = "dict"
        keys = list(obj.keys())
        key_names = [str(k) for k in keys]
        key_types = [type(k).__name__ for k in keys]
        str_dt = h5py_mod.string_dtype(encoding="utf-8")
        grp.create_dataset("_key_order", data=np.array(key_names, dtype=str_dt), dtype=str_dt)
        grp.create_dataset("_key_types", data=np.array(key_types, dtype=str_dt), dtype=str_dt)
        items_grp = grp.create_group("items")
        for idx, (_orig_k, val) in enumerate(obj.items()):
            _write_node(items_grp, str(idx), val, h5py_mod)
        return

    if isinstance(obj, (list, tuple)):
        grp = parent.create_group(name)
        grp.attrs["_type"] = "tuple" if isinstance(obj, tuple) else "list"
        grp.attrs["length"] = len(obj)
        for idx, item in enumerate(obj):
            _write_node(grp, str(idx), item, h5py_mod)
        return

    if isinstance(obj, np.ndarray):
        grp = parent.create_group(name)
        grp.attrs["_type"] = "ndarray"
        _write_array_or_str(grp, "data", obj, h5py_mod)
        return

    if isinstance(obj, (bool, np.bool_)):
        grp = parent.create_group(name)
        grp.attrs["_type"] = "bool"
        grp.attrs["value"] = bool(obj)
        return

    if isinstance(obj, (int, np.integer)):
        grp = parent.create_group(name)
        grp.attrs["_type"] = "int"
        grp.attrs["value"] = int(obj)
        return

    if isinstance(obj, (float, np.floating)):
        grp = parent.create_group(name)
        grp.attrs["_type"] = "float"
        grp.attrs["value"] = float(obj)
        return

    if isinstance(obj, (complex, np.complexfloating)):
        grp = parent.create_group(name)
        grp.attrs["_type"] = "complex"
        grp.attrs["real"] = float(obj.real)
        grp.attrs["imag"] = float(obj.imag)
        return

    if isinstance(obj, (str, bytes)):
        grp = parent.create_group(name)
        grp.attrs["_type"] = "str"
        grp.attrs["value"] = obj.decode("utf-8") if isinstance(obj, bytes) else obj
        return

    # Fallback string representation
    grp = parent.create_group(name)
    grp.attrs["_type"] = "str"
    grp.attrs["value"] = str(obj)


def _cast_dict_key(key_str: str, type_name: str) -> Any:
    if type_name in ("int", "int64", "int32"):
        return int(key_str)
    if type_name in ("float", "float64", "float32"):
        return float(key_str)
    return key_str


def _read_node(node) -> Any:
    """Recursively reconstruct Python / NumPy / pandas objects from HDF5."""
    t = str(node.attrs.get("_type", ""))
    if t == "none":
        return None
    if t == "bool":
        return bool(node.attrs["value"])
    if t == "int":
        return int(node.attrs["value"])
    if t == "float":
        return float(node.attrs["value"])
    if t == "complex":
        return complex(float(node.attrs["real"]), float(node.attrs["imag"]))
    if t == "str":
        val = node.attrs["value"]
        return val.decode("utf-8") if isinstance(val, bytes) else str(val)
    if t == "ndarray":
        return _decode_array_or_str(node["data"])
    if t in ("list", "tuple"):
        length = int(node.attrs["length"])
        items = [_read_node(node[str(i)]) for i in range(length)]
        return tuple(items) if t == "tuple" else items
    if t == "Series":
        idx = _decode_index(node["index"])
        vals = _decode_array_or_str(node["values"])
        sname = node.attrs.get("series_name")
        return pd.Series(vals, index=idx, name=str(sname) if sname is not None else None)
    if t == "DataFrame":
        idx = _decode_index(node["index"])
        cols = _decode_index(node["columns"])
        if node.attrs.get("_empty_cols", False):
            return pd.DataFrame(index=idx, columns=cols)
        if node.attrs.get("_colwise", False):
            cols_grp = node["cols"]
            data = {
                cols[i]: _decode_array_or_str(cols_grp[str(i)])
                for i in range(len(cols))
            }
            df = pd.DataFrame(data, index=idx)
            df.columns = cols
            return df
        vals = np.asarray(node["values"][()])
        return pd.DataFrame(vals, index=idx, columns=cols)
    if t == "dict":
        k_names = _decode_array_or_str(node["_key_order"]).tolist()
        k_types = _decode_array_or_str(node["_key_types"]).tolist()
        items_grp = node["items"]
        out = OrderedDict()
        for i, (kn, kt) in enumerate(zip(k_names, k_types)):
            out[_cast_dict_key(kn, kt)] = _read_node(items_grp[str(i)])
        return out
    raise ValueError(f"Unsupported HDF5 node type {t!r}.")


def save_epr_hdf5(
    filepath: Union[str, os.PathLike],
    data: Mapping[str, Any],
) -> str:
    """Save a pyEPR results dictionary into a versioned HDF5 archive.

    Parameters
    ----------
    filepath : str or path-like
        Destination HDF5 file path.
    data : mapping
        Dictionary containing ``project_info`` and ``results``.

    Returns
    -------
    str
        Resolved path to the saved HDF5 file.
    """
    h5py = _require_h5py()
    out_path = Path(filepath)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(out_path, "w") as f:
        f.attrs["schema_version"] = SCHEMA_VERSION
        f.attrs["format"] = "pyEPR_HDF5"
        _write_node(f, "root", dict(data), h5py)
    return str(out_path)


def load_epr_hdf5(filepath: Union[str, os.PathLike]) -> AddictDict:
    """Load a versioned HDF5 pyEPR results archive into an ``AddictDict``."""
    h5py = _require_h5py()
    with h5py.File(Path(filepath), "r") as f:
        root_data = _read_node(f["root"])
    return AddictDict(root_data)
