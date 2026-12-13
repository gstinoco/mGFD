"""
mGFD.utils.adapters - In-Memory Data Structure Adapters

Overview:
    Provides soft-dependency adapters integrating pandas DataFrames and xarray
    DataArrays/Datasets into mGFD without making either library a mandatory dependency.
    Normalizes coordinate inputs into contiguous (m, 3) [x, y, flag] NumPy arrays and
    repacks numerical solutions back into tabular or labeled scientific containers.

Public API:
    map_classification_to_flag  Convert string node labels into numeric boundary flags.
    normalize_cloud_array       Validate and normalize (m, 2) or (m, 3) arrays to (m, 3).
    extract_cloud               Extract (m, 3) float64 ndarray from NumPy, pandas, or xarray.
    repack_solution             Attach a computed solution back onto its original container.
    solution_to_dataframe       Convert (p, u_ap) into a pandas DataFrame.
    solution_to_xarray          Convert (p, u_ap) into an xarray Dataset.

Credits:
    All the codes presented below were developed by:
        Dr. Gerardo Tinoco-Guerrero
        Dr. Francisco Javier Domínguez-Mota
        Dr. José Alberto Guzmán-Torres
        Universidad Michoacana de San Nicolás de Hidalgo
        gerardo.tinoco@umich.mx

    With the funding of:
        Secretary of Science, Humanities, Technology and Innovation, SECIHTI. México.
        Coordination of Scientific Research, CIC-UMSNH. México.
        Aula CIMNE-Morelia. México.
        SIIIA MATH: Soluciones de Ingeniería. México.

    Based on the theoretical concepts presented in:
        "mGFD: A meshless generalized finite difference method",
        Gerardo Tinoco-Guerrero, Francisco Javier Domínguez-Mota, José Alberto Guzmán-Torres,
        Gabriela Pedraza-Jiménez, José Gerardo Tinoco-Ruiz,
        Computers & Mathematics with Applications, Volume 195 (2025) 396-418.
        https://doi.org/10.1016/j.camwa.2025.07.034

Date:
    August, 2026.
Last Modification:
    December, 2026.
"""

import sys
from typing import Any

import numpy as np

from mGFD.exceptions import CloudShapeError


def map_classification_to_flag(labels: Any) -> np.ndarray:
    """
    map_classification_to_flag
    Map textual node classifications ('interior', 'boundary', 'hole', 'interior_boundary',
    'inner_boundary') to integer mGFD boundary flags (0, 1, 2).
    """
    # Normalize string labels (case and whitespace) and map them onto mGFD's
    # numeric boundary codes: 0 = interior, 1 = outer boundary, 2 = hole/inner.
    cls = np.char.strip(np.char.lower(np.asarray(labels).astype(str)))
    flag = np.zeros(cls.shape, dtype=np.int64)
    flag[np.isin(cls, ["boundary"])] = 1
    flag[np.isin(cls, ["hole", "interior_boundary", "inner_boundary"])] = 2
    return flag


def normalize_cloud_array(arr: Any) -> np.ndarray:
    """
    normalize_cloud_array
    Validate that an array has shape (m, 2) or (m, 3) and return a contiguous float64
    array with columns [x, y, flag] (padding flag=0 when only 2 columns are supplied).
    """
    # Enforce a 2D (m, 2) or (m, 3) layout, padding missing boundary flags with
    # zeros (all interior) and guaranteeing C-contiguous float64 storage.
    pts = np.asarray(arr, dtype=np.float64)
    if pts.ndim != 2 or pts.shape[1] not in (2, 3):
        raise CloudShapeError(f"Point cloud must have shape (m, 2) or (m, 3), got {pts.shape}.")
    if pts.shape[1] == 2:
        pts = np.column_stack([pts[:, 0], pts[:, 1], np.zeros(pts.shape[0], dtype=np.float64)])
    return np.ascontiguousarray(pts, dtype=np.float64)


def extract_cloud(p: Any) -> np.ndarray:
    """Extract a contiguous ``(m, 3)`` ``[x, y, flag]`` array from common containers.

    Supports NumPy arrays, Python sequences, ``pandas.DataFrame``, and
    ``xarray.DataArray`` / ``xarray.Dataset`` without requiring optional packages.

    Parameters
    ----------
    p : array_like, pandas.DataFrame, or xarray.DataArray
        Input point cloud container.

    Returns
    -------
    ndarray of float, shape (m, 3)
        Normalized float64 point cloud array.
    """
    # Inspect sys.modules before checking pandas or xarray types so callers who
    # only pass NumPy arrays never trigger optional third-party imports.
    if "pandas" in sys.modules:
        import pandas as pd

        if isinstance(p, pd.DataFrame):
            # Extract named coordinate/flag columns when present; otherwise
            # fall back to positional 2- or 3-column numeric conversion.
            col_map = {str(col).strip().lower(): col for col in p.columns}
            if "x" in col_map and "y" in col_map:
                x = np.asarray(p[col_map["x"]].to_numpy(), dtype=np.float64)
                y = np.asarray(p[col_map["y"]].to_numpy(), dtype=np.float64)
                if "flag" in col_map:
                    flag = np.asarray(p[col_map["flag"]].to_numpy(), dtype=np.float64)
                elif "classification" in col_map:
                    flag = map_classification_to_flag(
                        p[col_map["classification"]].to_numpy()
                    ).astype(np.float64)
                else:
                    flag = np.zeros(x.shape, dtype=np.float64)
                return np.ascontiguousarray(np.column_stack([x, y, flag]), dtype=np.float64)
            return normalize_cloud_array(p.to_numpy())
        if isinstance(p, pd.Series):
            return np.asarray(p.to_numpy())

    if "xarray" in sys.modules:
        import xarray as xr

        if isinstance(p, xr.Dataset):
            # Search both data variables and coordinates for x/y/flag vectors,
            # or fall back to a packed ('cloud', 'points', 'p') array variable.
            var_map = {
                str(name).strip().lower(): name for name in list(p.data_vars) + list(p.coords)
            }
            if "x" in var_map and "y" in var_map:
                x = np.asarray(p[var_map["x"]].values, dtype=np.float64).ravel()
                y = np.asarray(p[var_map["y"]].values, dtype=np.float64).ravel()
                if "flag" in var_map:
                    flag = np.asarray(p[var_map["flag"]].values, dtype=np.float64).ravel()
                elif "classification" in var_map:
                    flag = (
                        map_classification_to_flag(p[var_map["classification"]].values)
                        .ravel()
                        .astype(np.float64)
                    )
                else:
                    flag = np.zeros(x.shape, dtype=np.float64)
                return np.ascontiguousarray(np.column_stack([x, y, flag]), dtype=np.float64)
            for candidate in ("cloud", "points", "p"):
                if candidate in var_map:
                    return normalize_cloud_array(p[var_map[candidate]].values)
        if isinstance(p, xr.DataArray):
            return normalize_cloud_array(p.values)

    # Standard NumPy arrays and Python sequences pass through normalization when
    # they match a 2- or 3-column point cloud shape.
    if isinstance(p, (list, tuple, np.ndarray)):
        arr = np.asarray(p)
        if arr.ndim == 2 and arr.shape[1] in (2, 3):
            return normalize_cloud_array(arr)
        return arr

    return p


def repack_solution(p_orig: Any, u_ap: np.ndarray) -> Any:
    """Attach a computed solution back onto a copy of a DataFrame or DataArray.

    Parameters
    ----------
    p_orig : any
        Original input container (NumPy array, DataFrame, or DataArray).
    u_ap : ndarray of float
        Stationary ``(m,)`` or transient ``(m, t)`` solution array.

    Returns
    -------
    any
        Container matching ``p_orig`` with solution columns attached, or ``u_ap``.
    """
    # Mirror the caller's original tabular or labeled container without mutating
    # it in place; plain NumPy inputs return the raw solution array unchanged.
    u = np.squeeze(np.asarray(u_ap))
    if "pandas" in sys.modules:
        import pandas as pd

        if isinstance(p_orig, pd.DataFrame):
            df = p_orig.copy()
            if u.ndim == 1:
                df["u_ap"] = u  # type: ignore
            else:
                for k in range(u.shape[1]):
                    df[f"u_ap_t{k}"] = u[:, k]  # type: ignore
            return df

    if "xarray" in sys.modules:
        import xarray as xr

        if isinstance(p_orig, xr.DataArray):
            xa = p_orig.copy()
            ds = xr.Dataset({"cloud": xa})
            if u.ndim == 1:
                ds["u_ap"] = (xa.dims[0], u)
            else:
                ds["u_ap"] = ((xa.dims[0], "time"), u)
            return ds

    return u_ap


def solution_to_dataframe(p: np.ndarray, u_ap: np.ndarray) -> Any:
    """Build a ``pandas.DataFrame`` with coordinates and nodal solution columns.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud coordinates and boundary flags.
    u_ap : ndarray of float
        Stationary ``(m,)`` or transient ``(m, t)`` solution array.

    Returns
    -------
    pandas.DataFrame
        Table with ``['x', 'y', 'flag', 'u_ap']`` (or ``u_ap_t0`` ... columns).
    """
    try:
        import pandas as pd
    except ImportError as exc:
        raise ImportError(
            "Optional dependency 'pandas' is required for DataFrame export. Install it with `pip install pandas`."
        ) from exc

    # Assemble coordinate columns alongside either a single stationary 'u_ap'
    # column or per-step 'u_ap_t{k}' columns for transient solutions.
    pts = normalize_cloud_array(p)
    u = np.squeeze(np.asarray(u_ap))
    data = {"x": pts[:, 0], "y": pts[:, 1], "flag": pts[:, 2].astype(np.int64)}
    if u.ndim == 1:
        data["u_ap"] = u
    else:
        for k in range(u.shape[1]):
            data[f"u_ap_t{k}"] = u[:, k]
    return pd.DataFrame(data)


def solution_to_xarray(p: np.ndarray, u_ap: np.ndarray) -> Any:
    """Build an ``xarray.Dataset`` with node coordinates and solution field ``u_ap``.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud coordinates and boundary flags.
    u_ap : ndarray of float
        Stationary ``(m,)`` or transient ``(m, t)`` solution array.

    Returns
    -------
    xarray.Dataset
        Dataset indexed by ``('node',)`` or ``('node', 'time')``.
    """
    try:
        import xarray as xr
    except ImportError as exc:
        raise ImportError(
            "Optional dependency 'xarray' is required for xarray export. Install it with `pip install xarray`."
        ) from exc

    # Store coordinates along the 'node' axis and index u_ap by ('node',) for
    # stationary solves or ('node', 'time') for transient histories.
    pts = normalize_cloud_array(p)
    u = np.squeeze(np.asarray(u_ap))
    coords = {
        "x": ("node", pts[:, 0]),
        "y": ("node", pts[:, 1]),
        "flag": ("node", pts[:, 2].astype(np.int64)),
    }
    data_vars = {"u_ap": (("node",), u) if u.ndim == 1 else (("node", "time"), u)}
    return xr.Dataset(data_vars=data_vars, coords=coords)
