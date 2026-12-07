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
        SIIIA-MATH: Soluciones de Ingeniería. México.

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

## Library importation.
import sys                                                                                                                              # Loaded-module checks for soft deps.
from typing import Any                                                                                                                  # Type hinting support.
import numpy as np                                                                                                                      # Core numerical operations.

from mGFD.exceptions import CloudShapeError                                                                                             # Point cloud shape validation error.

def map_classification_to_flag(labels: Any) -> np.ndarray:                                                                              # Map string labels to numeric flags.
    """
    map_classification_to_flag
    Map textual node classifications ('interior', 'boundary', 'hole', 'interior_boundary',
    'inner_boundary') to integer mGFD boundary flags (0, 1, 2).
    """
    cls  = np.char.strip(np.char.lower(np.asarray(labels).astype(str)))                                                                 # Normalize strings cleanly.
    flag = np.zeros(cls.shape, dtype=np.int64)                                                                                          # Default all nodes to interior (0).
    flag[np.isin(cls, ["boundary"])]                                    = 1                                                             # Outer boundary flag = 1.
    flag[np.isin(cls, ["hole", "interior_boundary", "inner_boundary"])] = 2                                                             # Inner hole boundary flag = 2.
    return flag                                                                                                                         # Return integer flag vector.

def normalize_cloud_array(arr: Any) -> np.ndarray:                                                                                      # Normalize 2D cloud array to (m, 3).
    """
    normalize_cloud_array
    Validate that an array has shape (m, 2) or (m, 3) and return a contiguous float64
    array with columns [x, y, flag] (padding flag=0 when only 2 columns are supplied).
    """
    pts = np.asarray(arr, dtype=np.float64)                                                                                             # Cast to float64 ndarray.
    if pts.ndim != 2 or pts.shape[1] not in (2, 3):                                                                                     # Enforce valid 2D point cloud shape.
        raise CloudShapeError(                                                                                                          # Reject incompatible dimensions.
            f"Point cloud must have shape (m, 2) or (m, 3), got {pts.shape}."                                                           # Detailed diagnostic message.
        )                                                                                                                               # End error raise.
    if pts.shape[1] == 2:                                                                                                               # Pad missing boundary flag column.
        pts = np.column_stack([pts[:, 0], pts[:, 1], np.zeros(pts.shape[0], dtype=np.float64)])                                         # Append zero flag column.
    return np.ascontiguousarray(pts, dtype=np.float64)                                                                                  # Return contiguous (m, 3) array.

def extract_cloud(p: Any) -> np.ndarray:                                                                                                # Extract NumPy array from input.
    """
    extract_cloud
    Extract a contiguous (m, 3) float64 [x, y, flag] NumPy array from NumPy arrays,
    Python sequences, pandas DataFrames, or xarray DataArrays/Datasets without requiring
    pandas or xarray as mandatory dependencies.
    """
    if "pandas" in sys.modules:                                                                                                         # Check loaded pandas soft dep.
        import pandas as pd                                                                                                             # Local import only when active.
        if isinstance(p, pd.DataFrame):                                                                                                 # Handle pandas DataFrame input.
            col_map = {str(col).strip().lower(): col for col in p.columns}                                                              # Case-insensitive column lookup.
            if "x" in col_map and "y" in col_map:                                                                                       # Named coordinate columns path.
                x = np.asarray(p[col_map["x"]].to_numpy(), dtype=np.float64)                                                            # Extract X column.
                y = np.asarray(p[col_map["y"]].to_numpy(), dtype=np.float64)                                                            # Extract Y column.
                if "flag" in col_map:                                                                                                   # Explicit numeric flag column.
                    flag = np.asarray(p[col_map["flag"]].to_numpy(), dtype=np.float64)                                                  # Extract flag column.
                elif "classification" in col_map:                                                                                       # String classification column.
                    flag = map_classification_to_flag(p[col_map["classification"]].to_numpy()).astype(np.float64)                       # Map labels to flags.
                else:                                                                                                                   # No boundary column provided.
                    flag = np.zeros(x.shape, dtype=np.float64)                                                                          # Default to interior flags.
                return np.ascontiguousarray(np.column_stack([x, y, flag]), dtype=np.float64)                                            # Return assembled cloud array.
            return normalize_cloud_array(p.to_numpy())                                                                                  # Positional columns fallback.
        if isinstance(p, pd.Series):                                                                                                    # Handle raw pandas Series.
            return np.asarray(p.to_numpy())                                                                                             # Forward to downstream validator.

    if "xarray" in sys.modules:                                                                                                         # Check loaded xarray soft dep.
        import xarray as xr                                                                                                             # Local import only when active.
        if isinstance(p, xr.Dataset):                                                                                                   # Handle xarray Dataset input.
            var_map = {str(name).strip().lower(): name for name in list(p.data_vars) + list(p.coords)}                                  # Case-insensitive variable map.
            if "x" in var_map and "y" in var_map:                                                                                       # Named coordinate variables path.
                x = np.asarray(p[var_map["x"]].values, dtype=np.float64).ravel()                                                        # Extract X variable.
                y = np.asarray(p[var_map["y"]].values, dtype=np.float64).ravel()                                                        # Extract Y variable.
                if "flag" in var_map:                                                                                                   # Explicit flag variable.
                    flag = np.asarray(p[var_map["flag"]].values, dtype=np.float64).ravel()                                              # Extract flag variable.
                elif "classification" in var_map:                                                                                       # Classification label variable.
                    flag = map_classification_to_flag(p[var_map["classification"]].values).ravel().astype(np.float64)                   # Map labels to flags.
                else:                                                                                                                   # No flag variable present.
                    flag = np.zeros(x.shape, dtype=np.float64)                                                                          # Default to interior flags.
                return np.ascontiguousarray(np.column_stack([x, y, flag]), dtype=np.float64)                                            # Return assembled cloud array.
            for candidate in ("cloud", "points", "p"):                                                                                  # Check packed array variables.
                if candidate in var_map:                                                                                                # Found packed point array.
                    return normalize_cloud_array(p[var_map[candidate]].values)                                                          # Normalize packed array.
        if isinstance(p, xr.DataArray):                                                                                                 # Handle xarray DataArray input.
            return normalize_cloud_array(p.values)                                                                                      # Normalize underlying ndarray.

    if isinstance(p, (list, tuple, np.ndarray)):                                                                                        # Standard array-like inputs.
        arr = np.asarray(p)                                                                                                             # Convert to NumPy array.
        if arr.ndim == 2 and arr.shape[1] in (2, 3):                                                                                    # Valid cloud array shape.
            return normalize_cloud_array(arr)                                                                                           # Return contiguous (m, 3) array.
        return arr                                                                                                                      # Let caller raise CloudShapeError.

    return p                                                                                                                            # Forward unknown type unchanged.

def repack_solution(p_orig: Any, u_ap: np.ndarray) -> Any:                                                                              # Repack solution into container.
    """
    repack_solution
    Attach a computed stationary (1D) or transient (2D) solution back onto a copy of
    the original pandas DataFrame or xarray DataArray when applicable.
    """
    u = np.squeeze(np.asarray(u_ap))                                                                                                    # Normalize solution dimensions.
    if "pandas" in sys.modules:                                                                                                         # Check loaded pandas soft dep.
        import pandas as pd                                                                                                             # Local import only when active.
        if isinstance(p_orig, pd.DataFrame):                                                                                            # Repack into DataFrame copy.
            df = p_orig.copy()                                                                                                          # Mutable copy of input table.
            if u.ndim == 1:                                                                                                             # Stationary 1D solution.
                df["u_ap"] = u                                                                                                          # type: ignore
            else:                                                                                                                       # Transient 2D solution.
                for k in range(u.shape[1]):                                                                                             # Attach one column per time step.
                    df[f"u_ap_t{k}"] = u[:, k]                                                                                          # type: ignore
            return df                                                                                                                   # Return augmented DataFrame.

    if "xarray" in sys.modules:                                                                                                         # Check loaded xarray soft dep.
        import xarray as xr                                                                                                             # Local import only when active.
        if isinstance(p_orig, xr.DataArray):                                                                                            # Repack into xarray Dataset.
            xa = p_orig.copy()                                                                                                          # Copy original DataArray.
            ds = xr.Dataset({"cloud": xa})                                                                                              # Wrap cloud into Dataset.
            if u.ndim == 1:                                                                                                             # Stationary solution variable.
                ds["u_ap"] = (xa.dims[0], u)                                                                                            # Attach 1D spatial field.
            else:                                                                                                                       # Transient solution variable.
                ds["u_ap"] = ((xa.dims[0], "time"), u)                                                                                  # Attach 2D space-time field.
            return ds                                                                                                                   # Return augmented Dataset.

    return u_ap                                                                                                                         # Fallback to raw NumPy solution.

def solution_to_dataframe(p: np.ndarray, u_ap: np.ndarray) -> Any:                                                                      # Build pandas DataFrame output.
    """
    solution_to_dataframe
    Build a pandas DataFrame containing columns ['x', 'y', 'flag'] alongside 'u_ap'
    (stationary) or 'u_ap_t0'..'u_ap_t{K-1}' (transient).
    """
    try:                                                                                                                                # Lazy optional pandas import.
        import pandas as pd                                                                                                             # Import pandas on demand.
    except ImportError as exc:                                                                                                          # Actionable missing-dep error.
        raise ImportError(                                                                                                              # Inform user how to install.
            "Optional dependency 'pandas' is required for DataFrame export. Install it with `pip install pandas`."                      # Actionable install hint.
        ) from exc                                                                                                                      # Chain original ImportError.

    pts  = normalize_cloud_array(p)                                                                                                     # Ensure (m, 3) float64 array.
    u    = np.squeeze(np.asarray(u_ap))                                                                                                 # Normalize solution dimensions.
    data = {"x": pts[:, 0], "y": pts[:, 1], "flag": pts[:, 2].astype(np.int64)}                                                         # Base spatial columns.
    if u.ndim == 1:                                                                                                                     # Stationary scalar field.
        data["u_ap"] = u                                                                                                                # Attach single solution column.
    else:                                                                                                                               # Transient space-time matrix.
        for k in range(u.shape[1]):                                                                                                     # Attach per-step solution columns.
            data[f"u_ap_t{k}"] = u[:, k]                                                                                                # Time step k column.
    return pd.DataFrame(data)                                                                                                           # Return constructed DataFrame.

def solution_to_xarray(p: np.ndarray, u_ap: np.ndarray) -> Any:                                                                         # Build xarray Dataset output.
    """
    solution_to_xarray
    Build an xarray Dataset storing node coordinates ('x', 'y', 'flag') and 'u_ap' over
    ('node',) for stationary problems or ('node', 'time') for transient problems.
    """
    try:                                                                                                                                # Lazy optional xarray import.
        import xarray as xr                                                                                                             # Import xarray on demand.
    except ImportError as exc:                                                                                                          # Actionable missing-dep error.
        raise ImportError(                                                                                                              # Inform user how to install.
            "Optional dependency 'xarray' is required for xarray export. Install it with `pip install xarray`."                         # Actionable install hint.
        ) from exc                                                                                                                      # Chain original ImportError.

    pts = normalize_cloud_array(p)                                                                                                      # Ensure (m, 3) float64 array.
    u   = np.squeeze(np.asarray(u_ap))                                                                                                  # Normalize solution dimensions.
    coords = {                                                                                                                          # Node coordinate metadata.
        "x": ("node", pts[:, 0]),                                                                                                       # X coordinate vector.
        "y": ("node", pts[:, 1]),                                                                                                       # Y coordinate vector.
        "flag": ("node", pts[:, 2].astype(np.int64)),                                                                                   # Integer boundary flag vector.
    }                                                                                                                                   # End coordinates mapping.
    data_vars = {"u_ap": (("node",), u) if u.ndim == 1 else (("node", "time"), u)}                                                      # Stationary or transient field.
    return xr.Dataset(data_vars=data_vars, coords=coords)                                                                               # Return labeled xarray Dataset.
