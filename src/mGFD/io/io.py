"""
mGFD.io.io - Multi-Format Point Cloud Ingestion and Solution Export

Overview:
    Provides point cloud loaders and solution exporters across standard scientific
    file formats without adding mandatory dependencies:
      - Text tabular:   .csv, .txt, .dat (headered or headerless, comma/semicolon/whitespace)
      - NumPy binary:   .npy, .npz
      - Mesh / VTK:     .vtk, .vtp, .vtu, .ply, .stl, .obj (via PyVista, with automatic
                        boundary edge detection when no Flag field is stored)
      - JSON / GeoJSON: .json, .geojson (Point/MultiPoint/Polygon/MultiPolygon features)
      - Optional:       .parquet, .xlsx, .xls (via pandas), .nc (via xarray)

Public API:
    SUPPORTED_CLOUD_FORMATS     Tuple of supported input file extensions.
    load_points                 Load a point cloud from CSV/TXT/DAT into (m, 3) [x, y, flag].
    load_cloud                  Unified multi-format point cloud loader dispatching by extension.
    load_cloud_regions          Read optional integer region IDs from a CSV point cloud file.
    save_solution               Save a PDE solution to .npy, .npz, .csv, VTK, .parquet, or .nc.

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
    May, 2024.
Last Modification:
    December, 2026.
"""

import csv
import json
import logging
import os
from typing import Any, List, Optional, Tuple

import numpy as np
from scipy.spatial import cKDTree

from mGFD.utils.adapters import (
    extract_cloud,
    map_classification_to_flag,
    normalize_cloud_array,
    solution_to_dataframe,
    solution_to_xarray,
)

logger = logging.getLogger(__name__)

_TEXT_FORMATS = (".csv", ".txt", ".dat")
_VTK_FORMATS = (".vtk", ".vtp", ".vtu", ".ply", ".stl", ".obj")
_JSON_FORMATS = (".json", ".geojson")

SUPPORTED_CLOUD_FORMATS: Tuple[str, ...] = (
    ".csv",
    ".txt",
    ".dat",
    ".npy",
    ".npz",
    ".vtk",
    ".vtp",
    ".vtu",
    ".ply",
    ".stl",
    ".obj",
    ".json",
    ".geojson",
    ".parquet",
    ".xlsx",
    ".xls",
    ".nc",
)


def _detect_delimiter(file_path: str) -> Optional[str]:
    """
    Inspect the first non-empty line to distinguish comma, semicolon, and whitespace files.

    Parameters
    ----------
    file_path : str
        Path to the delimited text file.

    Returns
    -------
    str or None
        Detected delimiter (``','`` or ``';'``), or ``None`` for arbitrary whitespace.
    """
    # Scan past leading blank or comment lines (stripping any UTF-8 BOM via
    # utf-8-sig) and infer whether fields are separated by commas, semicolons,
    # or arbitrary whitespace (represented by None for numpy.genfromtxt).
    with open(file_path, "r", encoding="utf-8-sig") as f:
        for line in f:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            if "," in stripped:
                return ","
            if ";" in stripped:
                return ";"
            return None
    return ","


def load_points(file_path: str, verbose: bool = False) -> np.ndarray:
    """
    Load a point cloud from CSV, TXT, or DAT into ``(m, 3)`` ``[x, y, flag]``.

    Supports headered tables (``x``, ``y``, optional ``flag`` or
    ``classification``) and headerless 2- or 3-column files delimited by
    commas, semicolons, or whitespace.

    Parameters
    ----------
    file_path : str
        Path to a CSV, TXT, or DAT file.
    verbose : bool, default=False
        Log a summary of loaded nodes when ``True``.

    Returns
    -------
    ndarray of float, shape (m, 3)
        Contiguous float64 array ``[x, y, flag]``.
    """
    # 1. Detect delimiter and attempt named-header parsing ('x', 'y', optional 'flag')
    delimiter = _detect_delimiter(file_path)
    try:
        data = np.genfromtxt(
            file_path, delimiter=delimiter, names=True, dtype=None, encoding="utf-8-sig"
        )
        if data.dtype.names:
            name_map = {n.strip().lower(): n for n in data.dtype.names}
            if "x" in name_map and "y" in name_map:
                x = np.atleast_1d(np.asarray(data[name_map["x"]], dtype=np.float64))
                y = np.atleast_1d(np.asarray(data[name_map["y"]], dtype=np.float64))
                if "flag" in name_map:
                    flag = np.atleast_1d(np.asarray(data[name_map["flag"]], dtype=np.float64))
                elif "classification" in name_map:
                    flag = map_classification_to_flag(
                        np.atleast_1d(data[name_map["classification"]])
                    ).astype(np.float64)
                else:
                    flag = np.zeros(x.shape, dtype=np.float64)

                pts = np.ascontiguousarray(np.column_stack([x, y, flag]), dtype=np.float64)
                if verbose:
                    logger.info(f"Loaded {pts.shape[0]} points from {file_path}")
                return pts
    except Exception:
        pass

    # 2. Fallback to headerless numeric parsing and (m, 3) array normalization
    raw = np.genfromtxt(file_path, delimiter=delimiter, skip_header=0)
    if raw.ndim == 1:
        raw = np.vstack([raw])
    pts = normalize_cloud_array(raw)
    if verbose:
        logger.info(f"Loaded {pts.shape[0]} points from {file_path}")
    return pts


def _load_numpy_cloud(file_path: str, key: Optional[str] = None) -> np.ndarray:
    """
    Load point cloud coordinates from a native NumPy ``.npy`` or ``.npz`` archive.

    Parameters
    ----------
    file_path : str
        Path to the ``.npy`` or ``.npz`` file.
    key : str, optional
        Specific array key to extract from a ``.npz`` archive.

    Returns
    -------
    ndarray of float, shape (m, 3)
        Contiguous float64 array ``[x, y, flag]``.
    """
    # 1. Handle single-array .npy files directly
    ext = os.path.splitext(file_path)[1].lower()
    if ext == ".npy":
        return normalize_cloud_array(np.load(file_path, allow_pickle=False))

    # 2. Inspect .npz archive keys and resolve caller-specified or standard cloud arrays
    with np.load(file_path, allow_pickle=False) as archive:
        keys = list(archive.files)
        if not keys:
            raise ValueError(f"Archive '{file_path}' contains no arrays.")
        if key is not None:
            if key not in archive:
                raise KeyError(f"Key '{key}' not found in '{file_path}'. Available keys: {keys}.")
            return normalize_cloud_array(archive[key])

        key_map = {k.lower(): k for k in keys}
        for candidate in ("p", "points", "cloud", "nodes"):
            if candidate in key_map:
                return normalize_cloud_array(archive[key_map[candidate]])

        # 3. Assemble split coordinate vectors or fall back to the first archive entry
        if "x" in key_map and "y" in key_map:
            x = np.asarray(archive[key_map["x"]], dtype=np.float64).ravel()
            y = np.asarray(archive[key_map["y"]], dtype=np.float64).ravel()
            if "flag" in key_map:
                flag = np.asarray(archive[key_map["flag"]], dtype=np.float64).ravel()
            elif "classification" in key_map:
                flag = (
                    map_classification_to_flag(archive[key_map["classification"]])
                    .ravel()
                    .astype(np.float64)
                )
            else:
                flag = np.zeros(x.shape, dtype=np.float64)
            return np.ascontiguousarray(np.column_stack([x, y, flag]), dtype=np.float64)
        return normalize_cloud_array(archive[keys[0]])


def _load_vtk_cloud(file_path: str) -> np.ndarray:
    """
    Load 2D point coordinates and boundary flags from a VTK/PLY/STL/OBJ mesh file.

    Parameters
    ----------
    file_path : str
        Path to the mesh file readable by PyVista.

    Returns
    -------
    ndarray of float, shape (m, 3)
        Contiguous float64 array ``[x, y, flag]``.
    """
    # 1. Read mesh geometry and extract 2D vertex coordinates
    import pyvista as pv

    mesh = pv.read(file_path)
    coords = np.asarray(mesh.points, dtype=np.float64)[:, :2]
    n_pts = coords.shape[0]
    if n_pts == 0:
        raise ValueError(f"Mesh file '{file_path}' contains no points.")

    # 2. Extract boundary flags from point_data metadata or open topological edges
    pd_map = {str(k).strip().lower(): k for k in mesh.point_data.keys()}
    if "flag" in pd_map:
        flag = np.asarray(mesh.point_data[pd_map["flag"]], dtype=np.float64).ravel()
    elif "boundary" in pd_map:
        flag = np.asarray(mesh.point_data[pd_map["boundary"]], dtype=np.float64).ravel()
    elif "classification" in pd_map:
        flag = (
            map_classification_to_flag(mesh.point_data[pd_map["classification"]])
            .ravel()
            .astype(np.float64)
        )
    else:
        flag = np.zeros(n_pts, dtype=np.float64)
        if getattr(mesh, "n_cells", 0) > 0:
            try:
                surface = (
                    mesh
                    if isinstance(mesh, pv.PolyData)
                    else mesh.extract_surface(algorithm="dataset_surface")
                )
                edges = surface.extract_feature_edges(
                    boundary_edges=True,
                    feature_edges=False,
                    manifold_edges=False,
                    non_manifold_edges=False,
                )
                if edges.n_points > 0:
                    edge_xy = np.asarray(edges.points, dtype=np.float64)[:, :2]
                    span = max(float(np.ptp(coords[:, 0])), float(np.ptp(coords[:, 1])), 1.0)
                    dists, idx = cKDTree(coords).query(edge_xy, k=1)
                    flag[idx[dists <= 1e-8 * span]] = 1.0
            except Exception:
                pass

    # 3. Pack coordinates and boundary flags into a contiguous (m, 3) array
    return np.ascontiguousarray(
        np.column_stack([coords[:, 0], coords[:, 1], flag]), dtype=np.float64
    )


def _extract_geojson_rows(obj: Any, out_rows: List[Tuple[float, float, float]]) -> None:
    """
    Collect ``(x, y, flag)`` tuples from GeoJSON feature or geometry objects.

    Parameters
    ----------
    obj : any
        Parsed GeoJSON dictionary (FeatureCollection, Feature, or Geometry).
    out_rows : list of tuple of (float, float, float)
        Output list appended in place with extracted ``(x, y, flag)`` rows.
    """
    # 1. Recursively unwrap container GeoJSON nodes and propagate feature flags
    if not isinstance(obj, dict):
        return

    gtype = obj.get("type")
    if gtype == "FeatureCollection":
        for feat in obj.get("features", []):
            _extract_geojson_rows(feat, out_rows)
        return

    if gtype == "Feature":
        props = obj.get("properties") or {}
        prop_flag = None
        if "flag" in props:
            prop_flag = float(props["flag"])
        elif "classification" in props:
            prop_flag = float(map_classification_to_flag([props["classification"]])[0])
        geom = obj.get("geometry")
        if isinstance(geom, dict):
            geom_copy = dict(geom)
            if prop_flag is not None:
                geom_copy["_mGFD_flag"] = prop_flag
            _extract_geojson_rows(geom_copy, out_rows)
        return

    if gtype == "GeometryCollection":
        for sub in obj.get("geometries", []):
            _extract_geojson_rows(sub, out_rows)
        return

    # 2. Convert primitive GeoJSON geometries into (x, y, flag) coordinate rows
    coords = obj.get("coordinates", [])
    default_flag = float(obj.get("_mGFD_flag", 0.0))

    if gtype == "Point" and len(coords) >= 2:
        out_rows.append((float(coords[0]), float(coords[1]), default_flag))
    elif gtype == "MultiPoint":
        for pt in coords:
            if len(pt) >= 2:
                out_rows.append((float(pt[0]), float(pt[1]), default_flag))
    elif gtype == "LineString":
        line_flag = default_flag if "_mGFD_flag" in obj else 1.0
        for pt in coords:
            if len(pt) >= 2:
                out_rows.append((float(pt[0]), float(pt[1]), line_flag))
    elif gtype in ("Polygon", "MultiPolygon"):
        polys = [coords] if gtype == "Polygon" else coords
        for poly in polys:
            for ring_idx, ring in enumerate(poly):
                ring_flag = 1.0 if ring_idx == 0 else 2.0
                pts_ring = [(float(pt[0]), float(pt[1])) for pt in ring if len(pt) >= 2]
                if len(pts_ring) > 1 and np.allclose(pts_ring[0], pts_ring[-1]):
                    pts_ring = pts_ring[:-1]
                for rx, ry in pts_ring:
                    out_rows.append((rx, ry, ring_flag))


def _load_json_cloud(file_path: str) -> np.ndarray:
    """
    Load point cloud coordinates from a GeoJSON or structured JSON file.

    Parameters
    ----------
    file_path : str
        Path to the ``.json`` or ``.geojson`` file.

    Returns
    -------
    ndarray of float, shape (m, 3)
        Contiguous float64 array ``[x, y, flag]``.
    """
    # 1. Parse JSON payload from disk
    with open(file_path, "r", encoding="utf-8") as f:
        payload = json.load(f)

    # 2. Handle GeoJSON feature and geometry layouts
    if isinstance(payload, dict) and "type" in payload:
        rows: List[Tuple[float, float, float]] = []
        _extract_geojson_rows(payload, rows)
        if not rows:
            raise ValueError(
                f"GeoJSON file '{file_path}' contains no supported point or polygon geometries."
            )
        return np.asarray(rows, dtype=np.float64)

    # 3. Handle column/key dictionaries or fall back to raw 2D coordinate lists
    if isinstance(payload, dict):
        key_map = {str(k).strip().lower(): k for k in payload.keys()}
        if "x" in key_map and "y" in key_map:
            x = np.asarray(payload[key_map["x"]], dtype=np.float64).ravel()
            y = np.asarray(payload[key_map["y"]], dtype=np.float64).ravel()
            if "flag" in key_map:
                flag = np.asarray(payload[key_map["flag"]], dtype=np.float64).ravel()
            elif "classification" in key_map:
                flag = (
                    map_classification_to_flag(payload[key_map["classification"]])
                    .ravel()
                    .astype(np.float64)
                )
            else:
                flag = np.zeros(x.shape, dtype=np.float64)
            return np.ascontiguousarray(np.column_stack([x, y, flag]), dtype=np.float64)
        for candidate in ("points", "cloud", "nodes", "p"):
            if candidate in key_map:
                return normalize_cloud_array(payload[key_map[candidate]])

    return normalize_cloud_array(payload)


def load_cloud(file_path: str, key: Optional[str] = None, verbose: bool = False) -> np.ndarray:
    """
    Load a 2D point cloud into ``(m, 3)`` ``[x, y, flag]``, dispatching by extension.

    Supports text tables (`.csv`, `.txt`, `.dat`), NumPy (`.npy`, `.npz`),
    VTK/CAD meshes (`.vtk`, `.vtp`, `.vtu`, `.ply`, `.stl`, `.obj`), JSON/GeoJSON,
    and optional Parquet, Excel, and NetCDF files.

    Parameters
    ----------
    file_path : str
        Path to the point cloud or mesh file.
    key : str, optional
        Array or variable key for ``.npz`` archives.
    verbose : bool, default=False
        Log loaded node count when ``True``.

    Returns
    -------
    ndarray of float, shape (m, 3)
        Contiguous float64 array ``[x, y, flag]``.
    """
    # 1. Validate file existence and extract lowercase extension
    if not os.path.exists(file_path):
        raise FileNotFoundError(f"Point cloud file not found: '{file_path}'.")

    ext = os.path.splitext(file_path)[1].lower()

    # 2. Dispatch reader by file format with lazy optional dependencies
    if ext in _TEXT_FORMATS:
        return load_points(file_path, verbose=verbose)

    if ext in (".npy", ".npz"):
        pts = _load_numpy_cloud(file_path, key=key)
    elif ext in _VTK_FORMATS:
        pts = _load_vtk_cloud(file_path)
    elif ext in _JSON_FORMATS:
        pts = _load_json_cloud(file_path)
    elif ext == ".parquet":
        try:
            import pandas as pd

            df = pd.read_parquet(file_path)
        except ImportError as exc:
            raise ImportError(
                "Reading .parquet files requires 'pandas' and 'pyarrow' "
                "(`pip install pandas pyarrow`)."
            ) from exc
        pts = extract_cloud(df)
    elif ext in (".xlsx", ".xls"):
        try:
            import pandas as pd

            df = pd.read_excel(file_path)
        except ImportError as exc:
            raise ImportError(
                "Reading Excel files requires 'pandas' and 'openpyxl' "
                "(`pip install pandas openpyxl`)."
            ) from exc
        pts = extract_cloud(df)
    elif ext == ".nc":
        try:
            import xarray as xr

            with xr.open_dataset(file_path) as ds:
                pts = extract_cloud(ds)
        except ImportError as exc:
            raise ImportError(
                "Reading .nc (NetCDF) files requires 'xarray' (`pip install xarray netCDF4`)."
            ) from exc
    else:
        raise ValueError(
            f"Unsupported point cloud format '{ext}'. "
            f"Supported formats: {SUPPORTED_CLOUD_FORMATS}."
        )

    # 3. Log summary when requested and return normalized cloud
    if verbose:
        logger.info(f"Loaded {pts.shape[0]} points from {file_path}")
    return pts


def load_cloud_regions(file_path: str) -> Optional[np.ndarray]:
    """
    Extract integer ``region`` identifiers from a delimited text cloud file when present.

    Parameters
    ----------
    file_path : str
        Path to a CSV, TXT, or DAT point cloud file.

    Returns
    -------
    regions : ndarray of int64, shape (m,), or None
        Per-node component/region identifiers, or ``None`` if the file has no
        ``region`` column or is not a delimited text format.
    """
    ext = os.path.splitext(file_path)[1].lower()
    if ext not in _TEXT_FORMATS:
        return None
    delimiter = _detect_delimiter(file_path)
    try:
        data = np.genfromtxt(
            file_path, delimiter=delimiter, names=True, dtype=None, encoding="utf-8-sig"
        )
        if data.dtype.names:
            name_map = {n.strip().lower(): n for n in data.dtype.names}
            if "x" in name_map and "y" in name_map and "region" in name_map:
                reg = np.atleast_1d(np.asarray(data[name_map["region"]], dtype=np.float64))
                return np.asarray(np.rint(reg), dtype=np.int64)
    except Exception:
        return None
    return None


def save_solution(p: np.ndarray, u_ap: np.ndarray, filepath: str, verbose: bool = False) -> str:
    """
    Save a stationary or transient PDE solution in a format chosen by extension.

    Supports ``.npy``, ``.npz``, ``.csv``, ``.vtp``, ``.vtu``, ``.vtk``, ``.pvd``,
    and optional ``.parquet`` or ``.nc`` files.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    u_ap : ndarray of float, shape (m,) or (m, t)
        Stationary ``(m,)`` or transient ``(m, t)`` solution array.
    filepath : str
        Target output path with format extension.
    verbose : bool, default=False
        Log the saved path when ``True``.

    Returns
    -------
    str
        Path written to disk.
    """
    # 1. Normalize cloud and solution arrays and create output directory
    pts = normalize_cloud_array(p)
    u = np.squeeze(np.asarray(u_ap, dtype=np.float64))
    ext = os.path.splitext(filepath)[1].lower()
    out_dir = os.path.dirname(os.path.abspath(filepath))
    os.makedirs(out_dir, exist_ok=True)

    # 2. Route export to the format-specific writer by file extension
    if ext == ".npy":
        np.save(filepath, u)
    elif ext == ".npz":
        np.savez_compressed(filepath, p=pts, solution=u)
    elif ext == ".csv":
        headers = (
            ["x", "y", "flag", "u_ap"]
            if u.ndim == 1
            else (["x", "y", "flag"] + [f"u_ap_t{k}" for k in range(u.shape[1])])
        )
        with open(filepath, "w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(headers)
            if u.ndim == 1:
                for i in range(pts.shape[0]):
                    writer.writerow([pts[i, 0], pts[i, 1], int(pts[i, 2]), u[i]])
            else:
                for i in range(pts.shape[0]):
                    writer.writerow([pts[i, 0], pts[i, 1], int(pts[i, 2]), *u[i].tolist()])
    elif ext in (".vtp", ".vtu", ".vtk", ".pvd"):
        from mGFD.io.export_vtk import export_vtk

        export_vtk(pts, u, filepath, verbose=verbose)
    elif ext == ".parquet":
        df = solution_to_dataframe(pts, u)
        try:
            df.to_parquet(filepath, index=False)
        except ImportError as exc:
            raise ImportError(
                "Writing .parquet files requires 'pyarrow' or 'fastparquet' "
                "(`pip install pyarrow`)."
            ) from exc
    elif ext == ".nc":
        ds = solution_to_xarray(pts, u)
        ds.to_netcdf(filepath)
    else:
        raise ValueError(
            f"Unsupported solution output format '{ext}'. "
            "Supported: .npy, .npz, .csv, .vtp, .pvd, .parquet, .nc."
        )

    # 3. Log saved destination and return filepath
    if verbose:
        logger.info(f"Saved solution to {filepath}")
    return filepath
