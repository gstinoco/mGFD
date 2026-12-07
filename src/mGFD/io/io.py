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
        SIIIA-MATH: Soluciones de Ingeniería. México.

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

## Library importation.
import csv                                                                                                                              # Standard CSV writing.
import json                                                                                                                             # Standard JSON / GeoJSON parsing.
import logging                                                                                                                          # Standard logging module.
import os                                                                                                                               # Filesystem path utilities.
from typing import Any, List, Optional, Tuple                                                                                           # Type hinting.
import numpy as np                                                                                                                      # Core numerical operations.
from scipy.spatial import cKDTree                                                                                                       # Spatial lookup for mesh borders.

from mGFD.utils.adapters import (                                                                                                       # Shared normalization & adapters.
    extract_cloud,                                                                                                                      # Soft-dependency container parser.
    map_classification_to_flag,                                                                                                         # String label to flag mapper.
    normalize_cloud_array,                                                                                                              # (m, 2)/(m, 3) normalizer.
    solution_to_dataframe,                                                                                                              # pandas DataFrame serializer.
    solution_to_xarray,                                                                                                                 # xarray Dataset serializer.
)                                                                                                                                       # End adapter imports.

logger = logging.getLogger(__name__)                                                                                                    # Module level logger.

_TEXT_FORMATS = (".csv", ".txt", ".dat")                                                                                                # Delimited text extensions.
_VTK_FORMATS  = (".vtk", ".vtp", ".vtu", ".ply", ".stl", ".obj")                                                                        # PyVista mesh/cloud extensions.
_JSON_FORMATS = (".json", ".geojson")                                                                                                   # JSON and GeoJSON extensions.

SUPPORTED_CLOUD_FORMATS: Tuple[str, ...] = (                                                                                            # All recognized input extensions.
    ".csv", ".txt", ".dat",                                                                                                             # Delimited text formats.
    ".npy", ".npz",                                                                                                                     # Native NumPy binary formats.
    ".vtk", ".vtp", ".vtu", ".ply", ".stl", ".obj",                                                                                     # VTK / CAD / mesh formats.
    ".json", ".geojson",                                                                                                                # JSON and GeoJSON formats.
    ".parquet", ".xlsx", ".xls", ".nc",                                                                                                 # Optional pandas / xarray formats.
)                                                                                                                                       # End supported extensions tuple.

def _detect_delimiter(file_path: str) -> Optional[str]:                                                                                 # Detect text column delimiter.
    """Inspect the first non-empty line to distinguish comma, semicolon, and whitespace files."""
    with open(file_path, "r", encoding="utf-8-sig") as f:                                                                               # Open text file for sniffing.
        for line in f:                                                                                                                  # Scan until first non-blank line.
            stripped = line.strip()                                                                                                     # Strip surrounding whitespace.
            if not stripped or stripped.startswith("#"):                                                                                # Ignore empty/comment lines.
                continue                                                                                                                # Advance to next line.
            if "," in stripped:                                                                                                         # Comma-separated table.
                return ","                                                                                                              # Use comma delimiter.
            if ";" in stripped:                                                                                                         # Semicolon-separated table.
                return ";"                                                                                                              # Use semicolon delimiter.
            return None                                                                                                                 # Use whitespace splitting.
    return ","                                                                                                                          # Fallback to standard CSV.

def load_points(file_path: str, verbose: bool = False) -> np.ndarray:                                                                   # Load point cloud from text file.
    """
    load_points
    Load a point cloud from a CSV, TXT, or DAT file into the (m, 3) [x, y, flag] format.

    Supported layouts:
        - Headered table with columns 'x', 'y', and optional 'flag' or 'classification'
        - Headerless table with 2 columns (x, y) or 3 columns (x, y, flag)
        - Comma-, semicolon-, or whitespace-delimited columns

    Input:
        file_path                   str             Path to a CSV, TXT, or DAT file.
        verbose                     bool            Log summary of loaded nodes when True.

    Output:
        p           m x 3           ndarray         Contiguous float64 array [x, y, flag].
    """
    delimiter = _detect_delimiter(file_path)                                                                                            # Sniff file column delimiter.

    try:                                                                                                                                # Attempt headered table loading.
        data = np.genfromtxt(file_path, delimiter=delimiter, names=True, dtype=None, encoding="utf-8-sig")                              # Parse table with header names.
        if data.dtype.names:                                                                                                            # Check parsed field names.
            name_map = {n.strip().lower(): n for n in data.dtype.names}                                                                 # Case-insensitive header lookup.
            if "x" in name_map and "y" in name_map:                                                                                     # Standard x/y coordinate columns.
                x = np.atleast_1d(np.asarray(data[name_map["x"]], dtype=np.float64))                                                    # Extract X coordinates.
                y = np.atleast_1d(np.asarray(data[name_map["y"]], dtype=np.float64))                                                    # Extract Y coordinates.
                if "flag" in name_map:                                                                                                  # Explicit numeric flag column.
                    flag = np.atleast_1d(np.asarray(data[name_map["flag"]], dtype=np.float64))                                          # Extract numeric boundary flags.
                elif "classification" in name_map:                                                                                      # Textual classification column.
                    flag = map_classification_to_flag(np.atleast_1d(data[name_map["classification"]])).astype(np.float64)               # Map labels to 0/1/2 flags.
                else:                                                                                                                   # Missing flag column.
                    flag = np.zeros(x.shape, dtype=np.float64)                                                                          # Default all nodes to interior.

                pts = np.ascontiguousarray(np.column_stack([x, y, flag]), dtype=np.float64)                                             # Assemble (m, 3) point cloud.
                if verbose:                                                                                                             # Optional load summary log.
                    logger.info(f"Loaded {pts.shape[0]} points from {file_path}")                                                       # Log point count.
                return pts                                                                                                              # Return loaded point cloud.
    except Exception:                                                                                                                   # Fallback to headerless parsing.
        pass                                                                                                                            # Proceed to raw matrix parser.

    raw = np.genfromtxt(file_path, delimiter=delimiter, skip_header=0)                                                                  # Parse headerless numeric matrix.
    if raw.ndim == 1:                                                                                                                   # Single-row file edge case.
        raw = np.vstack([raw])                                                                                                          # Promote to 2D row matrix.
    pts = normalize_cloud_array(raw)                                                                                                    # Normalize (m, 2)/(m, 3) to (m, 3).
    if verbose:                                                                                                                         # Optional load summary log.
        logger.info(f"Loaded {pts.shape[0]} points from {file_path}")                                                                   # Log point count.
    return pts                                                                                                                          # Return loaded point cloud.

def _load_numpy_cloud(file_path: str, key: Optional[str] = None) -> np.ndarray:                                                         # Load .npy or .npz cloud.
    """Load point cloud coordinates from a native NumPy .npy or .npz archive."""
    ext = os.path.splitext(file_path)[1].lower()                                                                                        # File extension.
    if ext == ".npy":                                                                                                                   # Single binary array.
        return normalize_cloud_array(np.load(file_path, allow_pickle=False))                                                            # Normalize loaded ndarray.

    with np.load(file_path, allow_pickle=False) as archive:                                                                             # Compressed/uncompressed archive.
        keys = list(archive.files)                                                                                                      # Available archive member names.
        if not keys:                                                                                                                    # Guard empty .npz archive.
            raise ValueError(f"Archive '{file_path}' contains no arrays.")                                                              # Raise descriptive error.
        if key is not None:                                                                                                             # Explicit member key requested.
            if key not in archive:                                                                                                      # Validate requested key.
                raise KeyError(f"Key '{key}' not found in '{file_path}'. Available keys: {keys}.")                                      # Report missing key.
            return normalize_cloud_array(archive[key])                                                                                  # Return requested array.

        key_map = {k.lower(): k for k in keys}                                                                                          # Case-insensitive key lookup.
        for candidate in ("p", "points", "cloud", "nodes"):                                                                             # Standard packed array names.
            if candidate in key_map:                                                                                                    # Found packed cloud array.
                return normalize_cloud_array(archive[key_map[candidate]])                                                               # Return normalized array.
        if "x" in key_map and "y" in key_map:                                                                                           # Separate coordinate arrays.
            x = np.asarray(archive[key_map["x"]], dtype=np.float64).ravel()                                                             # Extract X vector.
            y = np.asarray(archive[key_map["y"]], dtype=np.float64).ravel()                                                             # Extract Y vector.
            if "flag" in key_map:                                                                                                       # Explicit flag vector.
                flag = np.asarray(archive[key_map["flag"]], dtype=np.float64).ravel()                                                   # Extract flag vector.
            elif "classification" in key_map:                                                                                           # Text label vector.
                flag = map_classification_to_flag(archive[key_map["classification"]]).ravel().astype(np.float64)                        # Map labels to flags.
            else:                                                                                                                       # Default interior flags.
                flag = np.zeros(x.shape, dtype=np.float64)                                                                              # Zero flag vector.
            return np.ascontiguousarray(np.column_stack([x, y, flag]), dtype=np.float64)                                                # Assemble (m, 3) cloud.
        return normalize_cloud_array(archive[keys[0]])                                                                                  # Fallback to first archive array.

def _load_vtk_cloud(file_path: str) -> np.ndarray:                                                                                      # Load VTK/CAD mesh via PyVista.
    """Load 2D point coordinates and boundary flags from a VTK/PLY/STL/OBJ mesh file."""
    import pyvista as pv                                                                                                                # Core dependency PyVista.

    mesh   = pv.read(file_path)                                                                                                         # Read VTK / CAD dataset.
    coords = np.asarray(mesh.points, dtype=np.float64)[:, :2]                                                                           # Extract planar (x, y) coordinates.
    n_pts  = coords.shape[0]                                                                                                            # Total node count.
    if n_pts == 0:                                                                                                                      # Reject empty mesh.
        raise ValueError(f"Mesh file '{file_path}' contains no points.")                                                                # Report empty dataset.

    pd_map = {str(k).strip().lower(): k for k in mesh.point_data.keys()}                                                                # Case-insensitive point_data map.
    if "flag" in pd_map:                                                                                                                # Explicit Flag point array.
        flag = np.asarray(mesh.point_data[pd_map["flag"]], dtype=np.float64).ravel()                                                    # Extract numeric flags.
    elif "boundary" in pd_map:                                                                                                          # Explicit boundary mask array.
        flag = np.asarray(mesh.point_data[pd_map["boundary"]], dtype=np.float64).ravel()                                                # Extract boundary mask.
    elif "classification" in pd_map:                                                                                                    # String classification array.
        flag = map_classification_to_flag(mesh.point_data[pd_map["classification"]]).ravel().astype(np.float64)                         # Map labels to flags.
    else:                                                                                                                               # Infer boundary from mesh topology.
        flag = np.zeros(n_pts, dtype=np.float64)                                                                                        # Default all nodes to interior.
        if getattr(mesh, "n_cells", 0) > 0:                                                                                             # Only meshes have boundary edges.
            try:                                                                                                                        # Extract open mesh border edges.
                surface = mesh if isinstance(mesh, pv.PolyData) else mesh.extract_surface(algorithm="dataset_surface")                  # Ensure PolyData surface.
                edges   = surface.extract_feature_edges(                                                                                # Extract topological boundary.
                    boundary_edges=True, feature_edges=False, manifold_edges=False, non_manifold_edges=False,                           # Open boundary edges only.
                )                                                                                                                       # End edge extraction.
                if edges.n_points > 0:                                                                                                  # Match border vertices to nodes.
                    edge_xy = np.asarray(edges.points, dtype=np.float64)[:, :2]                                                         # Boundary vertex coordinates.
                    span    = max(float(np.ptp(coords[:, 0])), float(np.ptp(coords[:, 1])), 1.0)                                        # Domain coordinate scale.
                    dists, idx = cKDTree(coords).query(edge_xy, k=1)                                                                    # Nearest node indices.
                    flag[idx[dists <= 1e-8 * span]] = 1.0                                                                               # Mark matched vertices as boundary.
            except Exception:                                                                                                           # Keep zero flags on pure clouds.
                pass                                                                                                                    # Ignore edge-extraction failures.

    return np.ascontiguousarray(np.column_stack([coords[:, 0], coords[:, 1], flag]), dtype=np.float64)                                  # Return assembled (m, 3) array.

def _extract_geojson_rows(obj: Any, out_rows: List[Tuple[float, float, float]]) -> None:                                                # Recursively unpack GeoJSON nodes.
    """Collect (x, y, flag) tuples from GeoJSON FeatureCollection, Feature, or Geometry objects."""
    if not isinstance(obj, dict):                                                                                                       # Ignore non-mapping entries.
        return                                                                                                                          # Exit early.

    gtype = obj.get("type")                                                                                                             # GeoJSON object type tag.
    if gtype == "FeatureCollection":                                                                                                    # Recurse into feature list.
        for feat in obj.get("features", []):                                                                                            # Visit each feature.
            _extract_geojson_rows(feat, out_rows)                                                                                       # Collect feature vertices.
        return                                                                                                                          # Done with collection.

    if gtype == "Feature":                                                                                                              # Extract feature properties.
        props     = obj.get("properties") or {}                                                                                         # Feature property mapping.
        prop_flag = None                                                                                                                # Optional per-feature flag.
        if "flag" in props:                                                                                                             # Explicit numeric flag property.
            prop_flag = float(props["flag"])                                                                                            # Parse numeric flag.
        elif "classification" in props:                                                                                                 # Textual classification property.
            prop_flag = float(map_classification_to_flag([props["classification"]])[0])                                                 # Map text label to flag.
        geom = obj.get("geometry")                                                                                                      # Underlying geometry dict.
        if isinstance(geom, dict):                                                                                                      # Attach optional feature flag.
            geom_copy = dict(geom)                                                                                                      # Shallow copy without mutating.
            if prop_flag is not None:                                                                                                   # Propagate feature flag.
                geom_copy["_mGFD_flag"] = prop_flag                                                                                     # Internal flag annotation.
            _extract_geojson_rows(geom_copy, out_rows)                                                                                  # Recurse into geometry.
        return                                                                                                                          # Done with feature.

    if gtype == "GeometryCollection":                                                                                                   # Recurse into sub-geometries.
        for sub in obj.get("geometries", []):                                                                                           # Visit each sub-geometry.
            _extract_geojson_rows(sub, out_rows)                                                                                        # Collect sub-geometry vertices.
        return                                                                                                                          # Done with geometry collection.

    coords       = obj.get("coordinates", [])                                                                                           # Geometry coordinate payload.
    default_flag = float(obj.get("_mGFD_flag", 0.0))                                                                                    # Inherited feature flag.

    if gtype == "Point" and len(coords) >= 2:                                                                                           # Single point feature.
        out_rows.append((float(coords[0]), float(coords[1]), default_flag))                                                             # Append point row.
    elif gtype == "MultiPoint":                                                                                                         # Collection of points.
        for pt in coords:                                                                                                               # Append each point.
            if len(pt) >= 2:                                                                                                            # Guard 2D+ coordinate.
                out_rows.append((float(pt[0]), float(pt[1]), default_flag))                                                             # Append point row.
    elif gtype == "LineString":                                                                                                         # Polyline contour.
        line_flag = default_flag if "_mGFD_flag" in obj else 1.0                                                                        # Default line vertices to boundary.
        for pt in coords:                                                                                                               # Append polyline vertices.
            if len(pt) >= 2:                                                                                                            # Guard 2D+ coordinate.
                out_rows.append((float(pt[0]), float(pt[1]), line_flag))                                                                # Append vertex row.
    elif gtype in ("Polygon", "MultiPolygon"):                                                                                          # Polygon exterior & hole rings.
        polys = [coords] if gtype == "Polygon" else coords                                                                              # Normalize to list of polygons.
        for poly in polys:                                                                                                              # Visit each polygon part.
            for ring_idx, ring in enumerate(poly):                                                                                      # Ring 0 = outer, 1+ = holes.
                ring_flag = 1.0 if ring_idx == 0 else 2.0                                                                               # Outer=1, inner hole=2.
                pts_ring  = [(float(pt[0]), float(pt[1])) for pt in ring if len(pt) >= 2]                                               # Parse 2D ring vertices.
                if len(pts_ring) > 1 and np.allclose(pts_ring[0], pts_ring[-1]):                                                        # Strip duplicate closing vertex.
                    pts_ring = pts_ring[:-1]                                                                                            # Keep unique cyclic vertices.
                for rx, ry in pts_ring:                                                                                                 # Emit ring vertices.
                    out_rows.append((rx, ry, ring_flag))                                                                                # Append ring vertex with flag.

def _load_json_cloud(file_path: str) -> np.ndarray:                                                                                     # Load JSON or GeoJSON cloud.
    """Load point cloud coordinates from a GeoJSON geometry/collection or structured JSON file."""
    with open(file_path, "r", encoding="utf-8") as f:                                                                                   # Read JSON document.
        payload = json.load(f)                                                                                                          # Decode JSON structure.

    if isinstance(payload, dict) and "type" in payload:                                                                                 # GeoJSON document branch.
        rows: List[Tuple[float, float, float]] = []                                                                                     # Collected GeoJSON vertices.
        _extract_geojson_rows(payload, rows)                                                                                            # Unpack features/geometries.
        if not rows:                                                                                                                    # Reject empty GeoJSON payload.
            raise ValueError(f"GeoJSON file '{file_path}' contains no supported point or polygon geometries.")                          # Report unsupported GeoJSON.
        return np.asarray(rows, dtype=np.float64)                                                                                       # Return (m, 3) array.

    if isinstance(payload, dict):                                                                                                       # Structured dictionary JSON.
        key_map = {str(k).strip().lower(): k for k in payload.keys()}                                                                   # Case-insensitive key map.
        if "x" in key_map and "y" in key_map:                                                                                           # Column-oriented JSON object.
            x = np.asarray(payload[key_map["x"]], dtype=np.float64).ravel()                                                             # Extract X vector.
            y = np.asarray(payload[key_map["y"]], dtype=np.float64).ravel()                                                             # Extract Y vector.
            if "flag" in key_map:                                                                                                       # Explicit flag list.
                flag = np.asarray(payload[key_map["flag"]], dtype=np.float64).ravel()                                                   # Extract flags.
            elif "classification" in key_map:                                                                                           # String label list.
                flag = map_classification_to_flag(payload[key_map["classification"]]).ravel().astype(np.float64)                        # Map labels to flags.
            else:                                                                                                                       # Default interior flags.
                flag = np.zeros(x.shape, dtype=np.float64)                                                                              # Zero flag vector.
            return np.ascontiguousarray(np.column_stack([x, y, flag]), dtype=np.float64)                                                # Assemble (m, 3) cloud.
        for candidate in ("points", "cloud", "nodes", "p"):                                                                             # Row-oriented JSON array key.
            if candidate in key_map:                                                                                                    # Found coordinate array key.
                return normalize_cloud_array(payload[key_map[candidate]])                                                               # Normalize array payload.

    return normalize_cloud_array(payload)                                                                                               # Raw nested-list JSON fallback.

def load_cloud(file_path: str, key: Optional[str] = None, verbose: bool = False) -> np.ndarray:                                         # Unified multi-format cloud loader.
    """
    load_cloud
    Load a 2D point cloud into the standard (m, 3) float64 [x, y, flag] format, automatically
    dispatching by file extension across text, NumPy, VTK/CAD, JSON/GeoJSON, Parquet, Excel,
    and NetCDF files.

    Input:
        file_path       str             Path to the point cloud or mesh file.
        key             Optional[str]   Optional array/variable key for .npz archives.
        verbose         bool            Log summary of loaded points when True.

    Output:
        p               m x 3 ndarray   Contiguous float64 array [x, y, flag].
    """
    if not os.path.exists(file_path):                                                                                                   # Verify source file exists.
        raise FileNotFoundError(f"Point cloud file not found: '{file_path}'.")                                                          # Raise clear missing-file error.

    ext = os.path.splitext(file_path)[1].lower()                                                                                        # Inspect normalized extension.

    if ext in _TEXT_FORMATS:                                                                                                            # Delimited text formats.
        return load_points(file_path, verbose=verbose)                                                                                  # Delegate to text loader.

    if ext in (".npy", ".npz"):                                                                                                         # Native NumPy binary formats.
        pts = _load_numpy_cloud(file_path, key=key)                                                                                     # Load binary NumPy cloud.
    elif ext in _VTK_FORMATS:                                                                                                           # PyVista mesh/cloud formats.
        pts = _load_vtk_cloud(file_path)                                                                                                # Load mesh and extract flags.
    elif ext in _JSON_FORMATS:                                                                                                          # JSON / GeoJSON formats.
        pts = _load_json_cloud(file_path)                                                                                               # Parse JSON / GeoJSON cloud.
    elif ext == ".parquet":                                                                                                             # Optional Parquet format.
        try:                                                                                                                            # Lazy pandas + pyarrow import.
            import pandas as pd                                                                                                         # Import pandas on demand.
            df = pd.read_parquet(file_path)                                                                                             # Read Parquet table.
        except ImportError as exc:                                                                                                      # Missing optional dependency.
            raise ImportError(                                                                                                          # Provide install guidance.
                "Reading .parquet files requires 'pandas' and 'pyarrow' (`pip install pandas pyarrow`)."                                # Actionable install hint.
            ) from exc                                                                                                                  # Chain original ImportError.
        pts = extract_cloud(df)                                                                                                         # Convert DataFrame to (m, 3).
    elif ext in (".xlsx", ".xls"):                                                                                                      # Optional Excel spreadsheet format.
        try:                                                                                                                            # Lazy pandas + openpyxl import.
            import pandas as pd                                                                                                         # Import pandas on demand.
            df = pd.read_excel(file_path)                                                                                               # Read Excel worksheet.
        except ImportError as exc:                                                                                                      # Missing optional dependency.
            raise ImportError(                                                                                                          # Provide install guidance.
                "Reading Excel files requires 'pandas' and 'openpyxl' (`pip install pandas openpyxl`)."                                 # Actionable install hint.
            ) from exc                                                                                                                  # Chain original ImportError.
        pts = extract_cloud(df)                                                                                                         # Convert DataFrame to (m, 3).
    elif ext == ".nc":                                                                                                                  # Optional NetCDF format.
        try:                                                                                                                            # Lazy xarray import.
            import xarray as xr                                                                                                         # Import xarray on demand.
            with xr.open_dataset(file_path) as ds:                                                                                      # Open NetCDF dataset cleanly.
                pts = extract_cloud(ds)                                                                                                 # Convert Dataset to (m, 3).
        except ImportError as exc:                                                                                                      # Missing optional dependency.
            raise ImportError(                                                                                                          # Provide install guidance.
                "Reading .nc (NetCDF) files requires 'xarray' (`pip install xarray netCDF4`)."                                          # Actionable install hint.
            ) from exc                                                                                                                  # Chain original ImportError.
    else:                                                                                                                               # Reject unknown file extension.
        raise ValueError(                                                                                                               # Report supported extensions.
            f"Unsupported point cloud format '{ext}'. Supported formats: {SUPPORTED_CLOUD_FORMATS}."                                    # List all valid extensions.
        )                                                                                                                               # End ValueError raise.

    if verbose:                                                                                                                         # Optional load summary log.
        logger.info(f"Loaded {pts.shape[0]} points from {file_path}")                                                                   # Log point count.
    return pts                                                                                                                          # Return contiguous (m, 3) cloud.

def save_solution(p: np.ndarray, u_ap: np.ndarray, filepath: str, verbose: bool = False) -> str:                                        # Multi-format solution saver.
    """
    save_solution
    Persist a computed stationary or transient PDE solution in a format chosen by extension:
    .npy, .npz, .csv, .vtp/.vtu/.vtk/.pvd, .parquet (optional), or .nc (optional).

    Input:
        p               m x 3 ndarray   Point cloud array [x, y, flag].
        u_ap            ndarray         Stationary (m,) or transient (m, t) solution array.
        filepath        str             Target output path with format extension.
        verbose         bool            Log saved path when True.

    Output:
        filepath        str             Path written to disk.
    """
    pts     = normalize_cloud_array(p)                                                                                                  # Normalize point cloud coordinates.
    u       = np.squeeze(np.asarray(u_ap, dtype=np.float64))                                                                            # Normalize solution array.
    ext     = os.path.splitext(filepath)[1].lower()                                                                                     # Inspect destination extension.
    out_dir = os.path.dirname(os.path.abspath(filepath))                                                                                # Parent directory path.
    os.makedirs(out_dir, exist_ok=True)                                                                                                 # Ensure destination folder exists.

    if ext == ".npy":                                                                                                                   # Raw NumPy array export.
        np.save(filepath, u)                                                                                                            # Save solution ndarray.
    elif ext == ".npz":                                                                                                                 # Compressed NumPy bundle.
        np.savez_compressed(filepath, p=pts, solution=u)                                                                                # Save cloud + solution bundle.
    elif ext == ".csv":                                                                                                                 # Delimited CSV export.
        headers = ["x", "y", "flag", "u_ap"] if u.ndim == 1 else (                                                                      # Header for stationary vs transient.
            ["x", "y", "flag"] + [f"u_ap_t{k}" for k in range(u.shape[1])]                                                              # Per-step transient columns.
        )                                                                                                                               # End header construction.
        with open(filepath, "w", newline="", encoding="utf-8") as f:                                                                    # Write output CSV table.
            writer = csv.writer(f)                                                                                                      # Standard CSV writer.
            writer.writerow(headers)                                                                                                    # Write header row.
            if u.ndim == 1:                                                                                                             # Stationary rows.
                for i in range(pts.shape[0]):                                                                                           # Emit each node row.
                    writer.writerow([pts[i, 0], pts[i, 1], int(pts[i, 2]), u[i]])                                                       # Write node + scalar value.
            else:                                                                                                                       # Transient rows.
                for i in range(pts.shape[0]):                                                                                           # Emit each node time series.
                    writer.writerow([pts[i, 0], pts[i, 1], int(pts[i, 2]), *u[i].tolist()])                                             # Write node + step history.
    elif ext in (".vtp", ".vtu", ".vtk", ".pvd"):                                                                                       # VTK / ParaView export.
        from mGFD.io.export_vtk import export_vtk                                                                                       # Lazy import VTK backend.
        export_vtk(pts, u, filepath, verbose=verbose)                                                                                   # Delegate to VTK exporter.
    elif ext == ".parquet":                                                                                                             # Optional Parquet export.
        df = solution_to_dataframe(pts, u)                                                                                              # Build pandas DataFrame.
        try:                                                                                                                            # Write Parquet via pyarrow/fastparquet.
            df.to_parquet(filepath, index=False)                                                                                        # Persist Parquet table.
        except ImportError as exc:                                                                                                      # Missing parquet engine.
            raise ImportError(                                                                                                          # Actionable install hint.
                "Writing .parquet files requires 'pyarrow' or 'fastparquet' (`pip install pyarrow`)."                                   # Missing engine hint.
            ) from exc                                                                                                                  # Chain original ImportError.
    elif ext == ".nc":                                                                                                                  # Optional NetCDF export.
        ds = solution_to_xarray(pts, u)                                                                                                 # Build xarray Dataset.
        ds.to_netcdf(filepath)                                                                                                          # Persist NetCDF archive.
    else:                                                                                                                               # Reject unsupported output format.
        raise ValueError(                                                                                                               # Descriptive format error.
            f"Unsupported solution output format '{ext}'. Supported: .npy, .npz, .csv, .vtp, .pvd, .parquet, .nc."                      # List supported output formats.
        )                                                                                                                               # End ValueError raise.

    if verbose:                                                                                                                         # Optional save confirmation log.
        logger.info(f"Saved solution to {filepath}")                                                                                    # Log written path.
    return filepath                                                                                                                     # Return written output path.
