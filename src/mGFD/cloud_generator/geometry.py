"""
mGFD.cloud_generator.geometry - Geometry, Contour, and Numba JIT Ray-Casting Helpers

Overview:
    Provides planar geometry utilities for point cloud generation, including adaptive
    spacing heuristics, closed-contour validation, Shapely polygon cleanup, hole filtering,
    CSR contour flattening, and Numba JIT-compiled ray-casting containment tests.

Public API:
    CLOUD_FACTORS                           Default spacing and boundary refinement factors.
    calculate_cloud_size                    Calculate adaptive spacing from boundary geometry.
    create_closed_contour                   Ensure a contour starts and ends at the same vertex.
    calculate_dynamic_boundary_refinement   Estimate dynamic boundary classification tolerance.
    make_valid_polygon                      Construct a topology-checked Shapely Polygon.
    filter_points_outside_holes             Exclude coordinates falling inside any hole polygon.
    extract_poly_contours                   Decompose Polygon/MultiPolygon into CSR arrays.
    create_fast_polygon_checker             Build a fast (x, y) -> bool containment predicate.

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
    March, 2026.
Last Modification:
    December, 2026.
"""

## Library importation.
import numpy as np                                                                                                                      # Core numerical operations.
import numba as nb                                                                                                                      # JIT compilation.
import shapely                                                                                                                          # Vectorized geometric predicates.

from typing import Any, Callable, List, Optional, Tuple                                                                                 # Type hinting.
from shapely.geometry import MultiPolygon, Polygon                                                                                      # Planar polygon geometries.

CLOUD_FACTORS = {                                                                                                                       # Global spacing defaults.
    "adaptive_factor": 0.15,                                                                                                            # Factor scaling boundary spacing.
    "default_cloud_size": 0.05,                                                                                                         # Fallback cloud spacing.
    "boundary_refinement": 0.02,                                                                                                        # Fallback boundary tolerance.
}                                                                                                                                       # End default factors.

def calculate_cloud_size(region_points: List[Tuple[float, float]]) -> float:                                                            # Calculate adaptive cloud size.
    """
    calculate_cloud_size
    Calculate adaptive cloud spacing from consecutive boundary vertex distances, bounded
    below by bounding_box_span / 250.0 to prevent runaway densities on ultra-dense contours.

    Input:
        region_points       List[Tuple[float, float]]       Boundary contour coordinates.

    Output:
        cloud_size          float                           Target inter-node spacing.
    """
    try:                                                                                                                                # Guard geometry calculations.
        if len(region_points) < 2:                                                                                                      # Need at least two vertices.
            return CLOUD_FACTORS["default_cloud_size"]                                                                                  # Fallback to default size.

        pts_arr   = np.asarray(region_points, dtype=np.float64)                                                                         # Convert contour to ndarray.
        diffs     = np.diff(pts_arr, axis=0)                                                                                            # Consecutive edge vectors.
        distances = np.hypot(diffs[:, 0], diffs[:, 1])                                                                                  # Euclidean edge lengths.

        if len(distances) > 0:                                                                                                          # Ensure non-empty edges.
            cloud_size = float(np.mean(distances)) * CLOUD_FACTORS["adaptive_factor"]                                                   # Apply adaptive scale factor.
            bbox_span  = max(float(np.ptp(pts_arr[:, 0])), float(np.ptp(pts_arr[:, 1])))                                                # Domain bounding-box span.
            if bbox_span > 0.0:                                                                                                         # Guard non-degenerate span.
                cloud_size = max(cloud_size, bbox_span / 250.0)                                                                         # Enforce domain-scale lower bound.
            return float(cloud_size)                                                                                                    # Return target spacing.
        return CLOUD_FACTORS["default_cloud_size"]                                                                                      # Fallback when no edges exist.

    except Exception:                                                                                                                   # Fallback on invalid input.
        return CLOUD_FACTORS["default_cloud_size"]                                                                                      # Return default spacing.

def create_closed_contour(points: List[Tuple[float, float]]) -> List[Tuple[float, float]]:                                              # Ensure contour is closed.
    """
    create_closed_contour
    Ensure a polygon contour starts and ends at the same vertex.

    Input:
        points              List[Tuple[float, float]]       Ordered contour vertices.

    Output:
        closed_contour      List[Tuple[float, float]]       Closed vertex sequence.
    """
    if len(points) < 3:                                                                                                                 # Require at least three vertices.
        raise ValueError("At least 3 points are needed to create a contour")                                                            # Reject degenerate contour.

    if points[0] != points[-1]:                                                                                                         # Check whether loop is open.
        return points + [points[0]]                                                                                                     # Close by repeating first vertex.
    return points                                                                                                                       # Return already-closed contour.

def make_valid_polygon(contour: List[Tuple[float, float]]) -> Any:                                                                      # Build valid Shapely polygon.
    """
    make_valid_polygon
    Construct a Shapely Polygon from a closed contour and repair self-intersections if needed.

    Input:
        contour             List[Tuple[float, float]]       Closed contour vertices.

    Output:
        polygon             Polygon or MultiPolygon         Valid Shapely geometry.
    """
    polygon = Polygon(contour)                                                                                                          # Construct raw Shapely polygon.
    if not polygon.is_valid:                                                                                                            # Check topological validity.
        polygon = polygon.buffer(0)                                                                                                     # Repair self-intersections.
    return polygon                                                                                                                      # Return cleaned geometry.

def filter_points_outside_holes(points: np.ndarray, hole_polygons: List[Any]) -> np.ndarray:                                            # Remove points inside holes.
    """
    filter_points_outside_holes
    Exclude any 2D points that fall strictly inside any of the supplied hole polygons.

    Input:
        points              m x 2 ndarray                   Candidate interior coordinates.
        hole_polygons       List[Any]                       Shapely hole geometries.

    Output:
        clean_points        k x 2 ndarray                   Points strictly outside all holes.
    """
    if not hole_polygons or len(points) == 0:                                                                                           # Fast path without holes/points.
        return points                                                                                                                   # Return input unchanged.

    clean_mask = np.ones(len(points), dtype=bool)                                                                                       # Initialize keep mask.
    for hole_poly in hole_polygons:                                                                                                     # Check each hole polygon.
        clean_mask &= ~shapely.contains_xy(hole_poly, points[:, 0], points[:, 1])                                                       # Exclude points inside hole.
    return points[clean_mask]                                                                                                           # Return verified exterior points.

def calculate_dynamic_boundary_refinement(points: np.ndarray, cloud_size: Optional[float] = None) -> float:                             # Dynamic boundary tolerance.
    """
    calculate_dynamic_boundary_refinement
    Estimate an appropriate boundary classification distance tolerance from point density,
    domain dimensions, and optional cloud spacing.

    Input:
        points              m x 2 ndarray                   Point cloud coordinates.
        cloud_size          Optional[float]                 Target cloud spacing.

    Output:
        dynamic_refinement  float                           Boundary distance tolerance.
    """
    if len(points) < 2:                                                                                                                 # Require at least two nodes.
        return CLOUD_FACTORS["boundary_refinement"]                                                                                     # Return default tolerance.

    try:                                                                                                                                # Guard statistical estimation.
        points_array  = np.array(points, dtype=float)                                                                                   # Convert to float array.
        domain_width  = np.max(points_array[:, 0]) - np.min(points_array[:, 0])                                                         # Domain extent in X.
        domain_height = np.max(points_array[:, 1]) - np.min(points_array[:, 1])                                                         # Domain extent in Y.
        domain_area   = domain_width * domain_height                                                                                    # Bounding box area.

        sample_size    = min(500, len(points_array))                                                                                    # Cap pairwise sample size.
        sample_indices = np.random.choice(len(points_array), sample_size, replace=False)                                                # Random node subset.
        sample_points  = points_array[sample_indices]                                                                                   # Extract sampled coordinates.

        diff      = sample_points[:, np.newaxis, :] - sample_points[np.newaxis, :, :]                                                   # Pairwise coordinate offsets.
        distances = np.sqrt(np.sum(diff**2, axis=-1))                                                                                   # Pairwise Euclidean distances.
        np.fill_diagonal(distances, np.inf)                                                                                             # Exclude self-distances.
        avg_nearest_distance = float(np.mean(np.min(distances, axis=1)))                                                                # Mean nearest-neighbor distance.

        point_density            = len(points_array) / domain_area if domain_area > 0 else 1.0                                          # Global point density.
        density_based_refinement = 1.0 / np.sqrt(point_density) if point_density > 0 else 0.01                                          # Density spacing estimate.

        refinement_candidates = [avg_nearest_distance * 0.3, density_based_refinement * 0.1]                                            # Candidate tolerance estimates.
        if cloud_size:                                                                                                                  # Prefer explicit cloud spacing.
            dynamic_refinement = cloud_size * 0.05                                                                                      # Fraction of target spacing.
        else:                                                                                                                           # Fall back to statistical median.
            dynamic_refinement = float(np.median(refinement_candidates))                                                                # Median candidate tolerance.

        min_refinement = 0.0001                                                                                                         # Lower clamp floor.
        if cloud_size:                                                                                                                  # Scale lower floor with spacing.
            min_refinement = max(min_refinement, cloud_size * 0.005)                                                                    # Keep minimum fraction of h.

        max_refinement = min(domain_width, domain_height) * 0.02                                                                        # Upper clamp relative to domain.
        if cloud_size:                                                                                                                  # Respect spacing scale.
            max_refinement = max(max_refinement, cloud_size * 1.0)                                                                      # Upper bound from spacing.

        return float(np.clip(dynamic_refinement, min_refinement, max_refinement))                                                       # Return clamped tolerance.

    except Exception:                                                                                                                   # Fallback on failure.
        return CLOUD_FACTORS["boundary_refinement"]                                                                                     # Return default tolerance.

def extract_poly_contours(geometry: Any) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:                                      # Extract contours for JIT routines.
    """
    extract_poly_contours
    Decompose a Shapely Polygon or MultiPolygon into flattened exterior and hole coordinate
    arrays with CSR-style offsets.

    Input:
        geometry        Polygon or MultiPolygon     Target geometric object to decompose.

    Output:
        flat_ext        n x 2 ndarray               Flattened exterior boundary vertices.
        ext_offsets     e ndarray                   CSR offsets for each exterior contour.
        flat_holes      m x 2 ndarray               Flattened hole boundary vertices.
        hole_offsets    k ndarray                   CSR offsets for each hole contour.
    """
    if isinstance(geometry, Polygon):                                                                                                   # Single polygon geometry.
        ext_list  = [np.array(geometry.exterior.coords, dtype=np.float64)]                                                              # Single exterior contour.
        hole_list = [np.array(interior.coords, dtype=np.float64) for interior in geometry.interiors]                                    # Hole contours list.
    elif isinstance(geometry, MultiPolygon):                                                                                            # MultiPolygon collection.
        ext_list  = [np.array(p.exterior.coords, dtype=np.float64) for p in geometry.geoms]                                             # Exterior contours per part.
        hole_list = [np.array(interior.coords, dtype=np.float64) for p in geometry.geoms for interior in p.interiors]                   # All hole contours across parts.
    elif hasattr(geometry, "exterior"):                                                                                                 # Polygon-like duck typing.
        ext_list  = [np.array(geometry.exterior.coords, dtype=np.float64)]                                                              # Exterior coordinates.
        has_int   = hasattr(geometry, "interiors")                                                                                      # Check for interior holes.
        hole_list = [np.array(i.coords, dtype=np.float64) for i in geometry.interiors] if has_int else []                               # Extract holes if present.
    elif hasattr(geometry, "geoms"):                                                                                                    # Collection duck typing.
        ext_list  = [np.array(p.exterior.coords, dtype=np.float64) for p in geometry.geoms if hasattr(p, "exterior")]                   # Extract exteriors.
        hole_list = [np.array(i.coords, dtype=np.float64) for p in geometry.geoms if hasattr(p, "interiors") for i in p.interiors]      # Extract interior holes.
    else:                                                                                                                               # Raw coordinate sequence fallback.
        ext_list  = [np.array(geometry, dtype=np.float64)]                                                                              # Wrap as single exterior.
        hole_list = []                                                                                                                  # No holes present.

    flat_ext    = np.vstack(ext_list) if len(ext_list) > 0 else np.empty((0, 2), dtype=np.float64)                                      # Concatenate exterior vertices.
    ext_offsets = np.zeros(len(ext_list) + 1, dtype=np.int32)                                                                           # Allocate exterior CSR offsets.
    if len(ext_list) > 0:                                                                                                               # Populate offsets if non-empty.
        ext_offsets[1:] = np.cumsum([len(e) for e in ext_list])                                                                         # Cumulative exterior lengths.

    if len(hole_list) > 0:                                                                                                              # When holes are present.
        flat_holes       = np.vstack(hole_list)                                                                                         # Concatenate hole vertices.
        hole_offsets     = np.zeros(len(hole_list) + 1, dtype=np.int32)                                                                 # Allocate hole CSR offsets.
        hole_offsets[1:] = np.cumsum([len(h) for h in hole_list])                                                                       # Cumulative hole lengths.
    else:                                                                                                                               # When no holes are present.
        flat_holes   = np.empty((0, 2), dtype=np.float64)                                                                               # Empty hole coordinates array.
        hole_offsets = np.zeros(1, dtype=np.int32)                                                                                      # Single zero offset.

    return flat_ext, ext_offsets, flat_holes, hole_offsets                                                                              # Return CSR contour arrays.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Compile ray-casting kernel.
def _is_point_in_polygon_jit(px: float, py: float, poly: np.ndarray) -> bool:                                                           # JIT single-contour ray casting.
    """
    _is_point_in_polygon_jit
    Numba JIT ray-casting test determining whether (px, py) lies inside a closed polygon.
    """
    inside = False                                                                                                                      # Initialize parity flag.
    n      = poly.shape[0]                                                                                                              # Vertex count.
    j      = n - 1                                                                                                                      # Previous vertex index.

    for i in range(n):                                                                                                                  # Traverse polygon edges.
        xi, yi = poly[i, 0], poly[i, 1]                                                                                                 # Current vertex.
        xj, yj = poly[j, 0], poly[j, 1]                                                                                                 # Previous vertex.

        intersect = ((yi > py) != (yj > py)) and (px < (xj - xi) * (py - yi) / (yj - yi) + xi)                                          # Ray-edge intersection check.
        if intersect:                                                                                                                   # Toggle parity on crossing.
            inside = not inside                                                                                                         # Flip inclusion state.
        j = i                                                                                                                           # Advance trailing vertex.

    return inside                                                                                                                       # Return parity result.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Compile multi-contour kernel.
def _is_point_in_multipoly_with_holes_jit(px: float, py: float,                                                                         # Multi-polygon test with holes.
                                          flat_ext: np.ndarray, ext_offsets: np.ndarray,                                                # Flattened exterior contours.
                                          flat_holes: np.ndarray, hole_offsets: np.ndarray) -> bool:                                    # Flattened hole contours.
    """
    _is_point_in_multipoly_with_holes_jit
    Numba JIT test for multipolygon domains with multiple exterior and interior hole contours.
    """
    in_any_ext = False                                                                                                                  # Exterior containment flag.
    num_ext    = len(ext_offsets) - 1                                                                                                   # Number of exterior contours.

    for e in range(num_ext):                                                                                                            # Check each exterior ring.
        start = ext_offsets[e]                                                                                                          # Slice start.
        end   = ext_offsets[e + 1]                                                                                                      # Slice end.
        if _is_point_in_polygon_jit(px, py, flat_ext[start:end]):                                                                       # Test current exterior ring.
            in_any_ext = True                                                                                                           # Point lies inside domain.
            break                                                                                                                       # Stop scanning exteriors.

    if not in_any_ext:                                                                                                                  # Reject exterior points.
        return False                                                                                                                    # Outside all outer contours.

    num_holes = len(hole_offsets) - 1                                                                                                   # Number of hole contours.
    for h in range(num_holes):                                                                                                          # Check each hole ring.
        start = hole_offsets[h]                                                                                                         # Slice start.
        end   = hole_offsets[h + 1]                                                                                                     # Slice end.
        if _is_point_in_polygon_jit(px, py, flat_holes[start:end]):                                                                     # Reject points inside any hole.
            return False                                                                                                                # Point lies in hole void.

    return True                                                                                                                         # Valid point inside domain.

def create_fast_polygon_checker(polygon: Any) -> Callable[[float, float], bool]:                                                        # Build fast containment checker.
    """
    create_fast_polygon_checker
    Return a fast point-in-polygon predicate supporting holes and multipolygons, using
    Shapely GEOS with a Numba JIT ray-casting fallback.

    Input:
        polygon         Polygon or MultiPolygon     Shapely domain geometry.

    Output:
        contains        Callable                    Predicate (x, y) -> bool.
    """
    try:                                                                                                                                # Probe Shapely GEOS support.
        shapely.contains_xy(polygon, 0.0, 0.0)                                                                                          # Smoke-test vectorized call.

        def contains_shapely(x: float, y: float) -> bool:                                                                               # GEOS containment closure.
            return bool(shapely.contains_xy(polygon, x, y))                                                                             # Exact GEOS inclusion test.

        return contains_shapely                                                                                                         # Return GEOS predicate.

    except Exception:                                                                                                                   # Fall back to Numba ray-casting.
        flat_ext, ext_offsets, flat_holes, hole_offsets = extract_poly_contours(polygon)                                                # Flatten contours once.

        def contains_jit(x: float, y: float) -> bool:                                                                                   # JIT ray-casting closure.
            return bool(_is_point_in_multipoly_with_holes_jit(x, y, flat_ext, ext_offsets, flat_holes, hole_offsets))                   # Evaluate JIT predicate.

        return contains_jit                                                                                                             # Return JIT predicate.
