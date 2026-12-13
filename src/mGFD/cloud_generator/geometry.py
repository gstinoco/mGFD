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

from typing import Any, Callable, List, Optional, Tuple

import numba as nb
import numpy as np
import shapely
from shapely.geometry import MultiPolygon, Polygon

CLOUD_FACTORS = {
    "adaptive_factor": 0.15,
    "default_cloud_size": 0.05,
    "boundary_refinement": 0.02,
}


def calculate_cloud_size(region_points: List[Tuple[float, float]]) -> float:
    """Calculate adaptive cloud spacing bounded below by ``bbox_span / 250.0``.

    Parameters
    ----------
    region_points : list of (float, float)
        Ordered boundary contour coordinates.

    Returns
    -------
    float
        Target inter-node spacing.
    """
    try:
        if len(region_points) < 2:
            return CLOUD_FACTORS["default_cloud_size"]

        # Compute consecutive edge lengths along the boundary contour and scale
        # their mean by the adaptive spacing factor. The lower bound of
        # bbox_span / 250 prevents dense polygon vertices (such as finely
        # digitized coastlines) from triggering millions of interior nodes.
        pts_arr = np.asarray(region_points, dtype=np.float64)
        diffs = np.diff(pts_arr, axis=0)
        distances = np.hypot(diffs[:, 0], diffs[:, 1])

        if len(distances) > 0:
            cloud_size = float(np.mean(distances)) * CLOUD_FACTORS["adaptive_factor"]
            bbox_span = max(float(np.ptp(pts_arr[:, 0])), float(np.ptp(pts_arr[:, 1])))
            if bbox_span > 0.0:
                cloud_size = max(cloud_size, bbox_span / 250.0)
            return float(cloud_size)
        return CLOUD_FACTORS["default_cloud_size"]

    except Exception:
        return CLOUD_FACTORS["default_cloud_size"]


def create_closed_contour(points: List[Tuple[float, float]]) -> List[Tuple[float, float]]:
    """
    create_closed_contour
    Ensure a polygon contour starts and ends at the same vertex.

    Input:
        points              List[Tuple[float, float]]       Ordered contour vertices.

    Output:
        closed_contour      List[Tuple[float, float]]       Closed vertex sequence.
    """
    if len(points) < 3:
        raise ValueError("At least 3 points are needed to create a contour")

    if points[0] != points[-1]:
        return points + [points[0]]
    return points


def make_valid_polygon(contour: List[Tuple[float, float]]) -> Any:
    """
    make_valid_polygon
    Construct a Shapely Polygon from a closed contour and repair self-intersections if needed.

    Input:
        contour             List[Tuple[float, float]]       Closed contour vertices.

    Output:
        polygon             Polygon or MultiPolygon         Valid Shapely geometry.
    """
    # Shapely's zero-width buffer heals bow-tie vertices and minor contour
    # self-intersections before downstream boolean or containment queries.
    polygon = Polygon(contour)
    if not polygon.is_valid:
        polygon = polygon.buffer(0)
    return polygon


def filter_points_outside_holes(points: np.ndarray, hole_polygons: List[Any]) -> np.ndarray:
    """
    filter_points_outside_holes
    Exclude any 2D points that fall strictly inside any of the supplied hole polygons.

    Input:
        points              m x 2 ndarray                   Candidate interior coordinates.
        hole_polygons       List[Any]                       Shapely hole geometries.

    Output:
        clean_points        k x 2 ndarray                   Points strictly outside all holes.
    """
    if not hole_polygons or len(points) == 0:
        return points

    # Accumulate a vectorized keep-mask across all hole polygons so points
    # inside any interior void are dropped in a single final slice.
    clean_mask = np.ones(len(points), dtype=bool)
    for hole_poly in hole_polygons:
        clean_mask &= ~shapely.contains_xy(hole_poly, points[:, 0], points[:, 1])
    return points[clean_mask]


def calculate_dynamic_boundary_refinement(
    points: np.ndarray, cloud_size: Optional[float] = None
) -> float:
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
    if len(points) < 2:
        return CLOUD_FACTORS["boundary_refinement"]

    try:
        # Estimate local node spacing from a bounded random subsample (at most
        # 500 points) to avoid O(m^2) pairwise distance matrices on large clouds.
        points_array = np.array(points, dtype=float)
        domain_width = np.max(points_array[:, 0]) - np.min(points_array[:, 0])
        domain_height = np.max(points_array[:, 1]) - np.min(points_array[:, 1])
        domain_area = domain_width * domain_height

        sample_size = min(500, len(points_array))
        sample_indices = np.random.choice(len(points_array), sample_size, replace=False)
        sample_points = points_array[sample_indices]

        diff = sample_points[:, np.newaxis, :] - sample_points[np.newaxis, :, :]
        distances = np.sqrt(np.sum(diff**2, axis=-1))
        np.fill_diagonal(distances, np.inf)
        avg_nearest_distance = float(np.mean(np.min(distances, axis=1)))

        # Combine nearest-neighbor spacing with global point-density spacing,
        # or anchor directly to cloud_size when the target spacing is known.
        point_density = len(points_array) / domain_area if domain_area > 0 else 1.0
        density_based_refinement = 1.0 / np.sqrt(point_density) if point_density > 0 else 0.01

        refinement_candidates = [avg_nearest_distance * 0.3, density_based_refinement * 0.1]
        if cloud_size:
            dynamic_refinement = cloud_size * 0.05
        else:
            dynamic_refinement = float(np.median(refinement_candidates))

        # Clamp the tolerance to safe domain-relative bounds so neither
        # boundary nodes are missed nor interior nodes are misclassified.
        min_refinement = 0.0001
        if cloud_size:
            min_refinement = max(min_refinement, cloud_size * 0.005)

        max_refinement = min(domain_width, domain_height) * 0.02
        if cloud_size:
            max_refinement = max(max_refinement, cloud_size * 1.0)

        return float(np.clip(dynamic_refinement, min_refinement, max_refinement))

    except Exception:
        return CLOUD_FACTORS["boundary_refinement"]


def extract_poly_contours(geometry: Any) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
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
    # Collect exterior shells and interior hole rings from Shapely Polygon,
    # MultiPolygon, duck-typed geometry containers, or raw coordinate lists.
    if isinstance(geometry, Polygon):
        ext_list = [np.array(geometry.exterior.coords, dtype=np.float64)]
        hole_list = [np.array(interior.coords, dtype=np.float64) for interior in geometry.interiors]
    elif isinstance(geometry, MultiPolygon):
        ext_list = [np.array(p.exterior.coords, dtype=np.float64) for p in geometry.geoms]
        hole_list = [
            np.array(interior.coords, dtype=np.float64)
            for p in geometry.geoms
            for interior in p.interiors
        ]
    elif hasattr(geometry, "exterior"):
        ext_list = [np.array(geometry.exterior.coords, dtype=np.float64)]
        has_int = hasattr(geometry, "interiors")
        hole_list = (
            [np.array(i.coords, dtype=np.float64) for i in geometry.interiors] if has_int else []
        )
    elif hasattr(geometry, "geoms"):
        ext_list = [
            np.array(p.exterior.coords, dtype=np.float64)
            for p in geometry.geoms
            if hasattr(p, "exterior")
        ]
        hole_list = [
            np.array(i.coords, dtype=np.float64)
            for p in geometry.geoms
            if hasattr(p, "interiors")
            for i in p.interiors
        ]
    else:
        ext_list = [np.array(geometry, dtype=np.float64)]
        hole_list = []

    # Pack variable-length rings into contiguous (N, 2) coordinate buffers plus
    # CSR offset arrays so Numba JIT kernels can scan contours without Python
    # list overhead.
    flat_ext = np.vstack(ext_list) if len(ext_list) > 0 else np.empty((0, 2), dtype=np.float64)
    ext_offsets = np.zeros(len(ext_list) + 1, dtype=np.int32)
    if len(ext_list) > 0:
        ext_offsets[1:] = np.cumsum([len(e) for e in ext_list])

    if len(hole_list) > 0:
        flat_holes = np.vstack(hole_list)
        hole_offsets = np.zeros(len(hole_list) + 1, dtype=np.int32)
        hole_offsets[1:] = np.cumsum([len(h) for h in hole_list])
    else:
        flat_holes = np.empty((0, 2), dtype=np.float64)
        hole_offsets = np.zeros(1, dtype=np.int32)

    return flat_ext, ext_offsets, flat_holes, hole_offsets


@nb.njit(cache=True, fastmath=True)
def _is_point_in_polygon_jit(px: float, py: float, poly: np.ndarray) -> bool:
    """
    _is_point_in_polygon_jit
    Numba JIT ray-casting test determining whether (px, py) lies inside a closed polygon.
    """
    # Even-odd horizontal ray-casting rule: count how many polygon edges cross
    # the ray extending to +infinity from (px, py). An odd count means inside.
    inside = False
    n = poly.shape[0]
    j = n - 1

    for i in range(n):
        xi, yi = poly[i, 0], poly[i, 1]
        xj, yj = poly[j, 0], poly[j, 1]

        intersect = ((yi > py) != (yj > py)) and (px < (xj - xi) * (py - yi) / (yj - yi) + xi)
        if intersect:
            inside = not inside
        j = i

    return inside


@nb.njit(cache=True, fastmath=True)
def _is_point_in_multipoly_with_holes_jit(
    px: float,
    py: float,
    flat_ext: np.ndarray,
    ext_offsets: np.ndarray,
    flat_holes: np.ndarray,
    hole_offsets: np.ndarray,
) -> bool:
    """
    _is_point_in_multipoly_with_holes_jit
    Numba JIT test for multipolygon domains with multiple exterior and interior hole contours.
    """
    # Step 1: verify the point lies inside at least one exterior shell.
    in_any_ext = False
    num_ext = len(ext_offsets) - 1

    for e in range(num_ext):
        start = ext_offsets[e]
        end = ext_offsets[e + 1]
        if _is_point_in_polygon_jit(px, py, flat_ext[start:end]):
            in_any_ext = True
            break

    if not in_any_ext:
        return False

    # Step 2: reject the point if it falls inside any interior hole contour.
    num_holes = len(hole_offsets) - 1
    for h in range(num_holes):
        start = hole_offsets[h]
        end = hole_offsets[h + 1]
        if _is_point_in_polygon_jit(px, py, flat_holes[start:end]):
            return False

    return True


def create_fast_polygon_checker(polygon: Any) -> Callable[[float, float], bool]:
    """
    create_fast_polygon_checker
    Return a fast point-in-polygon predicate supporting holes and multipolygons, using
    Shapely GEOS with a Numba JIT ray-casting fallback.

    Input:
        polygon         Polygon or MultiPolygon     Shapely domain geometry.

    Output:
        contains        Callable                    Predicate (x, y) -> bool.
    """
    # Probe Shapely's C-level GEOS containment once; if the geometry is not a
    # Shapely object or GEOS raises an error, fall back to CSR Numba ray-casting.
    try:
        shapely.contains_xy(polygon, 0.0, 0.0)

        def contains_shapely(x: float, y: float) -> bool:
            return bool(shapely.contains_xy(polygon, x, y))

        return contains_shapely

    except Exception:
        flat_ext, ext_offsets, flat_holes, hole_offsets = extract_poly_contours(polygon)

        def contains_jit(x: float, y: float) -> bool:
            return bool(
                _is_point_in_multipoly_with_holes_jit(
                    x, y, flat_ext, ext_offsets, flat_holes, hole_offsets
                )
            )

        return contains_jit
