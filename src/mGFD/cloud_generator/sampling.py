"""
mGFD.cloud_generator.sampling - Regular Grid, Poisson-Disk Sampling, and Lloyd Relaxation

Overview:
    Implements interior point generation strategies for multi-region 2D domains with
    optional holes: vectorized grid sampling (with Numba JIT ray-casting fallback),
    SciPy QMC Poisson-disk sampling, and Voronoi-based Lloyd relaxation.

Public API:
    lloyd_relaxation                            Regularize interior nodes with Lloyd iterations.
    generate_interior_points                    Generate regular grid interior nodes.
    poisson_disk_sampling                       Sample interior points via Poisson-disk QMC.
    generate_interior_points_poisson            Generate Poisson interior nodes with grid fallback.
    generate_region_cloud_with_uniform_density  Generate regular single-region cloud.
    generate_region_cloud_poisson               Generate Poisson single-region cloud.
    generate_region_cloud_with_holes            Generate main-region cloud respecting holes.
    generate_region_task                        Generate a single interior subregion cloud.
    generate_interior_regions_clouds            Generate clouds for subregions 2..k.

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

from typing import Any, List, Optional, Tuple, Union

import numba as nb
import numpy as np
import shapely
from scipy.spatial import Voronoi, cKDTree
from scipy.stats.qmc import PoissonDisk
from shapely.geometry import MultiPolygon, Polygon

from mGFD.cloud_generator.boundary import (
    check_boundary_interior_consistency,
    extract_preserved_boundary,
    generate_boundary_points,
)
from mGFD.cloud_generator.geometry import (
    _is_point_in_multipoly_with_holes_jit,
    calculate_cloud_size,
    create_closed_contour,
    create_fast_polygon_checker,
    extract_poly_contours,
    filter_points_outside_holes,
    make_valid_polygon,
)


@nb.njit(cache=True, fastmath=True, parallel=True)
def _compute_relaxation_step_jit(
    int_pts: np.ndarray,
    point_region: np.ndarray,
    flat_regions: np.ndarray,
    offsets: np.ndarray,
    vertices: np.ndarray,
    flat_ext: np.ndarray,
    ext_offsets: np.ndarray,
    flat_holes: np.ndarray,
    hole_offsets: np.ndarray,
) -> Tuple[np.ndarray, float]:
    """
    _compute_relaxation_step_jit
    Numba JIT kernel computing Voronoi cell centroids while enforcing strict containment
    inside exterior boundaries and outside all hole contours.
    """
    n = len(int_pts)
    new_int_pts = np.zeros_like(int_pts)
    movements = np.zeros(n, dtype=np.float64)

    # Evaluate each interior node's Voronoi cell in parallel, moving the node to
    # the average of its finite cell vertices only when that centroid remains
    # strictly inside the domain and outside all holes.
    for i in nb.prange(n):  # type: ignore
        reg_idx = point_region[i]
        start = offsets[reg_idx]
        end = offsets[reg_idx + 1]

        if end - start == 0:
            new_int_pts[i] = int_pts[i]
        else:
            # Accumulate finite Voronoi vertices; vertex index -1 marks an
            # unbounded ray, in which case the node stays frozen for this step.
            is_unbounded = False
            sum_x = 0.0
            sum_y = 0.0
            count = 0

            for j in range(start, end):
                v_idx = flat_regions[j]
                if v_idx == -1:
                    is_unbounded = True
                    break
                sum_x += vertices[v_idx, 0]
                sum_y += vertices[v_idx, 1]
                count += 1

            if is_unbounded or count == 0:
                new_int_pts[i] = int_pts[i]
            else:
                # Commit the centroid update only if it satisfies exterior and
                # hole containment, recording displacement for convergence checks.
                cx = sum_x / count
                cy = sum_y / count
                if _is_point_in_multipoly_with_holes_jit(
                    cx, cy, flat_ext, ext_offsets, flat_holes, hole_offsets
                ):
                    new_int_pts[i, 0] = cx
                    new_int_pts[i, 1] = cy
                    movements[i] = np.sqrt((cx - int_pts[i, 0]) ** 2 + (cy - int_pts[i, 1]) ** 2)
                else:
                    new_int_pts[i] = int_pts[i]

    return new_int_pts, float(np.max(movements))


def lloyd_relaxation(
    interior_points: np.ndarray,
    boundary_points: np.ndarray,
    polygon: Union[Polygon, MultiPolygon, Any],
    iterations: int = 5,
    tolerance: float = 1e-4,
) -> np.ndarray:
    """
    lloyd_relaxation
    Apply Voronoi-based Lloyd relaxation to smooth interior points while keeping boundary
    nodes fixed and enforcing domain/hole containment.
    """
    if len(interior_points) == 0:
        return interior_points

    # Add four distant corner guards around the domain bounding box so every
    # interior Voronoi cell near the boundary stays bounded and finite.
    minx, miny, maxx, maxy = polygon.bounds
    dx, dy = maxx - minx, maxy - miny
    dummy_points = np.array(
        [
            [minx - dx, miny - dy],
            [maxx + dx, miny - dy],
            [maxx + dx, maxy + dy],
            [minx - dx, maxy + dy],
        ]
    )

    int_pts = np.array(interior_points, dtype=np.float64)
    bnd_arr = np.array(boundary_points, dtype=np.float64)
    bnd_pts = bnd_arr if len(bnd_arr) > 0 else np.empty((0, 2))
    flat_ext, ext_offsets, flat_holes, hole_offsets = extract_poly_contours(polygon)

    # Iteratively build the Voronoi diagram on (interior + fixed boundary +
    # dummy guards), flatten ragged region vertex lists into CSR arrays for
    # Numba, and stop early once the maximum node shift drops below tolerance.
    for _ in range(iterations):
        pts = (
            np.vstack([int_pts, bnd_pts, dummy_points])
            if len(bnd_pts) > 0
            else np.vstack([int_pts, dummy_points])
        )
        try:
            vor = Voronoi(pts)
        except Exception:
            break

        region_lens = np.array([len(r) for r in vor.regions], dtype=np.int32)
        offsets = np.zeros(len(vor.regions) + 1, dtype=np.int32)
        offsets[1:] = np.cumsum(region_lens)

        if len(vor.regions) > 0:
            flat_regions = np.concatenate([np.array(r, dtype=np.int32) for r in vor.regions])
        else:
            flat_regions = np.empty(0, dtype=np.int32)

        point_region = np.array(vor.point_region[: len(int_pts)], dtype=np.int32)
        int_pts, max_movement = _compute_relaxation_step_jit(
            int_pts,
            point_region,
            flat_regions,
            offsets,
            vor.vertices,
            flat_ext,
            ext_offsets,
            flat_holes,
            hole_offsets,
        )
        if max_movement < tolerance:
            break

    return int_pts


@nb.njit(cache=True, fastmath=True, parallel=True)
def _generate_interior_fallback_jit(
    x_range: np.ndarray,
    y_range: np.ndarray,
    flat_ext: np.ndarray,
    ext_offsets: np.ndarray,
    flat_holes: np.ndarray,
    hole_offsets: np.ndarray,
) -> np.ndarray:
    """
    _generate_interior_fallback_jit
    Numba JIT ray-casting grid generator respecting exterior and hole boundaries.
    """
    nx = len(x_range)
    ny = len(y_range)
    capacity = nx * ny
    out = np.zeros((capacity, 2), dtype=np.float64)
    valid = np.zeros(capacity, dtype=np.bool_)

    # Phase 1: test every Cartesian grid node in parallel against the CSR
    # exterior and hole contours, marking valid slots without write races.
    for i in nb.prange(nx):  # type: ignore
        x = x_range[i]
        for j in range(ny):
            y = y_range[j]
            idx = i * ny + j
            if _is_point_in_multipoly_with_holes_jit(
                x, y, flat_ext, ext_offsets, flat_holes, hole_offsets
            ):
                out[idx, 0] = x
                out[idx, 1] = y
                valid[idx] = True

    # Phase 2: compact the marked grid points into a dense (count, 2) array.
    count = 0
    for idx in range(capacity):
        if valid[idx]:
            count += 1

    final_out = np.zeros((count, 2), dtype=np.float64)
    idx_out = 0
    for idx in range(capacity):
        if valid[idx]:
            final_out[idx_out, 0] = out[idx, 0]
            final_out[idx_out, 1] = out[idx, 1]
            idx_out += 1

    return final_out


def generate_interior_points(polygon: Any, cloud_size: float) -> np.ndarray:
    """
    generate_interior_points
    Generate strictly interior points on a regular Cartesian grid using vectorized
    Shapely containment with a Numba JIT ray-casting fallback.
    """
    # Fast path: build the bounding-box meshgrid and filter interior points in
    # bulk with Shapely's vectorized C predicate; fall back to Numba ray-casting
    # if the geometry is not a standard Shapely polygon.
    x_min, y_min, x_max, y_max = polygon.bounds
    try:
        x_range = np.arange(x_min, x_max + cloud_size, cloud_size)
        y_range = np.arange(y_min, y_max + cloud_size, cloud_size)
        if len(x_range) == 0 or len(y_range) == 0:
            return np.empty((0, 2))

        xx, yy = np.meshgrid(x_range, y_range)
        grid_x = xx.ravel()
        grid_y = yy.ravel()
        in_poly = shapely.contains_xy(polygon, grid_x, grid_y)
        points = np.column_stack((grid_x[in_poly], grid_y[in_poly]))
        return points if len(points) > 0 else np.empty((0, 2))

    except Exception:
        x_range = np.arange(x_min, x_max + cloud_size, cloud_size, dtype=np.float64)
        y_range = np.arange(y_min, y_max + cloud_size, cloud_size, dtype=np.float64)
        flat_ext, ext_offsets, flat_holes, hole_offsets = extract_poly_contours(polygon)
        points = _generate_interior_fallback_jit(
            x_range, y_range, flat_ext, ext_offsets, flat_holes, hole_offsets
        )
        return points if len(points) > 0 else np.empty((0, 2))


def poisson_disk_sampling(
    polygon: Union[Polygon, MultiPolygon, Any],
    radius: float,
    k: int = 30,
    boundary_points: Optional[List[Tuple[float, float]]] = None,
) -> List[Tuple[float, float]]:
    """
    poisson_disk_sampling
    Generate blue-noise interior points using SciPy's PoissonDisk engine, enforcing exact
    polygon containment and minimum clearance from boundary points.
    """
    # SciPy's PoissonDisk engine operates on the unit hypercube [0, 1]^2, so
    # scale the target radius by the longest bounding-box dimension and map
    # samples back to physical coordinates afterward.
    minx, miny, maxx, maxy = polygon.bounds
    width = maxx - minx
    height = maxy - miny
    if width <= 0 or height <= 0:
        return []

    scale_factor = max(width, height)
    scaled_radius = radius / scale_factor

    try:
        samples = PoissonDisk(d=2, radius=scaled_radius).fill_space()
    except Exception:
        return []

    samples[:, 0] = samples[:, 0] * scale_factor + minx
    samples[:, 1] = samples[:, 1] * scale_factor + miny

    # Discard samples outside the domain polygon (or inside holes).
    try:
        in_polygon = shapely.contains_xy(polygon, samples[:, 0], samples[:, 1])
        interior_points = [(float(p[0]), float(p[1])) for p in samples[in_polygon]]
    except Exception:
        fast_contains = create_fast_polygon_checker(polygon)
        interior_points = [(float(x), float(y)) for x, y in samples if fast_contains(x, y)]

    if not interior_points:
        return []

    # Enforce minimum clearance from boundary nodes via a KD-tree query so
    # interior stars near the boundary do not become ill-conditioned.
    if boundary_points and len(boundary_points) > 0:
        tree = cKDTree(np.asarray(boundary_points, dtype=np.float64))
        interior_arr = np.asarray(interior_points, dtype=np.float64)
        distances, _ = tree.query(interior_arr, k=1)
        valid = distances >= (radius * 0.8)
        return [(float(p[0]), float(p[1])) for p in interior_arr[valid]]

    return interior_points


def generate_interior_points_poisson(
    polygon: Any, cloud_size: float, boundary_points: Optional[List[Tuple[float, float]]] = None
) -> List[Tuple[float, float]]:
    """
    generate_interior_points_poisson
    Generate Poisson-disk interior points, falling back to regular grid points on failure.
    """
    radius = cloud_size * 0.8
    try:
        return poisson_disk_sampling(polygon, radius, boundary_points=boundary_points)
    except Exception:
        return [(float(p[0]), float(p[1])) for p in generate_interior_points(polygon, cloud_size)]


def _sample_region_boundary(
    region_points: List[Tuple[float, float]], cloud_size: float, preserve_boundary: bool = False
) -> Tuple[np.ndarray, List[Tuple[float, float]]]:
    """Build closed contour and either preserve raw boundary vertices or resample uniformly."""
    contour = create_closed_contour(region_points)
    if preserve_boundary:
        boundary_points = extract_preserved_boundary(region_points)
        check_boundary_interior_consistency(boundary_points, cloud_size)
    else:
        boundary_points = generate_boundary_points(contour, cloud_size)
    return boundary_points, contour


def _populate_region_interior(
    polygon: Any, constraint_boundary: np.ndarray, cloud_size: float, method: str = "regular"
) -> np.ndarray:
    """Fill a valid domain polygon using either regular grid or relaxed Poisson-disk sampling."""
    # Poisson mode samples blue-noise nodes, smooths them with 5 Lloyd steps
    # against fixed boundary constraints, and re-filters strict containment.
    if method == "poisson":
        boundary_tuples = (
            [(float(bp[0]), float(bp[1])) for bp in constraint_boundary]
            if len(constraint_boundary) > 0
            else None
        )
        interior_list = generate_interior_points_poisson(
            polygon, cloud_size, boundary_points=boundary_tuples
        )
        if len(interior_list) == 0:
            return np.empty((0, 2), dtype=np.float64)
        relaxed = lloyd_relaxation(
            np.asarray(interior_list, dtype=np.float64), constraint_boundary, polygon, iterations=5
        )
        if len(relaxed) == 0:
            return np.empty((0, 2), dtype=np.float64)
        in_poly = shapely.contains_xy(polygon, relaxed[:, 0], relaxed[:, 1])
        return relaxed[in_poly]

    return generate_interior_points(polygon, cloud_size)


def generate_region_cloud_with_uniform_density(
    region_points: List[Tuple[float, float]], cloud_size: float
) -> Tuple[Any, Any, Any]:
    """
    generate_region_cloud_with_uniform_density
    Generate boundary and regular-grid interior points for a single region at fixed spacing.
    """
    try:
        boundary_points, contour = _sample_region_boundary(
            region_points, cloud_size, preserve_boundary=False
        )
        polygon = make_valid_polygon(contour)
        interior_points = _populate_region_interior(
            polygon, boundary_points, cloud_size, method="regular"
        )
        return boundary_points, interior_points, cloud_size
    except Exception:
        return None, None, None


def generate_region_cloud_poisson(
    region_points: List[Tuple[float, float]], cloud_size: float
) -> Tuple[Any, Any, Any]:
    """
    generate_region_cloud_poisson
    Generate boundary and relaxed Poisson-disk interior points for a single region, falling
    back to uniform grid generation on failure.
    """
    try:
        boundary_points, contour = _sample_region_boundary(
            region_points, cloud_size, preserve_boundary=False
        )
        polygon = make_valid_polygon(contour)
        interior_points = _populate_region_interior(
            polygon, boundary_points, cloud_size, method="poisson"
        )
        return boundary_points, interior_points, cloud_size
    except Exception:
        return generate_region_cloud_with_uniform_density(region_points, cloud_size)


def generate_region_cloud_with_holes(
    main_region_points: List[Tuple[float, float]],
    hole_regions_list: List[List[Tuple[float, float]]],
    cloud_size: Optional[float] = None,
    inside_regions: bool = False,
    preserve_boundary: bool = False,
    method: str = "regular",
) -> Tuple[Any, Any, Any]:
    """
    generate_region_cloud_with_holes
    Generate boundary and interior points for the main domain while subtracting interior
    hole polygons and preserving strict hole exclusion.
    """
    try:
        if cloud_size is None:
            cloud_size = calculate_cloud_size(main_region_points)

        # Sample the outer contour and each hole contour; hole vertices are
        # appended to the returned boundary cloud only when holes represent
        # empty voids (inside_regions=False), while they always constrain Lloyd
        # relaxation and Poisson clearance.
        boundary_points, main_contour = _sample_region_boundary(
            main_region_points, cloud_size, preserve_boundary=preserve_boundary
        )
        main_polygon = make_valid_polygon(main_contour)

        hole_polygons: List[Any] = []
        all_hole_boundary_points: List[Any] = []

        for hole_region in hole_regions_list:
            hole_contour = create_closed_contour(hole_region)
            hole_points = (
                extract_preserved_boundary(hole_region)
                if preserve_boundary
                else generate_boundary_points(hole_contour, cloud_size)
            )
            if len(hole_points) > 0:
                all_hole_boundary_points.append(hole_points)
                if not inside_regions:
                    boundary_points = np.vstack((boundary_points, hole_points))
            hole_polygons.append(make_valid_polygon(hole_contour))

        # Subtract every hole geometry from the outer polygon, populate interior
        # nodes, and run a final explicit hole filter to guard against numerical
        # drift near concave corners.
        polygon_with_holes = main_polygon
        for hole in hole_polygons:
            polygon_with_holes = polygon_with_holes.difference(hole)

        if all_hole_boundary_points:
            constraint_boundary = np.vstack([boundary_points] + all_hole_boundary_points)
        else:
            constraint_boundary = boundary_points

        interior_points = _populate_region_interior(
            polygon_with_holes, constraint_boundary, cloud_size, method=method
        )
        interior_points = filter_points_outside_holes(interior_points, hole_polygons)
        return boundary_points, interior_points, cloud_size

    except Exception:
        # If Poisson sampling or Lloyd relaxation fails on an awkward geometry,
        # retry automatically with deterministic regular grid sampling.
        if method == "poisson":
            return generate_region_cloud_with_holes(
                main_region_points,
                hole_regions_list,
                cloud_size,
                inside_regions,
                preserve_boundary=preserve_boundary,
                method="regular",
            )
        return None, None, None


def generate_region_task(
    region_points: List[Tuple[float, float]],
    region_id: int,
    main_cloud_size: float,
    preserve_boundary: bool = False,
    method: str = "regular",
) -> Optional[Tuple[np.ndarray, np.ndarray, int]]:
    """
    generate_region_task
    Generate boundary and interior nodes for an interior subregion, automatically scaling
    down spacing on very narrow subregions and guaranteeing at least one interior node.
    """
    try:
        # Shrink spacing on narrow subregions whose shortest span is smaller
        # than 2 * main_cloud_size so the subregion receives interior nodes.
        poly = Polygon(region_points)
        minx, miny, maxx, maxy = poly.bounds
        min_dim = min(maxx - minx, maxy - miny)

        actual_cloud_size = main_cloud_size
        if min_dim < main_cloud_size * 2:
            actual_cloud_size = min_dim / 3.0

        if preserve_boundary:
            boundary_points, contour = _sample_region_boundary(
                region_points, actual_cloud_size, preserve_boundary=True
            )
            polygon = make_valid_polygon(contour)
            interior_points = _populate_region_interior(
                polygon, boundary_points, actual_cloud_size, method=method
            )
        elif method == "poisson":
            boundary_points, interior_points, _ = generate_region_cloud_poisson(
                region_points, actual_cloud_size
            )
        else:
            boundary_points, interior_points, _ = generate_region_cloud_with_uniform_density(
                region_points, actual_cloud_size
            )

        # Guarantee at least one interior point via Shapely's guaranteed-inside
        # representative point when a thin sliver yields zero grid/Poisson hits.
        if interior_points is not None and len(interior_points) == 0:
            rep = poly.representative_point()
            interior_points = np.array([[rep.x, rep.y]], dtype=np.float64)

        if boundary_points is not None and interior_points is not None:
            return (np.asarray(boundary_points), np.asarray(interior_points), region_id)
        return None

    except Exception:
        return None


def generate_interior_regions_clouds(
    regions: List[List[Tuple[float, float]]],
    main_cloud_size: float,
    preserve_boundary: bool = False,
    method: str = "regular",
) -> List[Tuple[np.ndarray, np.ndarray, int]]:
    """
    generate_interior_regions_clouds
    Sequentially generate clouds for interior subregions (regions 2..k) to remain fork-safe
    with Numba/OpenMP thread pools.
    """
    # Iterate sequentially rather than spawning worker processes because Numba
    # and OpenMP thread pools inside the JIT kernels are not fork-safe.
    interior_clouds: List[Tuple[np.ndarray, np.ndarray, int]] = []
    for i in range(1, len(regions)):
        result = generate_region_task(
            regions[i],
            i + 1,
            main_cloud_size,
            preserve_boundary=preserve_boundary,
            method=method,
        )
        if result is not None:
            interior_clouds.append(result)
    return interior_clouds
