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
        SIIIA MATH: Soluciones de Ingeniería. México.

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

import itertools
import math
from typing import Any, List, Optional, Tuple, Union

import numba as nb
import numpy as np
import shapely
from scipy.spatial import Voronoi, cKDTree
from shapely.geometry import MultiPolygon, Polygon

from mGFD.cloud_generator.boundary import (
    check_boundary_interior_consistency,
    extract_preserved_boundary,
    generate_boundary_points,
)
from mGFD.cloud_generator.geometry import (
    _is_point_in_multipoly_with_holes_jit,
    _min_dist_to_multipoly_boundary_jit,
    calculate_cloud_size,
    create_closed_contour,
    create_fast_polygon_checker,
    extract_poly_contours,
    filter_points_outside_holes,
    make_valid_polygon,
)


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _bridson_poisson_disk_jit(
    minx: float,
    miny: float,
    width: float,
    height: float,
    radius: float,
    k: int,
) -> np.ndarray:
    """
    Run Bridson (2007) O(N) 2D Poisson-disk sampling inside a bounding rectangle.

    Uses a 2D spatial hash grid of cell size ``radius / sqrt(2)`` so each candidate
    checks at most 25 neighboring cells in constant time.

    Parameters
    ----------
    minx : float
        Minimum x-coordinate of the sampling rectangle.
    miny : float
        Minimum y-coordinate of the sampling rectangle.
    width : float
        Width of the sampling rectangle along the x-axis.
    height : float
        Height of the sampling rectangle along the y-axis.
    radius : float
        Minimum Euclidean separation distance between accepted samples.
    k : int
        Number of random annulus candidates tested per active sample.

    Returns
    -------
    points : ndarray of float, shape (m, 2)
        Accepted Poisson-disk sample coordinates ``(x, y)``.
    """
    # 1. Validate bounds and allocate the spatial hash grid and sample buffers.
    if width <= 0.0 or height <= 0.0 or radius <= 0.0:
        return np.empty((0, 2), dtype=np.float64)

    cell = radius / math.sqrt(2.0)
    inv_cell = 1.0 / cell
    nx = max(1, int(math.ceil(width * inv_cell)))
    ny = max(1, int(math.ceil(height * inv_cell)))
    r2 = radius * radius

    grid = np.full((nx, ny), -1, dtype=np.int32)
    cap = max(64, int((width * height) / (0.55 * r2)) + 64)
    pts = np.empty((cap, 2), dtype=np.float64)
    active = np.empty(cap, dtype=np.int32)

    # 2. Seed the active queue with an initial random interior point.
    sx = minx + np.random.random() * width
    sy = miny + np.random.random() * height
    pts[0, 0] = sx
    pts[0, 1] = sy
    gx0 = min(nx - 1, max(0, int((sx - minx) * inv_cell)))
    gy0 = min(ny - 1, max(0, int((sy - miny) * inv_cell)))
    grid[gx0, gy0] = 0
    active[0] = 0
    n_pts = 1
    active_len = 1
    two_pi = 2.0 * math.pi

    # 3. Expand blue-noise samples by testing annulus candidates around active nodes.
    while active_len > 0:
        a_pos = np.random.randint(0, active_len)
        p_idx = active[a_pos]
        px = pts[p_idx, 0]
        py = pts[p_idx, 1]
        found = False

        for _ in range(k):
            angle = np.random.random() * two_pi
            # Area-uniform radius in [radius, 2*radius] for isotropic blue-noise packing
            dist = radius * math.sqrt(1.0 + 3.0 * np.random.random())
            cx = px + dist * math.cos(angle)
            cy = py + dist * math.sin(angle)
            if cx < minx or cx >= minx + width or cy < miny or cy >= miny + height:
                continue

            gx = int((cx - minx) * inv_cell)
            gy = int((cy - miny) * inv_cell)
            if gx < 0 or gx >= nx or gy < 0 or gy >= ny:
                continue
            if grid[gx, gy] != -1:
                continue

            x0 = gx - 2 if gx > 1 else 0
            x1 = gx + 3 if gx + 3 < nx else nx
            y0 = gy - 2 if gy > 1 else 0
            y1 = gy + 3 if gy + 3 < ny else ny

            ok = True
            for ix in range(x0, x1):
                for iy in range(y0, y1):
                    nb_idx = grid[ix, iy]
                    if nb_idx != -1:
                        dx = cx - pts[nb_idx, 0]
                        dy = cy - pts[nb_idx, 1]
                        if dx * dx + dy * dy < r2:
                            ok = False
                            break
                if not ok:
                    break

            if ok:
                if n_pts >= cap:
                    new_cap = cap * 2
                    new_pts = np.empty((new_cap, 2), dtype=np.float64)
                    new_pts[:n_pts] = pts[:n_pts]
                    pts = new_pts
                    new_act = np.empty(new_cap, dtype=np.int32)
                    new_act[:active_len] = active[:active_len]
                    active = new_act
                    cap = new_cap
                pts[n_pts, 0] = cx
                pts[n_pts, 1] = cy
                grid[gx, gy] = n_pts
                active[active_len] = n_pts
                n_pts += 1
                active_len += 1
                found = True
                break

        if not found:
            active_len -= 1
            active[a_pos] = active[active_len]

    return pts[:n_pts]


@nb.njit(cache=True, fastmath=True, parallel=True)
def _compute_relaxation_step_jit(
    int_pts: np.ndarray,
    safe_r: np.ndarray,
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
    Compute one parallel Lloyd relaxation step over Voronoi cell centroids.

    Enforces containment inside exterior boundaries and outside all hole contours.
    Interior nodes moving strictly within their remaining safe clearance radius skip
    redundant O(n_edges) ray-casting.

    Parameters
    ----------
    int_pts : ndarray of float, shape (n, 2)
        Current interior node coordinates.
    safe_r : ndarray of float, shape (n,)
        Per-node safe clearance radius to the nearest boundary edge (updated in place).
    point_region : ndarray of int32, shape (n,)
        Mapping from each interior node index to its Voronoi region index.
    flat_regions : ndarray of int32, shape (r,)
        Flattened Voronoi region vertex indices in CSR layout.
    offsets : ndarray of int32, shape (n_reg + 1,)
        CSR slice offsets delimiting each Voronoi region in ``flat_regions``.
    vertices : ndarray of float, shape (v, 2)
        Voronoi diagram vertex coordinates.
    flat_ext : ndarray of float, shape (e_pts, 2)
        Flattened exterior boundary vertices in CSR layout.
    ext_offsets : ndarray of int32, shape (e + 1,)
        CSR slice offsets delimiting each exterior contour.
    flat_holes : ndarray of float, shape (h_pts, 2)
        Flattened hole boundary vertices in CSR layout.
    hole_offsets : ndarray of int32, shape (k + 1,)
        CSR slice offsets delimiting each hole contour.

    Returns
    -------
    new_int_pts : ndarray of float, shape (n, 2)
        Updated interior node coordinates after one centroidal sweep.
    max_movement : float
        Maximum Euclidean displacement across all interior nodes.
    """
    # 1. Allocate output coordinate and displacement buffers.
    n = len(int_pts)
    new_int_pts = np.zeros_like(int_pts)
    movements = np.zeros(n, dtype=np.float64)

    # 2. Compute Voronoi cell centroids in parallel and enforce domain containment.
    for i in nb.prange(n):  # type: ignore
        reg_idx = point_region[i]
        start = offsets[reg_idx]
        end = offsets[reg_idx + 1]

        if end - start == 0:
            new_int_pts[i, 0] = int_pts[i, 0]
            new_int_pts[i, 1] = int_pts[i, 1]
        else:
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
                new_int_pts[i, 0] = int_pts[i, 0]
                new_int_pts[i, 1] = int_pts[i, 1]
            else:
                cx = sum_x / count
                cy = sum_y / count
                mv = math.hypot(cx - int_pts[i, 0], cy - int_pts[i, 1])
                sr = safe_r[i]
                if mv < sr:
                    # Strictly inside the certified safe disk -> guaranteed inside domain
                    new_int_pts[i, 0] = cx
                    new_int_pts[i, 1] = cy
                    safe_r[i] = sr - mv
                    movements[i] = mv
                elif _is_point_in_multipoly_with_holes_jit(
                    cx, cy, flat_ext, ext_offsets, flat_holes, hole_offsets
                ):
                    new_int_pts[i, 0] = cx
                    new_int_pts[i, 1] = cy
                    safe_r[i] = 0.0
                    movements[i] = mv
                else:
                    new_int_pts[i, 0] = int_pts[i, 0]
                    new_int_pts[i, 1] = int_pts[i, 1]

    return new_int_pts, float(np.max(movements))


def lloyd_relaxation(
    interior_points: np.ndarray,
    boundary_points: np.ndarray,
    polygon: Union[Polygon, MultiPolygon, Any],
    iterations: int = 5,
    tolerance: float = 1e-4,
) -> np.ndarray:
    """
    Apply Voronoi-based Lloyd relaxation to smooth interior points inside a polygon.

    Keeps all boundary nodes fixed and enforces exact domain and interior-hole containment.

    Parameters
    ----------
    interior_points : ndarray of float, shape (m_int, 2)
        Initial interior node coordinates.
    boundary_points : ndarray of float, shape (m_bnd, 2)
        Fixed boundary node coordinates constraining outer Voronoi cells.
    polygon : shapely.geometry.Polygon or MultiPolygon
        Domain geometry (with any interior holes subtracted).
    iterations : int, default=5
        Maximum number of Lloyd relaxation sweeps.
    tolerance : float, default=1e-4
        Early-stopping threshold on maximum nodal displacement.

    Returns
    -------
    int_pts : ndarray of float, shape (m_int, 2)
        Relaxed interior node coordinates.
    """
    if len(interior_points) == 0:
        return interior_points

    # 1. Build four distant corner guards so boundary-adjacent Voronoi cells stay finite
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

    int_pts = np.ascontiguousarray(interior_points, dtype=np.float64)
    bnd_arr = np.asarray(boundary_points, dtype=np.float64)
    bnd_pts = bnd_arr if len(bnd_arr) > 0 else np.empty((0, 2), dtype=np.float64)
    flat_ext, ext_offsets, flat_holes, hole_offsets = extract_poly_contours(polygon)

    # 2. Precompute safe boundary clearance to skip redundant ray-casting in deep interior
    safe_r = _min_dist_to_multipoly_boundary_jit(
        int_pts, flat_ext, ext_offsets, flat_holes, hole_offsets
    )

    # 3. Iterate Voronoi centroid updates until convergence or max iterations
    n_int = len(int_pts)
    n_bnd = len(bnd_pts)
    pts_buf = np.empty((n_int + n_bnd + 4, 2), dtype=np.float64)
    if n_bnd > 0:
        pts_buf[n_int : n_int + n_bnd] = bnd_pts
    pts_buf[n_int + n_bnd :] = dummy_points

    for _ in range(iterations):
        pts_buf[:n_int] = int_pts
        try:
            vor = Voronoi(pts_buf)
        except Exception:
            break

        n_regs = len(vor.regions)
        offsets = np.empty(n_regs + 1, dtype=np.int32)
        offsets[0] = 0
        if n_regs > 0:
            np.cumsum([len(r) for r in vor.regions], out=offsets[1:])
            total_entries = int(offsets[-1])
            flat_regions = np.fromiter(
                itertools.chain.from_iterable(vor.regions),
                dtype=np.int32,
                count=total_entries,
            )
        else:
            flat_regions = np.empty(0, dtype=np.int32)

        point_region = np.asarray(vor.point_region[:n_int], dtype=np.int32)
        int_pts, max_movement = _compute_relaxation_step_jit(
            int_pts,
            safe_r,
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
    Generate interior Cartesian grid points via parallel Numba ray-casting.

    Parameters
    ----------
    x_range : ndarray of float, shape (nx,)
        Grid sample coordinates along the x-axis.
    y_range : ndarray of float, shape (ny,)
        Grid sample coordinates along the y-axis.
    flat_ext : ndarray of float, shape (e_pts, 2)
        Flattened exterior boundary vertices in CSR layout.
    ext_offsets : ndarray of int32, shape (e + 1,)
        CSR slice offsets delimiting each exterior contour.
    flat_holes : ndarray of float, shape (h_pts, 2)
        Flattened hole boundary vertices in CSR layout.
    hole_offsets : ndarray of int32, shape (k + 1,)
        CSR slice offsets delimiting each hole contour.

    Returns
    -------
    final_out : ndarray of float, shape (m, 2)
        Interior grid coordinates lying inside the domain and outside all holes.
    """
    # 1. Allocate grid buffers and test Cartesian nodes in parallel against CSR contours.
    nx = len(x_range)
    ny = len(y_range)
    capacity = nx * ny
    out = np.zeros((capacity, 2), dtype=np.float64)
    valid = np.zeros(capacity, dtype=np.bool_)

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

    # 2. Compact the marked grid points into a dense (count, 2) array.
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
    Generate strictly interior points on a regular Cartesian grid inside ``polygon``.

    Uses vectorized Shapely containment with a Numba JIT ray-casting fallback.

    Parameters
    ----------
    polygon : shapely.geometry.Polygon or MultiPolygon
        Target 2D domain geometry.
    cloud_size : float
        Uniform Cartesian grid spacing.

    Returns
    -------
    points : ndarray of float, shape (m_int, 2)
        Coordinates of strictly interior grid nodes.
    """
    # 1. Build bounding-box meshgrid and filter interior nodes via vectorized Shapely.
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

    # 2. Fall back to CSR contour extraction and Numba ray-casting on non-Shapely inputs.
    except Exception:
        x_range = np.arange(x_min, x_max + cloud_size, cloud_size, dtype=np.float64)
        y_range = np.arange(y_min, y_max + cloud_size, cloud_size, dtype=np.float64)
        flat_ext, ext_offsets, flat_holes, hole_offsets = extract_poly_contours(polygon)
        points = _generate_interior_fallback_jit(
            x_range, y_range, flat_ext, ext_offsets, flat_holes, hole_offsets
        )
        return points if len(points) > 0 else np.empty((0, 2))


def _poisson_disk_sampling_array(
    polygon: Union[Polygon, MultiPolygon, Any],
    radius: float,
    k: int = 30,
    boundary_points: Optional[np.ndarray] = None,
) -> np.ndarray:
    """
    Generate interior Poisson-disk samples as a contiguous NumPy coordinate array.

    Parameters
    ----------
    polygon : shapely.geometry.Polygon or MultiPolygon
        Target 2D domain geometry.
    radius : float
        Minimum separation distance between interior samples.
    k : int, default=30
        Candidate attempts per active sample in Bridson's algorithm.
    boundary_points : ndarray of float, shape (m_bnd, 2), optional
        Fixed boundary coordinates used to enforce near-wall clearance.

    Returns
    -------
    points : ndarray of float, shape (m, 2)
        Accepted interior coordinates inside ``polygon``.
    """
    # 1. Generate candidate Poisson-disk samples over the polygon bounding box.
    minx, miny, maxx, maxy = polygon.bounds
    width = float(maxx - minx)
    height = float(maxy - miny)
    if width <= 0.0 or height <= 0.0 or radius <= 0.0:
        return np.empty((0, 2), dtype=np.float64)

    samples = _bridson_poisson_disk_jit(
        float(minx), float(miny), width, height, float(radius), int(k)
    )
    if len(samples) == 0:
        return np.empty((0, 2), dtype=np.float64)

    # 2. Discard samples outside the domain polygon or inside interior holes.
    try:
        in_polygon = shapely.contains_xy(polygon, samples[:, 0], samples[:, 1])
        interior_arr = samples[in_polygon]
    except Exception:
        fast_contains = create_fast_polygon_checker(polygon)
        mask = np.array([fast_contains(float(x), float(y)) for x, y in samples], dtype=bool)
        interior_arr = samples[mask]

    if len(interior_arr) == 0:
        return np.empty((0, 2), dtype=np.float64)

    # 3. Enforce minimum clearance from boundary nodes via a KD-tree query.
    if boundary_points is not None and len(boundary_points) > 0:
        bnd_arr = np.asarray(boundary_points, dtype=np.float64)
        tree = cKDTree(bnd_arr)
        kd_w = -1 if len(interior_arr) >= 2000 else 1
        distances, _ = tree.query(interior_arr, k=1, workers=kd_w)
        valid = distances >= (radius * 0.8)
        return np.ascontiguousarray(interior_arr[valid], dtype=np.float64)

    return np.ascontiguousarray(interior_arr, dtype=np.float64)


def poisson_disk_sampling(
    polygon: Union[Polygon, MultiPolygon, Any],
    radius: float,
    k: int = 30,
    boundary_points: Optional[List[Tuple[float, float]]] = None,
) -> List[Tuple[float, float]]:
    """
    Generate blue-noise interior points via Numba-compiled Bridson 2D Poisson-disk sampling.

    Enforces exact polygon containment and minimum clearance from fixed boundary points.

    Parameters
    ----------
    polygon : shapely.geometry.Polygon or MultiPolygon
        Target 2D domain geometry.
    radius : float
        Minimum separation distance between interior samples.
    k : int, default=30
        Candidate attempts per active sample in Bridson's algorithm.
    boundary_points : list of tuple of float, optional
        Fixed boundary coordinates used to enforce near-wall clearance.

    Returns
    -------
    list of tuple of float
        Generated ``(x, y)`` interior coordinates.
    """
    bnd_arr = (
        np.asarray(boundary_points, dtype=np.float64)
        if boundary_points and len(boundary_points) > 0
        else None
    )
    pts = _poisson_disk_sampling_array(polygon, radius, k=k, boundary_points=bnd_arr)
    return [(float(p[0]), float(p[1])) for p in pts]


def generate_interior_points_poisson(
    polygon: Any, cloud_size: float, boundary_points: Optional[List[Tuple[float, float]]] = None
) -> List[Tuple[float, float]]:
    """
    Generate Poisson-disk interior points with automatic regular-grid fallback.

    Parameters
    ----------
    polygon : shapely.geometry.Polygon or MultiPolygon
        Target 2D domain geometry.
    cloud_size : float
        Target nominal point spacing.
    boundary_points : list of tuple of float, optional
        Fixed boundary coordinates used for near-wall clearance checks.

    Returns
    -------
    list of tuple of float
        Generated ``(x, y)`` interior coordinates.
    """
    radius = cloud_size * 0.8
    try:
        return poisson_disk_sampling(polygon, radius, boundary_points=boundary_points)
    except Exception:
        return [(float(p[0]), float(p[1])) for p in generate_interior_points(polygon, cloud_size)]


def _sample_region_boundary(
    region_points: List[Tuple[float, float]], cloud_size: float, preserve_boundary: bool = False
) -> Tuple[np.ndarray, List[Tuple[float, float]]]:
    """
    Build a closed contour and obtain boundary coordinates for a region.

    Either preserves raw input vertices or resamples them uniformly at ``cloud_size``.

    Parameters
    ----------
    region_points : list of tuple of float
        Ordered ``(x, y)`` contour vertices describing the region boundary.
    cloud_size : float
        Target spacing between boundary nodes when resampling.
    preserve_boundary : bool, default=False
        Keep exact input vertices instead of resampling uniformly.

    Returns
    -------
    boundary_points : ndarray of float, shape (m, 2)
        Extracted or resampled boundary node coordinates.
    contour : list of tuple of float
        Closed contour vertex sequence.
    """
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
    """
    Populate a valid domain polygon with interior nodes.

    Supports deterministic Cartesian grid placement or Bridson Poisson-disk
    sampling smoothed with five Lloyd relaxation sweeps.

    Parameters
    ----------
    polygon : shapely.geometry.Polygon or MultiPolygon
        Valid 2D domain geometry.
    constraint_boundary : ndarray of float, shape (m_bnd, 2)
        Fixed boundary coordinates used for clearance checks and Lloyd relaxation.
    cloud_size : float
        Target nominal spacing between interior nodes.
    method : {'regular', 'poisson'}, default='regular'
        Interior point sampling strategy.

    Returns
    -------
    interior_points : ndarray of float, shape (m_int, 2)
        Generated interior node coordinates strictly inside ``polygon``.
    """
    # Poisson mode samples blue-noise nodes directly in NumPy/Numba, smooths them
    # with 5 Lloyd steps against fixed boundary constraints, and re-filters containment.
    if method == "poisson":
        bnd_arg = constraint_boundary if len(constraint_boundary) > 0 else None
        try:
            interior_arr = _poisson_disk_sampling_array(
                polygon, cloud_size * 0.8, boundary_points=bnd_arg
            )
        except Exception:
            interior_arr = generate_interior_points(polygon, cloud_size)
        if len(interior_arr) == 0:
            return np.empty((0, 2), dtype=np.float64)
        relaxed = lloyd_relaxation(interior_arr, constraint_boundary, polygon, iterations=5)
        if len(relaxed) == 0:
            return np.empty((0, 2), dtype=np.float64)
        in_poly = shapely.contains_xy(polygon, relaxed[:, 0], relaxed[:, 1])
        return relaxed[in_poly]

    return generate_interior_points(polygon, cloud_size)


def generate_region_cloud_with_uniform_density(
    region_points: List[Tuple[float, float]], cloud_size: float
) -> Tuple[Any, Any, Any]:
    """
    Generate boundary and regular-grid interior points for a single region.

    Parameters
    ----------
    region_points : list of tuple of float
        Ordered ``(x, y)`` contour vertices describing the region boundary.
    cloud_size : float
        Target uniform spacing.

    Returns
    -------
    boundary_points : ndarray of float, shape (m_bnd, 2) or None
        Resampled boundary coordinates.
    interior_points : ndarray of float, shape (m_int, 2) or None
        Interior grid coordinates.
    cloud_size : float or None
        Effective spacing used, or ``None`` on failure.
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
    Generate boundary and relaxed Poisson-disk interior points for a single region.

    Falls back to uniform regular grid generation if Poisson sampling fails.

    Parameters
    ----------
    region_points : list of tuple of float
        Ordered ``(x, y)`` contour vertices describing the region boundary.
    cloud_size : float
        Target nominal spacing.

    Returns
    -------
    boundary_points : ndarray of float, shape (m_bnd, 2) or None
        Resampled boundary coordinates.
    interior_points : ndarray of float, shape (m_int, 2) or None
        Relaxed interior coordinates.
    cloud_size : float or None
        Effective spacing used, or ``None`` on failure.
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
    return_hole_boundaries: bool = False,
) -> Tuple[Any, ...]:
    """
    Generate boundary and interior points for a domain while subtracting interior holes.

    Parameters
    ----------
    main_region_points : list of tuple of float
        Outer contour vertices ``(x, y)``.
    hole_regions_list : list of list of tuple of float
        List of closed contour vertex sequences representing interior islands or holes.
    cloud_size : float, optional
        Target node spacing (auto-calculated from domain dimensions when omitted).
    inside_regions : bool, default=False
        When ``True``, holes are populated separately rather than treated as empty voids.
    preserve_boundary : bool, default=False
        Keep original contour vertices without uniform resampling.
    method : {'regular', 'poisson'}, default='regular'
        Interior point sampling strategy.
    return_hole_boundaries : bool, default=False
        When ``True``, keep hole boundary arrays separate from ``boundary_points``
        and return them as a fourth element.

    Returns
    -------
    boundary_points : ndarray of float, shape (m_bnd, 2) or None
        Outer boundary coordinates (plus holes when ``inside_regions=False`` and
        ``return_hole_boundaries=False``).
    interior_points : ndarray of float, shape (m_int, 2) or None
        Strictly interior node coordinates outside all holes.
    cloud_size : float or None
        Effective spacing used, or ``None`` on failure.
    hole_boundaries : list of ndarray, optional
        Per-hole boundary coordinate arrays (returned only when
        ``return_hole_boundaries=True``).
    """
    try:
        if cloud_size is None:
            cloud_size = calculate_cloud_size(main_region_points)

        # 1. Sample outer contour and each hole contour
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
                if (not inside_regions) and (not return_hole_boundaries):
                    boundary_points = np.vstack((boundary_points, hole_points))
            hole_polygons.append(make_valid_polygon(hole_contour))

        # 2. Subtract hole polygons, populate interior nodes, and verify hole exclusion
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
        if return_hole_boundaries:
            return boundary_points, interior_points, cloud_size, all_hole_boundary_points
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
                return_hole_boundaries=return_hole_boundaries,
            )
        if return_hole_boundaries:
            return None, None, None, []
        return None, None, None


def generate_region_task(
    region_points: List[Tuple[float, float]],
    region_id: int,
    main_cloud_size: float,
    preserve_boundary: bool = False,
    method: str = "regular",
) -> Optional[Tuple[np.ndarray, np.ndarray, int]]:
    """
    Generate boundary and interior nodes for an interior subregion.

    Automatically scales down spacing on narrow subregions and guarantees at least
    one interior representative point.

    Parameters
    ----------
    region_points : list of tuple of float
        Ordered ``(x, y)`` contour vertices for the subregion.
    region_id : int
        Numeric subregion identifier (2, 3, ...).
    main_cloud_size : float
        Nominal spacing inherited from the outer domain.
    preserve_boundary : bool, default=False
        Keep original subregion boundary vertices without resampling.
    method : {'regular', 'poisson'}, default='regular'
        Interior point sampling strategy.

    Returns
    -------
    tuple of (ndarray, ndarray, int) or None
        Tuple ``(boundary_points, interior_points, region_id)``, or ``None`` on failure.
    """
    try:
        # 1. Compute effective spacing, shrinking it on narrow subregions.
        poly = Polygon(region_points)
        minx, miny, maxx, maxy = poly.bounds
        min_dim = min(maxx - minx, maxy - miny)

        actual_cloud_size = main_cloud_size
        if min_dim < main_cloud_size * 2:
            actual_cloud_size = min_dim / 3.0

        # 2. Sample subregion boundary and interior nodes with the chosen strategy.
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

        # 3. Insert a representative interior node if a thin sliver yields none.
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
    Sequentially generate clouds for interior subregions (regions 2..k).

    Runs sequentially rather than forking worker processes so Numba/OpenMP thread
    pools remain fork-safe.

    Parameters
    ----------
    regions : list of list of tuple of float
        Full list of domain contours (index 0 is the outer region; indices 1.. are subregions).
    main_cloud_size : float
        Nominal spacing from the outer domain.
    preserve_boundary : bool, default=False
        Preserve original contour vertices without resampling.
    method : {'regular', 'poisson'}, default='regular'
        Interior point sampling strategy.

    Returns
    -------
    list of tuple of (ndarray, ndarray, int)
        Generated ``(boundary_points, interior_points, region_id)`` entries.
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
