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
    generate_region_cloud_with_holes_poisson    Poisson wrapper with regular fallback.
    generate_region_task                        Generate a single interior subregion cloud.
    generate_region_task_poisson                Poisson wrapper for subregion cloud generation.
    generate_interior_regions_clouds            Generate clouds for subregions 2..k.
    generate_interior_regions_clouds_poisson    Poisson wrapper for subregions 2..k.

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

from scipy.spatial import Voronoi, cKDTree                                                                                              # Voronoi and KD-tree engines.
from scipy.stats.qmc import PoissonDisk                                                                                                 # QMC Poisson-disk sampler.
from shapely.geometry import MultiPolygon, Polygon                                                                                      # Planar polygon geometries.
from typing import Any, List, Optional, Tuple, Union                                                                                    # Type hinting.

from mGFD.cloud_generator.boundary import (                                                                                             # Boundary generation routines.
    check_boundary_interior_consistency,                                                                                                # Boundary-interior ratio guard.
    extract_preserved_boundary,                                                                                                         # Raw contour boundary extractor.
    generate_boundary_points,                                                                                                           # Uniform perimeter interpolator.
)                                                                                                                                       # End boundary imports.
from mGFD.cloud_generator.geometry import (                                                                                             # Geometry and contour helpers.
    _is_point_in_multipoly_with_holes_jit,                                                                                              # JIT multi-contour containment.
    calculate_cloud_size,                                                                                                               # Adaptive cloud spacing helper.
    create_closed_contour,                                                                                                              # Closed contour normalizer.
    create_fast_polygon_checker,                                                                                                        # Fallback containment closure.
    extract_poly_contours,                                                                                                              # CSR contour extractor.
    filter_points_outside_holes,                                                                                                        # Strict hole exclusion filter.
    make_valid_polygon,                                                                                                                 # Topology-checked polygon builder.
)                                                                                                                                       # End geometry imports.

@nb.njit(cache=True, fastmath=True, parallel=True)                                                                                      # Compile Lloyd relaxation step.
def _compute_relaxation_step_jit(int_pts: np.ndarray, point_region: np.ndarray,                                                         # Interior points and regions.
                                 flat_regions: np.ndarray, offsets: np.ndarray,                                                         # CSR Voronoi vertex indices.
                                 vertices: np.ndarray, flat_ext: np.ndarray,                                                            # Voronoi vertices and exteriors.
                                 ext_offsets: np.ndarray, flat_holes: np.ndarray,                                                       # Exterior offsets and holes.
                                 hole_offsets: np.ndarray) -> Tuple[np.ndarray, float]:                                                 # Updated points and max move.
    """
    _compute_relaxation_step_jit
    Numba JIT kernel computing Voronoi cell centroids while enforcing strict containment
    inside exterior boundaries and outside all hole contours.
    """
    n           = len(int_pts)                                                                                                          # Interior node count.
    new_int_pts = np.zeros_like(int_pts)                                                                                                # Updated node positions.
    movements   = np.zeros(n, dtype=np.float64)                                                                                         # Per-node displacement buffer.

    for i in nb.prange(n):                                                                                                              # type: ignore
        reg_idx = point_region[i]                                                                                                       # Voronoi cell index.
        start   = offsets[reg_idx]                                                                                                      # CSR cell start.
        end     = offsets[reg_idx + 1]                                                                                                  # CSR cell end.

        if end - start == 0:                                                                                                            # Empty Voronoi cell.
            new_int_pts[i] = int_pts[i]                                                                                                 # Keep current position.
        else:                                                                                                                           # Non-empty Voronoi cell.
            is_unbounded = False                                                                                                        # Unbounded cell flag.
            sum_x        = 0.0                                                                                                          # Centroid X accumulator.
            sum_y        = 0.0                                                                                                          # Centroid Y accumulator.
            count        = 0                                                                                                            # Finite vertex counter.

            for j in range(start, end):                                                                                                 # Sum finite Voronoi vertices.
                v_idx = flat_regions[j]                                                                                                 # Vertex index.
                if v_idx == -1:                                                                                                         # Unbounded cell sentinel.
                    is_unbounded = True                                                                                                 # Mark cell unbounded.
                    break                                                                                                               # Abort vertex summation.
                sum_x += vertices[v_idx, 0]                                                                                             # Accumulate X.
                sum_y += vertices[v_idx, 1]                                                                                             # Accumulate Y.
                count += 1                                                                                                              # Count valid vertex.

            if is_unbounded or count == 0:                                                                                              # Skip unbounded/degenerate cell.
                new_int_pts[i] = int_pts[i]                                                                                             # Keep current position.
            else:                                                                                                                       # Evaluate finite centroid.
                cx = sum_x / count                                                                                                      # Mean X coordinate.
                cy = sum_y / count                                                                                                      # Mean Y coordinate.
                if _is_point_in_multipoly_with_holes_jit(cx, cy, flat_ext, ext_offsets, flat_holes, hole_offsets):                      # Enforce domain containment.
                    new_int_pts[i, 0] = cx                                                                                              # Accept new X.
                    new_int_pts[i, 1] = cy                                                                                              # Accept new Y.
                    movements[i]      = np.sqrt((cx - int_pts[i, 0])**2 + (cy - int_pts[i, 1])**2)                                      # Record node displacement.
                else:                                                                                                                   # Reject out-of-domain move.
                    new_int_pts[i] = int_pts[i]                                                                                         # Keep current position.

    return new_int_pts, float(np.max(movements))                                                                                        # Return updated points and step.

def lloyd_relaxation(interior_points: np.ndarray, boundary_points: np.ndarray,                                                          # Lloyd Voronoi relaxation.
                     polygon: Union[Polygon, MultiPolygon, Any], iterations: int = 5,                                                   # Domain polygon and iteration cap.
                     tolerance: float = 1e-4) -> np.ndarray:                                                                            # Early-stop displacement cutoff.
    """
    lloyd_relaxation
    Apply Voronoi-based Lloyd relaxation to smooth interior points while keeping boundary
    nodes fixed and enforcing domain/hole containment.
    """
    if len(interior_points) == 0:                                                                                                       # Fast exit on empty interior.
        return interior_points                                                                                                          # Nothing to relax.

    minx, miny, maxx, maxy = polygon.bounds                                                                                             # Domain bounding box.
    dx, dy                 = maxx - minx, maxy - miny                                                                                   # Bounding box extents.
    dummy_points           = np.array([                                                                                                 # Four distant bounding vertices.
        [minx - dx, miny - dy], [maxx + dx, miny - dy],                                                                                 # Bottom corners.
        [maxx + dx, maxy + dy], [minx - dx, maxy + dy],                                                                                 # Top corners.
    ])                                                                                                                                  # End dummy corners.

    int_pts                                         = np.array(interior_points, dtype=np.float64)                                       # Mutable interior coordinates.
    bnd_arr                                         = np.array(boundary_points, dtype=np.float64)                                       # Boundary coordinates array.
    bnd_pts                                         = bnd_arr if len(bnd_arr) > 0 else np.empty((0, 2))                                 # Valid 2D boundary array.
    flat_ext, ext_offsets, flat_holes, hole_offsets = extract_poly_contours(polygon)                                                    # Flatten contours for JIT step.

    for _ in range(iterations):                                                                                                         # Run Lloyd iterations.
        pts = np.vstack([int_pts, bnd_pts, dummy_points]) if len(bnd_pts) > 0 else np.vstack([int_pts, dummy_points])                   # Combine Voronoi sites.
        try:                                                                                                                            # Guard Voronoi tessellation.
            vor = Voronoi(pts)                                                                                                          # Build Voronoi diagram.
        except Exception:                                                                                                               # Stop cleanly on Qhull error.
            break                                                                                                                       # Exit relaxation loop.

        region_lens = np.array([len(r) for r in vor.regions], dtype=np.int32)                                                           # Vertex counts per Voronoi cell.
        offsets     = np.zeros(len(vor.regions) + 1, dtype=np.int32)                                                                    # Allocate CSR offsets.
        offsets[1:] = np.cumsum(region_lens)                                                                                            # Cumulative cell offsets.

        if len(vor.regions) > 0:                                                                                                        # Flatten cell vertex lists.
            flat_regions = np.concatenate([np.array(r, dtype=np.int32) for r in vor.regions])                                           # Contiguous vertex index array.
        else:                                                                                                                           # Empty Voronoi regions guard.
            flat_regions = np.empty(0, dtype=np.int32)                                                                                  # Empty index buffer.

        point_region          = np.array(vor.point_region[:len(int_pts)], dtype=np.int32)                                               # Cell index per interior node.
        int_pts, max_movement = _compute_relaxation_step_jit(                                                                           # Execute JIT centroid update.
            int_pts, point_region, flat_regions, offsets, vor.vertices,                                                                 # Voronoi CSR inputs.
            flat_ext, ext_offsets, flat_holes, hole_offsets,                                                                            # Domain and hole contours.
        )                                                                                                                               # End JIT call.
        if max_movement < tolerance:                                                                                                    # Check convergence tolerance.
            break                                                                                                                       # Stop early once settled.

    return int_pts                                                                                                                      # Return smoothed interior nodes.

@nb.njit(cache=True, fastmath=True, parallel=True)                                                                                      # Compile grid fallback kernel.
def _generate_interior_fallback_jit(x_range: np.ndarray, y_range: np.ndarray,                                                           # Grid axis coordinates.
                                    flat_ext: np.ndarray, ext_offsets: np.ndarray,                                                      # Flattened exterior contours.
                                    flat_holes: np.ndarray, hole_offsets: np.ndarray) -> np.ndarray:                                    # Flattened hole contours.
    """
    _generate_interior_fallback_jit
    Numba JIT ray-casting grid generator respecting exterior and hole boundaries.
    """
    nx       = len(x_range)                                                                                                             # X grid length.
    ny       = len(y_range)                                                                                                             # Y grid length.
    capacity = nx * ny                                                                                                                  # Total candidate grid points.
    out      = np.zeros((capacity, 2), dtype=np.float64)                                                                                # Candidate buffer.
    valid    = np.zeros(capacity, dtype=np.bool_)                                                                                       # Inclusion mask.

    for i in nb.prange(nx):                                                                                                             # type: ignore
        x = x_range[i]                                                                                                                  # Grid X coordinate.
        for j in range(ny):                                                                                                             # Traverse Y column.
            y   = y_range[j]                                                                                                            # Grid Y coordinate.
            idx = i * ny + j                                                                                                            # Linear slot index.
            if _is_point_in_multipoly_with_holes_jit(x, y, flat_ext, ext_offsets, flat_holes, hole_offsets):                            # Check strict inclusion.
                out[idx, 0] = x                                                                                                         # Store X.
                out[idx, 1] = y                                                                                                         # Store Y.
                valid[idx]  = True                                                                                                      # Mark valid.

    count = 0                                                                                                                           # Count valid points.
    for idx in range(capacity):                                                                                                         # Sequential reduction.
        if valid[idx]:                                                                                                                  # Valid slot check.
            count += 1                                                                                                                  # Increment total.

    final_out = np.zeros((count, 2), dtype=np.float64)                                                                                  # Compact output array.
    idx_out   = 0                                                                                                                       # Output write cursor.
    for idx in range(capacity):                                                                                                         # Pack valid coordinates.
        if valid[idx]:                                                                                                                  # Valid slot check.
            final_out[idx_out, 0] = out[idx, 0]                                                                                         # Copy X.
            final_out[idx_out, 1] = out[idx, 1]                                                                                         # Copy Y.
            idx_out              += 1                                                                                                   # Advance write cursor.

    return final_out                                                                                                                    # Return interior points.

def generate_interior_points(polygon: Any, cloud_size: float) -> np.ndarray:                                                            # Generate regular grid interior.
    """
    generate_interior_points
    Generate strictly interior points on a regular Cartesian grid using vectorized
    Shapely containment with a Numba JIT ray-casting fallback.
    """
    x_min, y_min, x_max, y_max = polygon.bounds                                                                                         # Extract bounding box limits.
    try:                                                                                                                                # Vectorized GEOS fast path.
        x_range = np.arange(x_min, x_max + cloud_size, cloud_size)                                                                      # X grid ticks.
        y_range = np.arange(y_min, y_max + cloud_size, cloud_size)                                                                      # Y grid ticks.
        if len(x_range) == 0 or len(y_range) == 0:                                                                                      # Empty grid guard.
            return np.empty((0, 2))                                                                                                     # Return empty array.

        xx, yy  = np.meshgrid(x_range, y_range)                                                                                         # Cartesian product grid.
        grid_x  = xx.ravel()                                                                                                            # Flattened X candidates.
        grid_y  = yy.ravel()                                                                                                            # Flattened Y candidates.
        in_poly = shapely.contains_xy(polygon, grid_x, grid_y)                                                                          # Vectorized containment test.
        points  = np.column_stack((grid_x[in_poly], grid_y[in_poly]))                                                                   # Keep strictly interior nodes.
        return points if len(points) > 0 else np.empty((0, 2))                                                                          # Return 2D coordinate array.

    except Exception:                                                                                                                   # Fallback to JIT ray-casting.
        x_range = np.arange(x_min, x_max + cloud_size, cloud_size, dtype=np.float64)                                                    # Float64 X ticks.
        y_range = np.arange(y_min, y_max + cloud_size, cloud_size, dtype=np.float64)                                                    # Float64 Y ticks.
        flat_ext, ext_offsets, flat_holes, hole_offsets = extract_poly_contours(polygon)                                                # Decompose geometry contours.
        points  = _generate_interior_fallback_jit(x_range, y_range, flat_ext, ext_offsets, flat_holes, hole_offsets)                    # Run parallel JIT filter.
        return points if len(points) > 0 else np.empty((0, 2))                                                                          # Return interior points.

def poisson_disk_sampling(polygon: Union[Polygon, MultiPolygon, Any], radius: float,                                                    # SciPy QMC Poisson-disk sampler.
                          k: int = 30,                                                                                                  # Retained for API compatibility.
                          boundary_points: Optional[List[Tuple[float, float]]] = None) -> List[Tuple[float, float]]:                    # Optional boundary exclusion set.
    """
    poisson_disk_sampling
    Generate blue-noise interior points using SciPy's PoissonDisk engine, enforcing exact
    polygon containment and minimum clearance from boundary points.
    """
    minx, miny, maxx, maxy = polygon.bounds                                                                                             # Domain bounding box.
    width  = maxx - minx                                                                                                                # Bounding width.
    height = maxy - miny                                                                                                                # Bounding height.
    if width <= 0 or height <= 0:                                                                                                       # Reject degenerate 1D/0D box.
        return []                                                                                                                       # Return empty list.

    scale_factor  = max(width, height)                                                                                                  # Normalization scale.
    scaled_radius = radius / scale_factor                                                                                               # Unit-square Poisson radius.

    try:                                                                                                                                # Run SciPy QMC sampler.
        samples = PoissonDisk(d=2, radius=scaled_radius).fill_space()                                                                   # Sample [0, 1]^2 blue noise.
    except Exception:                                                                                                                   # Handle oversized radius error.
        return []                                                                                                                       # Return empty list.

    samples[:, 0] = samples[:, 0] * scale_factor + minx                                                                                 # Rescale X to world coordinates.
    samples[:, 1] = samples[:, 1] * scale_factor + miny                                                                                 # Rescale Y to world coordinates.

    try:                                                                                                                                # Vectorized GEOS inclusion test.
        in_polygon      = shapely.contains_xy(polygon, samples[:, 0], samples[:, 1])                                                    # Exact polygon containment.
        interior_points = [(float(p[0]), float(p[1])) for p in samples[in_polygon]]                                                     # Convert accepted samples.
    except Exception:                                                                                                                   # Fallback containment checker.
        fast_contains   = create_fast_polygon_checker(polygon)                                                                          # Build fallback predicate.
        interior_points = [(float(x), float(y)) for x, y in samples if fast_contains(x, y)]                                             # Filter samples inside domain.

    if not interior_points:                                                                                                             # No surviving samples.
        return []                                                                                                                       # Return empty list.

    if boundary_points and len(boundary_points) > 0:                                                                                    # Enforce boundary clearance.
        tree         = cKDTree(np.asarray(boundary_points, dtype=np.float64))                                                           # KD-tree of boundary nodes.
        interior_arr = np.asarray(interior_points, dtype=np.float64)                                                                    # Candidate interior array.
        distances, _ = tree.query(interior_arr, k=1)                                                                                    # Distance to nearest boundary.
        valid        = distances >= (radius * 0.8)                                                                                      # Clearance threshold mask.
        return [(float(p[0]), float(p[1])) for p in interior_arr[valid]]                                                                # Return cleared interior points.

    return interior_points                                                                                                              # Return interior points directly.

def generate_interior_points_poisson(polygon: Any, cloud_size: float,                                                                   # Poisson interior with fallback.
                                     boundary_points: Optional[List[Tuple[float, float]]] = None) -> List[Tuple[float, float]]:         # Optional boundary points.
    """
    generate_interior_points_poisson
    Generate Poisson-disk interior points, falling back to regular grid points on failure.
    """
    radius = cloud_size * 0.8                                                                                                           # Poisson minimum spacing radius.
    try:                                                                                                                                # Try Poisson disk sampling.
        return poisson_disk_sampling(polygon, radius, boundary_points=boundary_points)                                                  # Execute QMC sampler.
    except Exception:                                                                                                                   # Fallback to regular grid.
        return [(float(p[0]), float(p[1])) for p in generate_interior_points(polygon, cloud_size)]                                      # Grid fallback tuples.

def _sample_region_boundary(region_points: List[Tuple[float, float]], cloud_size: float,                                                # Shared boundary extraction helper.
                            preserve_boundary: bool = False) -> Tuple[np.ndarray, List[Tuple[float, float]]]:                           # Return (boundary_pts, contour).
    """Build closed contour and either preserve raw boundary vertices or resample uniformly."""
    contour = create_closed_contour(region_points)                                                                                      # Ensure closed contour loop.
    if preserve_boundary:                                                                                                               # Raw boundary preservation mode.
        boundary_points = extract_preserved_boundary(region_points)                                                                     # Keep exact input coordinates.
        check_boundary_interior_consistency(boundary_points, cloud_size)                                                                # Check spacing ratio warning.
    else:                                                                                                                               # Adaptive perimeter resampling.
        boundary_points = generate_boundary_points(contour, cloud_size)                                                                 # Interpolate uniform perimeter.
    return boundary_points, contour                                                                                                     # Return boundary array & contour.

def _populate_region_interior(polygon: Any, constraint_boundary: np.ndarray,                                                            # Shared interior population helper.
                              cloud_size: float, method: str = "regular") -> np.ndarray:                                                # Dispatch regular vs Poisson fill.
    """Fill a valid domain polygon using either regular grid or relaxed Poisson-disk sampling."""
    if method == "poisson":                                                                                                             # Natural Poisson-disk branch.
        boundary_tuples = (                                                                                                             # Convert constraints to tuples.
            [(float(bp[0]), float(bp[1])) for bp in constraint_boundary] if len(constraint_boundary) > 0 else None                      # Tuple list or None.
        )                                                                                                                               # End tuple conversion.
        interior_list = generate_interior_points_poisson(polygon, cloud_size, boundary_points=boundary_tuples)                          # Sample Poisson interior nodes.
        if len(interior_list) == 0:                                                                                                     # Empty Poisson interior guard.
            return np.empty((0, 2), dtype=np.float64)                                                                                   # Return empty 2D array.
        relaxed = lloyd_relaxation(np.asarray(interior_list, dtype=np.float64), constraint_boundary, polygon, iterations=5)             # Smooth with Lloyd iterations.
        if len(relaxed) == 0:                                                                                                           # Guard empty post-relaxation.
            return np.empty((0, 2), dtype=np.float64)                                                                                   # Return empty 2D array.
        in_poly = shapely.contains_xy(polygon, relaxed[:, 0], relaxed[:, 1])                                                            # Re-verify strict containment.
        return relaxed[in_poly]                                                                                                         # Return verified interior nodes.

    return generate_interior_points(polygon, cloud_size)                                                                                # Regular grid branch.

def generate_region_cloud_with_uniform_density(region_points: List[Tuple[float, float]], cloud_size: float) -> Tuple[Any, Any, Any]:    # Regular single-region generator.
    """
    generate_region_cloud_with_uniform_density
    Generate boundary and regular-grid interior points for a single region at fixed spacing.
    """
    try:                                                                                                                                # Guard geometry construction.
        boundary_points, contour = _sample_region_boundary(region_points, cloud_size, preserve_boundary=False)                          # Discretize region perimeter.
        polygon                  = make_valid_polygon(contour)                                                                          # Build topology-valid polygon.
        interior_points          = _populate_region_interior(polygon, boundary_points, cloud_size, method="regular")                    # Fill regular interior nodes.
        return boundary_points, interior_points, cloud_size                                                                             # Return single-region cloud.
    except Exception:                                                                                                                   # Return failure sentinel tuple.
        return None, None, None                                                                                                         # Signal generation failure.

def generate_region_cloud_poisson(region_points: List[Tuple[float, float]], cloud_size: float) -> Tuple[Any, Any, Any]:                 # Poisson single-region generator.
    """
    generate_region_cloud_poisson
    Generate boundary and relaxed Poisson-disk interior points for a single region, falling
    back to uniform grid generation on failure.
    """
    try:                                                                                                                                # Guard Poisson generation.
        boundary_points, contour = _sample_region_boundary(region_points, cloud_size, preserve_boundary=False)                          # Discretize region perimeter.
        polygon                  = make_valid_polygon(contour)                                                                          # Build topology-valid polygon.
        interior_points          = _populate_region_interior(polygon, boundary_points, cloud_size, method="poisson")                    # Fill relaxed Poisson interior.
        return boundary_points, interior_points, cloud_size                                                                             # Return single-region cloud.
    except Exception:                                                                                                                   # Fall back to regular grid.
        return generate_region_cloud_with_uniform_density(region_points, cloud_size)                                                    # Delegate to grid generator.

def generate_region_cloud_with_holes(main_region_points: List[Tuple[float, float]],                                                     # Main region cloud with holes.
                                     hole_regions_list: List[List[Tuple[float, float]]],                                                # Interior hole contours.
                                     cloud_size: Optional[float] = None,                                                                # Target node spacing.
                                     inside_regions: bool = False,                                                                      # Whether holes are separate regions.
                                     preserve_boundary: bool = False,                                                                   # Preserve raw contour vertices.
                                     method: str = "regular") -> Tuple[Any, Any, Any]:                                                  # 'regular' or 'poisson'.
    """
    generate_region_cloud_with_holes
    Generate boundary and interior points for the main domain while subtracting interior
    hole polygons and preserving strict hole exclusion.
    """
    try:                                                                                                                                # Guard multi-hole generation.
        if cloud_size is None:                                                                                                          # Auto-compute target spacing.
            cloud_size = calculate_cloud_size(main_region_points)                                                                       # Adaptive spacing heuristic.

        boundary_points, main_contour = _sample_region_boundary(main_region_points, cloud_size, preserve_boundary=preserve_boundary)    # Build outer boundary points.
        main_polygon                  = make_valid_polygon(main_contour)                                                                # Build valid exterior polygon.

        hole_polygons: List[Any]              = []                                                                                      # Hole polygon geometries.
        all_hole_boundary_points: List[Any]   = []                                                                                      # Hole perimeter arrays for Poisson.

        for hole_region in hole_regions_list:                                                                                           # Process each interior hole.
            hole_contour = create_closed_contour(hole_region)                                                                           # Close hole contour loop.
            hole_points  = (                                                                                                            # Discretize or preserve hole edge.
                extract_preserved_boundary(hole_region) if preserve_boundary else generate_boundary_points(hole_contour, cloud_size)    # Hole boundary nodes.
            )                                                                                                                           # End hole boundary sampling.
            if len(hole_points) > 0:                                                                                                    # Collect non-empty hole edges.
                all_hole_boundary_points.append(hole_points)                                                                            # Store for relaxation constraints.
                if not inside_regions:                                                                                                  # Attach hole walls to main region.
                    boundary_points = np.vstack((boundary_points, hole_points))                                                         # Append hole perimeter nodes.
            hole_polygons.append(make_valid_polygon(hole_contour))                                                                      # Store validated hole geometry.

        polygon_with_holes = main_polygon                                                                                               # Initialize perforated domain.
        for hole in hole_polygons:                                                                                                      # Subtract each hole polygon.
            polygon_with_holes = polygon_with_holes.difference(hole)                                                                    # Cut hole out of main domain.

        if all_hole_boundary_points:                                                                                                    # Include all hole walls as guards.
            constraint_boundary = np.vstack([boundary_points] + all_hole_boundary_points)                                               # Combined outer + hole walls.
        else:                                                                                                                           # Domain without holes.
            constraint_boundary = boundary_points                                                                                       # Exterior wall only.

        interior_points = _populate_region_interior(polygon_with_holes, constraint_boundary, cloud_size, method=method)                 # Fill perforated interior.
        interior_points = filter_points_outside_holes(interior_points, hole_polygons)                                                   # Strict secondary hole check.
        return boundary_points, interior_points, cloud_size                                                                             # Return main-region cloud.

    except Exception:                                                                                                                   # Fallback handling on failure.
        if method == "poisson":                                                                                                         # Fall back from Poisson to grid.
            return generate_region_cloud_with_holes(                                                                                    # Retry with regular grid.
                main_region_points, hole_regions_list, cloud_size, inside_regions,                                                      # Forward domain parameters.
                preserve_boundary=preserve_boundary, method="regular",                                                                  # Switch to regular method.
            )                                                                                                                           # Return fallback cloud.
        return None, None, None                                                                                                         # Signal generation failure.

def generate_region_cloud_with_holes_poisson(main_region_points: List[Tuple[float, float]],                                             # Poisson main-region wrapper.
                                             hole_regions_list: List[List[Tuple[float, float]]],                                        # Hole contours.
                                             cloud_size: Optional[float] = None,                                                        # Target spacing.
                                             inside_regions: bool = False,                                                              # Interior regions flag.
                                             preserve_boundary: bool = False) -> Tuple[Any, Any, Any]:                                  # Return (boundary, interior, h).
    """Generate a main-region cloud with holes using Poisson-disk sampling and Lloyd relaxation."""
    return generate_region_cloud_with_holes(                                                                                            # Delegate to unified builder.
        main_region_points, hole_regions_list, cloud_size=cloud_size,                                                                   # Forward geometry & spacing.
        inside_regions=inside_regions, preserve_boundary=preserve_boundary, method="poisson",                                           # Select Poisson method.
    )                                                                                                                                   # Return generated cloud.

def generate_region_task(region_points: List[Tuple[float, float]], region_id: int,                                                      # Single subregion generator.
                         main_cloud_size: float, preserve_boundary: bool = False,                                                       # Spacing and boundary options.
                         method: str = "regular") -> Optional[Tuple[np.ndarray, np.ndarray, int]]:                                      # Return (boundary, interior, id).
    """
    generate_region_task
    Generate boundary and interior nodes for an interior subregion, automatically scaling
    down spacing on very narrow subregions and guaranteeing at least one interior node.
    """
    try:                                                                                                                                # Guard subregion generation.
        poly                   = Polygon(region_points)                                                                                 # Probe bounding box dimensions.
        minx, miny, maxx, maxy = poly.bounds                                                                                            # Bounding extents.
        min_dim                = min(maxx - minx, maxy - miny)                                                                          # Shortest bounding span.

        actual_cloud_size = main_cloud_size                                                                                             # Default to main cloud spacing.
        if min_dim < main_cloud_size * 2:                                                                                               # Narrow subregion refinement.
            actual_cloud_size = min_dim / 3.0                                                                                           # Scale spacing to fit interior.

        if preserve_boundary:                                                                                                           # Raw boundary preservation path.
            boundary_points, contour = _sample_region_boundary(region_points, actual_cloud_size, preserve_boundary=True)                # Extract preserved perimeter.
            polygon                  = make_valid_polygon(contour)                                                                      # Build valid subregion polygon.
            interior_points          = _populate_region_interior(polygon, boundary_points, actual_cloud_size, method=method)            # Fill subregion interior.
        elif method == "poisson":                                                                                                       # Standard Poisson path.
            boundary_points, interior_points, _ = generate_region_cloud_poisson(region_points, actual_cloud_size)                       # Generate Poisson subregion.
        else:                                                                                                                           # Standard regular grid path.
            boundary_points, interior_points, _ = generate_region_cloud_with_uniform_density(region_points, actual_cloud_size)          # Generate regular subregion.

        if interior_points is not None and len(interior_points) == 0:                                                                   # Guarantee non-empty interior.
            rep             = poly.representative_point()                                                                               # Guaranteed interior point.
            interior_points = np.array([[rep.x, rep.y]], dtype=np.float64)                                                              # Single representative node.

        if boundary_points is not None and interior_points is not None:                                                                 # Validate generated arrays.
            return (np.asarray(boundary_points), np.asarray(interior_points), region_id)                                                # Return subregion payload.
        return None                                                                                                                     # Indicate subregion failure.

    except Exception:                                                                                                                   # Guard unexpected geometry error.
        return None                                                                                                                     # Indicate subregion failure.

def generate_region_task_poisson(region_points: List[Tuple[float, float]], region_id: int,                                              # Poisson subregion wrapper.
                                 main_cloud_size: float,                                                                                # Base spacing.
                                 preserve_boundary: bool = False) -> Optional[Tuple[np.ndarray, np.ndarray, int]]:                      # Return (boundary, interior, id).
    """Generate a single interior subregion cloud using Poisson-disk sampling."""
    return generate_region_task(                                                                                                        # Delegate to unified task.
        region_points, region_id, main_cloud_size, preserve_boundary=preserve_boundary, method="poisson",                               # Select Poisson method.
    )                                                                                                                                   # Return subregion payload.

def generate_interior_regions_clouds(regions: List[List[Tuple[float, float]]], main_cloud_size: float,                                  # Multi-subregion generator.
                                     preserve_boundary: bool = False,                                                                   # Boundary preservation flag.
                                     method: str = "regular") -> List[Tuple[np.ndarray, np.ndarray, int]]:                              # Return subregion clouds list.
    """
    generate_interior_regions_clouds
    Sequentially generate clouds for interior subregions (regions 2..k) to remain fork-safe
    with Numba/OpenMP thread pools.
    """
    interior_clouds: List[Tuple[np.ndarray, np.ndarray, int]] = []                                                                      # Accumulated subregion clouds.
    for i in range(1, len(regions)):                                                                                                    # Iterate over regions 2..k.
        result = generate_region_task(                                                                                                  # Generate current subregion.
            regions[i], i + 1, main_cloud_size, preserve_boundary=preserve_boundary, method=method,                                     # Forward spacing & method.
        )                                                                                                                               # End task call.
        if result is not None:                                                                                                          # Keep valid subregion clouds.
            interior_clouds.append(result)                                                                                              # Append to results list.
    return interior_clouds                                                                                                              # Return subregion clouds.

def generate_interior_regions_clouds_poisson(regions: List[List[Tuple[float, float]]],                                                  # Poisson multi-subregion wrapper.
                                             main_cloud_size: float,                                                                    # Base spacing.
                                             preserve_boundary: bool = False) -> List[Tuple[np.ndarray, np.ndarray, int]]:              # Return subregion clouds list.
    """Generate clouds for interior subregions (regions 2..k) using Poisson-disk sampling."""
    return generate_interior_regions_clouds(                                                                                            # Delegate to unified loop.
        regions, main_cloud_size, preserve_boundary=preserve_boundary, method="poisson",                                                # Select Poisson method.
    )                                                                                                                                   # Return subregion clouds.
