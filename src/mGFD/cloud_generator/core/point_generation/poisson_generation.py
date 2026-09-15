"""
CloudGenerator.core.point_generation.poisson_generation — Poisson-Based Point Generation

Overview:
    This module implements the regular (Poisson Disk Sampling) point generation algorithms.
    It relies on SciPy's QMC engine for fast generation and Lloyd's relaxation for uniformity.

Public API:
    generate_poisson_disk_points Generate Poisson disk interior nodes.

Credits:
    All the codes presented below were developed by:
        Dr. Gerardo Tinoco-Guerrero
        Dr. Francisco Javier Domínguez-Mota
        Dr. José Alberto Guzmán-Torres
        Universidad Michoacana de San Nicolás de Hidalgo
        gerardo.tinoco@umich.mx
    
    With the funding of:
        Secretary of Science, Humanities, Technology and Innovation, SECIHTI (Secretaria de Ciencia, Humanidades, Tecnología e Innovación). México.
        Coordination of Scientific Research, CIC-UMSNH (Coordinación de la Investigación Científica de la Universidad Michoacana de San Nicolás de Hidalgo, CIC-UMSNH). México.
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
    August, 2026.
"""

## Library importation.
import os                                                                                                                               # Operating system interfaces.
import numpy as np                                                                                                                      # Core numerical operations.
import shapely                                                                                                                          # Vectorized geometric checks.

from scipy.spatial import cKDTree                                                                                                       # Import KDTree for distance checks.
from shapely.geometry import Polygon, MultiPolygon                                                                                      # Geometric objects and operations.
from scipy.stats.qmc import PoissonDisk                                                                                                 # Import SciPy Poisson Disk generator.
from concurrent.futures import ProcessPoolExecutor                                                                                      # Parallel execution.
from typing import List, Tuple, Optional, Any, Union, cast                                                                              # Type hinting.

from mGFD.cloud_generator.core.point_generation.relaxation import lloyd_relaxation                                                      # Node relaxation.
from mGFD.cloud_generator.utils.utils import calculate_cloud_size, create_closed_contour                                                # Utility functions.
from mGFD.cloud_generator.core.point_generation.boundary import generate_boundary_points                                                # Boundary generation.
from mGFD.cloud_generator.core.point_generation.geometry import create_fast_polygon_checker                                             # Geometric operations.
from mGFD.cloud_generator.core.point_generation.regular_generation import (                                                             # Fallback regular generation methods.
    generate_interior_points,                                                                                                           # Execute statement.
    generate_region_cloud_with_uniform_density,                                                                                         # Execute statement.
    generate_region_cloud_with_holes                                                                                                    # Execute statement.
)                                                                                                                                       # Execute statement.

def poisson_disk_sampling(polygon: Union[Polygon, MultiPolygon, Any], radius: float,                                                    # Poisson-disk sampling method.
                          k: int = 30,                                                                                                  # Sample candidates parameter.
                          boundary_points: Optional[List[Tuple[float, float]]] = None) -> List[Tuple[float, float]]:                    # Sample Poisson points.
    """
    poisson_disk_sampling
    Generate points using Poisson Disk Sampling algorithm via SciPy QMC engine for extreme speed with exact geometric verification.
    
    Input:
        polygon             Polygon/MultiPoly   Target polygon to fill with points.
        radius              float               Minimum distance between any two generated points.
        k                   int                 Ignored in SciPy version, kept for API compatibility. Default is 30.
        boundary_points     List                Pre-existing boundary points to check distances against.
    
    Output:
        final_points        List                List of (x, y) coordinate tuples representing generated points.
    """
    minx, miny, maxx, maxy = polygon.bounds                                                                                             # Get bounding box limits.
    
    # 1. Scale dimensions and radius to [0, 1] space
    # We must scale our dimensions and the radius down to [0, 1].
    width  = maxx - minx                                                                                                                # Calculate domain width.
    height = maxy - miny                                                                                                                # Calculate domain height.
    
    # If the polygon is just a point or a line, we can't fill it
    if width <= 0 or height <= 0:                                                                                                       # Ensure domain is 2D.
        return []                                                                                                                       # Return empty list if not.
        
    scale_factor  = max(width, height)                                                                                                  # Determine scale factor for normalization.
    scaled_radius = radius / scale_factor                                                                                               # Normalize the sampling radius.
    
    try:                                                                                                                                # Try sampling generation.
        # 2. Initialize SciPy engine
        engine  = PoissonDisk(d=2, radius=scaled_radius)                                                                                # Create Poisson generator engine.
        # Generate samples in [0, 1]^2
        samples = engine.fill_space()                                                                                                   # Generate the normalized points.
    except Exception as e:                                                                                                              # Fallback if sampling fails.
        # Very rough fallback if radius is too large for the bounding box
        return []                                                                                                                       # Return empty list.

    # 3. Scale back to world coordinates
    samples[:, 0] = samples[:, 0] * scale_factor + minx                                                                                 # Scale and shift x coordinates.
    samples[:, 1] = samples[:, 1] * scale_factor + miny                                                                                 # Scale and shift y coordinates.
    
    # 4. Filter points inside polygon using vectorized GEOS containment for exact mathematical precision
    try:                                                                                                                                # Attempt exact containment check.
        in_polygon      = shapely.contains_xy(polygon, samples[:, 0], samples[:, 1])                                                    # Exact point-in-polygon test.
        interior_points = samples[in_polygon].tolist()                                                                                  # Extract samples inside polygon.
        interior_points = [(p[0], p[1]) for p in interior_points]                                                                       # Convert to list of coordinate tuples.
        
    except Exception as e:                                                                                                              # If GEOS check fails.
        # 5. Fallback if GEOS check fails
        fast_contains   = create_fast_polygon_checker(polygon)                                                                          # Create fast path checker.
        interior_points = [                                                                                                             # List comprehension for fallback filtering.
            (x, y) for x, y in samples                                                                                                  # Iterate over samples.
            if fast_contains(x, y)                                                                                                      # Check inclusion.
        ]                                                                                                                               # Execute statement.
    
    if not interior_points:                                                                                                             # Check if any points survived filtering.
        return []                                                                                                                       # Return empty list if not.
        
    if boundary_points and len(boundary_points) > 0:                                                                                    # If boundary points exist for distance checking.
        # 6. Filter points that are too close to the boundary points using cKDTree
        boundary_array = np.array(boundary_points)                                                                                      # Convert boundary to NumPy array.
        interior_array = np.array(interior_points)                                                                                      # Convert interior to NumPy array.
        
        # Build KDTree for boundary points
        tree = cKDTree(boundary_array)                                                                                                  # Initialize the KDTree.
        
        # Query distances. k=1 gets the closest boundary point to each interior point
        distances, _ = tree.query(interior_array, k=1)                                                                                  # Get distances to nearest boundary point.
        
        # Keep only interior points that are at least `radius` away from any boundary
        valid_indices = distances >= (radius * 0.8)                                                                                     # Filter condition.
        
        final_points = interior_array[valid_indices].tolist()                                                                           # Filter array using mask.
        return [(p[0], p[1]) for p in final_points]                                                                                     # Convert and return valid points.
        
    return interior_points                                                                                                              # Return points directly if no boundary checks needed.

def generate_interior_points_poisson(polygon: Polygon, cloud_size: float,                                                               # Generate Poisson interior nodes.
                                     boundary_points: Optional[List[Tuple[float, float]]] = None) -> List[Tuple[float, float]]:         # Interior points generator.
    """
    generate_interior_points_poisson
    Generate interior points using Poisson Disk Sampling for more natural distribution.
    
    Input:
        polygon             Polygon     Shapely polygon representing the region.
        cloud_size          float       Target spacing between points (used as radius).
        boundary_points     List        Optional boundary points to filter distance against.
    
    Output:
        interior_points     List        List of (x, y) tuples representing interior points.
    """
    # Use cloud_size as the minimum distance between points
    radius = cloud_size * 0.8                                                                                                           # Set the sampling radius.
    
    try:                                                                                                                                # Start generation.
        interior_points = poisson_disk_sampling(polygon, radius, boundary_points=boundary_points)                                       # Perform Poisson sampling with boundary distance check.
        
        return interior_points                                                                                                          # Return the interior points.
    except Exception as e:                                                                                                              # On failure.
        # Fallback to original method
        
        return list(map(tuple, generate_interior_points(polygon, cloud_size)))                                                          # Return grid-based points.

def generate_region_cloud_poisson(region_points: List[Tuple[float, float]], cloud_size: float) -> Tuple[Any, Any, Any]:                 # Generate Poisson cloud for region.
    """
    generate_region_cloud_poisson
    Generate a complete cloud for a single region using Poisson Disk Sampling for more natural distribution.
    
    Input:
        region_points       List                List of region points.
        cloud_size          float               Cloud size.
        
    Output:
        boundary_points     m x 2 ndarray       Boundary points.
        interior_points     m x 2 ndarray       Interior points.
        cloud_size          float               Cloud size.
    """
    try:                                                                                                                                # Start generation.
        # 1. Create closed contour
        contour = create_closed_contour(region_points)                                                                                  # Obtain closed path.
        
        # 2. Generate boundary points
        boundary_points = generate_boundary_points(contour, cloud_size)                                                                 # Generate perimeter nodes.
        
        # 3. Create polygon for interior point generation
        polygon = Polygon(contour)                                                                                                      # Instantiate Shapely polygon.
        if not polygon.is_valid:                                                                                                        # Ensure topology is valid.
            polygon = polygon.buffer(0)                                                                                                 # Fix self-intersections.
        
        # 4. Generate interior points
        boundary_tuples = [(bp[0], bp[1]) for bp in boundary_points] if len(boundary_points) > 0 else None                              # Convert boundary array to list of tuples.
        interior_points = generate_interior_points_poisson(polygon, cloud_size, boundary_points=boundary_tuples)                        # Populate interior with Poisson disk.
        
        # 5. Apply Lloyd's relaxation
        if len(interior_points) > 0:                                                                                                    # Check if any interior points exist.
            interior_points = lloyd_relaxation(np.array(interior_points), np.array(boundary_points), polygon, iterations=5).tolist()    # Apply smoothing.
            if len(interior_points) > 0:                                                                                                # Ensure strict polygon containment.
                int_arr         = np.array(interior_points)                                                                             # Convert to array.
                in_poly         = shapely.contains_xy(polygon, int_arr[:, 0], int_arr[:, 1])                                            # Vectorized containment test.
                interior_points = [(p[0], p[1]) for p in int_arr[in_poly]]                                                              # Keep strictly interior points.

        return boundary_points, interior_points, cloud_size                                                                             # Return the generated data.
        
    except Exception as e:                                                                                                              # On failure.
        
        # Fallback to uniform density method
        return generate_region_cloud_with_uniform_density(region_points, cloud_size)                                                    # Use simpler grid-based generator.

def generate_region_cloud_with_holes_poisson(main_region_points: List[Tuple[float, float]],                                             # Generate region cloud with holes.
                                             hole_regions_list: List[List[Tuple[float, float]]],                                        # Subregion hole boundaries.
                                             cloud_size: Optional[float] = None,                                                        # Target node spacing.
                                             inside_regions: bool = False) -> Tuple[Any, Any, Any]:                                     # Poisson cloud with holes generator.
    """
    generate_region_cloud_with_holes_poisson
    Generate a cloud for the main region (region 1) considering interior regions as holes,
    using Poisson Disk Sampling for more natural distribution.
    
    Input:
        main_region_points  List                Points for main region.
        hole_regions_list   List                List of hole regions.
        cloud_size          float               Cloud size.
        inside_regions      bool                Flag to process interior regions as holes.
        
    Output:
        boundary_points     m x 2 ndarray       Boundary points.
        interior_points     m x 2 ndarray       Interior points.
        cloud_size          float               Cloud size.
    """
    try:                                                                                                                                # Start poisson region with holes logic.
        # 1. Calculate cloud size for the main region if not provided
        if cloud_size is None:                                                                                                          # Check if explicit spacing is needed.
            cloud_size = calculate_cloud_size(main_region_points)                                                                       # Compute base cloud size dynamically.
        
        # 2. Create closed contour for main region
        main_contour = create_closed_contour(main_region_points)                                                                        # Obtain exterior path.
        
        # 3. Generate boundary points for main region
        boundary_points = generate_boundary_points(main_contour, cloud_size)                                                            # Populate exterior boundary.
        
        # 4. Create main polygon
        main_polygon = Polygon(main_contour)                                                                                            # Create exterior geometric polygon.
        if not main_polygon.is_valid:                                                                                                   # Ensure it is valid.
            main_polygon = main_polygon.buffer(0)                                                                                       # Clean geometry.
        
        # 5. Create hole polygons and generate boundary points for holes
        hole_polygons            = []                                                                                                   # List to store inner void geometries.
        hole_boundary_count      = 0                                                                                                    # Counter for hole boundary nodes.
        all_hole_boundary_points = []                                                                                                   # Store all hole boundary coordinates.
        
        for hole_region in hole_regions_list:                                                                                           # Iterate over each hole definition.
            hole_contour = create_closed_contour(hole_region)                                                                           # Create closed path for the hole.
            hole_points  = generate_boundary_points(hole_contour, cloud_size)                                                           # Generate nodes along the hole border.
            
            if len(hole_points) > 0:                                                                                                    # If hole points generated.
                all_hole_boundary_points.append(hole_points)                                                                            # Keep for generation and relaxation constraints.
                
            # Generate boundary points for this hole (it is an interior boundary)
            # Only if inside_regions is False (meaning we are NOT filling the holes with other regions)
            # If inside_regions is True, these boundaries belong to the interior regions (regions 2, 3, etc.)
            if not inside_regions:                                                                                                      # If holes are empty spaces.
                if len(hole_points) > 0:                                                                                                # Ensure valid points were generated.
                    boundary_points      = np.vstack((boundary_points, hole_points))                                                    # Add them to the main boundary array.
                    hole_boundary_count += len(hole_points)                                                                             # Increment the tracking counter.
                
            hole_polygon = Polygon(hole_contour)                                                                                        # Create geometric polygon for the hole.
            if not hole_polygon.is_valid:                                                                                               # Ensure validity.
                hole_polygon = hole_polygon.buffer(0)                                                                                   # Clean geometry.
            hole_polygons.append(hole_polygon)                                                                                          # Store the hole polygon.
        
        if hole_boundary_count > 0:                                                                                                     # If hole boundaries were generated.
            pass                                                                                                                        # No action needed.
        
        # 6. Create polygon with holes
        if hole_polygons:                                                                                                               # If there are any holes.
            polygon_with_holes = main_polygon                                                                                           # Start with the main body.
            for hole in hole_polygons:                                                                                                  # Iterate over the holes.
                polygon_with_holes = polygon_with_holes.difference(hole)                                                                # Cut the hole out of the main shape.
        else:                                                                                                                           # If no holes exist.
            polygon_with_holes = main_polygon                                                                                           # Proceed with the solid main polygon.
        
        # 7. Define constraint boundaries for Poisson distance checks and Voronoi relaxation
        # Must include all hole perimeters so nodes don't cluster on or cross hole edges
        if all_hole_boundary_points:                                                                                                    # If any hole boundaries exist.
            constraint_boundary = np.vstack([boundary_points] + all_hole_boundary_points)                                               # Merge exterior and all hole perimeters.
        else:                                                                                                                           # If domain has no holes.
            constraint_boundary = boundary_points                                                                                       # Use exterior boundary only.
            
        boundary_tuples = [(bp[0], bp[1]) for bp in constraint_boundary] if len(constraint_boundary) > 0 else None                      # Convert to list of coordinate tuples.
        interior_points = generate_interior_points_poisson(                                                                             # Call Poisson interior point generation.
            cast(Polygon, polygon_with_holes), cloud_size, boundary_points=boundary_tuples                                              # Fill space with Poisson sampling & distance check.
        )                                                                                                                               # Execute statement.
        
        # 8. Apply Lloyd's relaxation with constraint boundary
        if len(interior_points) > 0:                                                                                                    # Check if any interior points exist.
            interior_points = lloyd_relaxation(                                                                                         # Smooth point distribution via Lloyd.
                np.array(interior_points), constraint_boundary, polygon_with_holes, iterations=5                                        # Apply Lloyd relaxation iterations.
            ).tolist()                                                                                                                  # Convert relaxed array to list.

        # 9. Strict secondary verification against all hole polygons
        if hole_polygons and len(interior_points) > 0:                                                                                  # Ensure no points leaked into any hole.
            int_arr    = np.array(interior_points)                                                                                      # Convert interior points to array.
            clean_mask = np.ones(len(int_arr), dtype=bool)                                                                              # Initialize boolean validity mask.
            for hp in hole_polygons:                                                                                                    # Iterate through all hole polygons.
                clean_mask &= ~shapely.contains_xy(hp, int_arr[:, 0], int_arr[:, 1])                                                    # Exclude points inside any hole.
            interior_points = [(p[0], p[1]) for p in int_arr[clean_mask]]                                                               # Keep only verified non-hole points.

        return boundary_points, interior_points, cloud_size                                                                             # Return generated data.
        
    except Exception as e:                                                                                                              # If Poisson execution fails.
        # Fallback to grid-based method with holes
        return generate_region_cloud_with_holes(main_region_points, hole_regions_list)                                                  # Use simpler grid-based generator.

def generate_region_task_poisson(region_points: List[Tuple[float, float]], region_id: int,                                              # Parallel task for Poisson region.
                                 main_cloud_size: float) -> Optional[Tuple[np.ndarray, np.ndarray, int]]:                               # Return generated regional cloud.
    """
    generate_region_task_poisson
    Helper for parallel Poisson interior regions.
    
    Input:
        region_points       List        Points for this region.
        region_id           int         ID of region.
        main_cloud_size     float       Base cloud size.
        
    Output:
        tuple containing (boundary_points, interior_points, region_id) or None.
    """
    try:                                                                                                                                # Start isolated Poisson task execution.
        poly                   = Polygon(region_points)                                                                                 # Create a geometry for checking dimensions.
        minx, miny, maxx, maxy = poly.bounds                                                                                            # Get bounding box.
        min_dim                = min(maxx - minx, maxy - miny)                                                                          # Compute the shortest dimension span.
        
        actual_cloud_size = main_cloud_size                                                                                             # Start with the main spacing.
        if min_dim < main_cloud_size * 2:                                                                                               # If region is extremely thin or small.
            actual_cloud_size = min_dim / 3.0                                                                                           # Scale down spacing to ensure points fit.
            
        boundary_points, interior_points, _ = generate_region_cloud_poisson(region_points, actual_cloud_size)                           # Delegate to Poisson generator.
        
        if interior_points is not None and len(interior_points) == 0:                                                                   # If it failed to place interior points.
            rep             = poly.representative_point()                                                                               # Get a guaranteed internal coordinate.
            interior_points = np.array([[rep.x, rep.y]])                                                                                # Use it as the single interior point.
            
        if boundary_points is not None and interior_points is not None:                                                                 # Validate generated data.
            return (boundary_points, interior_points, region_id)                                                                        # Return packaged results.
        return None                                                                                                                     # Return failure if data is missing.
    except Exception as e:                                                                                                              # If execution crashes.
        return None                                                                                                                     # Return failure.

def generate_interior_regions_clouds_poisson(regions: List[List[Tuple[float, float]]],                                                  # Generate clouds for interior regions.
                                             main_cloud_size: float) -> List[Tuple[np.ndarray, np.ndarray, int]]:                       # Multiprocessing Poisson generator.
    """
    generate_interior_regions_clouds_poisson
    Parallel generation for interior regions using Poisson.
    
    Input:
        regions             List        List of region points.
        main_cloud_size     float       Base cloud size.
        
    Output:
        interior_clouds     List        List of tuples with results.
    """
    interior_clouds = []                                                                                                                # Initialize the results container.
    
    # 1. Process regions 2 onwards sequentially (avoids OpenMP fork safety issues)
    for i in range(1, len(regions)):                                                                                                    # Iterate over inner regions only.
        region_points = regions[i]                                                                                                      # Extract contour.
        region_id     = i + 1                                                                                                           # Compute region ID.
        result        = generate_region_task_poisson(region_points, region_id, main_cloud_size)                                         # Generate sub-region cloud.
        if result:                                                                                                                      # Ensure valid result.
            interior_clouds.append(result)                                                                                              # Add to collection.
    
    return interior_clouds                                                                                                              # Return compiled results.
