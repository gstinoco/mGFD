"""
mGFD.cloud_generator.classification - Node Boundary/Interior Classification

Overview:
    Classifies generated cloud nodes as 'boundary' or 'interior' using vectorized
    Shapely distance checks against region contours and the global bounding box.

Public API:
    classify_nodes      Classify nodes as 'boundary' or 'interior' using Shapely contours.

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
import shapely                                                                                                                          # Vectorized geometry predicates.

from typing import Any, List, Optional, Tuple                                                                                           # Type hinting.
from shapely.geometry import LineString, Polygon                                                                                        # Contour geometry types.

from mGFD.cloud_generator.geometry import calculate_dynamic_boundary_refinement                                                         # Adaptive boundary tolerance.

def classify_nodes(points: np.ndarray, regions_list: List[int],                                                                         # Node classification entry point.
                   original_regions_contours: Optional[List[List[Tuple[float, float]]]] = None,                                         # Original region contours.
                   cloud_size: Optional[float] = None,                                                                                  # Cloud spacing parameter.
                   inside_regions: bool = False) -> List[str]:                                                                          # Region-specific hole flag.
    """
    classify_nodes
    Classify generated nodes as 'boundary' or 'interior' via vectorized Shapely distances
    to the domain bounding box and input region contours.

    Input:
        points                      m x 2 ndarray       Node coordinates.
        regions_list                List[int]           Region ID per node.
        original_regions_contours   Optional[List]      Original boundary contours per region.
        cloud_size                  Optional[float]     Target cloud spacing.
        inside_regions              bool                Scope contour matching per region ID.

    Output:
        classifications             List[str]           'boundary' or 'interior' per node.
    """
    points_array       = np.array(points, dtype=float)                                                                                  # Float coordinate array.
    regions_array      = np.array(regions_list)                                                                                         # Region ID array.
    boundary_tolerance = calculate_dynamic_boundary_refinement(points_array, cloud_size)                                                # Distance threshold.

    global_min_x, global_max_x = np.min(points_array[:, 0]), np.max(points_array[:, 0])                                                 # Global X bounds.
    global_min_y, global_max_y = np.min(points_array[:, 1]), np.max(points_array[:, 1])                                                 # Global Y bounds.

    shapely_contours: List[Any] = []                                                                                                    # Parsed boundary geometries.
    if original_regions_contours:                                                                                                       # Build contour LineStrings.
        for contour_points in original_regions_contours:                                                                                # Iterate over region contours.
            if contour_points and len(contour_points) >= 3:                                                                             # Require at least 3 vertices.
                try:                                                                                                                    # Guard geometry construction.
                    valid_coords = [(cp[0], cp[1]) for cp in contour_points if len(cp) >= 2]                                            # Extract 2D vertex tuples.
                    if len(valid_coords) >= 3:                                                                                          # Confirm valid vertex count.
                        if valid_coords[0] != valid_coords[-1]:                                                                         # Close open contour.
                            valid_coords.append(valid_coords[0])                                                                        # Repeat first vertex.

                        geom: Any = None                                                                                                # Contour boundary geometry.
                        if len(valid_coords) >= 4:                                                                                      # Attempt Polygon boundary first.
                            try:                                                                                                        # Guard Polygon construction.
                                polygon = Polygon(valid_coords)                                                                         # Instantiate Shapely Polygon.
                                geom    = polygon.boundary if polygon.is_valid else LineString(valid_coords)                            # Prefer valid polygon boundary.
                            except Exception:                                                                                           # Fallback to LineString.
                                geom = LineString(valid_coords)                                                                         # Plain polyline fallback.
                        else:                                                                                                           # Fewer than 4 vertices.
                            geom = LineString(valid_coords)                                                                             # Polyline contour.

                        shapely_contours.append(geom)                                                                                   # Append parsed contour.
                    else:                                                                                                               # Insufficient valid coords.
                        shapely_contours.append(None)                                                                                   # Preserve contour index slot.
                except Exception:                                                                                                       # Guard unexpected parse error.
                    shapely_contours.append(None)                                                                                       # Preserve contour index slot.
            else:                                                                                                                       # Empty or too-short contour.
                shapely_contours.append(None)                                                                                           # Preserve contour index slot.

    domain_boundary: Optional[LineString] = None                                                                                        # Global bounding-box perimeter.
    try:                                                                                                                                # Build rectangular perimeter.
        domain_boundary = LineString([                                                                                                  # Bounding box ring.
            (global_min_x, global_min_y),                                                                                               # Bottom-left corner.
            (global_max_x, global_min_y),                                                                                               # Bottom-right corner.
            (global_max_x, global_max_y),                                                                                               # Top-right corner.
            (global_min_x, global_max_y),                                                                                               # Top-left corner.
            (global_min_x, global_min_y),                                                                                               # Close loop.
        ])                                                                                                                              # End box coordinates.
    except Exception:                                                                                                                   # Fallback if box is degenerate.
        domain_boundary = None                                                                                                          # Skip box distance check.

    points_geoms = shapely.points(points_array[:, 0], points_array[:, 1])                                                               # Vectorized Point array.
    if domain_boundary is not None:                                                                                                     # Check bounding-box distance.
        is_boundary_mask = shapely.distance(points_geoms, domain_boundary) <= boundary_tolerance                                        # Nodes near domain box.
    else:                                                                                                                               # No global bounding box.
        is_boundary_mask = np.zeros(len(points_array), dtype=bool)                                                                      # Empty boolean mask.

    for idx, contour in enumerate(shapely_contours):                                                                                    # Check distance to each contour.
        if contour is None:                                                                                                             # Skip invalid contours.
            continue                                                                                                                    # Advance to next contour.

        dists = shapely.distance(points_geoms, contour)                                                                                 # Vectorized contour distances.
        if inside_regions:                                                                                                              # Scope contour to its region ID.
            target_region     = 1 if idx == 0 else idx + 1                                                                              # Region 1 or subregion idx+1.
            is_boundary_mask |= (regions_array == target_region) & (dists <= boundary_tolerance)                                        # Update masked region nodes.
        else:                                                                                                                           # Global contour boundary check.
            is_boundary_mask |= dists <= boundary_tolerance                                                                             # Mark nodes near any contour.

    return np.where(is_boundary_mask, "boundary", "interior").tolist()                                                                  # Return label strings list.
