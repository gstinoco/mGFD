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

from typing import Any, List, Optional, Tuple

import numpy as np
import shapely
from shapely.geometry import LineString, Polygon

from mGFD.cloud_generator.geometry import calculate_dynamic_boundary_refinement


def classify_nodes(
    points: np.ndarray,
    regions_list: List[int],
    original_regions_contours: Optional[List[List[Tuple[float, float]]]] = None,
    cloud_size: Optional[float] = None,
    inside_regions: bool = False,
) -> List[str]:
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
    # 1. Estimate proximity tolerance and convert input contours into Shapely boundaries
    points_array = np.array(points, dtype=float)
    regions_array = np.array(regions_list)
    boundary_tolerance = calculate_dynamic_boundary_refinement(points_array, cloud_size)

    global_min_x, global_max_x = np.min(points_array[:, 0]), np.max(points_array[:, 0])
    global_min_y, global_max_y = np.min(points_array[:, 1]), np.max(points_array[:, 1])

    shapely_contours: List[Any] = []
    if original_regions_contours:
        for contour_points in original_regions_contours:
            if contour_points and len(contour_points) >= 3:
                try:
                    valid_coords = [(cp[0], cp[1]) for cp in contour_points if len(cp) >= 2]
                    if len(valid_coords) >= 3:
                        if valid_coords[0] != valid_coords[-1]:
                            valid_coords.append(valid_coords[0])

                        geom: Any = None
                        if len(valid_coords) >= 4:
                            try:
                                polygon = Polygon(valid_coords)
                                geom = (
                                    polygon.boundary
                                    if polygon.is_valid
                                    else LineString(valid_coords)
                                )
                            except Exception:
                                geom = LineString(valid_coords)
                        else:
                            geom = LineString(valid_coords)

                        shapely_contours.append(geom)
                    else:
                        shapely_contours.append(None)
                except Exception:
                    shapely_contours.append(None)
            else:
                shapely_contours.append(None)

    domain_boundary: Optional[LineString] = None
    try:
        domain_boundary = LineString(
            [
                (global_min_x, global_min_y),
                (global_max_x, global_min_y),
                (global_max_x, global_max_y),
                (global_min_x, global_max_y),
                (global_min_x, global_min_y),
            ]
        )
    except Exception:
        domain_boundary = None

    # 2. Vectorized distance check against the outer bounding box and each region contour
    points_geoms = shapely.points(points_array[:, 0], points_array[:, 1])
    if domain_boundary is not None:
        is_boundary_mask = shapely.distance(points_geoms, domain_boundary) <= boundary_tolerance
    else:
        is_boundary_mask = np.zeros(len(points_array), dtype=bool)

    for idx, contour in enumerate(shapely_contours):
        if contour is None:
            continue

        dists = shapely.distance(points_geoms, contour)
        if inside_regions:
            target_region = 1 if idx == 0 else idx + 1
            is_boundary_mask |= (regions_array == target_region) & (dists <= boundary_tolerance)
        else:
            is_boundary_mask |= dists <= boundary_tolerance

    return np.where(is_boundary_mask, "boundary", "interior").tolist()
