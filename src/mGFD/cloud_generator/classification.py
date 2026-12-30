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

from typing import List, Optional, Tuple

import numpy as np

from mGFD.cloud_generator.geometry import (
    _points_within_contour_tol_jit,
    calculate_dynamic_boundary_refinement,
)


def classify_nodes(
    points: np.ndarray,
    regions_list: List[int],
    original_regions_contours: Optional[List[List[Tuple[float, float]]]] = None,
    cloud_size: Optional[float] = None,
    inside_regions: bool = False,
) -> List[str]:
    """
    Classify generated nodes as 'boundary' or 'interior'.

    Computes distances from each node to the domain bounding box and input region contours.

    Parameters
    ----------
    points : ndarray of float, shape (m, 2)
        Node coordinates.
    regions_list : list of int
        Region ID per node.
    original_regions_contours : list of list of tuple of float, optional
        Original boundary contours per region.
    cloud_size : float, optional
        Target cloud spacing.
    inside_regions : bool, default=False
        Scope contour matching per region ID.

    Returns
    -------
    classifications : list of str
        ``'boundary'`` or ``'interior'`` label per node.
    """
    # 1. Estimate proximity tolerance and extract closed contour polylines
    points_array = np.ascontiguousarray(points, dtype=np.float64)
    if len(points_array) == 0:
        return []
    regions_array = np.asarray(regions_list)
    boundary_tolerance = calculate_dynamic_boundary_refinement(points_array, cloud_size)

    global_min_x = float(np.min(points_array[:, 0]))
    global_max_x = float(np.max(points_array[:, 0]))
    global_min_y = float(np.min(points_array[:, 1]))
    global_max_y = float(np.max(points_array[:, 1]))

    # Exact distance to the outer axis-aligned bounding box rectangle
    px = points_array[:, 0]
    py = points_array[:, 1]
    bbox_dist = np.minimum(
        np.minimum(np.abs(px - global_min_x), np.abs(global_max_x - px)),
        np.minimum(np.abs(py - global_min_y), np.abs(global_max_y - py)),
    )
    is_boundary_mask = bbox_dist <= boundary_tolerance
    is_hole_mask = np.zeros(len(points_array), dtype=bool)

    # 2. Parallel Numba exact point-to-segment distance check for each region contour
    if original_regions_contours:
        for idx, contour_points in enumerate(original_regions_contours):
            if not contour_points or len(contour_points) < 3:
                continue
            valid_coords = [(float(cp[0]), float(cp[1])) for cp in contour_points if len(cp) >= 2]
            if len(valid_coords) < 3:
                continue
            if valid_coords[0] != valid_coords[-1]:
                valid_coords.append(valid_coords[0])

            c_arr = np.ascontiguousarray(valid_coords, dtype=np.float64)
            c_minx = float(np.min(c_arr[:, 0]))
            c_maxx = float(np.max(c_arr[:, 0]))
            c_miny = float(np.min(c_arr[:, 1]))
            c_maxy = float(np.max(c_arr[:, 1]))
            near_contour = _points_within_contour_tol_jit(
                points_array, c_arr, boundary_tolerance, c_minx, c_maxx, c_miny, c_maxy
            )
            if inside_regions:
                target_region = 1 if idx == 0 else idx + 1
                is_boundary_mask |= (regions_array == target_region) & near_contour
            elif idx == 0:
                is_boundary_mask |= near_contour
            else:
                is_hole_mask |= near_contour

    labels = np.full(len(points_array), "interior", dtype=object)
    labels[is_hole_mask] = "hole"
    labels[is_boundary_mask] = "boundary"
    return labels.tolist()
