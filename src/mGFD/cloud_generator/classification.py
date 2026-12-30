"""
mGFD.cloud_generator.classification - Node Boundary/Interior Classification

Overview:
    Classifies generated cloud nodes as 'boundary' or 'interior' using vectorized
    Shapely distance checks against region contours and the global bounding box.

Public API:
    classify_nodes                Classify nodes as 'boundary', 'hole', or 'interior'.
    classify_nodes_with_regions   Classify nodes and keep island component IDs consistent.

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
    _point_to_polyline_sq_jit,
    _points_within_contour_tol_jit,
    calculate_dynamic_boundary_refinement,
)


def classify_nodes_with_regions(
    points: np.ndarray,
    regions_list: List[int],
    original_regions_contours: Optional[List[List[Tuple[float, float]]]] = None,
    cloud_size: Optional[float] = None,
    inside_regions: bool = False,
) -> Tuple[List[str], List[int]]:
    """
    Classify generated nodes and synchronize hole component identifiers.

    Computes distances from each node to the domain bounding box and input
    region contours. When ``inside_regions=False``, any node promoted to
    ``'hole'`` receives the region identifier (``>= 2``) of its nearest island
    contour so ``flag = 2`` nodes never retain ``region = 1``.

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
        ``'boundary'``, ``'hole'``, or ``'interior'`` label per node.
    updated_regions : list of int
        Region identifiers consistent with the returned boundary labels.
    """
    # 1. Estimate proximity tolerance and extract closed contour polylines
    points_array = np.ascontiguousarray(points, dtype=np.float64)
    if len(points_array) == 0:
        return [], []
    regions_array = np.asarray(regions_list, dtype=np.int32).copy()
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
    best_hole_dist_sq = np.full(len(points_array), np.inf, dtype=np.float64)
    best_hole_region = np.zeros(len(points_array), dtype=np.int32)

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
                hole_reg = idx + 1
                is_hole_mask |= near_contour
                near_idx = np.where(near_contour)[0]
                tol_sq = boundary_tolerance * boundary_tolerance
                for i_pt in near_idx:
                    d2 = float(
                        _point_to_polyline_sq_jit(
                            float(points_array[i_pt, 0]),
                            float(points_array[i_pt, 1]),
                            c_arr,
                            tol_sq,
                        )
                    )
                    if d2 < best_hole_dist_sq[i_pt]:
                        best_hole_dist_sq[i_pt] = d2
                        best_hole_region[i_pt] = hole_reg

    labels = np.full(len(points_array), "interior", dtype=object)
    labels[is_hole_mask] = "hole"
    labels[is_boundary_mask] = "boundary"

    # Synchronize region IDs for every node promoted to a hole boundary
    if not inside_regions:
        promoted_hole = is_hole_mask & (~is_boundary_mask) & (best_hole_region >= 2)
        regions_array[promoted_hole] = best_hole_region[promoted_hole]

    return labels.tolist(), regions_array.astype(int).tolist()


def classify_nodes(
    points: np.ndarray,
    regions_list: List[int],
    original_regions_contours: Optional[List[List[Tuple[float, float]]]] = None,
    cloud_size: Optional[float] = None,
    inside_regions: bool = False,
) -> List[str]:
    """
    Classify generated nodes as 'boundary', 'hole', or 'interior'.

    Wrapper around :func:`classify_nodes_with_regions` returning only labels.
    """
    labels, _ = classify_nodes_with_regions(
        points,
        regions_list,
        original_regions_contours=original_regions_contours,
        cloud_size=cloud_size,
        inside_regions=inside_regions,
    )
    return labels
