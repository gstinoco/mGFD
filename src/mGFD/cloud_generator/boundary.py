"""
mGFD.cloud_generator.boundary - Boundary Node Generation and Preservation

Overview:
    Implements perimeter discretization, raw boundary coordinate preservation without
    resampling, and boundary-to-interior spacing diagnostics.

Public API:
    generate_boundary_points            Interpolate nodes along a domain boundary contour.
    extract_preserved_boundary          Extract raw boundary coordinates without resampling.
    check_boundary_interior_consistency Warn when boundary and interior spacings diverge.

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

import logging
from typing import List, Tuple

import numba as nb
import numpy as np

logger = logging.getLogger(__name__)


@nb.njit(cache=True, fastmath=True)
def _generate_boundary_points_jit(contour: np.ndarray, cloud_size: float) -> np.ndarray:
    """
    Numba JIT helper to interpolate points along each segment of a boundary contour.

    Parameters
    ----------
    contour : ndarray of float, shape (n, 2)
        Ordered contour coordinates.
    cloud_size : float
        Target spacing between perimeter points.

    Returns
    -------
    points : ndarray of float, shape (m, 2)
        Interpolated (x, y) boundary coordinates.
    """
    # 1. Preallocate an expandable coordinate buffer since Numba cannot append Python lists.
    n_pts = contour.shape[0]
    capacity = n_pts * 10
    out = np.zeros((capacity, 2), dtype=np.float64)
    count = 0

    # 2. Walk each boundary edge and place uniformly spaced samples along the segment.
    for i in range(n_pts - 1):
        x1, y1 = contour[i, 0], contour[i, 1]
        x2, y2 = contour[i + 1, 0], contour[i + 1, 1]
        distance = np.sqrt((x2 - x1) ** 2 + (y2 - y1) ** 2)

        if distance > 0:
            num_points = int(np.ceil(distance / cloud_size))
            if num_points < 1:
                num_points = 1

            for j in range(num_points):
                # Double the output buffer capacity dynamically when full
                if count >= capacity:
                    capacity *= 2
                    new_out = np.zeros((capacity, 2), dtype=np.float64)
                    for k in range(count):
                        new_out[k, 0] = out[k, 0]
                        new_out[k, 1] = out[k, 1]
                    out = new_out

                t = j / num_points
                out[count, 0] = x1 + t * (x2 - x1)
                out[count, 1] = y1 + t * (y2 - y1)
                count += 1

    return out[:count]


def generate_boundary_points(contour: List[Tuple[float, float]], cloud_size: float) -> np.ndarray:
    """
    Generate uniformly spaced boundary points along a contour preserving order.

    Parameters
    ----------
    contour : list of (float, float)
        Ordered boundary contour vertices.
    cloud_size : float
        Target spacing between consecutive boundary points.

    Returns
    -------
    boundary_points : ndarray of float, shape (m, 2)
        Deduplicated boundary coordinates.
    """
    if len(contour) < 2:
        return np.empty((0, 2))

    # 1. Resample contour segments in compiled Numba code.
    contour_arr = np.array(contour, dtype=np.float64)
    boundary_points = _generate_boundary_points_jit(contour_arr, cloud_size)

    # 2. Snap to a 0.1 * cloud_size tolerance grid to merge coincident corner endpoints,
    # then sort unique indices to keep the original cyclic perimeter traversal order.
    if len(boundary_points) > 0:
        rounded_points = np.round(boundary_points / (cloud_size * 0.1)) * (cloud_size * 0.1)
        _, unique_indices = np.unique(rounded_points, axis=0, return_index=True)
        boundary_points = boundary_points[np.sort(unique_indices)]
        return boundary_points

    return np.empty((0, 2))


def extract_preserved_boundary(contour: List[Tuple[float, float]]) -> np.ndarray:
    """
    Extract exact boundary vertices from a contour, dropping a duplicate closing point.

    Parameters
    ----------
    contour : list of (float, float)
        Ordered boundary contour vertices.

    Returns
    -------
    points : ndarray of float, shape (m, 2)
        Sanitized boundary coordinate array.
    """
    if len(contour) < 2:
        return np.empty((0, 2), dtype=np.float64)

    # Drop a duplicated closing vertex so the start/end node is not emitted twice
    pts = np.array(contour, dtype=np.float64)
    if len(pts) > 1 and np.allclose(pts[0], pts[-1]):
        pts = pts[:-1]
    return pts.copy()


def check_boundary_interior_consistency(boundary_points: np.ndarray, cloud_size: float) -> None:
    """
    Warn when the interior spacing exceeds three times the average boundary step size.

    Parameters
    ----------
    boundary_points : ndarray of float, shape (m, 2)
        Boundary coordinates.
    cloud_size : float
        Target interior spacing.
    """
    # Compare average boundary step size h_b against interior target spacing;
    # overly dense boundaries (ratio > 3) create skewed boundary-adjacent stars.
    if len(boundary_points) > 1 and cloud_size > 0.0:
        b_diffs = np.diff(boundary_points, axis=0)
        b_dists = np.hypot(b_diffs[:, 0], b_diffs[:, 1])
        valid = b_dists > 1e-12
        if np.any(valid):
            h_b = float(np.mean(b_dists[valid]))
            if h_b > 0.0:
                ratio = cloud_size / h_b
                if ratio > 3.0:
                    logger.warning(
                        f"mGFD Warning: High disparity between interior spacing ({cloud_size:.4e}) "
                        f"and boundary spacing ({h_b:.4e}, ratio={ratio:.1f}). "
                        "Disproportionately dense boundaries relative to the interior may degrade "
                        "Generalized Finite Difference stencil condition numbers and solver "
                        "accuracy."
                    )
