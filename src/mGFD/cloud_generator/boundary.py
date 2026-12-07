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
import logging                                                                                                                          # Standard logging module.
import numpy as np                                                                                                                      # Core numerical operations.
import numba as nb                                                                                                                      # JIT compilation.

from typing import List, Tuple                                                                                                          # Type hinting.

logger = logging.getLogger(__name__)                                                                                                    # Module level logger.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Compile boundary interpolator.
def _generate_boundary_points_jit(contour: np.ndarray, cloud_size: float) -> np.ndarray:                                                # Fast JIT boundary point generator.
    """
    _generate_boundary_points_jit
    Numba JIT helper to interpolate points along each segment of a boundary contour.

    Input:
        contour         n x 2 ndarray   Ordered contour coordinates.
        cloud_size      float           Target spacing between perimeter points.

    Output:
        points          m x 2 ndarray   Interpolated (x, y) boundary coordinates.
    """
    n_pts    = contour.shape[0]                                                                                                         # Number of contour vertices.
    capacity = n_pts * 10                                                                                                               # Initial output capacity.
    out      = np.zeros((capacity, 2), dtype=np.float64)                                                                                # Preallocate output buffer.
    count    = 0                                                                                                                        # Emitted point counter.

    for i in range(n_pts - 1):                                                                                                          # Iterate over contour segments.
        x1, y1   = contour[i, 0], contour[i, 1]                                                                                         # Segment start vertex.
        x2, y2   = contour[i + 1, 0], contour[i + 1, 1]                                                                                 # Segment end vertex.
        distance = np.sqrt((x2 - x1)**2 + (y2 - y1)**2)                                                                                 # Segment Euclidean length.

        if distance > 0:                                                                                                                # Skip zero-length edges.
            num_points = int(np.ceil(distance / cloud_size))                                                                            # Subdivisions along edge.
            if num_points < 1:                                                                                                          # Guarantee at least one point.
                num_points = 1                                                                                                          # Clamp minimum count.

            for j in range(num_points):                                                                                                 # Interpolate along edge.
                if count >= capacity:                                                                                                   # Grow output buffer if full.
                    capacity *= 2                                                                                                       # Double buffer capacity.
                    new_out   = np.zeros((capacity, 2), dtype=np.float64)                                                               # Allocate enlarged buffer.
                    for k in range(count):                                                                                              # Copy accumulated vertices.
                        new_out[k, 0] = out[k, 0]                                                                                       # Copy x coordinate.
                        new_out[k, 1] = out[k, 1]                                                                                       # Copy y coordinate.
                    out = new_out                                                                                                       # Swap buffer reference.

                t             = j / num_points                                                                                          # Linear parameter in [0, 1).
                out[count, 0] = x1 + t * (x2 - x1)                                                                                      # Interpolated x coordinate.
                out[count, 1] = y1 + t * (y2 - y1)                                                                                      # Interpolated y coordinate.
                count        += 1                                                                                                       # Increment emitted counter.

    return out[:count]                                                                                                                  # Return populated slice.

def generate_boundary_points(contour: List[Tuple[float, float]], cloud_size: float) -> np.ndarray:                                      # Generate boundary points.
    """
    generate_boundary_points
    Generate uniformly spaced points along a contour while preserving cyclic traversal order.

    Input:
        contour             List                Ordered (x, y) contour vertices.
        cloud_size          float               Desired spacing between boundary points.

    Output:
        boundary_points     m x 2 ndarray       Deduplicated boundary coordinates.
    """
    if len(contour) < 2:                                                                                                                # Need at least two vertices.
        return np.empty((0, 2))                                                                                                         # Return empty array.

    contour_arr     = np.array(contour, dtype=np.float64)                                                                               # Convert contour to ndarray.
    boundary_points = _generate_boundary_points_jit(contour_arr, cloud_size)                                                            # Interpolate boundary nodes.

    if len(boundary_points) > 0:                                                                                                        # Deduplicate near-coincident nodes.
        rounded_points    = np.round(boundary_points / (cloud_size * 0.1)) * (cloud_size * 0.1)                                         # Snap to 0.1*h tolerance grid.
        _, unique_indices = np.unique(rounded_points, axis=0, return_index=True)                                                        # First occurrence indices.
        boundary_points   = boundary_points[np.sort(unique_indices)]                                                                    # Keep cyclic traversal order.
        return boundary_points                                                                                                          # Return ordered boundary array.

    return np.empty((0, 2))                                                                                                             # Return empty array.

def extract_preserved_boundary(contour: List[Tuple[float, float]]) -> np.ndarray:                                                       # Extract raw boundary nodes.
    """
    extract_preserved_boundary
    Extract raw boundary points from an input contour, removing a duplicate closing vertex
    while preserving exact coordinates and ordering.

    Input:
        contour             List                Ordered (x, y) contour vertices.

    Output:
        boundary_points     m x 2 ndarray       Sanitized boundary coordinate array.
    """
    if len(contour) < 2:                                                                                                                # Require at least two vertices.
        return np.empty((0, 2), dtype=np.float64)                                                                                       # Return empty array.

    pts = np.array(contour, dtype=np.float64)                                                                                           # Convert to float64 ndarray.
    if len(pts) > 1 and np.allclose(pts[0], pts[-1]):                                                                                   # Drop duplicate closing node.
        pts = pts[:-1]                                                                                                                  # Strip last vertex.
    return pts.copy()                                                                                                                   # Return contiguous copy.

def check_boundary_interior_consistency(boundary_points: np.ndarray, cloud_size: float) -> None:                                        # Validate spacing consistency.
    """
    check_boundary_interior_consistency
    Warn when the interior spacing exceeds three times the average boundary step size.

    Input:
        boundary_points     m x 2 ndarray       Boundary coordinates.
        cloud_size          float               Target interior spacing.
    """
    if len(boundary_points) > 1 and cloud_size > 0.0:                                                                                   # Check prerequisites.
        b_diffs = np.diff(boundary_points, axis=0)                                                                                      # Consecutive edge vectors.
        b_dists = np.hypot(b_diffs[:, 0], b_diffs[:, 1])                                                                                # Euclidean step lengths.
        valid   = b_dists > 1e-12                                                                                                       # Exclude zero-length edges.
        if np.any(valid):                                                                                                               # Ensure positive step lengths.
            h_b = float(np.mean(b_dists[valid]))                                                                                        # Mean boundary spacing.
            if h_b > 0.0:                                                                                                               # Guard division by zero.
                ratio = cloud_size / h_b                                                                                                # Interior-to-boundary ratio.
                if ratio > 3.0:                                                                                                         # Warn on extreme disparity.
                    logger.warning(                                                                                                     # Emit formal warning.
                        f"mGFD Warning: High disparity between interior spacing ({cloud_size:.4e}) "                                    # Warning message line 1.
                        f"and boundary spacing ({h_b:.4e}, ratio={ratio:.1f}). "                                                        # Warning message line 2.
                        f"Disproportionately dense boundaries relative to the interior may degrade Generalized "                        # Warning message line 3.
                        f"Finite Difference stencil condition numbers and solver accuracy."                                             # Warning message line 4.
                    )                                                                                                                   # End warning.
