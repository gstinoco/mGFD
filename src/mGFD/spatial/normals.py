"""
normals - Automated Boundary Normal Estimation for Point Clouds

Overview:
    Geometric routine to estimate unit outward normal vectors for boundary nodes of 2D point clouds.
    Uses local Principal Component Analysis (PCA) on boundary neighbors to find tangent lines,
    and interior neighbor centroids to orient normals strictly outward.

Public API:
    estimate_cloud_normals      Estimates (m, 2) unit outward normal vectors for point cloud boundary nodes.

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

Date:
    September, 2026.
"""

## Library importation.
import numpy as np                                                                                                                      # Core numerical operations.
from scipy.spatial import cKDTree                                                                                                       # Fast spatial coordinate lookup.
from typing import Optional                                                                                                             # Type hinting.

def estimate_cloud_normals(p: np.ndarray,                                                                                               # Point cloud array (m, 3).
                           n_boundary_neighbors: int = 4,                                                                               # Number of boundary neighbors for PCA.
                           n_interior_neighbors: int = 6) -> np.ndarray:                                                                # Number of interior neighbors for orientation.
    """
    estimate_cloud_normals
    Estimates unit outward normal vectors for boundary nodes of a 2D point cloud.

    For each boundary node (flag 1 or 2), this function finds its nearest boundary neighbors,
    computes the local tangent vector via Principal Component Analysis (covariance matrix SVD),
    constructs the perpendicular normal, and orients it outwards using the direction vector from
    the local interior centroid.

    Input:
        p                       m x 3       ndarray         Point cloud [x, y, flag].
        n_boundary_neighbors                int             Number of boundary neighbors for PCA tangent (default 4).
        n_interior_neighbors                int             Number of interior neighbors for orientation (default 6).

    Output:
        normals                 m x 2       ndarray         Unit outward normal vectors (zeros for interior nodes).
    """
    # 0. Input validation
    if not isinstance(p, np.ndarray) or p.ndim != 2 or p.shape[1] < 3:                                                                  # Validate input dimensions.
        raise ValueError("Point cloud 'p' must be a 2D numpy array with shape (m, 3).")                                                 # Raise ValueError.

    # 1. Variable initialization
    m        = p.shape[0]                                                                                                               # Total number of nodes.
    normals  = np.zeros((m, 2), dtype=np.float64)                                                                                       # Normal vectors initialization.
    boun_idx = np.where((p[:, 2] == 1) | (p[:, 2] == 2))[0]                                                                             # Extract boundary node indices.
    inne_idx = np.where(p[:, 2] == 0)[0]                                                                                                # Extract interior node indices.

    if len(boun_idx) == 0:                                                                                                              # If no boundary nodes present.
        return normals                                                                                                                  # Return zeros array.

    # 2. Build spatial search trees
    boun_coords = p[boun_idx, :2]                                                                                                       # Coordinates of boundary nodes.
    tree_boun   = cKDTree(boun_coords)                                                                                                  # KDTree for boundary nodes.

    has_interior = len(inne_idx) > 0                                                                                                    # Flag indicating interior presence.
    if has_interior:                                                                                                                    # If interior nodes exist.
        inne_coords = p[inne_idx, :2]                                                                                                   # Coordinates of interior nodes.
        tree_inne   = cKDTree(inne_coords)                                                                                              # KDTree for interior nodes.
        k_in        = min(len(inne_idx), max(1, n_interior_neighbors))                                                                  # Clamp interior neighbor count.
    else:                                                                                                                               # Fallback if no interior.
        center_coords = np.mean(boun_coords, axis=0)                                                                                    # Compute geometric boundary center.

    k_b = min(len(boun_idx), max(2, n_boundary_neighbors + 1))                                                                          # Clamp boundary neighbor count.

    # 3. Compute normal for each boundary node
    for local_i, global_i in enumerate(boun_idx):                                                                                       # Iterate over boundary nodes.
        p_i = p[global_i, :2]                                                                                                           # Coordinate of current node.

        # 3.1 Local boundary PCA for tangent
        _, neigh_local_idx = tree_boun.query(p_i, k=k_b)                                                                                # Query nearest boundary nodes.
        neigh_pts          = boun_coords[neigh_local_idx]                                                                               # Neighbor coordinates.
        dx                 = neigh_pts - p_i                                                                                            # Centered neighbor offsets.

        cov = np.dot(dx.T, dx)                                                                                                          # Covariance matrix (2x2).
        eigenvalues, eigenvectors = np.linalg.eigh(cov)                                                                                 # Eigen-decomposition.
        tangent = eigenvectors[:, -1]                                                                                                   # Principal direction is tangent.

        # 3.2 Construct candidate perpendicular normal
        normal   = np.array([-tangent[1], tangent[0]], dtype=np.float64)                                                                # Perpendicular unit vector (-ty, tx).
        norm_val = np.linalg.norm(normal)                                                                                               # Compute vector norm.
        if norm_val > 1e-12:                                                                                                            # If non-degenerate norm.
            normal = normal / norm_val                                                                                                  # Normalize to unit length.
        else:                                                                                                                           # Degenerate case fallback.
            normal = np.array([1.0, 0.0], dtype=np.float64)                                                                             # Arbitrary unit normal.

        # 3.3 Orient outward using interior centroid
        if has_interior:                                                                                                                # Interior orientation check.
            _, in_neigh_idx = tree_inne.query(p_i, k=k_in)                                                                              # Query nearest interior nodes.
            in_pts          = inne_coords[in_neigh_idx]                                                                                 # Interior neighbor coordinates.
            if in_pts.ndim == 1:                                                                                                        # Single neighbor dimension fix.
                in_pts = in_pts.reshape(1, 2)                                                                                           # Reshape to 2D array.
            centroid_in = np.mean(in_pts, axis=0)                                                                                       # Compute interior centroid.
            v_in        = centroid_in - p_i                                                                                             # Inward pointing vector.
        else:                                                                                                                           # Center of mass orientation fallback.
            v_in = center_coords - p_i                                                                                                  # Inward vector toward domain center.

        if np.dot(normal, v_in) > 0.0:                                                                                                  # If normal points inward toward interior.
            normal = -normal                                                                                                            # Flip normal to point outward.

        normals[global_i] = normal                                                                                                      # Store computed outward normal.

    return normals                                                                                                                      # Return (m, 2) unit normals array.
