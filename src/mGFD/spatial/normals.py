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

import numpy as np
from scipy.spatial import cKDTree


def estimate_cloud_normals(
    p: np.ndarray, n_boundary_neighbors: int = 4, n_interior_neighbors: int = 6
) -> np.ndarray:
    """Estimate unit outward normal vectors for boundary nodes of a 2D cloud.

    For each boundary node (``flag`` 1 or 2), fits a local tangent line via PCA
    over its nearest boundary neighbors and orients the perpendicular unit
    normal away from the local interior centroid.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    n_boundary_neighbors : int, default=4
        Number of neighboring boundary points used for local PCA.
    n_interior_neighbors : int, default=6
        Number of interior neighbors used to orient the normal outward.

    Returns
    -------
    ndarray of float, shape (m, 2)
        Unit outward normal vectors (zero on interior nodes).
    """
    # 0. Input validation
    if not isinstance(p, np.ndarray) or p.ndim != 2 or p.shape[1] < 3:
        raise ValueError("Point cloud 'p' must be a 2D numpy array with shape (m, 3).")

    # 1. Variable initialization
    m = p.shape[0]
    normals = np.zeros((m, 2), dtype=np.float64)
    boun_idx = np.where((p[:, 2] == 1) | (p[:, 2] == 2))[0]
    inne_idx = np.where(p[:, 2] == 0)[0]

    if len(boun_idx) == 0:
        return normals

    # 2. Build spatial search trees
    boun_coords = p[boun_idx, :2]
    tree_boun = cKDTree(boun_coords)

    has_interior = len(inne_idx) > 0
    if has_interior:
        inne_coords = p[inne_idx, :2]
        tree_inne = cKDTree(inne_coords)
        k_in = min(len(inne_idx), max(1, n_interior_neighbors))
    else:
        center_coords = np.mean(boun_coords, axis=0)

    k_b = min(len(boun_idx), max(2, n_boundary_neighbors + 1))

    # 3. Compute normal for each boundary node
    for local_i, global_i in enumerate(boun_idx):
        p_i = p[global_i, :2]

        # 3.1 Local boundary PCA for tangent
        _, neigh_local_idx = tree_boun.query(p_i, k=k_b)
        neigh_pts = boun_coords[neigh_local_idx]
        dx = neigh_pts - p_i

        cov = np.dot(dx.T, dx)
        eigenvalues, eigenvectors = np.linalg.eigh(cov)
        tangent = eigenvectors[:, -1]

        # 3.2 Construct candidate perpendicular normal
        normal = np.array([-tangent[1], tangent[0]], dtype=np.float64)
        norm_val = np.linalg.norm(normal)
        if norm_val > 1e-12:
            normal = normal / norm_val
        else:
            normal = np.array([1.0, 0.0], dtype=np.float64)

        # 3.3 Orient outward using interior centroid
        if has_interior:
            _, in_neigh_idx = tree_inne.query(p_i, k=k_in)
            in_pts = inne_coords[in_neigh_idx]
            if in_pts.ndim == 1:
                in_pts = in_pts.reshape(1, 2)
            centroid_in = np.mean(in_pts, axis=0)
            v_in = centroid_in - p_i
        else:
            v_in = center_coords - p_i

        if np.dot(normal, v_in) > 0.0:
            normal = -normal

        normals[global_i] = normal

    return normals
