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
        SIIIA MATH: Soluciones de Ingeniería. México.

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

    # 2. Build spatial search trees (separating outer boundary flag=1 and island
    # boundary flag=2 when each group has >= 3 nodes so closely spaced islands
    # never contaminate outer shoreline tangents, and vice versa).
    boun_coords = p[boun_idx, :2]
    tree_boun_all = cKDTree(boun_coords)
    flag_trees = {}
    for flag_val in (1.0, 2.0):
        sub_idx = np.where(p[:, 2] == flag_val)[0]
        if len(sub_idx) >= 3:
            sub_coords = p[sub_idx, :2]
            flag_trees[flag_val] = (sub_idx, sub_coords, cKDTree(sub_coords))

    has_interior = len(inne_idx) > 0
    if has_interior:
        inne_coords = p[inne_idx, :2]
        tree_inne = cKDTree(inne_coords)
        k_in = min(len(inne_idx), max(1, min(3, n_interior_neighbors)))
    else:
        center_coords = np.mean(boun_coords, axis=0)

    # 3. Compute outward unit normal for each boundary node
    for global_i in boun_idx:
        p_i = p[global_i, :2]
        flag_i = float(p[global_i, 2])
        if flag_i in flag_trees:
            _, src_coords, src_tree = flag_trees[flag_i]
        else:
            src_coords, src_tree = boun_coords, tree_boun_all

        k_b = min(len(src_coords), max(2, n_boundary_neighbors + 1))

        # 3.1 Local boundary PCA frame (e1, e2) and sharp-corner / hairpin detection.
        # At corners (<= 90 deg) or narrow peninsula tips, all boundary neighbors lie
        # in a one-sided cone so PCA rotates the tangent by 90 deg. Using the mean
        # unit direction recovers the exact angle-bisector normal axis.
        _, neigh_local_idx = src_tree.query(p_i, k=k_b)
        neigh_pts = src_coords[neigh_local_idx]
        dx = neigh_pts - p_i

        cov = np.dot(dx.T, dx)
        _, eigenvectors = np.linalg.eigh(cov)
        e1 = eigenvectors[:, -1]
        e2 = np.array([-e1[1], e1[0]], dtype=np.float64)

        s = dx @ e1
        s_scale = float(np.max(np.abs(s)))
        dists_b = np.hypot(dx[:, 0], dx[:, 1])
        valid_b = dists_b > 1e-12
        is_sharp_corner = False
        normal = np.array([1.0, 0.0], dtype=np.float64)

        if int(np.sum(valid_b)) >= 2:
            unit_dirs = dx[valid_b] / dists_b[valid_b, None]
            mean_u = np.mean(unit_dirs, axis=0)
            mean_u_norm = float(np.linalg.norm(mean_u))
            one_sided = (s_scale > 1e-12) and (
                float(np.min(s)) >= -0.02 * s_scale or float(np.max(s)) <= 0.02 * s_scale
            )
            if (one_sided or mean_u_norm >= 0.68) and mean_u_norm > 1e-12:
                normal = mean_u / mean_u_norm
                is_sharp_corner = True

        # 3.2 On smooth boundary segments, refine the PCA tangent via local quadratic
        # curve fit q(s) = b*s + a*s^2 passing through p_i = (0, 0) to remove O(h)
        # tilt under asymmetric boundary spacing.
        if not is_sharp_corner:
            q = dx @ e2
            tangent = e1
            if s_scale > 1e-12 and np.min(s) < -0.05 * s_scale and np.max(s) > 0.05 * s_scale:
                sh = s / s_scale
                qh = q / s_scale
                s2 = float(np.dot(sh, sh))
                s3 = float(np.dot(sh, sh * sh))
                s4 = float(np.dot(sh * sh, sh * sh))
                det = s2 * s4 - s3 * s3
                if det > 1e-8 * (s2 * s4 + 1e-16):
                    r0 = float(np.dot(sh, qh))
                    r1 = float(np.dot(sh * sh, qh))
                    slope_b = (s4 * r0 - s3 * r1) / det
                    if abs(slope_b) <= 0.5:
                        cand = e1 + slope_b * e2
                        cand_norm = float(np.linalg.norm(cand))
                        if cand_norm > 1e-12:
                            tangent = cand / cand_norm

            normal = np.array([-tangent[1], tangent[0]], dtype=np.float64)
            norm_val = float(np.linalg.norm(normal))
            if norm_val > 1e-12:
                normal = normal / norm_val
            else:
                normal = np.array([1.0, 0.0], dtype=np.float64)

        # 3.3 Orient outward away from the nearest interior node (falling back to the
        # mean of the closest k_in interior nodes only when nearly tangential). Using
        # the nearest interior node avoids crossing narrow bays or peninsulas.
        if has_interior:
            _, in_neigh_idx = tree_inne.query(p_i, k=k_in)
            in_pts = inne_coords[in_neigh_idx]
            if in_pts.ndim == 1:
                in_pts = in_pts.reshape(1, 2)
            v1 = in_pts[0] - p_i
            d1 = float(np.linalg.norm(v1))
            if d1 > 1e-12 and abs(float(np.dot(normal, v1)) / d1) >= 0.15:
                v_in = v1
            else:
                v_in = np.mean(in_pts, axis=0) - p_i
        else:
            v_in = center_coords - p_i

        if float(np.dot(normal, v_in)) > 0.0:
            normal = -normal

        normals[global_i] = normal

    # 4. Local curve-coherence pass: flip any isolated boundary normal that opposes
    # both immediate same-flag neighbors (when those two neighbors agree) and stays
    # oriented away from the nearest interior node after flipping.
    if has_interior:
        for sub_idx, sub_coords, sub_tree in flag_trees.values():
            if len(sub_idx) < 4:
                continue
            for local_pos, global_i in enumerate(sub_idx):
                _, nb_loc = sub_tree.query(sub_coords[local_pos], k=3)
                nb_glob = sub_idx[nb_loc[1:3]]
                if float(np.dot(normals[nb_glob[0]], normals[nb_glob[1]])) > 0.3:
                    nb_sum = normals[nb_glob[0]] + normals[nb_glob[1]]
                    if float(np.dot(normals[global_i], nb_sum)) < -0.5:
                        _, loc1 = tree_inne.query(p[global_i, :2], k=1)
                        v1 = inne_coords[loc1] - p[global_i, :2]
                        if float(np.dot(-normals[global_i], v1)) <= 0.1 * float(np.linalg.norm(v1)):
                            normals[global_i] = -normals[global_i]

    return normals
