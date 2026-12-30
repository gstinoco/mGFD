"""
mGFD.spatial.normals - Automated Boundary Normal Estimation for Point Clouds

Overview:
    Geometric routine to estimate unit outward normal vectors for boundary nodes of 2D point clouds.
    Uses batched KD-tree queries and Numba-compiled local Principal Component Analysis (PCA) with
    local quadratic tangent refinement, sharp-corner angle-bisector fallback, and interior-centroid
    outward orientation.

Public API:
    estimate_cloud_normals      Estimate (m, 2) unit outward normal vectors for boundary nodes.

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
    December, 2026.
Last Modification:
    December, 2026.
"""

import math
from typing import Optional

import numba as nb
import numpy as np
from scipy.spatial import cKDTree


@nb.njit(cache=True, fastmath=True)
def _compute_normals_group_jit(
    p: np.ndarray,
    group_global_idx: np.ndarray,
    src_coords: np.ndarray,
    b_neigh_local: np.ndarray,
    has_interior: bool,
    inne_coords: np.ndarray,
    in_neigh_idx: np.ndarray,
    center_x: float,
    center_y: float,
    normals: np.ndarray,
) -> None:
    """
    Compute outward unit normals for one batch of boundary nodes via 2x2 PCA.

    Handles sharp-corner angle bisectors, smooth-arc local quadratic tangent
    refinement, and nearest-interior outward orientation across outer and island
    contours.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    group_global_idx : ndarray of int, shape (n_pts,)
        Global node indices of the boundary contour batch.
    src_coords : ndarray of float, shape (n_src, 2)
        Coordinates of the boundary search pool.
    b_neigh_local : ndarray of int, shape (n_pts, k_b)
        Local indices into ``src_coords`` for each node's boundary neighbors.
    has_interior : bool
        ``True`` when the cloud contains at least one interior node.
    inne_coords : ndarray of float, shape (n_in, 2)
        Coordinates of interior nodes.
    in_neigh_idx : ndarray of int, shape (n_pts, k_in)
        Indices into ``inne_coords`` for nearest interior neighbors.
    center_x : float
        Fallback reference x-coordinate used when no interior nodes exist.
    center_y : float
        Fallback reference y-coordinate used when no interior nodes exist.
    normals : ndarray of float, shape (m, 2)
        Output array of unit outward normal vectors updated in place.
    """
    n_pts = group_global_idx.shape[0]
    k_b = b_neigh_local.shape[1]
    k_in = in_neigh_idx.shape[1]

    for idx in range(n_pts):
        gi = group_global_idx[idx]
        px = p[gi, 0]
        py = p[gi, 1]

        # 1. Local 2x2 covariance matrix of boundary displacements around p_i
        c00 = 0.0
        c01 = 0.0
        c11 = 0.0
        valid_count = 0
        sum_ux = 0.0
        sum_uy = 0.0

        for j in range(k_b):
            loc = b_neigh_local[idx, j]
            dx = src_coords[loc, 0] - px
            dy = src_coords[loc, 1] - py
            c00 += dx * dx
            c01 += dx * dy
            c11 += dy * dy
            dist = math.hypot(dx, dy)
            if dist > 1e-12:
                valid_count += 1
                sum_ux += dx / dist
                sum_uy += dy / dist

        # Exact closed-form leading eigenvector e1 of symmetric 2x2 matrix [[c00, c01], [c01, c11]]
        diff = c00 - c11
        disc = math.hypot(diff, 2.0 * c01)
        if disc <= 1e-30:
            e1x = 1.0
            e1y = 0.0
        else:
            lam_max = 0.5 * (c00 + c11 + disc)
            v1x = lam_max - c11
            v1y = c01
            n1 = math.hypot(v1x, v1y)
            v2x = c01
            v2y = lam_max - c00
            n2 = math.hypot(v2x, v2y)
            if n1 >= n2 and n1 > 1e-30:
                e1x = v1x / n1
                e1y = v1y / n1
            elif n2 > 1e-30:
                e1x = v2x / n2
                e1y = v2y / n2
            else:
                e1x = 1.0
                e1y = 0.0
        e2x = -e1y
        e2y = e1x

        # 2. Sharp-corner / narrow peninsula detection along tangent coordinate s = dx . e1
        s_min = 1e300
        s_max = -1e300
        s_scale = 0.0
        for j in range(k_b):
            loc = b_neigh_local[idx, j]
            dx = src_coords[loc, 0] - px
            dy = src_coords[loc, 1] - py
            sj = dx * e1x + dy * e1y
            if sj < s_min:
                s_min = sj
            if sj > s_max:
                s_max = sj
            asj = abs(sj)
            if asj > s_scale:
                s_scale = asj

        is_sharp_corner = False
        nx = 1.0
        ny = 0.0

        if valid_count >= 2:
            mux = sum_ux / float(valid_count)
            muy = sum_uy / float(valid_count)
            mu_norm = math.hypot(mux, muy)
            one_sided = (s_scale > 1e-12) and (s_min >= -0.02 * s_scale or s_max <= 0.02 * s_scale)
            if (one_sided or mu_norm >= 0.68) and mu_norm > 1e-12:
                nx = mux / mu_norm
                ny = muy / mu_norm
                is_sharp_corner = True

        # 3. Fit local quadratic curve q(s) = b*s + a*s^2 on smooth arcs to cancel O(h) tilt
        if not is_sharp_corner:
            tx = e1x
            ty = e1y
            if s_scale > 1e-12 and s_min < -0.05 * s_scale and s_max > 0.05 * s_scale:
                inv_sc = 1.0 / s_scale
                s2 = 0.0
                s3 = 0.0
                s4 = 0.0
                r0 = 0.0
                r1 = 0.0
                for j in range(k_b):
                    loc = b_neigh_local[idx, j]
                    dx = src_coords[loc, 0] - px
                    dy = src_coords[loc, 1] - py
                    sh = (dx * e1x + dy * e1y) * inv_sc
                    qh = (dx * e2x + dy * e2y) * inv_sc
                    sh2 = sh * sh
                    s2 += sh2
                    s3 += sh2 * sh
                    s4 += sh2 * sh2
                    r0 += sh * qh
                    r1 += sh2 * qh
                det = s2 * s4 - s3 * s3
                if det > 1e-8 * (s2 * s4 + 1e-16):
                    slope_b = (s4 * r0 - s3 * r1) / det
                    if abs(slope_b) <= 0.5:
                        cx = e1x + slope_b * e2x
                        cy = e1y + slope_b * e2y
                        cn = math.hypot(cx, cy)
                        if cn > 1e-12:
                            tx = cx / cn
                            ty = cy / cn

            cand_nx = -ty
            cand_ny = tx
            nn = math.hypot(cand_nx, cand_ny)
            if nn > 1e-12:
                nx = cand_nx / nn
                ny = cand_ny / nn
            else:
                nx = 1.0
                ny = 0.0

        # 4. Orient strictly outward away from nearest interior node (or k_in interior centroid)
        if has_interior:
            i0 = in_neigh_idx[idx, 0]
            v1x = inne_coords[i0, 0] - px
            v1y = inne_coords[i0, 1] - py
            d1 = math.hypot(v1x, v1y)
            if d1 > 1e-12 and abs(nx * v1x + ny * v1y) / d1 >= 0.15:
                vin_x = v1x
                vin_y = v1y
            else:
                sx = 0.0
                sy = 0.0
                for j in range(k_in):
                    ij = in_neigh_idx[idx, j]
                    sx += inne_coords[ij, 0]
                    sy += inne_coords[ij, 1]
                vin_x = sx / float(k_in) - px
                vin_y = sy / float(k_in) - py
        else:
            vin_x = center_x - px
            vin_y = center_y - py

        if nx * vin_x + ny * vin_y > 0.0:
            nx = -nx
            ny = -ny

        normals[gi, 0] = nx
        normals[gi, 1] = ny


@nb.njit(cache=True, fastmath=True)
def _coherence_pass_jit(
    p: np.ndarray,
    sub_idx: np.ndarray,
    b_neigh_local: np.ndarray,
    inne_coords: np.ndarray,
    nearest_in_idx: np.ndarray,
    normals: np.ndarray,
) -> None:
    """
    Flip any isolated boundary normal opposing both immediate same-flag neighbors.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    sub_idx : ndarray of int, shape (n_sub,)
        Global node indices of the same-flag boundary contour.
    b_neigh_local : ndarray of int, shape (n_sub, k_q)
        Local neighbor indices within ``sub_idx`` ordered by distance.
    inne_coords : ndarray of float, shape (n_in, 2)
        Coordinates of interior nodes.
    nearest_in_idx : ndarray of int, shape (n_sub,)
        Index into ``inne_coords`` of the closest interior node per boundary point.
    normals : ndarray of float, shape (m, 2)
        Unit outward normal array updated in place.
    """
    n_sub = sub_idx.shape[0]
    for local_pos in range(n_sub):
        gi = sub_idx[local_pos]
        g0 = sub_idx[b_neigh_local[local_pos, 1]]
        g1 = sub_idx[b_neigh_local[local_pos, 2]]

        n0x = normals[g0, 0]
        n0y = normals[g0, 1]
        n1x = normals[g1, 0]
        n1y = normals[g1, 1]
        if n0x * n1x + n0y * n1y > 0.3:
            sx = n0x + n1x
            sy = n0y + n1y
            gx = normals[gi, 0]
            gy = normals[gi, 1]
            if gx * sx + gy * sy < -0.5:
                loc1 = nearest_in_idx[local_pos]
                v1x = inne_coords[loc1, 0] - p[gi, 0]
                v1y = inne_coords[loc1, 1] - p[gi, 1]
                if (-gx * v1x - gy * v1y) <= 0.1 * math.hypot(v1x, v1y):
                    normals[gi, 0] = -gx
                    normals[gi, 1] = -gy


def _as_2d_index(arr: np.ndarray, n_rows: int) -> np.ndarray:
    """
    Normalize SciPy ``cKDTree.query`` index output to contiguous 2D ``int64``.

    Parameters
    ----------
    arr : ndarray of int, shape (n_rows,) or (n_rows, k)
        Index array returned by ``cKDTree.query``.
    n_rows : int
        Number of query points corresponding to the leading dimension.

    Returns
    -------
    idx : ndarray of int, shape (n_rows, k)
        Contiguous 2D ``int64`` neighbor index array.
    """
    idx = np.asarray(arr, dtype=np.int64)
    if idx.ndim == 1:
        return np.ascontiguousarray(idx.reshape(n_rows, 1))
    return np.ascontiguousarray(idx)


def estimate_cloud_normals(
    p: np.ndarray,
    n_boundary_neighbors: int = 4,
    n_interior_neighbors: int = 6,
    boundary_components: Optional[np.ndarray] = None,
) -> np.ndarray:
    """
    Estimate unit outward normal vectors for boundary nodes of a 2D cloud.

    For each boundary node (``flag`` 1 or 2), fits a local tangent line via PCA
    over its nearest boundary neighbors on the same boundary component and
    orients the perpendicular unit normal away from the local interior centroid.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    n_boundary_neighbors : int, default=4
        Number of neighboring boundary points used for local PCA.
    n_interior_neighbors : int, default=6
        Number of interior neighbors used to orient the normal outward.
    boundary_components : ndarray of int, shape (m,), optional
        Optional per-node boundary component identifier (such as CSV ``region``
        IDs) so close outer and island contours never share tangent neighbors.

    Returns
    -------
    normals : ndarray of float, shape (m, 2)
        Unit outward normal vectors (zero on interior nodes).
    """
    # 1. Input validation
    if not isinstance(p, np.ndarray) or p.ndim != 2 or p.shape[1] < 3:
        raise ValueError("Point cloud 'p' must be a 2D numpy array with shape (m, 3).")

    # 2. Variable initialization
    p_arr = np.ascontiguousarray(p, dtype=np.float64)
    m = p_arr.shape[0]
    normals = np.zeros((m, 2), dtype=np.float64)
    boun_idx = np.where((p_arr[:, 2] == 1) | (p_arr[:, 2] == 2))[0].astype(np.int64)
    inne_idx = np.where(p_arr[:, 2] == 0)[0]

    if len(boun_idx) == 0:
        return normals

    # 3. Build per-component boundary search trees so close outer and island
    # contours (or distinct islands) never contaminate each other's tangents.
    boun_coords = np.ascontiguousarray(p_arr[boun_idx, :2])
    tree_boun_all = cKDTree(boun_coords)
    flag_trees = {}
    if boundary_components is not None and len(boundary_components) == m:
        comp_arr = np.asarray(boundary_components)
        boun_comps = comp_arr[boun_idx]
        for comp_val in np.unique(boun_comps):
            sub_idx = boun_idx[boun_comps == comp_val].astype(np.int64)
            if len(sub_idx) >= 3:
                sub_coords = np.ascontiguousarray(p_arr[sub_idx, :2])
                flag_trees[("comp", int(comp_val))] = (sub_idx, sub_coords, cKDTree(sub_coords))
    else:
        outer_idx = np.where(p_arr[:, 2] == 1)[0].astype(np.int64)
        if len(outer_idx) >= 3:
            outer_coords = np.ascontiguousarray(p_arr[outer_idx, :2])
            flag_trees[("flag", 1)] = (outer_idx, outer_coords, cKDTree(outer_coords))

        island_idx = np.where(p_arr[:, 2] == 2)[0].astype(np.int64)
        if len(island_idx) >= 6:
            from mGFD.utils.core_utils import _extract_boundary_loops

            isl_labels, _ = _extract_boundary_loops(p_arr[island_idx, :2], min_loop=3)
            for lbl in np.unique(isl_labels):
                sub_idx = island_idx[isl_labels == lbl].astype(np.int64)
                if len(sub_idx) >= 3:
                    sub_coords = np.ascontiguousarray(p_arr[sub_idx, :2])
                    flag_trees[("isl", int(lbl))] = (sub_idx, sub_coords, cKDTree(sub_coords))
        elif len(island_idx) >= 3:
            isl_coords = np.ascontiguousarray(p_arr[island_idx, :2])
            flag_trees[("flag", 2)] = (island_idx, isl_coords, cKDTree(isl_coords))

    has_interior = len(inne_idx) > 0
    if has_interior:
        inne_coords = np.ascontiguousarray(p_arr[inne_idx, :2])
        tree_inne = cKDTree(inne_coords)
        k_in = min(len(inne_idx), max(1, min(3, n_interior_neighbors)))
        w_in = -1 if len(boun_idx) >= 2000 else 1
        _, in_all_raw = tree_inne.query(boun_coords, k=k_in, workers=w_in)
        in_all_idx = _as_2d_index(in_all_raw, len(boun_idx))
        center_x = 0.0
        center_y = 0.0
    else:
        inne_coords = np.zeros((1, 2), dtype=np.float64)
        in_all_idx = np.zeros((len(boun_idx), 1), dtype=np.int64)
        center_x = float(np.mean(boun_coords[:, 0]))
        center_y = float(np.mean(boun_coords[:, 1]))

    # Map global node index -> row position inside boun_idx / in_all_idx
    boun_pos = np.full(m, -1, dtype=np.int64)
    boun_pos[boun_idx] = np.arange(len(boun_idx), dtype=np.int64)

    # 4. Compute outward unit normals per boundary contour group using batched KD-tree queries
    handled = np.zeros(len(boun_idx), dtype=bool)
    group_b_neighbors = {}
    for flag_val, (sub_idx, sub_coords, sub_tree) in flag_trees.items():
        k_b = min(len(sub_coords), max(2, n_boundary_neighbors + 1))
        k_query = max(k_b, 3) if len(sub_coords) >= 4 else k_b
        w_sub = -1 if len(sub_idx) >= 2000 else 1
        _, b_raw = sub_tree.query(sub_coords, k=k_query, workers=w_sub)
        b_all = _as_2d_index(b_raw, len(sub_idx))
        group_b_neighbors[flag_val] = b_all

        pos_sub = boun_pos[sub_idx]
        handled[pos_sub] = True
        in_sub = np.ascontiguousarray(in_all_idx[pos_sub])
        _compute_normals_group_jit(
            p_arr,
            sub_idx,
            sub_coords,
            np.ascontiguousarray(b_all[:, :k_b]),
            has_interior,
            inne_coords,
            in_sub,
            center_x,
            center_y,
            normals,
        )

    # Handle any rare flag group with < 3 boundary points via the combined boundary tree
    if not np.all(handled):
        rem_pos = np.where(~handled)[0]
        rem_global = boun_idx[rem_pos]
        k_b = min(len(boun_coords), max(2, n_boundary_neighbors + 1))
        w_rem = -1 if len(rem_global) >= 2000 else 1
        _, b_raw = tree_boun_all.query(boun_coords[rem_pos], k=k_b, workers=w_rem)
        b_rem = _as_2d_index(b_raw, len(rem_global))
        in_rem = np.ascontiguousarray(in_all_idx[rem_pos])
        _compute_normals_group_jit(
            p_arr,
            rem_global,
            boun_coords,
            b_rem,
            has_interior,
            inne_coords,
            in_rem,
            center_x,
            center_y,
            normals,
        )

    # 5. Local curve-coherence pass reusing the pre-queried boundary and nearest-interior indices
    if has_interior:
        for flag_val, (sub_idx, _, _) in flag_trees.items():
            if len(sub_idx) < 4:
                continue
            pos_sub = boun_pos[sub_idx]
            nearest_in = np.ascontiguousarray(in_all_idx[pos_sub, 0])
            _coherence_pass_jit(
                p_arr,
                sub_idx,
                group_b_neighbors[flag_val],
                inne_coords,
                nearest_in,
                normals,
            )

    return normals
