"""
Neighbors - Neighbor search utilities for 2D point clouds

Overview:
    Helper routines to build neighbor lists (vec) for a 2D point cloud used by the mGFD solvers.
    Two main workflows are provided:
    - Quadrant-balanced neighbor selection to stabilize stencils (compute_neighbors / find_neighbors_balanced)
    - Upwind-biased neighbor selection for advection-dominated problems (compute_upwind_neighbors / find_neighbors_adv)

Data conventions:
    p       (m, 3) ndarray
            Point cloud with columns [x, y, flag].
    vec     (m, nvec) ndarray[int]
            Neighbor list. Each row contains neighbor indices; unused slots are padded with -1.
    nvec    int
            Maximum number of neighbors stored per node.
    dist    float
            Search radius used to collect candidate neighbors.
    a, b    float
            Advection direction components for upwind selection (vector (a, b)).

Public API:
    compute_neighbors                   Convenience wrapper: computes radius and builds quadrant-balanced vec.
    compute_upwind_neighbors            Convenience wrapper: computes radius and builds upwind vec.
    compute_node_spacing                Compute characteristic spatial node spacing (h_min, h_avg) for a 2D point cloud.
    find_distances                      Compute a characteristic spacing and convert it to a search radius.
    find_neighbors_balanced             Build quadrant-balanced neighbor list for stencil stability.
    find_neighbors_adv                  Build upwind-biased neighbor list using KDTree candidates.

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
    May, 2024.
Last Modification:
    December, 2026.
"""

from typing import Optional, Tuple

import numba as nb
import numpy as np
from scipy.spatial import KDTree


@nb.njit(cache=True, fastmath=True)
def _check_stencil_condition_jit(dx: np.ndarray, dy: np.ndarray) -> float:
    """
    _check_stencil_condition_jit
    Numba JIT-compiled helper to compute the condition number of the local geometric matrix.

    Input:
        dx          n x 1           ndarray         x-offsets of the selected neighbors.
        dy          n x 1           ndarray         y-offsets of the selected neighbors.

    Output:
        cond                        float           Condition number of the M^T M geometric matrix.
    """
    # 1. Variable initialization
    n = len(dx)
    if n < 5:
        return np.inf

    a = 0.0
    b = 0.0
    c = 0.0

    # 2. Covariance matrix computation
    for j in range(n):
        a += dx[j] * dx[j]
        b += dx[j] * dy[j]
        c += dy[j] * dy[j]

    T = a + c
    D = a * c - b * b

    if D <= 0.0:
        return np.inf

    # 3. Eigenvalues and condition number
    sqrt_disc = np.sqrt(max(0.0, T * T - 4 * D))
    L1 = (T + sqrt_disc) / 2.0
    L2 = (T - sqrt_disc) / 2.0

    if L2 <= 1e-14 * L1:
        return np.inf

    return L1 / L2


@nb.njit(cache=True, fastmath=True, parallel=True)
def _find_neighbors_balanced_jit(
    p: np.ndarray,
    indices: np.ndarray,
    distances: np.ndarray,
    dist: float,
    m: int,
    nvec: int,
    target_per_quad: int,
    min_neighbors: int = 9,
) -> np.ndarray:
    """
    _find_neighbors_balanced_jit
    Numba JIT-compiled helper to extract quadrant-balanced and condition-aware neighbors.

    Input:
        p               m x 3       ndarray         Array with the coordinates of the nodes and the boundary flag.
        indices         m x k       ndarray         Array with neighbor indices from KDTree query.
        distances       m x k       ndarray         Array with neighbor distances from KDTree query.
        dist                        float           Search radius.
        m                           int             Total number of nodes.
        nvec                        int             Maximum number of neighbors per node.
        target_per_quad             int             Number of neighbors to attempt extracting per quadrant.
        min_neighbors               int             Minimum neighbor count before early stopping on condition < 100.

    Output:
        vec             m x nvec    ndarray         Array with the correspondence of the neighbors of each node.
    """
    vec = np.zeros((m, nvec), dtype=np.int64) - 1
    max_cand = indices.shape[1]

    for i in nb.prange(m):  # type: ignore
        cand = np.zeros(max_cand, dtype=np.int64)
        dist_c = np.zeros(max_cand, dtype=np.float64)
        cand_count = 0

        for j in range(1, max_cand):
            idx = indices[i, j]
            d = distances[i, j]

            if idx >= 0 and idx < m and d <= 5.0 * dist:
                cand[cand_count] = idx
                dist_c[cand_count] = d
                cand_count += 1

        if cand_count > 0:
            q1 = np.zeros(cand_count, dtype=np.int64)
            q2 = np.zeros(cand_count, dtype=np.int64)
            q3 = np.zeros(cand_count, dtype=np.int64)
            q4 = np.zeros(cand_count, dtype=np.int64)
            q1_c, q2_c, q3_c, q4_c = 0, 0, 0, 0

            for j in range(cand_count):
                idx = cand[j]
                dx = p[idx, 0] - p[i, 0]
                dy = p[idx, 1] - p[i, 1]

                if dx >= 0 and dy >= 0:
                    q1[q1_c] = idx
                    q1_c += 1
                elif dx < 0 and dy >= 0:
                    q2[q2_c] = idx
                    q2_c += 1
                elif dx < 0 and dy < 0:
                    q3[q3_c] = idx
                    q3_c += 1
                else:
                    q4[q4_c] = idx
                    q4_c += 1

            selected = np.zeros(nvec, dtype=np.int64) - 1
            sel_c = 0
            q_idx = np.zeros(4, dtype=np.int64)
            q_lens = np.array([q1_c, q2_c, q3_c, q4_c], dtype=np.int64)

            condition = 1e6
            dx_arr = np.zeros(nvec, dtype=np.float64)
            dy_arr = np.zeros(nvec, dtype=np.float64)

            while sel_c < nvec:
                added_any = False

                for quad in range(4):
                    if q_idx[quad] < q_lens[quad]:
                        if quad == 0:
                            idx = q1[q_idx[quad]]
                        elif quad == 1:
                            idx = q2[q_idx[quad]]
                        elif quad == 2:
                            idx = q3[q_idx[quad]]
                        else:
                            idx = q4[q_idx[quad]]

                        selected[sel_c] = idx
                        sel_c += 1
                        q_idx[quad] += 1
                        added_any = True

                        if sel_c >= nvec:
                            break

                        if sel_c >= min_neighbors:
                            for k in range(sel_c):
                                dx_arr[k] = p[selected[k], 0] - p[i, 0]
                                dy_arr[k] = p[selected[k], 1] - p[i, 1]
                            condition = _check_stencil_condition_jit(dx_arr[:sel_c], dy_arr[:sel_c])
                            if condition < 100.0:
                                break

                if sel_c >= min_neighbors and condition < 100.0:
                    break

                if not added_any:
                    break

            # 3. Transfer to final vec array
            for j in range(sel_c):
                vec[i, j] = selected[j]

    return vec


@nb.njit(cache=True, fastmath=True, parallel=True)
def _find_neighbors_adv_jit(
    p: np.ndarray,
    indices: np.ndarray,
    distances: np.ndarray,
    a: float,
    b: float,
    tol: float,
    m: int,
    nvec: int,
) -> np.ndarray:
    """
    _find_neighbors_adv_jit
    Numba JIT-compiled helper to extract upwind-biased neighbors from KDTree candidate pool.

    Input:
        p           m x 3           ndarray         Array with the coordinates of the nodes and the boundary flag.
        indices     m x k           ndarray         Array with neighbor indices from KDTree query.
        distances   m x k           ndarray         Array with neighbor distances from KDTree query.
        a, b                        float           Advection direction components.
        tol                         float           Tolerance for upwind dot product.
        m                           int             Total number of nodes.
        nvec                        int             Maximum number of neighbors per node.

    Output:
        vec         m x nvec        ndarray         Array with the correspondence of the neighbors of each node.
    """
    vec = np.zeros((m, nvec), dtype=np.int64) - 1
    max_cand = indices.shape[1]

    for i in nb.prange(m):  # type: ignore
        cand = np.zeros(max_cand, dtype=np.int64)
        dist_c = np.zeros(max_cand, dtype=np.float64)
        cand_count = 0

        for j in range(1, max_cand):
            idx = indices[i, j]
            d = distances[i, j]

            if idx >= 0 and idx < m and d < 1e10:
                cand[cand_count] = idx
                dist_c[cand_count] = d
                cand_count += 1

        if cand_count > 0:
            for j in range(cand_count):
                for k in range(0, cand_count - j - 1):
                    if dist_c[k] > dist_c[k + 1]:
                        tmp_d = dist_c[k]
                        dist_c[k] = dist_c[k + 1]
                        dist_c[k + 1] = tmp_d
                        tmp_idx = cand[k]
                        cand[k] = cand[k + 1]
                        cand[k + 1] = tmp_idx

            up = np.zeros(cand_count, dtype=np.int64)
            dn = np.zeros(cand_count, dtype=np.int64)
            up_c, dn_c = 0, 0

            for j in range(cand_count):
                idx = cand[j]
                dx = p[idx, 0] - p[i, 0]
                dy = p[idx, 1] - p[i, 1]

                if dx * a + dy * b <= tol:
                    up[up_c] = idx
                    up_c += 1
                else:
                    dn[dn_c] = idx
                    dn_c += 1

            if up_c >= nvec:
                for j in range(nvec):
                    vec[i, j] = up[j]
            else:
                for j in range(up_c):
                    vec[i, j] = up[j]

                rem = nvec - up_c
                take_dn = min(rem, dn_c)

                for j in range(take_dn):
                    vec[i, up_c + j] = dn[j]

    return vec


def compute_neighbors(p: np.ndarray, nvec: int, min_neighbors: int = 9) -> np.ndarray:
    """
    compute_neighbors
    Convenience function to build the neighbor list vec for a point cloud.

    This wrapper computes a characteristic search radius dist from the point distribution (KDTree-based)
    and then calls find_neighbors_balanced().

    Input:
        p               m x 3       ndarray         Array with the coordinates of the nodes and the boundary flag.
        nvec                        int             Maximum number of neighbors for each node.
        min_neighbors               int             Minimum neighbors before dynamic early stopping (default: 9).

    Output:
        vec             m x nvec    ndarray         Array with the correspondence of the neighbors of each node.
    """
    # 1. Estimate search radius
    dist = find_distances(p)

    # 2. Search radius scaling
    if nvec > 12:
        dist = dist * np.sqrt(nvec / 12.0)

    # 3. Neighbor search
    vec = find_neighbors_balanced(p, dist, nvec, min_neighbors=min_neighbors)

    return vec


def compute_upwind_neighbors(p: np.ndarray, a: float, b: float, nvec: int) -> np.ndarray:
    """
    compute_upwind_neighbors
    Convenience function to build an upwind-biased neighbor list for a point cloud.

    This wrapper computes a characteristic search radius dist and then calls find_neighbors_adv(), which
    selects neighbors preferentially in the upwind direction defined by (a, b).

    Input:
        p           m x 3           ndarray         Array with the coordinates of the nodes and the boundary flag.
        a, b                        float           Advection direction components.
        nvec                        int             Maximum number of neighbors for each node.

    Output:
        vec         m x nvec        ndarray         Array with the correspondence of the neighbors of each node.
    """
    dist = find_distances(p)

    # 2. Search radius scaling
    if nvec > 12:
        dist = dist * np.sqrt(nvec / 12.0)

    # 3. Upwind neighbor search
    vec = find_neighbors_adv(p, dist, a, b, nvec)

    return vec


def find_distances(p: np.ndarray) -> float:
    """
    find_distances
    Estimate a characteristic spacing from the point cloud and convert it to a search radius dist.

    The output dist is defined as (3/2) times the maximum nearest-neighbor distance.
    This provides a radius that tends to include a small neighborhood around each
    point even under moderate spacing non-uniformity.

    Input:
        p           m x 3           ndarray         Array with the coordinates of the nodes and the boundary flag.

    Output:
        dist                        float           Search radius used to collect candidate neighbors.
    """
    # 1. KDTree-based search
    tree = KDTree(p[:, :2])
    distances, _ = tree.query(p[:, :2], k=2, workers=-1)
    min_distances = distances[:, 1]
    dist = (3 / 2) * float(np.max(min_distances))

    return dist


def find_neighbors_balanced(
    p: np.ndarray, dist: float, nvec: int, min_neighbors: int = 9
) -> np.ndarray:
    """
    find_neighbors_balanced
    Find up to nvec neighbors for each point with a balanced spatial distribution by
    attempting to select an equal number of neighbors from each of the 4 geometric quadrants.

    Input:
        p               m x 3       ndarray         Array with the coordinates of the nodes and the boundary flag.
        dist                        float           Search radius.
        nvec                        int             Maximum number of neighbors.
        min_neighbors               int             Minimum neighbors before dynamic early stopping (default: 9).

    Output:
        vec             m x nvec    ndarray         Array with the correspondence of the neighbors of each node.
    """
    # 1. Variable initialization
    m = int(p.shape[0])

    if m == 0 or nvec <= 0:
        return np.zeros((m, nvec), dtype=np.int64) - 1

    # 2. KDTree vectorized candidate pool query
    eff_min = max(5, min(int(min_neighbors), int(nvec)))
    k_cand = min(m, max(10 * nvec, 4 * eff_min))
    tree = KDTree(p[:, :2])
    distances, indices = tree.query(p[:, :2], k=k_cand, workers=-1)

    if k_cand == 1:
        distances = distances.reshape(-1, 1)
        indices = indices.reshape(-1, 1)

    target_per_quad = min(3, int(np.ceil(nvec / 4.0)))

    # 3. JIT-accelerated quadrant-balanced selection
    vec = _find_neighbors_balanced_jit(
        np.asarray(p, dtype=np.float64), indices, distances, dist, m, nvec, target_per_quad, eff_min
    )

    # 4. Guarantee interior coupling for boundary nodes (essential for Neumann/derivative stencils)
    boun_mask = p[:, 2] != 0
    inner_mask = p[:, 2] == 0
    if np.any(boun_mask) and np.any(inner_mask):
        boun_idx = np.where(boun_mask)[0]
        vec_boun = vec[boun_idx]
        valid_mask = vec_boun >= 0
        boun_flags = np.ones_like(vec_boun, dtype=np.float64)
        boun_flags[valid_mask] = p[vec_boun[valid_mask], 2]
        has_inner = np.any((boun_flags == 0.0) & valid_mask, axis=1)
        missing_boun = boun_idx[~has_inner]

        if len(missing_boun) > 0:
            inner_idx = np.where(inner_mask)[0]
            inner_tree = KDTree(p[inner_idx, :2])
            k_inject = min(3, max(1, nvec // 4))
            _, near_inner_rel = inner_tree.query(p[missing_boun, :2], k=k_inject)

            if k_inject == 1:
                near_inner_rel = near_inner_rel[:, None]

            near_inner_global = inner_idx[near_inner_rel]

            for row_idx, node_i in enumerate(missing_boun):
                empty_slots = [s for s in range(nvec) if vec[node_i, s] == -1]
                for s_idx, in_node in enumerate(near_inner_global[row_idx]):
                    if s_idx < len(empty_slots):
                        vec[node_i, empty_slots[s_idx]] = in_node
                    else:
                        vec[node_i, nvec - 1 - s_idx] = in_node

    return vec


def find_neighbors_adv(p: np.ndarray, dist: float, a: float, b: float, nvec: int) -> np.ndarray:
    """
    find_neighbors_adv
    Find up to nvec neighbors per node with an upwind preference for direction (a, b).

    The procedure collects a set of KDTree candidate neighbors for each node, sorts them by distance,
    then splits them into upwind (dx*a + dy*b <= tol) and downwind groups. Upwind candidates are taken
    first, and remaining slots are filled with downwind candidates.

    Input:
        p           m x 3           ndarray         Array with the coordinates of the nodes and the boundary flag.
        dist                        float           Search radius.
        a, b                        float           Advection direction components.
        nvec                        int             Maximum number of neighbors.

    Output:
        vec         m x nvec        ndarray         Array with the correspondence of the neighbors of each node.
    """
    # 1. Variable initialization
    m = int(p.shape[0])

    if m == 0 or nvec <= 0:
        return np.zeros((m, nvec), dtype=np.int64) - 1

    # 2. Advection direction magnitude
    speed = float(np.hypot(a, b))

    if not np.isfinite(speed) or speed == 0.0:
        dist0 = find_distances(p)
        return find_neighbors_balanced(p, dist0, nvec)

    # 3. KDTree vectorized candidate query
    k = min(m, max(nvec + 1, 128, 40 * nvec))
    tree = KDTree(p[:, :2])
    distances, indices = tree.query(p[:, :2], k=k, workers=-1)

    if k == 1:
        distances = distances.reshape(-1, 1)
        indices = indices.reshape(-1, 1)

    tol = 1e-14 * speed

    # 4. JIT-accelerated upwind filtering and selection
    vec = _find_neighbors_adv_jit(
        np.asarray(p, dtype=np.float64), indices, distances, a, b, tol, m, nvec
    )

    return vec


def compute_node_spacing(p: np.ndarray, vec: Optional[np.ndarray] = None) -> Tuple[float, float]:
    """
    compute_node_spacing
    Compute characteristic spatial node spacing (h_min, h_avg) for a 2D point cloud.

    Input:
        p           m x 3           ndarray         Point cloud array [x, y, flag].
        vec         m x nvec        ndarray         Cached neighbor matrix (optional).

    Output:
        h_min                       float           Minimum spatial step between neighbor nodes.
        h_avg                       float           Average spatial step between neighbor nodes.
    """
    tree = KDTree(p[:, :2])
    distances, _ = tree.query(p[:, :2], k=2, workers=-1)
    min_dists = distances[:, 1]
    h_min = float(np.min(min_dists))
    h_avg = float(np.mean(min_dists))
    return h_min, h_avg
