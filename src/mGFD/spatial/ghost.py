"""
mGFD.spatial.ghost - Ghost-Node Neumann Stencils with Algebraic Elimination

Overview:
    Eliminates a virtual exterior ghost node p_i* = p_i + h_i n_i along the
    outward unit normal at each Neumann boundary node without enlarging the
    global sparse operator matrix K (m x m). Both the PDE operator L and the
    outward normal derivative du/dn are discretized on the augmented star
    {p_i*} U S_i using the same row-scaled, parameter-free Taylor SVD solver
    used in the interior, with batched KD-tree queries, parallel Numba JIT
    stencil assembly, and direct CSR row splicing (zero LIL conversion).

Public API:
    supports_ghost_neumann      Check whether an operator supports ghost-node Neumann rows.
    apply_ghost_neumann         Replace Neumann boundary rows with ghost-eliminated PDE rows.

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
from typing import Optional, Tuple

import numba as nb
import numpy as np
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree

from mGFD.spatial.stencils import (
    _parse_spatial_order,
    _solve_high_order_stencil_jit,
    _solve_taylor_stencil_jit,
)

# Stability bounds for ghost-eliminated PDE rows and rare algebraic flux fallbacks.
GHOST_LEBESGUE_MAX: float = 2.5
GHOST_BOUNDARY_RATIO_MAX: float = 0.85
GHOST_INTERIOR_NEUMANN_LEBESGUE_MAX: float = 2.5
GHOST_FALLBACK_INTERIOR_LEBESGUE_MAX: float = 1.5
GHOST_FALLBACK_DEG2_LEBESGUE_MAX: float = 3.5
GHOST_FALLBACK_DEG1_LEBESGUE_MAX: float = 5.0


def supports_ghost_neumann(L: np.ndarray) -> bool:
    """
    Return ``True`` when the differential operator contains a second-order diffusive term.

    Ghost-node elimination requires coupling a second-order PDE operator ``L``
    with the first-order Neumann normal flux ``du/dn = g_N``. Purely first-order
    advective operators fall back to standard directional flux rows.

    Parameters
    ----------
    L : ndarray of float, shape (k,)
        Differential operator coefficient vector (5, 6, 14, or 15 entries).

    Returns
    -------
    supported : bool
        ``True`` if ``L[2] + L[4]`` is nonzero.
    """
    L_flat = np.asarray(L, dtype=np.float64).ravel()
    if L_flat.size < 5:
        return False
    return abs(float(L_flat[2] + L_flat[4])) > 1e-15


@nb.njit(cache=True, fastmath=True)
def _dedup_sort_by_dist_jit(
    p: np.ndarray,
    px: float,
    py: float,
    raw_ids: np.ndarray,
    n_raw: int,
    max_out: int,
) -> Tuple[np.ndarray, np.ndarray, int]:
    """
    Deduplicate small candidate node lists and sort by ascending distance to ``(px, py)``.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    px : float
        Central node x-coordinate.
    py : float
        Central node y-coordinate.
    raw_ids : ndarray of int, shape (n_raw,)
        Unsorted candidate global node indices.
    n_raw : int
        Number of valid entries in ``raw_ids``.
    max_out : int
        Maximum number of sorted unique candidates to return.

    Returns
    -------
    uniq : ndarray of int, shape (n_keep,)
        Deduplicated candidate indices ordered by ascending distance.
    dists : ndarray of float, shape (n_keep,)
        Euclidean distances from ``(px, py)`` matching ``uniq``.
    n_keep : int
        Number of retained candidates (at most ``max_out``).
    """
    # 1. Deduplicate candidate indices and compute Euclidean distances
    uniq = np.empty(n_raw, dtype=np.int64)
    dists = np.empty(n_raw, dtype=np.float64)
    n_u = 0
    for k in range(n_raw):
        cid = raw_ids[k]
        seen = False
        for j in range(n_u):
            if uniq[j] == cid:
                seen = True
                break
        if not seen:
            uniq[n_u] = cid
            dists[n_u] = math.hypot(p[cid, 0] - px, p[cid, 1] - py)
            n_u += 1

    # 2. Insertion sort unique candidates by ascending distance (<= 36 items)
    for a in range(1, n_u):
        key_id = uniq[a]
        key_d = dists[a]
        b = a - 1
        while b >= 0 and (dists[b] > key_d or (dists[b] == key_d and uniq[b] > key_id)):
            uniq[b + 1] = uniq[b]
            dists[b + 1] = dists[b]
            b -= 1
        uniq[b + 1] = key_id
        dists[b + 1] = key_d

    # 3. Truncate sorted candidates to max_out entries
    n_keep = n_u if n_u < max_out else max_out
    return uniq[:n_keep], dists[:n_keep], n_keep


@nb.njit(cache=True, fastmath=True)
def _try_ghost_star_jit(
    p: np.ndarray,
    i: int,
    nx: float,
    ny: float,
    bc_types: np.ndarray,
    L_arr: np.ndarray,
    L_n: np.ndarray,
    reaction: float,
    lap_sign: float,
    nbrs: np.ndarray,
    m_real: int,
    h_ref: float,
    max_deg: int,
    leb_cap: float,
    bnd_cap: float,
    out_cols_row: np.ndarray,
    out_vals_row: np.ndarray,
) -> Tuple[bool, int, float]:
    """
    Attempt ghost-node elimination on one candidate star and write to row buffers.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    i : int
        Global index of the target Neumann boundary node.
    nx : float
        Outward unit normal x-component at node ``i``.
    ny : float
        Outward unit normal y-component at node ``i``.
    bc_types : ndarray of int32, shape (m,)
        Per-node BC flags (``0`` interior, ``1`` Dirichlet, ``2`` Neumann).
    L_arr : ndarray of float, shape (k,)
        Differential operator coefficient vector.
    L_n : ndarray of float, shape (5,)
        Normal-derivative operator vector ``[nx, ny, 0, 0, 0]``.
    reaction : float
        Zero-order reaction coefficient added to the diagonal entry.
    lap_sign : float
        Sign indicator ``L_arr[2] + L_arr[4]`` of the diffusive part.
    nbrs : ndarray of int, shape (m_real,)
        Candidate neighbor global indices sorted by ascending distance.
    m_real : int
        Number of real cloud neighbors in ``nbrs``.
    h_ref : float
        Reference ghost-node step length along ``(nx, ny)``.
    max_deg : int
        Highest Taylor polynomial degree attempted (``3`` or ``4``).
    leb_cap : float
        Maximum allowed total Lebesgue ratio for the eliminated row.
    bnd_cap : float
        Maximum allowed ratio of Neumann-neighbor coefficient sum to ``|w_0|``.
    out_cols_row : ndarray of int, shape (max_width,)
        Output column-index buffer for node ``i`` updated in place.
    out_vals_row : ndarray of float, shape (max_width,)
        Output stencil-value buffer for node ``i`` updated in place.

    Returns
    -------
    ok : bool
        ``True`` when a stable ghost-eliminated stencil was written.
    row_len : int
        Number of nonzero entries written to ``out_cols_row`` and ``out_vals_row``.
    ratio : float
        Flux coupling factor ``g_ghost / a_ghost`` (``0.0`` on failure).
    """
    if m_real < 5 or h_ref <= 1e-14:
        return False, 0, 0.0

    px = p[i, 0]
    py = p[i, 1]
    dx_aug = np.empty(m_real + 1, dtype=np.float64)
    dy_aug = np.empty(m_real + 1, dtype=np.float64)
    for j in range(m_real):
        nb_j = nbrs[j]
        dx_aug[j + 1] = p[nb_j, 0] - px
        dy_aug[j + 1] = p[nb_j, 1] - py

    for hm_idx in range(2):
        h_i = h_ref if hm_idx == 0 else (0.65 * h_ref)
        dx_aug[0] = h_i * nx
        dy_aug[0] = h_i * ny

        for deg in range(max_deg, 1, -1):
            k_need = 14 if deg == 4 else (9 if deg == 3 else 5)
            k_target = 20 if deg == 4 else (14 if deg == 3 else 9)
            k_compact = m_real if m_real < k_target else k_target
            n_sizes = 1 if k_compact == m_real else 2

            for sz_i in range(n_sizes):
                k_use = k_compact if sz_i == 0 else m_real
                if k_use < k_need:
                    continue
                dx_s = dx_aug[: k_use + 1]
                dy_s = dy_aug[: k_use + 1]

                g_c, ok_g = _solve_taylor_stencil_jit(dx_s, dy_s, L_arr, deg)
                if not ok_g:
                    continue
                a_c, ok_a = _solve_taylor_stencil_jit(dx_s, dy_s, L_n, deg)
                if not ok_a:
                    continue

                # 1. Physical flux signs on ghost node along +n_i
                a_ghost = a_c[0]
                g_ghost = g_c[0]
                if a_ghost <= 1e-12:
                    continue
                if lap_sign > 0.0 and g_ghost <= 1e-12:
                    continue
                if lap_sign < 0.0 and g_ghost >= -1e-12:
                    continue

                # 2. Algebraic elimination of u(p_i*) = (g_N - a_0 u_i - a_real . u) / a_ghost
                g_sum = 0.0
                a_sum = 0.0
                for j in range(k_use + 1):
                    g_sum += g_c[j]
                    a_sum += a_c[j]
                ratio = g_ghost / a_ghost
                w0_diff = -g_sum + ratio * a_sum

                if lap_sign > 0.0 and w0_diff >= -1e-12:
                    continue
                if lap_sign < 0.0 and w0_diff <= 1e-12:
                    continue

                # 3. Total Lebesgue bound and Gershgorin dominance on Neumann subblock
                abs_w0 = abs(w0_diff)
                abs_sum = 0.0
                neu_abs_sum = 0.0
                for j in range(k_use):
                    wj = g_c[j + 1] - ratio * a_c[j + 1]
                    awj = abs(wj)
                    abs_sum += awj
                    if bc_types[nbrs[j]] == 2:
                        neu_abs_sum += awj

                if abs_sum / abs_w0 > leb_cap:
                    continue
                if neu_abs_sum > 0.0 and (neu_abs_sum / abs_w0 > bnd_cap):
                    continue

                out_cols_row[0] = i
                out_vals_row[0] = w0_diff + reaction
                for j in range(k_use):
                    out_cols_row[j + 1] = nbrs[j]
                    out_vals_row[j + 1] = g_c[j + 1] - ratio * a_c[j + 1]
                return True, k_use + 1, ratio

    return False, 0, 0.0


@nb.njit(cache=True, fastmath=True)
def _solve_flux_fallback_jit(
    p: np.ndarray,
    i: int,
    nx: float,
    ny: float,
    bc_types: np.ndarray,
    L_n: np.ndarray,
    nbrs_bal: np.ndarray,
    n_bal: int,
    nbrs_int: np.ndarray,
    n_int: int,
    nbrs_loc: np.ndarray,
    n_loc: int,
    out_cols_row: np.ndarray,
    out_vals_row: np.ndarray,
) -> int:
    """
    Build a Gershgorin-safe algebraic Neumann flux row when ghost elimination fails.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    i : int
        Global index of the target Neumann boundary node.
    nx : float
        Outward unit normal x-component at node ``i``.
    ny : float
        Outward unit normal y-component at node ``i``.
    bc_types : ndarray of int32, shape (m,)
        Per-node BC flags (``0`` interior, ``1`` Dirichlet, ``2`` Neumann).
    L_n : ndarray of float, shape (5,)
        Normal-derivative operator vector ``[nx, ny, 0, 0, 0]``.
    nbrs_bal : ndarray of int, shape (n_bal,)
        Radially balanced candidate star indices.
    n_bal : int
        Number of valid entries in ``nbrs_bal``.
    nbrs_int : ndarray of int, shape (n_int,)
        Inward interior candidate star indices.
    n_int : int
        Number of valid entries in ``nbrs_int``.
    nbrs_loc : ndarray of int, shape (n_loc,)
        Local-scale tip candidate star indices.
    n_loc : int
        Number of valid entries in ``nbrs_loc``.
    out_cols_row : ndarray of int, shape (max_width,)
        Output column-index buffer for node ``i`` updated in place.
    out_vals_row : ndarray of float, shape (max_width,)
        Output stencil-value buffer for node ``i`` updated in place.

    Returns
    -------
    row_len : int
        Number of entries written to ``out_cols_row`` and ``out_vals_row``.
    """
    px = p[i, 0]
    py = p[i, 1]

    strict_in = np.empty(n_int, dtype=np.int64)
    n_strict = 0
    for j in range(n_int):
        nb_j = nbrs_int[j]
        dx = p[nb_j, 0] - px
        dy = p[nb_j, 1] - py
        d = math.hypot(dx, dy)
        if dx * nx + dy * ny < -0.1 * d:
            strict_in[n_strict] = nb_j
            n_strict += 1

    # 1. Degree-2 Taylor flux row (O(h^2) consistent)
    deg2_ks = np.array([6, 9, 12], dtype=np.int64)
    for s_idx in range(4):
        if s_idx == 0:
            star = nbrs_int
            s_len = n_int
            is_mix = False
        elif s_idx == 1:
            star = strict_in
            s_len = n_strict
            is_mix = False
        elif s_idx == 2:
            star = nbrs_bal
            s_len = n_bal
            is_mix = True
        else:
            star = nbrs_loc
            s_len = n_loc
            is_mix = True

        for ki in range(3):
            k = deg2_ks[ki]
            if s_len < k:
                continue
            dx_s = np.empty(k, dtype=np.float64)
            dy_s = np.empty(k, dtype=np.float64)
            for j in range(k):
                dx_s[j] = p[star[j], 0] - px
                dy_s[j] = p[star[j], 1] - py
            w_c, ok = _solve_taylor_stencil_jit(dx_s, dy_s, L_n, 2)
            if not ok:
                continue
            w_sum = 0.0
            abs_sum = 0.0
            neu_sum = 0.0
            for j in range(k):
                w_sum += w_c[j]
                aw = abs(w_c[j])
                abs_sum += aw
                if is_mix and bc_types[star[j]] == 2:
                    neu_sum += aw
            w0 = -w_sum
            if w0 <= 1e-12 or (abs_sum / w0 > GHOST_FALLBACK_DEG2_LEBESGUE_MAX):
                continue
            if is_mix and neu_sum > 0.0 and (neu_sum / w0 > 0.70):
                continue
            out_cols_row[0] = i
            out_vals_row[0] = w0
            for j in range(k):
                out_cols_row[j + 1] = star[j]
                out_vals_row[j + 1] = w_c[j]
            return k + 1

    # 2. Degree-1 linear Taylor flux row (O(h) consistent)
    deg1_ks = np.array([2, 3, 4, 6, 8, 12], dtype=np.int64)
    best_leb = 1e300
    best_k = 0
    best_w0 = 0.0
    best_cols = np.empty(12, dtype=np.int64)
    best_vals = np.empty(12, dtype=np.float64)

    for s_idx in range(4):
        if s_idx == 0:
            star = nbrs_int
            s_len = n_int
            is_mix = False
        elif s_idx == 1:
            star = strict_in
            s_len = n_strict
            is_mix = False
        elif s_idx == 2:
            star = nbrs_bal
            s_len = n_bal
            is_mix = True
        else:
            star = nbrs_loc
            s_len = n_loc
            is_mix = True

        for ki in range(6):
            k = deg1_ks[ki]
            if s_len < k:
                continue
            dx_s = np.empty(k, dtype=np.float64)
            dy_s = np.empty(k, dtype=np.float64)
            for j in range(k):
                dx_s[j] = p[star[j], 0] - px
                dy_s[j] = p[star[j], 1] - py
            w_c, ok = _solve_taylor_stencil_jit(dx_s, dy_s, L_n, 1)
            if not ok:
                continue
            w_sum = 0.0
            abs_sum = 0.0
            neu_sum = 0.0
            for j in range(k):
                w_sum += w_c[j]
                aw = abs(w_c[j])
                abs_sum += aw
                if is_mix and bc_types[star[j]] == 2:
                    neu_sum += aw
            w0 = -w_sum
            if w0 <= 1e-12:
                continue
            leb = abs_sum / w0
            if leb > GHOST_FALLBACK_DEG1_LEBESGUE_MAX:
                continue
            if is_mix and neu_sum > 0.0 and (neu_sum / w0 > 0.75):
                continue
            if leb < best_leb:
                best_leb = leb
                best_k = k
                best_w0 = w0
                for j in range(k):
                    best_cols[j] = star[j]
                    best_vals[j] = w_c[j]

    if best_k > 0:
        out_cols_row[0] = i
        out_vals_row[0] = best_w0
        for j in range(best_k):
            out_cols_row[j + 1] = best_cols[j]
            out_vals_row[j + 1] = best_vals[j]
        return best_k + 1

    # 3. Last-resort monotone 2-point inward ray (M-matrix, Lebesgue = 1.0)
    if n_int == 0:
        out_cols_row[0] = i
        out_vals_row[0] = 1.0
        return 1
    best_cos = -1e300
    best_j = 0
    best_d = 1.0
    for j in range(n_int):
        nb_j = nbrs_int[j]
        dx = p[nb_j, 0] - px
        dy = p[nb_j, 1] - py
        d = math.hypot(dx, dy)
        denom = d if d > 1e-14 else 1e-14
        ct = -(dx * nx + dy * ny) / denom
        if ct > best_cos:
            best_cos = ct
            best_j = j
            best_d = d
    ct_clamped = best_cos if best_cos > 0.5 else 0.5
    w0_ray = 1.0 / (best_d * ct_clamped)
    out_cols_row[0] = i
    out_vals_row[0] = w0_ray
    out_cols_row[1] = nbrs_int[best_j]
    out_vals_row[1] = -w0_ray
    return 2


@nb.njit(parallel=True, cache=True, fastmath=True)
def _assemble_ghost_rows_jit(
    p: np.ndarray,
    neu_idx: np.ndarray,
    normals: np.ndarray,
    bc_types: np.ndarray,
    L_arr: np.ndarray,
    reaction: float,
    lap_sign: float,
    max_deg: int,
    raw_int_all: np.ndarray,
    raw_bnd_all: np.ndarray,
    raw_all_all: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Assemble ghost-eliminated PDE rows or flux fallbacks for all Neumann nodes in parallel.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    neu_idx : ndarray of int, shape (n_neu,)
        Global indices of Neumann boundary nodes.
    normals : ndarray of float, shape (m, 2)
        Unit outward boundary normal vectors.
    bc_types : ndarray of int32, shape (m,)
        Per-node BC flags (``0`` interior, ``1`` Dirichlet, ``2`` Neumann).
    L_arr : ndarray of float, shape (k,)
        Differential operator coefficient vector.
    reaction : float
        Zero-order reaction term added to ghost-eliminated diagonals.
    lap_sign : float
        Sign indicator ``L_arr[2] + L_arr[4]`` of the diffusive operator.
    max_deg : int
        Highest Taylor degree attempted (``3`` for order 2, ``4`` for order 4).
    raw_int_all : ndarray of int, shape (n_neu, k_q)
        Pre-queried nearest interior node indices for each Neumann node.
    raw_bnd_all : ndarray of int, shape (n_neu, k_b)
        Pre-queried nearest boundary node indices for each Neumann node.
    raw_all_all : ndarray of int, shape (n_neu, k_a)
        Pre-queried nearest cloud node indices for each Neumann node.

    Returns
    -------
    out_cols : ndarray of int, shape (n_neu, 25)
        Column indices for each assembled Neumann row padded with ``-1``.
    out_vals : ndarray of float, shape (n_neu, 25)
        Stencil coefficients aligned with ``out_cols``.
    out_lens : ndarray of int, shape (n_neu,)
        Number of valid entries written per Neumann row.
    out_c_neu : ndarray of float, shape (n_neu,)
        Flux coupling factor ``g_ghost / a_ghost`` per Neumann node.
    out_is_ghost : ndarray of bool, shape (n_neu,)
        Mask indicating rows built by ghost-node elimination.
    """
    n_neu = neu_idx.shape[0]
    max_width = 25
    out_cols = np.full((n_neu, max_width), -1, dtype=np.int64)
    out_vals = np.zeros((n_neu, max_width), dtype=np.float64)
    out_lens = np.zeros(n_neu, dtype=np.int64)
    out_c_neu = np.zeros(n_neu, dtype=np.float64)
    out_is_ghost = np.zeros(n_neu, dtype=np.bool_)

    k_q = raw_int_all.shape[1]
    k_b = raw_bnd_all.shape[1]
    k_a = raw_all_all.shape[1]

    for idx_k in nb.prange(n_neu):  # type: ignore
        i = neu_idx[idx_k]
        nx = normals[i, 0]
        ny = normals[i, 1]
        if nx == 0.0 and ny == 0.0:
            continue

        px = p[i, 0]
        py = p[i, 1]

        # 1. Inward-filtered interior star and local interior spacing h_base
        inward_ids = np.empty(k_q, dtype=np.int64)
        inward_d = np.empty(k_q, dtype=np.float64)
        raw_d = np.empty(k_q, dtype=np.float64)
        n_inw = 0
        for j in range(k_q):
            nid = raw_int_all[idx_k, j]
            dx = p[nid, 0] - px
            dy = p[nid, 1] - py
            dj = math.hypot(dx, dy)
            raw_d[j] = dj
            if dx * nx + dy * ny <= 0.35 * dj:
                inward_ids[n_inw] = nid
                inward_d[n_inw] = dj
                n_inw += 1

        if n_inw >= 10:
            n_int = 24 if n_inw > 24 else n_inw
            nbrs_int = inward_ids[:n_int]
            d_int = inward_d[:n_int]
        else:
            n_int = 24 if k_q > 24 else k_q
            nbrs_int = raw_int_all[idx_k, :n_int]
            d_int = raw_d[:n_int]

        if n_int > 0:
            n_h = 3 if n_int >= 3 else n_int
            hs = 0.0
            for j in range(n_h):
                hs += d_int[j]
            h_base = hs / float(n_h)
        else:
            h_base = 0.0

        # 2. Radially balanced star pairing interior nodes with <= 2 boundary nodes per side
        tx = -ny
        ty = nx
        picked_b = np.empty(4, dtype=np.int64)
        n_pick = 0
        if k_b > 0 and h_base > 0.0:
            for s_i in range(2):
                sign = 1.0 if s_i == 0 else -1.0
                best1_id = -1
                best1_err = 1e300
                best2_id = -1
                best2_err = 1e300
                for j in range(k_b):
                    bid = raw_bnd_all[idx_k, j]
                    if bid == i:
                        continue
                    dxb = p[bid, 0] - px
                    dyb = p[bid, 1] - py
                    db = math.hypot(dxb, dyb)
                    if db < 0.45 * h_base:
                        continue
                    if dxb * nx + dyb * ny > 0.5 * db:
                        continue
                    tb = dxb * tx + dyb * ty
                    if sign * tb <= 0.3 * db:
                        continue
                    e1 = abs(db - h_base)
                    if e1 < best1_err:
                        best1_err = e1
                        best1_id = bid
                    if db >= 1.5 * h_base:
                        e2 = abs(db - 2.0 * h_base)
                        if e2 < best2_err:
                            best2_err = e2
                            best2_id = bid
                if best1_id >= 0:
                    picked_b[n_pick] = best1_id
                    n_pick += 1
                    if best2_id >= 0 and best2_id != best1_id:
                        picked_b[n_pick] = best2_id
                        n_pick += 1

        if n_pick > 0:
            n_int20 = 20 if n_int > 20 else n_int
            cand_raw = np.empty(n_int20 + n_pick, dtype=np.int64)
            for j in range(n_int20):
                cand_raw[j] = nbrs_int[j]
            for j in range(n_pick):
                cand_raw[n_int20 + j] = picked_b[j]
            nbrs_bal, _, n_bal = _dedup_sort_by_dist_jit(p, px, py, cand_raw, n_int20 + n_pick, 24)
        else:
            nbrs_bal = nbrs_int
            n_bal = n_int

        # 3. Local-scale tip star for tight corners
        n_int12 = 12 if n_int > 12 else n_int
        loc_raw = np.empty(n_int12 + k_a, dtype=np.int64)
        n_lr = 0
        for j in range(n_int12):
            loc_raw[n_lr] = nbrs_int[j]
            n_lr += 1
        for j in range(k_a):
            aid = raw_all_all[idx_k, j]
            if aid != i:
                loc_raw[n_lr] = aid
                n_lr += 1
        nbrs_loc, d_loc, n_loc = _dedup_sort_by_dist_jit(p, px, py, loc_raw, n_lr, 20)
        if n_loc >= 4:
            h_loc = 0.5 * (d_loc[1] + d_loc[2])
        elif n_loc == 3:
            h_loc = d_loc[1]
        elif n_loc == 2:
            h_loc = 0.5 * (d_loc[0] + d_loc[1])
        elif n_loc == 1:
            h_loc = d_loc[0]
        else:
            h_loc = h_base

        # 4. Try ghost-node elimination across the three candidate stars
        L_n = np.array([nx, ny, 0.0, 0.0, 0.0], dtype=np.float64)
        ok_g, r_len, ratio = _try_ghost_star_jit(
            p,
            i,
            nx,
            ny,
            bc_types,
            L_arr,
            L_n,
            reaction,
            lap_sign,
            nbrs_bal,
            n_bal,
            h_base,
            max_deg,
            GHOST_LEBESGUE_MAX,
            GHOST_BOUNDARY_RATIO_MAX,
            out_cols[idx_k],
            out_vals[idx_k],
        )
        if not ok_g:
            ok_g, r_len, ratio = _try_ghost_star_jit(
                p,
                i,
                nx,
                ny,
                bc_types,
                L_arr,
                L_n,
                reaction,
                lap_sign,
                nbrs_int,
                n_int,
                h_base,
                max_deg,
                GHOST_LEBESGUE_MAX,
                GHOST_BOUNDARY_RATIO_MAX,
                out_cols[idx_k],
                out_vals[idx_k],
            )
        if not ok_g:
            ok_g, r_len, ratio = _try_ghost_star_jit(
                p,
                i,
                nx,
                ny,
                bc_types,
                L_arr,
                L_n,
                reaction,
                lap_sign,
                nbrs_loc,
                n_loc,
                h_loc,
                max_deg,
                GHOST_LEBESGUE_MAX,
                GHOST_BOUNDARY_RATIO_MAX,
                out_cols[idx_k],
                out_vals[idx_k],
            )

        if ok_g:
            out_lens[idx_k] = r_len
            out_c_neu[idx_k] = ratio
            out_is_ghost[idx_k] = True
        else:
            out_lens[idx_k] = _solve_flux_fallback_jit(
                p,
                i,
                nx,
                ny,
                bc_types,
                L_n,
                nbrs_bal,
                n_bal,
                nbrs_int,
                n_int,
                nbrs_loc,
                n_loc,
                out_cols[idx_k],
                out_vals[idx_k],
            )

    return out_cols, out_vals, out_lens, out_c_neu, out_is_ghost


@nb.njit(parallel=True, cache=True, fastmath=True)
def _guard_interior_rows_jit(
    p: np.ndarray,
    vec: np.ndarray,
    cand_rows: np.ndarray,
    cand_caps: np.ndarray,
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    L_arr: np.ndarray,
    L_pde: np.ndarray,
    reaction: float,
    order_v: int,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Recompute Neumann-adjacent interior CSR rows exceeding their Lebesgue stability cap.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    vec : ndarray of int, shape (m, nvec)
        Neighbor indices per node padded with ``-1``.
    cand_rows : ndarray of int, shape (n_c,)
        Global indices of interior rows selected for stability inspection.
    cand_caps : ndarray of float, shape (n_c,)
        Per-row Lebesgue ratio upper bounds aligned with ``cand_rows``.
    indptr : ndarray of int, shape (m + 1,)
        CSR row pointer array of the base operator matrix.
    indices : ndarray of int, shape (nnz,)
        CSR column index array of the base operator matrix.
    data : ndarray of float, shape (nnz,)
        CSR nonzero value array of the base operator matrix.
    L_arr : ndarray of float, shape (k,)
        Full differential operator coefficient vector.
    L_pde : ndarray of float, shape (5,)
        Second-order PDE operator slice ``L_arr[:5]`` for fallback stencils.
    reaction : float
        Zero-order reaction coefficient added to the diagonal entry.
    order_v : int
        Spatial Taylor reconstruction order (``2`` or ``4``).

    Returns
    -------
    out_cols : ndarray of int, shape (n_c, nvec + 1)
        Replacement column indices per candidate row padded with ``-1``.
    out_vals : ndarray of float, shape (n_c, nvec + 1)
        Replacement stencil coefficients aligned with ``out_cols``.
    out_lens : ndarray of int, shape (n_c,)
        Number of valid entries written per candidate row (``0`` if kept unchanged).
    """
    # 1. Allocate output patch buffers for guarded interior rows
    n_c = cand_rows.shape[0]
    max_w = vec.shape[1] + 1
    out_cols = np.full((n_c, max_w), -1, dtype=np.int64)
    out_vals = np.zeros((n_c, max_w), dtype=np.float64)
    out_lens = np.zeros(n_c, dtype=np.int64)

    for idx_k in nb.prange(n_c):  # type: ignore
        # 2. Evaluate current row Lebesgue ratio and skip rows within cap
        i = cand_rows[idx_k]
        cap_use = cand_caps[idx_k]
        start = indptr[i]
        end = indptr[i + 1]

        diag_val = 0.0
        found_diag = False
        abs_total = 0.0
        for ptr in range(start, end):
            v = data[ptr]
            abs_total += abs(v)
            if indices[ptr] == i:
                diag_val = v
                found_diag = True
        if not found_diag:
            continue

        w0_cur = diag_val - reaction
        denom = abs(w0_cur) if abs(w0_cur) > 1e-30 else 1e-30
        leb_cur = (abs_total - abs(diag_val)) / denom
        if leb_cur <= cap_use:
            continue

        # 3. Gather valid neighbor coordinate offsets from vec[i]
        nv_max = vec.shape[1]
        n_val = 0
        for j in range(nv_max):
            if vec[i, j] >= 0:
                n_val += 1
        if n_val == 0:
            continue

        valid_nb = np.empty(n_val, dtype=np.int64)
        dx = np.empty(n_val, dtype=np.float64)
        dy = np.empty(n_val, dtype=np.float64)
        px = p[i, 0]
        py = p[i, 1]
        pos = 0
        for j in range(nv_max):
            nb_j = vec[i, j]
            if nb_j >= 0:
                valid_nb[pos] = nb_j
                dx[pos] = p[nb_j, 0] - px
                dy[pos] = p[nb_j, 1] - py
                pos += 1

        # 4. Recompute guarded stencil and write replacement row entries
        w_ok = False
        w_new = np.zeros(n_val, dtype=np.float64)
        if order_v == 4:
            w_new, deg_used = _solve_high_order_stencil_jit(dx, dy, L_arr, cap_use, 0)
            w_ok = deg_used > 0
        if not w_ok:
            w_new, w_ok = _solve_taylor_stencil_jit(dx, dy, L_pde, 2)
        if w_ok:
            w_sum = 0.0
            for j in range(n_val):
                w_sum += w_new[j]
            out_cols[idx_k, 0] = i
            out_vals[idx_k, 0] = -w_sum + reaction
            for j in range(n_val):
                out_cols[idx_k, j + 1] = valid_nb[j]
                out_vals[idx_k, j + 1] = w_new[j]
            out_lens[idx_k] = n_val + 1

    return out_cols, out_vals, out_lens


@nb.njit(cache=True)
def _splice_csr_rows_jit(
    m: int,
    old_indptr: np.ndarray,
    old_indices: np.ndarray,
    old_data: np.ndarray,
    row_map: np.ndarray,
    patch_cols: np.ndarray,
    patch_vals: np.ndarray,
    patch_lens: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Build a fresh CSR matrix by splicing replaced rows in one O(nnz) pass.

    Parameters
    ----------
    m : int
        Number of rows and columns in the sparse operator matrix.
    old_indptr : ndarray of int, shape (m + 1,)
        Original CSR row pointer array.
    old_indices : ndarray of int, shape (nnz_old,)
        Original CSR column index array.
    old_data : ndarray of float, shape (nnz_old,)
        Original CSR nonzero value array.
    row_map : ndarray of int, shape (m,)
        Mapping from global row index to patch index (``-1`` keeps original row).
    patch_cols : ndarray of int, shape (n_patch, max_w)
        Replacement column indices per patched row.
    patch_vals : ndarray of float, shape (n_patch, max_w)
        Replacement nonzero values per patched row.
    patch_lens : ndarray of int, shape (n_patch,)
        Number of valid entries in each patched row.

    Returns
    -------
    new_indptr : ndarray of int, shape (m + 1,)
        Updated CSR row pointer array.
    new_indices : ndarray of int, shape (nnz_new,)
        Updated CSR column index array.
    new_data : ndarray of float, shape (nnz_new,)
        Updated CSR nonzero value array.
    """
    # 1. Compute spliced CSR row pointer offsets
    new_indptr = np.empty(m + 1, dtype=np.int64)
    new_indptr[0] = 0
    for i in range(m):
        p_idx = row_map[i]
        if p_idx >= 0:
            new_indptr[i + 1] = new_indptr[i] + patch_lens[p_idx]
        else:
            new_indptr[i + 1] = new_indptr[i] + (old_indptr[i + 1] - old_indptr[i])

    # 2. Allocate output index and value arrays
    total_nnz = new_indptr[m]
    new_indices = np.empty(total_nnz, dtype=np.int64)
    new_data = np.empty(total_nnz, dtype=np.float64)

    # 3. Copy patched and unmodified rows into the new CSR buffers
    for i in range(m):
        dst = new_indptr[i]
        p_idx = row_map[i]
        if p_idx >= 0:
            plen = patch_lens[p_idx]
            for j in range(plen):
                new_indices[dst + j] = patch_cols[p_idx, j]
                new_data[dst + j] = patch_vals[p_idx, j]
        else:
            s0 = old_indptr[i]
            s1 = old_indptr[i + 1]
            for j in range(s1 - s0):
                new_indices[dst + j] = old_indices[s0 + j]
                new_data[dst + j] = old_data[s0 + j]

    return new_indptr, new_indices, new_data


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


def apply_ghost_neumann(
    K: csr_matrix,
    p: np.ndarray,
    vec: np.ndarray,
    L: np.ndarray,
    bc_types: Optional[np.ndarray],
    normals: Optional[np.ndarray],
    spatial_order: int = 2,
    upwind: bool = False,
) -> Tuple[csr_matrix, np.ndarray, np.ndarray]:
    """
    Replace Neumann rows of ``K`` with ghost-node eliminated PDE stencils.

    For each Neumann boundary node ``p_i``, introduces a virtual exterior ghost
    node ``p_i* = p_i + h_i n_i`` and eliminates ``u(p_i*)`` algebraically
    between the local Taylor SVD approximations of ``L u(p_i)`` and
    ``du/dn(p_i) = g_N(p_i)``. This yields an ``(m, m)`` row satisfying:

    ``L u(p_i) ~= K_eff[i, :] @ u + c_neu[i] * g_N(p_i)``

    so stationary solvers apply ``rhs[i] = f_i - c_neu[i] * g_N(p_i)`` and
    transient solvers add ``+c_neu[i] * g_N(p_i, t)`` to the PDE forcing at
    every node where ``is_ghost_pde[i]`` is ``True``. Rare sharp-tip nodes that
    cannot satisfy physical sign and Gershgorin dominance bounds keep a
    consistent algebraic flux row (``is_ghost_pde[i] == False``).

    Parameters
    ----------
    K : scipy.sparse.csr_matrix
        Base ``(m, m)`` operator matrix with interior rows already assembled.
    p : ndarray of float, shape (m, 3)
        Point cloud coordinates and boundary flags ``[x, y, flag]``.
    vec : ndarray of int, shape (m, nvec)
        Interior neighbor index array padded with ``-1``.
    L : ndarray of float, shape (k,)
        Differential operator coefficient vector (5, 6, 14, or 15 entries).
    bc_types : ndarray of int32, shape (m,), optional
        Node classification (``0`` interior, ``1`` Dirichlet, ``2`` Neumann).
    normals : ndarray of float, shape (m, 2), optional
        Outward unit normal vectors on boundary nodes.
    spatial_order : {2, 4}, default=2
        Spatial Taylor reconstruction order.
    upwind : bool, default=False
        Whether operator-split upwind stencils are active on interior rows.

    Returns
    -------
    K_out : scipy.sparse.csr_matrix
        Updated ``(m, m)`` sparse operator matrix.
    c_neu : ndarray of float, shape (m,)
        Flux coupling factor ``g_ghost / a_ghost`` on ghost-eliminated Neumann
        nodes (``0.0`` elsewhere).
    is_ghost_pde : ndarray of bool, shape (m,)
        Mask of Neumann nodes converted to ghost-eliminated PDE rows.
    """
    p_arr = np.ascontiguousarray(p, dtype=np.float64)
    m = int(p_arr.shape[0])
    c_neu = np.zeros(m, dtype=np.float64)
    is_ghost_pde = np.zeros(m, dtype=bool)

    if bc_types is None or normals is None or not supports_ghost_neumann(L):
        return K, c_neu, is_ghost_pde

    bc_arr = np.ascontiguousarray(bc_types, dtype=np.int32)
    normals_arr = np.ascontiguousarray(normals, dtype=np.float64)
    neu_idx = np.where(bc_arr == 2)[0].astype(np.int64)
    int_idx = np.where(p_arr[:, 2] == 0)[0].astype(np.int64)
    if len(neu_idx) == 0 or len(int_idx) < 3:
        return K, c_neu, is_ghost_pde

    order_v = _parse_spatial_order(spatial_order)
    L_arr = np.ascontiguousarray(L, dtype=np.float64).ravel()
    reaction = (
        float(L_arr[14]) if L_arr.size >= 15 else (float(L_arr[5]) if L_arr.size == 6 else 0.0)
    )
    lap_sign = float(L_arr[2] + L_arr[4])

    # 1. Batch KD-tree queries for all Neumann nodes at once
    bnd_idx = np.where(p_arr[:, 2] != 0)[0].astype(np.int64)
    neu_coords = np.ascontiguousarray(p_arr[neu_idx, :2])
    n_neu = len(neu_idx)

    tree_int = cKDTree(p_arr[int_idx, :2])
    tree_bnd = cKDTree(p_arr[bnd_idx, :2])
    tree_all = cKDTree(p_arr[:, :2])

    k_q = min(36, len(int_idx))
    k_b = min(25, len(bnd_idx))
    k_a = min(15, m)

    kd_w = -1 if n_neu >= 2000 else 1
    raw_int_loc = _as_2d_index(tree_int.query(neu_coords, k=k_q, workers=kd_w)[1], n_neu)
    raw_bnd_loc = _as_2d_index(tree_bnd.query(neu_coords, k=k_b, workers=kd_w)[1], n_neu)
    raw_all_all = _as_2d_index(tree_all.query(neu_coords, k=k_a, workers=kd_w)[1], n_neu)

    raw_int_all = np.ascontiguousarray(int_idx[raw_int_loc])
    raw_bnd_all = np.ascontiguousarray(bnd_idx[raw_bnd_loc])

    # 2. Parallel Numba ghost-node elimination (or Gershgorin-safe flux fallback) on Neumann nodes
    max_deg = 4 if order_v == 4 else 3
    g_cols, g_vals, g_lens, g_c_neu, g_is_ghost = _assemble_ghost_rows_jit(
        p_arr,
        neu_idx,
        normals_arr,
        bc_arr,
        L_arr,
        reaction,
        lap_sign,
        max_deg,
        raw_int_all,
        raw_bnd_all,
        raw_all_all,
    )
    c_neu[neu_idx] = g_c_neu
    is_ghost_pde[neu_idx] = g_is_ghost

    # 3. Vectorized interior Lebesgue guard: inspect only interior nodes touching Neumann/fallback
    K_csr = K.tocsr()
    is_neu = bc_arr == 2
    is_fb = is_neu & (~is_ghost_pde)
    has_upwind_split = upwind and (L_arr[0] != 0.0 or L_arr[1] != 0.0)

    cand_rows = np.empty(0, dtype=np.int64)
    int_cols = np.empty((0, 1), dtype=np.int64)
    int_vals = np.empty((0, 1), dtype=np.float64)
    int_lens = np.empty(0, dtype=np.int64)

    if (not has_upwind_split) and (order_v == 4 or np.any(is_fb)):
        vec_arr = np.ascontiguousarray(vec, dtype=np.int64)
        vec_int = vec_arr[int_idx]
        valid_m = vec_int >= 0
        vec_safe = np.where(valid_m, vec_int, 0)
        touches_fb = np.any(valid_m & is_fb[vec_safe], axis=1)
        touches_neu = (
            np.any(valid_m & is_neu[vec_safe], axis=1)
            if order_v == 4
            else np.zeros(len(int_idx), dtype=bool)
        )
        need_check = touches_fb | touches_neu
        if np.any(need_check):
            cand_rows = np.ascontiguousarray(int_idx[need_check])
            cand_caps = np.where(
                touches_fb[need_check],
                GHOST_FALLBACK_INTERIOR_LEBESGUE_MAX,
                GHOST_INTERIOR_NEUMANN_LEBESGUE_MAX,
            ).astype(np.float64)
            L_pde = np.ascontiguousarray(L_arr[:5], dtype=np.float64)
            int_cols, int_vals, int_lens = _guard_interior_rows_jit(
                p_arr,
                vec_arr,
                cand_rows,
                cand_caps,
                np.ascontiguousarray(K_csr.indptr, dtype=np.int64),
                np.ascontiguousarray(K_csr.indices, dtype=np.int64),
                np.ascontiguousarray(K_csr.data, dtype=np.float64),
                L_arr,
                L_pde,
                reaction,
                order_v,
            )

    # 4. Splice all replaced Neumann and guarded interior rows into a fresh CSR matrix
    active_g = np.where(g_lens > 0)[0]
    active_i = np.where(int_lens > 0)[0]
    n_patch = len(active_g) + len(active_i)
    if n_patch == 0:
        return K_csr, c_neu, is_ghost_pde

    max_w = max(
        int(g_cols.shape[1]) if len(active_g) > 0 else 0,
        int(int_cols.shape[1]) if len(active_i) > 0 else 0,
    )
    patch_cols = np.full((n_patch, max_w), -1, dtype=np.int64)
    patch_vals = np.zeros((n_patch, max_w), dtype=np.float64)
    patch_lens = np.zeros(n_patch, dtype=np.int64)
    row_map = np.full(m, -1, dtype=np.int64)

    n_ag = len(active_g)
    if n_ag > 0:
        gw = g_cols.shape[1]
        patch_cols[:n_ag, :gw] = g_cols[active_g]
        patch_vals[:n_ag, :gw] = g_vals[active_g]
        patch_lens[:n_ag] = g_lens[active_g]
        row_map[neu_idx[active_g]] = np.arange(n_ag, dtype=np.int64)

    n_ai = len(active_i)
    if n_ai > 0:
        iw = int_cols.shape[1]
        patch_cols[n_ag:, :iw] = int_cols[active_i]
        patch_vals[n_ag:, :iw] = int_vals[active_i]
        patch_lens[n_ag:] = int_lens[active_i]
        row_map[cand_rows[active_i]] = np.arange(n_ag, n_ag + n_ai, dtype=np.int64)

    new_indptr, new_indices, new_data = _splice_csr_rows_jit(
        m,
        np.ascontiguousarray(K_csr.indptr, dtype=np.int64),
        np.ascontiguousarray(K_csr.indices, dtype=np.int64),
        np.ascontiguousarray(K_csr.data, dtype=np.float64),
        row_map,
        patch_cols,
        patch_vals,
        patch_lens,
    )
    K_out = csr_matrix((new_data, new_indices, new_indptr), shape=(m, m))
    K_out.sort_indices()
    return K_out, c_neu, is_ghost_pde
