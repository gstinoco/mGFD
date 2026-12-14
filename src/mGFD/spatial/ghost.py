"""
Ghost-Node Neumann Stencils - Parameter-Free Algebraic Elimination for mGFD

Overview:
    Eliminates a virtual exterior ghost node p_i* = p_i + h_i n_i along the
    outward unit normal at each Neumann boundary node without enlarging the
    global sparse operator matrix K (m x m). Both the PDE operator L and the
    outward normal derivative du/dn are discretized on the augmented star
    {p_i*} U S_i using the same row-scaled, parameter-free Taylor SVD solver
    used in the interior, with zero radial kernels or tunable parameters.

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

from typing import List, Optional, Tuple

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
    """Return ``True`` when the differential operator contains a second-order diffusive term.

    Ghost-node elimination requires coupling a second-order PDE operator ``L``
    with the first-order Neumann normal flux ``du/dn = g_N``. Purely first-order
    advective operators fall back to standard directional flux rows.

    Parameters
    ----------
    L : array_like
        Differential operator coefficient vector (5, 6, 14, or 15 entries).

    Returns
    -------
    bool
        ``True`` if ``L[2] + L[4]`` is nonzero.
    """
    L_flat = np.asarray(L, dtype=np.float64).ravel()
    if L_flat.size < 5:
        return False
    return abs(float(L_flat[2] + L_flat[4])) > 1e-15


def _build_ghost_stars(
    p: np.ndarray,
    i: int,
    nx: float,
    ny: float,
    int_idx: np.ndarray,
    tree_int: cKDTree,
    bnd_idx: np.ndarray,
    tree_bnd: cKDTree,
    tree_all: cKDTree,
) -> Tuple[float, float, np.ndarray, np.ndarray, np.ndarray]:
    """Assemble inward-filtered candidate stars and local spacings around boundary node ``i``.

    Filters interior candidates to the inward half-space ``(p_j - p_i) . n <= 0.35 d``
    so narrow land spits never pull interior nodes from across an opposite shoreline.
    """
    # 1. Inward-filtered interior star and local interior spacing h_base
    k_q = min(36, len(int_idx))
    _, loc_i = tree_int.query(p[i, :2], k=k_q)
    raw_int = np.atleast_1d(int_idx[loc_i])
    dxi = p[raw_int, 0] - p[i, 0]
    dyi = p[raw_int, 1] - p[i, 1]
    di = np.hypot(dxi, dyi)
    inward_mask = (dxi * nx + dyi * ny) <= 0.35 * di
    if int(np.sum(inward_mask)) >= 10:
        nbrs_int = raw_int[inward_mask][:24]
        d_int = di[inward_mask][:24]
    else:
        nbrs_int = raw_int[:24]
        d_int = di[:24]

    h_base = float(np.mean(d_int[: min(3, len(d_int))])) if len(d_int) > 0 else 0.0

    # 2. Radially balanced star pairing interior nodes with at most 2 well-spaced
    # tangential boundary nodes per side (at ~h_base and ~2*h_base) so densely
    # sampled shorelines do not drown out interior coupling.
    tx, ty = -ny, nx
    k_b = min(25, len(bnd_idx))
    _, loc_b = tree_bnd.query(p[i, :2], k=k_b)
    cand_b = np.atleast_1d(bnd_idx[loc_b])
    cand_b = cand_b[cand_b != i]
    picked_b: List[int] = []
    if len(cand_b) > 0 and h_base > 0.0:
        dxb = p[cand_b, 0] - p[i, 0]
        dyb = p[cand_b, 1] - p[i, 1]
        db = np.hypot(dxb, dyb)
        tb = dxb * tx + dyb * ty
        nb_dot = dxb * nx + dyb * ny
        ok_side = (db >= 0.45 * h_base) & (nb_dot <= 0.5 * db)
        for sign in (1.0, -1.0):
            mask_s = ok_side & (sign * tb > 0.3 * db)
            if np.any(mask_s):
                sub_ids = cand_b[mask_s]
                sub_d = db[mask_s]
                id1 = int(sub_ids[int(np.argmin(np.abs(sub_d - h_base)))])
                picked_b.append(id1)
                mask2 = sub_d >= 1.5 * h_base
                if np.any(mask2):
                    sub2 = sub_ids[mask2]
                    d2 = sub_d[mask2]
                    id2 = int(sub2[int(np.argmin(np.abs(d2 - 2.0 * h_base)))])
                    if id2 != id1:
                        picked_b.append(id2)

    if picked_b:
        cand = np.unique(np.concatenate([nbrs_int[:20], np.array(picked_b, dtype=np.int64)]))
    else:
        cand = nbrs_int[:24]
    nbrs_bal = cand[np.argsort(np.hypot(p[cand, 0] - p[i, 0], p[cand, 1] - p[i, 1]))][:24]

    # 3. Local-scale tip star for tight corners where boundary spacing is smaller than h_base
    k_a = min(15, p.shape[0])
    _, idx_a = tree_all.query(p[i, :2], k=k_a)
    idx_a_arr = np.atleast_1d(idx_a)
    cand_loc = np.unique(np.concatenate([nbrs_int[:12], idx_a_arr[idx_a_arr != i]]))
    d_loc = np.hypot(p[cand_loc, 0] - p[i, 0], p[cand_loc, 1] - p[i, 1])
    ord_loc = np.argsort(d_loc)
    nbrs_loc = cand_loc[ord_loc][:20]
    h_loc = float(np.median(d_loc[ord_loc][: min(4, len(ord_loc))])) if len(ord_loc) > 0 else h_base

    return h_base, h_loc, nbrs_bal, nbrs_int, nbrs_loc


def _solve_ghost_pde_row(
    p: np.ndarray,
    i: int,
    nx: float,
    ny: float,
    bc_types: np.ndarray,
    L_arr: np.ndarray,
    reaction: float,
    lap_sign: float,
    star_candidates: Tuple[Tuple[np.ndarray, float], ...],
    max_deg: int,
    leb_cap: float,
    bnd_cap: float,
) -> Optional[Tuple[List[int], List[float], float]]:
    """Eliminate virtual ghost node p_i* = p_i + h_i n_i from PDE and normal-flux stencils."""
    L_n = np.array([nx, ny, 0.0, 0.0, 0.0], dtype=np.float64)

    for nbrs, h_ref in star_candidates:
        m_real = len(nbrs)
        if m_real < 5 or h_ref <= 1e-14:
            continue
        for h_mult in (1.0, 0.65):
            h_i = h_mult * h_ref
            dx_aug = np.empty(m_real + 1, dtype=np.float64)
            dy_aug = np.empty(m_real + 1, dtype=np.float64)
            dx_aug[0] = h_i * nx
            dy_aug[0] = h_i * ny
            dx_aug[1:] = p[nbrs, 0] - p[i, 0]
            dy_aug[1:] = p[nbrs, 1] - p[i, 1]

            for deg in range(max_deg, 1, -1):
                k_need = 14 if deg == 4 else (9 if deg == 3 else 5)
                k_compact = min(m_real, 20 if deg == 4 else (14 if deg == 3 else 9))
                star_sizes = (k_compact, m_real) if k_compact != m_real else (k_compact,)
                for k_use in star_sizes:
                    if k_use + 1 < k_need + 1:
                        continue
                    dx_s = dx_aug[: k_use + 1]
                    dy_s = dy_aug[: k_use + 1]

                    g_c, ok_g = _solve_taylor_stencil_jit(dx_s, dy_s, L_arr, deg)
                    if not ok_g:
                        continue
                    a_c, ok_a = _solve_taylor_stencil_jit(dx_s, dy_s, L_n, deg)
                    if not ok_a:
                        continue

                    # 1. Physical flux sign: ghost node lies along +n_i, so a_ghost > 0
                    # and g_ghost must match the Laplacian sign (positive flux heats boundary).
                    a_ghost = float(a_c[0])
                    g_ghost = float(g_c[0])
                    if a_ghost <= 1e-12:
                        continue
                    if lap_sign > 0.0 and g_ghost <= 1e-12:
                        continue
                    if lap_sign < 0.0 and g_ghost >= -1e-12:
                        continue

                    # 2. Algebraic elimination of u(p_i*) = (g_N - a_0 u_i - a_real . u) / a_ghost
                    g0 = -float(np.sum(g_c))
                    a0 = -float(np.sum(a_c))
                    ratio = g_ghost / a_ghost
                    w0_diff = g0 - ratio * a0
                    w_real = g_c[1:] - ratio * a_c[1:]

                    if lap_sign > 0.0 and w0_diff >= -1e-12:
                        continue
                    if lap_sign < 0.0 and w0_diff <= 1e-12:
                        continue

                    # 3. Total Lebesgue bound and Gershgorin dominance on Neumann subblock
                    if float(np.sum(np.abs(w_real)) / abs(w0_diff)) > leb_cap:
                        continue
                    nb_sub = nbrs[:k_use]
                    neu_mask = bc_types[nb_sub] == 2
                    if np.any(neu_mask):
                        if float(np.sum(np.abs(w_real[neu_mask])) / abs(w0_diff)) > bnd_cap:
                            continue

                    cols = [int(i)] + [int(nb) for nb in nb_sub]
                    vals = [float(w0_diff + reaction)] + [float(v) for v in w_real]
                    return cols, vals, float(ratio)
    return None


def _solve_flux_fallback_row(
    p: np.ndarray,
    i: int,
    nx: float,
    ny: float,
    bc_types: np.ndarray,
    nbrs_bal: np.ndarray,
    nbrs_int: np.ndarray,
    nbrs_loc: np.ndarray,
) -> Tuple[List[int], List[float]]:
    """Build a Gershgorin-safe algebraic Neumann flux row when ghost elimination is rejected."""
    L_n = np.array([nx, ny, 0.0, 0.0, 0.0], dtype=np.float64)
    d_in = np.hypot(p[nbrs_int, 0] - p[i, 0], p[nbrs_int, 1] - p[i, 1])
    dn_in = (p[nbrs_int, 0] - p[i, 0]) * nx + (p[nbrs_int, 1] - p[i, 1]) * ny
    strict_in = nbrs_int[dn_in < -0.1 * d_in]

    star_list: Tuple[Tuple[np.ndarray, bool], ...] = (
        (nbrs_int, False),
        (strict_in, False),
        (nbrs_bal, True),
        (nbrs_loc, True),
    )

    # 1. Degree-2 Taylor flux row (O(h^2) consistent)
    for star, is_mix in star_list:
        for k in (6, 9, 12):
            if len(star) < k:
                continue
            nb = star[:k]
            w_c, ok = _solve_taylor_stencil_jit(p[nb, 0] - p[i, 0], p[nb, 1] - p[i, 1], L_n, 2)
            if not ok:
                continue
            w0 = -float(np.sum(w_c))
            if w0 <= 1e-12 or float(np.sum(np.abs(w_c)) / w0) > GHOST_FALLBACK_DEG2_LEBESGUE_MAX:
                continue
            if is_mix:
                neu_m = bc_types[nb] == 2
                if np.any(neu_m) and float(np.sum(np.abs(w_c[neu_m])) / w0) > 0.70:
                    continue
            return [int(i)] + [int(x) for x in nb], [w0] + [float(v) for v in w_c]

    # 2. Degree-1 linear Taylor flux row (O(h) consistent, including exact k=2 system)
    best: Optional[Tuple[float, np.ndarray, float, np.ndarray]] = None
    for star, is_mix in star_list:
        for k in (2, 3, 4, 6, 8, 12):
            if len(star) < k:
                continue
            nb = star[:k]
            w_c, ok = _solve_taylor_stencil_jit(p[nb, 0] - p[i, 0], p[nb, 1] - p[i, 1], L_n, 1)
            if not ok:
                continue
            w0 = -float(np.sum(w_c))
            if w0 <= 1e-12:
                continue
            leb = float(np.sum(np.abs(w_c)) / w0)
            if leb > GHOST_FALLBACK_DEG1_LEBESGUE_MAX:
                continue
            if is_mix:
                neu_m = bc_types[nb] == 2
                if np.any(neu_m) and float(np.sum(np.abs(w_c[neu_m])) / w0) > 0.75:
                    continue
            if best is None or leb < best[0]:
                best = (leb, nb, w0, w_c)
    if best is not None:
        _, nb_b, w0_b, w_b = best
        return [int(i)] + [int(x) for x in nb_b], [w0_b] + [float(v) for v in w_b]

    # 3. Last-resort monotone 2-point inward ray (M-matrix, Lebesgue = 1.0)
    if len(nbrs_int) == 0:
        return [int(i)], [1.0]
    cos_t = -dn_in / np.maximum(d_in, 1e-14)
    j = int(np.argmax(cos_t))
    w0_ray = 1.0 / (float(d_in[j]) * max(float(cos_t[j]), 0.5))
    return [int(i), int(nbrs_int[j])], [w0_ray, -w0_ray]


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
    """Replace Neumann rows of ``K`` with ghost-node eliminated PDE stencils.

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
    L : ndarray of float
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
    m = int(p.shape[0])
    c_neu = np.zeros(m, dtype=np.float64)
    is_ghost_pde = np.zeros(m, dtype=bool)

    if bc_types is None or normals is None or not supports_ghost_neumann(L):
        return K, c_neu, is_ghost_pde

    bc_arr = np.asarray(bc_types, dtype=np.int32)
    neu_idx = np.where(bc_arr == 2)[0]
    int_idx = np.where(p[:, 2] == 0)[0]
    if len(neu_idx) == 0 or len(int_idx) < 3:
        return K, c_neu, is_ghost_pde

    order_v = _parse_spatial_order(spatial_order)
    L_arr = np.asarray(L, dtype=np.float64).ravel()
    reaction = (
        float(L_arr[14]) if L_arr.size >= 15 else (float(L_arr[5]) if L_arr.size == 6 else 0.0)
    )
    lap_sign = float(L_arr[2] + L_arr[4])

    bnd_idx = np.where(p[:, 2] != 0)[0]
    tree_int = cKDTree(p[int_idx, :2])
    tree_bnd = cKDTree(p[bnd_idx, :2])
    tree_all = cKDTree(p[:, :2])

    max_deg = 4 if order_v == 4 else 3
    K_lil = K.tolil()

    # 1. Assemble ghost-eliminated PDE rows (or Gershgorin-safe flux fallbacks) on Neumann nodes
    for i in neu_idx:
        nx = float(normals[i, 0])
        ny = float(normals[i, 1])
        if nx == 0.0 and ny == 0.0:
            continue

        h_base, h_loc, nbrs_bal, nbrs_int, nbrs_loc = _build_ghost_stars(
            p, int(i), nx, ny, int_idx, tree_int, bnd_idx, tree_bnd, tree_all
        )
        star_cands: Tuple[Tuple[np.ndarray, float], ...] = (
            (nbrs_bal, h_base),
            (nbrs_int, h_base),
            (nbrs_loc, h_loc),
        )
        ghost_row = _solve_ghost_pde_row(
            p,
            int(i),
            nx,
            ny,
            bc_arr,
            L_arr,
            reaction,
            lap_sign,
            star_cands,
            max_deg,
            GHOST_LEBESGUE_MAX,
            GHOST_BOUNDARY_RATIO_MAX,
        )
        if ghost_row is not None:
            cols, vals, ratio = ghost_row
            K_lil.rows[i] = cols
            K_lil.data[i] = vals
            c_neu[i] = ratio
            is_ghost_pde[i] = True
        else:
            cols_fb, vals_fb = _solve_flux_fallback_row(
                p, int(i), nx, ny, bc_arr, nbrs_bal, nbrs_int, nbrs_loc
            )
            K_lil.rows[i] = cols_fb
            K_lil.data[i] = vals_fb

    # 2. Surgical interior Lebesgue guard: cap O4 interior rows touching Neumann
    # boundaries at 2.5 (preventing coupled boundary-interior modes on narrow inlets)
    # and cap interior rows touching algebraic fallback nodes at 1.5 (preventing
    # Schur-complement amplification).
    is_neu = bc_arr == 2
    is_fb = is_neu & (~is_ghost_pde)
    has_upwind_split = upwind and (L_arr[0] != 0.0 or L_arr[1] != 0.0)
    if (not has_upwind_split) and (order_v == 4 or np.any(is_fb)):
        L_pde = L_arr[:5]
        for i in int_idx:
            row_nbrs = vec[i]
            valid = row_nbrs[row_nbrs >= 0]
            if len(valid) == 0:
                continue
            touches_fb = bool(np.any(is_fb[valid]))
            touches_neu = (order_v == 4) and bool(np.any(is_neu[valid]))
            if not (touches_fb or touches_neu):
                continue

            cap_use = (
                GHOST_FALLBACK_INTERIOR_LEBESGUE_MAX
                if touches_fb
                else GHOST_INTERIOR_NEUMANN_LEBESGUE_MAX
            )
            row_cols = np.asarray(K_lil.rows[i], dtype=np.int64)
            row_vals = np.asarray(K_lil.data[i], dtype=np.float64)
            diag_matches = np.where(row_cols == i)[0]
            if len(diag_matches) == 0:
                continue
            diag_pos = int(diag_matches[0])
            w0_cur = float(row_vals[diag_pos]) - reaction
            leb_cur = (float(np.sum(np.abs(row_vals))) - abs(float(row_vals[diag_pos]))) / max(
                abs(w0_cur), 1e-30
            )
            if leb_cur <= cap_use:
                continue

            dx = p[valid, 0] - p[i, 0]
            dy = p[valid, 1] - p[i, 1]
            w_ok = False
            w_new = np.zeros(len(valid), dtype=np.float64)
            if order_v == 4:
                w_new, w_ok = _solve_high_order_stencil_jit(dx, dy, L_arr, cap_use, 0)
            if not w_ok:
                w_new, w_ok = _solve_taylor_stencil_jit(dx, dy, L_pde, 2)
            if w_ok:
                K_lil.rows[i] = [int(i)] + [int(nb) for nb in valid]
                K_lil.data[i] = [-float(np.sum(w_new)) + reaction] + [float(v) for v in w_new]

    return K_lil.tocsr(), c_neu, is_ghost_pde
