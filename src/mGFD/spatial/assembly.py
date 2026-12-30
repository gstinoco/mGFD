"""
mGFD.spatial.assembly - Sparse and Matrix-Free Operator Assembly

Overview:
    Provides the high-level operator assembly routines built on top of `mGFD.spatial.stencils`:
      - `Cloud`: dense stencil matrix assembly (O(m^2), primarily for small diagnostics)
      - `RHS`: right-hand-side vector assembly for Dirichlet and mixed Neumann problems
      - `CloudStencil`, `compute_K_matvec`: matrix-free stencil application
      - `compute_sparse_matrix`: sparse CSR operator with optional conservative symmetrization
      - `assemble_operator_matrix`: operator-split upwind and balanced assembly for O(h^2)/O(h^4)

Public API:
    Cloud                       Build a full dense stencil matrix K.
    RHS                         Build RHS vector with Dirichlet/Neumann values and interior forcing.
    CloudStencil                Build stencil in compact (diag, w) representation.
    compute_K_matvec            Build a matrix-free callable K @ x operator.
    compute_sparse_matrix       Assemble sparse CSR stencil matrix with optional symmetrization.
    assemble_operator_matrix    Assemble sparse operator with operator-split upwind for mixed PDEs.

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

from typing import Any, Callable, Dict, List, Optional, Tuple, Union

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.spatial import cKDTree

from mGFD.spatial.stencils import (
    NEUMANN_LEBESGUE_MAX,
    NEUMANN_SYMMETRIC_LEBESGUE_MAX,
    _compute_cloud_stencil_jit,
    _compute_K_matvec_numba,
    _min_required_degree_jit,
    _parse_spatial_order,
    _solve_taylor_stencil_jit,
)


def _populate_neumann_interior_stars(
    p_np: np.ndarray, vec_np: np.ndarray, bc_types: Optional[np.ndarray]
) -> np.ndarray:
    """
    Assign each Neumann boundary node its nearest interior nodes.

    Replaces Neumann rows of the neighbor matrix with inward interior stars so
    high-order directional Taylor stencils avoid boundary cycles.

    Parameters
    ----------
    p_np : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    vec_np : ndarray of int, shape (m, nvec)
        Neighbor indices per node padded with ``-1``.
    bc_types : ndarray of int32, shape (m,), optional
        Node classification (``0`` interior, ``1`` Dirichlet, ``2`` Neumann).

    Returns
    -------
    vec_eff : ndarray of int, shape (m, nvec)
        Neighbor index array with inward interior stars populated on Neumann nodes.
    """
    if bc_types is None:
        return vec_np
    bc_arr = np.asarray(bc_types, dtype=np.int32)
    neu_idx = np.where(bc_arr == 2)[0]
    if len(neu_idx) == 0:
        return vec_np
    inner_idx = np.where(p_np[:, 2] == 0)[0]
    if len(inner_idx) < 6:
        return vec_np

    vec_eff = vec_np.copy()
    k_q = min(vec_eff.shape[1], len(inner_idx))
    _, rel = cKDTree(p_np[inner_idx, :2]).query(p_np[neu_idx, :2], k=k_q)
    if k_q == 1:
        rel = rel[:, None]
    vec_eff[neu_idx, :] = -1
    vec_eff[neu_idx, :k_q] = inner_idx[rel]
    return vec_eff


def _prepare_bc_and_normals(
    m: int, bc_types: Optional[np.ndarray], normals: Optional[np.ndarray]
) -> Tuple[np.ndarray, np.ndarray, bool]:
    """
    Normalize optional ``bc_types`` and ``normals`` arrays for Numba stencil routines.

    Parameters
    ----------
    m : int
        Total number of nodes in the point cloud.
    bc_types : ndarray of int32, shape (m,), optional
        Boundary classification flags (``0`` interior, ``1`` Dirichlet, ``2`` Neumann).
    normals : ndarray of float, shape (m, 2), optional
        Unit outward boundary normal vectors.

    Returns
    -------
    bc_types_np : ndarray of int32, shape (m,)
        Normalized int32 boundary classification array.
    normals_np : ndarray of float, shape (m, 2)
        Normalized float64 normals array.
    has_neumann : bool
        ``True`` if any node has ``bc_types == 2``.
    """
    if bc_types is not None:
        bc_types_np = np.asarray(bc_types, dtype=np.int32)
        has_neumann = bool(np.any(bc_types_np == 2))
    else:
        bc_types_np = np.zeros(m, dtype=np.int32)
        has_neumann = False

    normals_np = (
        np.asarray(normals, dtype=np.float64)
        if normals is not None
        else np.zeros((m, 2), dtype=np.float64)
    )
    return bc_types_np, normals_np, has_neumann


def Cloud(
    p: np.ndarray,
    vec: np.ndarray,
    L: np.ndarray,
    bc_types: Optional[np.ndarray] = None,
    normals: Optional[np.ndarray] = None,
    spatial_order: int = 2,
) -> np.ndarray:
    """
    Assemble a full dense stencil matrix ``K`` (use ``compute_sparse_matrix`` for large clouds).

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    vec : ndarray of int, shape (m, nvec)
        Neighbor indices per node padded with ``-1``.
    L : ndarray of float, shape (k,)
        Operator vector (5, 6, 14, or 15 entries).
    bc_types : ndarray of int32, shape (m,), optional
        Node classification (``0`` interior, ``1`` Dirichlet, ``2`` Neumann).
    normals : ndarray of float, shape (m, 2), optional
        Unit outward boundary normals.
    spatial_order : {2, 4}, default=2
        Spatial Taylor reconstruction order.

    Returns
    -------
    K : ndarray of float, shape (m, m)
        Dense operator matrix.
    """
    return compute_sparse_matrix(
        np.asarray(p, dtype=np.float64),
        np.asarray(vec, dtype=np.int64),
        np.asarray(L, dtype=np.float64).flatten(),
        symmetric=False,
        bc_types=bc_types,
        normals=normals,
        spatial_order=spatial_order,
    ).toarray()


def _assign_rhs_segment(
    R: np.ndarray,
    mask: np.ndarray,
    p: np.ndarray,
    val: Optional[Union[Callable, np.ndarray, float, int]],
) -> None:
    """
    Evaluate and assign a callable, array, or scalar field into masked RHS entries.

    Parameters
    ----------
    R : ndarray of float, shape (m,)
        Target right-hand side vector (modified in place).
    mask : ndarray of bool, shape (m,)
        Boolean mask selecting target entries.
    p : ndarray of float, shape (m, 3)
        Point cloud coordinates ``[x, y, flag]``.
    val : callable, ndarray, float, or int, optional
        Callable ``f(x, y)``, nodal array, or scalar constant.
    """
    if val is None or not np.any(mask):
        return
    if callable(val):
        R[mask] = val(p[mask, 0], p[mask, 1])
    elif isinstance(val, np.ndarray):
        R[mask] = val[mask]
    elif isinstance(val, (int, float, np.number)):
        R[mask] = float(val)


def RHS(
    p: np.ndarray,
    boun_n: np.ndarray,
    inne_n: np.ndarray,
    phi: Union[Callable, np.ndarray, float, int],
    f: Union[Callable, np.ndarray, float, int],
    bc_types: Optional[np.ndarray] = None,
    neumann_val: Optional[Union[Callable, np.ndarray, float, int]] = None,
) -> np.ndarray:
    """
    Build the right-hand side vector for a stationary BVP on a point cloud.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    boun_n, inne_n : ndarray of bool, shape (m,)
        Boundary and interior node masks.
    phi : callable, ndarray, float, or int
        Dirichlet boundary values ``phi(x, y)``, nodal array, or constant.
    f : callable, ndarray, float, or int
        Interior forcing ``f(x, y)``, nodal array, or constant.
    bc_types : ndarray of int32, shape (m,), optional
        Per-node flags (``0`` interior, ``1`` Dirichlet, ``2`` Neumann).
    neumann_val : callable, ndarray, float, or int, optional
        Neumann normal flux specification on Neumann boundary nodes.

    Returns
    -------
    R : ndarray of float, shape (m,)
        Assembled right-hand side vector.
    """
    R = np.zeros(p.shape[0], dtype=np.float64)
    if bc_types is not None and np.any(bc_types == 2):
        _assign_rhs_segment(R, bc_types == 0, p, f)
        _assign_rhs_segment(R, bc_types == 1, p, phi)
        _assign_rhs_segment(R, bc_types == 2, p, neumann_val)
        return R

    _assign_rhs_segment(R, inne_n, p, f)
    _assign_rhs_segment(R, boun_n, p, phi)
    return R


def _operator_top_block_norm(L_np: np.ndarray, min_req: int) -> float:
    """
    Return the Euclidean norm of the highest-degree derivative block of ``L_np``.
    """
    if min_req == 4 and L_np.shape[0] >= 14:
        block = L_np[9:14]
    elif min_req == 3 and L_np.shape[0] >= 9:
        block = L_np[5:9]
    elif min_req == 2 and L_np.shape[0] >= 5:
        block = L_np[2:5]
    elif L_np.shape[0] >= 2:
        block = L_np[0:2]
    else:
        block = L_np
    return max(float(np.linalg.norm(block)), 1e-30)


def _expand_failed_stars(
    p_np: np.ndarray,
    vec_eff: np.ndarray,
    L_np: np.ndarray,
    row_degrees: np.ndarray,
    order_val: int,
    min_req: int,
    symmetric: bool,
    context: str,
) -> Dict[int, Tuple[np.ndarray, np.ndarray, float]]:
    """
    Expand neighbor rings for interior rows that failed moment/rank checks.

    Raises ``ValueError`` naming any interior node whose required polynomial
    degree remains unattainable even over the full cloud.
    """
    failed_idx = np.where(row_degrees == -1)[0]
    expanded_rows: Dict[int, Tuple[np.ndarray, np.ndarray, float]] = {}
    if failed_idx.size == 0:
        return expanded_rows

    m = p_np.shape[0]
    nvec = vec_eff.shape[1]
    F_react = (
        float(L_np[14])
        if L_np.shape[0] >= 15
        else (float(L_np[5]) if L_np.shape[0] == 6 else 0.0)
    )
    tree = cKDTree(p_np[:, :2])
    k_targets = sorted(
        {
            min(m - 1, max(nvec + 16, 40)),
            min(m - 1, max(2 * nvec, 64)),
            min(m - 1, max(3 * nvec, 96)),
            m - 1,
        }
    )
    if min_req == 4:
        deg_candidates: Tuple[int, ...] = (4,)
    elif min_req == 3:
        deg_candidates = (4, 3)
    elif order_val == 4:
        deg_candidates = (4, 3, 2, 1) if min_req == 1 else (4, 3, 2)
    elif not symmetric:
        deg_candidates = (3, 2, 1) if min_req == 1 else (3, 2)
    else:
        deg_candidates = (2, 1) if min_req == 1 else (2,)

    still_failed = []
    for i_raw in failed_idx:
        i_node = int(i_raw)
        solved = False
        for k_try in k_targets:
            if k_try < 1:
                continue
            _, nb_raw = tree.query(p_np[i_node, :2], k=min(k_try + 1, m))
            nb_arr = np.atleast_1d(np.asarray(nb_raw, dtype=np.int64))
            nb_arr = nb_arr[nb_arr != i_node][:k_try]
            if nb_arr.size == 0:
                continue
            dx_exp = np.ascontiguousarray(p_np[nb_arr, 0] - p_np[i_node, 0], dtype=np.float64)
            dy_exp = np.ascontiguousarray(p_np[nb_arr, 1] - p_np[i_node, 1], dtype=np.float64)
            for deg_try in deg_candidates:
                yy_exp, ok_exp = _solve_taylor_stencil_jit(dx_exp, dy_exp, L_np, deg_try)
                if ok_exp:
                    expanded_rows[i_node] = (
                        nb_arr,
                        np.asarray(yy_exp, dtype=np.float64),
                        float(-np.sum(yy_exp) + F_react),
                    )
                    row_degrees[i_node] = deg_try
                    solved = True
                    break
            if solved:
                break
        if not solved:
            still_failed.append(i_node)

    if still_failed:
        raise _format_failed_nodes_error(
            np.asarray(still_failed, dtype=np.int64), min_req, context
        )
    return expanded_rows


def _record_stencil_diagnostics(
    diagnostics: Optional[Dict[str, Any]],
    row_degrees: np.ndarray,
    expanded_nodes: int,
    min_req: int,
    max_scaled_weight_norm: Optional[float] = None,
    max_normalized_weight_norm: Optional[float] = None,
    max_scaled_weight_node: Optional[int] = None,
    weight_expanded_nodes: int = 0,
    max_scaled_weight: Optional[float] = None,
    weight_expanded_rows: Optional[List[int]] = None,
) -> None:
    """
    Populate an optional diagnostics dictionary with per-degree counts and weight norms.
    """
    if diagnostics is None:
        return
    counts: Dict[int, int] = {}
    for deg in np.unique(row_degrees):
        deg_i = int(deg)
        if deg_i > 0:
            counts[deg_i] = int(np.sum(row_degrees == deg))
    diagnostics["degree_counts"] = counts
    diagnostics["expanded_nodes"] = int(expanded_nodes)
    diagnostics["min_required_degree"] = int(min_req)
    diagnostics["weight_expanded_nodes"] = int(weight_expanded_nodes)
    diagnostics["max_scaled_weight"] = (
        float(max_scaled_weight) if max_scaled_weight is not None else None
    )
    diagnostics["weight_expanded_rows"] = (
        sorted(int(r) for r in weight_expanded_rows) if weight_expanded_rows else []
    )
    if max_scaled_weight_norm is not None:
        diagnostics["max_scaled_weight_norm"] = float(max_scaled_weight_norm)
    if max_normalized_weight_norm is not None:
        diagnostics["max_normalized_weight_norm"] = float(max_normalized_weight_norm)
    if max_scaled_weight_node is not None:
        diagnostics["max_scaled_weight_node"] = int(max_scaled_weight_node)


def _apply_weight_growth_guard(
    p_np: np.ndarray,
    vec_eff: np.ndarray,
    L_np: np.ndarray,
    diag: np.ndarray,
    w: np.ndarray,
    row_degrees: np.ndarray,
    expanded_rows: Dict[int, Tuple[np.ndarray, np.ndarray, float]],
    min_req: int,
    max_scaled_weight: Optional[float],
    diagnostics: Optional[Dict[str, Any]],
) -> Tuple[float, float, int, int, List[int]]:
    """
    Measure scaled weight growth ``R^r * ||row||_1`` and selectively enlarge high-order rows.

    When ``min_req >= 3`` and ``max_scaled_weight`` is not ``None``, any interior row whose
    normalized weight norm ``R^r * ||row||_1 / ||L_r||_2`` exceeds the trigger searches wider
    neighbor stars (``k = 40, 56, 72``) and keeps the candidate with the smallest normalized
    weight norm even if that best candidate still exceeds the trigger threshold.
    """
    m = p_np.shape[0]
    weight_expanded = 0
    weight_expanded_indices: List[int] = []
    max_raw_wn = 0.0
    max_norm_wn = 0.0
    max_wn_node = -1
    inner_rows = np.where(row_degrees > 0)[0]
    if inner_rows.size == 0 or (
        diagnostics is None and not (min_req >= 3 and max_scaled_weight is not None)
    ):
        return max_raw_wn, max_norm_wn, max_wn_node, weight_expanded, weight_expanded_indices

    op_norm = _operator_top_block_norm(L_np, min_req)
    r_pow = max(1, min_req)
    F_react = (
        float(L_np[14])
        if L_np.shape[0] >= 15
        else (float(L_np[5]) if L_np.shape[0] == 6 else 0.0)
    )
    enlarge_tree: Optional[cKDTree] = None
    enlarge_ks = sorted({min(m - 1, 40), min(m - 1, 56), min(m - 1, 72)})
    deg_w_cands: Tuple[int, ...] = (4, 3) if min_req == 3 else (4,)
    for i_raw in inner_rows:
        i_node = int(i_raw)
        if i_node in expanded_rows:
            nb_c, yy_c, d_c = expanded_rows[i_node]
            dx_c = p_np[nb_c, 0] - p_np[i_node, 0]
            dy_c = p_np[nb_c, 1] - p_np[i_node, 1]
            r_c = float(np.max(np.hypot(dx_c, dy_c))) if nb_c.size > 0 else 0.0
            row_l1 = float(np.sum(np.abs(yy_c))) + abs(d_c)
        else:
            v_row = vec_eff[i_node]
            mask_v = v_row != -1
            if not np.any(mask_v):
                continue
            nb_c = v_row[mask_v]
            dx_c = p_np[nb_c, 0] - p_np[i_node, 0]
            dy_c = p_np[nb_c, 1] - p_np[i_node, 1]
            r_c = float(np.max(np.hypot(dx_c, dy_c)))
            row_l1 = float(np.sum(np.abs(w[i_node, mask_v]))) + abs(float(diag[i_node]))
        raw_wn = (r_c**r_pow) * row_l1
        norm_wn = raw_wn / op_norm

        if min_req >= 3 and max_scaled_weight is not None and norm_wn > max_scaled_weight:
            if enlarge_tree is None:
                enlarge_tree = cKDTree(p_np[:, :2])
            best_norm = norm_wn
            best_raw = raw_wn
            best_entry: Optional[Tuple[np.ndarray, np.ndarray, float]] = None
            best_deg = int(row_degrees[i_node])
            for k_try in enlarge_ks:
                if k_try <= nb_c.size:
                    continue
                _, nb_raw = enlarge_tree.query(p_np[i_node, :2], k=min(k_try + 1, m))
                nb_arr = np.atleast_1d(np.asarray(nb_raw, dtype=np.int64))
                nb_arr = nb_arr[nb_arr != i_node][:k_try]
                if nb_arr.size == 0:
                    continue
                dx_e = np.ascontiguousarray(p_np[nb_arr, 0] - p_np[i_node, 0], dtype=np.float64)
                dy_e = np.ascontiguousarray(p_np[nb_arr, 1] - p_np[i_node, 1], dtype=np.float64)
                for deg_try in deg_w_cands:
                    yy_e, ok_e = _solve_taylor_stencil_jit(dx_e, dy_e, L_np, deg_try)
                    if not ok_e:
                        continue
                    r_e = float(np.max(np.hypot(dx_e, dy_e)))
                    d_e = float(-np.sum(yy_e) + F_react)
                    raw_e = (r_e**r_pow) * (float(np.sum(np.abs(yy_e))) + abs(d_e))
                    norm_e = raw_e / op_norm
                    if norm_e < best_norm:
                        best_norm = norm_e
                        best_raw = raw_e
                        best_entry = (nb_arr, np.asarray(yy_e, dtype=np.float64), d_e)
                        best_deg = deg_try
            if best_entry is not None:
                expanded_rows[i_node] = best_entry
                row_degrees[i_node] = best_deg
                raw_wn = best_raw
                norm_wn = best_norm
                weight_expanded += 1
                weight_expanded_indices.append(i_node)

        if norm_wn > max_norm_wn:
            max_norm_wn = norm_wn
            max_raw_wn = raw_wn
            max_wn_node = i_node

    return max_raw_wn, max_norm_wn, max_wn_node, weight_expanded, weight_expanded_indices


def _format_failed_nodes_error(failed_idx: np.ndarray, min_req: int, context: str) -> ValueError:
    """
    Build a clear ``ValueError`` listing nodes where the requested derivative degree failed.
    """
    sample = ", ".join(str(int(idx)) for idx in failed_idx[:10])
    extra = f" (showing first 10 of {len(failed_idx)})" if len(failed_idx) > 10 else ""
    return ValueError(
        f"Cannot attain required polynomial degree {min_req} for {context} on node(s) "
        f"[{sample}]{extra}: star geometry is rank-deficient or fails scaled moment "
        f"reproduction."
    )


def CloudStencil(
    p: np.ndarray,
    vec: np.ndarray,
    L: np.ndarray,
    bc_types: Optional[np.ndarray] = None,
    normals: Optional[np.ndarray] = None,
    spatial_order: int = 2,
    diag_sign_guard: int = 0,
    neumann_lebesgue_max: float = NEUMANN_LEBESGUE_MAX,
    allow_deg3_o2: bool = True,
    diagnostics: Optional[Dict[str, Any]] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Compute compact stencil coefficients ``(diag, w)`` without dense allocation.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    vec : ndarray of int, shape (m, nvec)
        Neighbor indices per node padded with ``-1``.
    L : ndarray of float, shape (k,)
        Operator vector ``[D, E, 2*A, B, 2*C(, F)]`` or 14/15-term 4th-order vector.
    bc_types : ndarray of int32, shape (m,), optional
        Node classification (``0`` interior, ``1`` Dirichlet, ``2`` Neumann).
    normals : ndarray of float, shape (m, 2), optional
        Unit outward boundary normals.
    spatial_order : {2, 4}, default=2
        Spatial Taylor reconstruction order.
    diag_sign_guard : int, default=0
        Optional 4th-order diagonal sign check (``0`` auto, ``-1`` negative, ``+1`` positive).
    neumann_lebesgue_max : float, default=2.5
        Maximum Lebesgue ratio accepted for Neumann directional stencils.
    allow_deg3_o2 : bool, default=True
        Allow degree-3 (9-monomial) cubic error cancellation on ``spatial_order=2``
        interior stars (disabled for conservatively symmetrized wave operators).
    diagnostics : dict, optional
        Mutable dictionary populated with ``degree_counts``, ``expanded_nodes``,
        and ``min_required_degree``.

    Returns
    -------
    diag : ndarray of float, shape (m,)
        Central stencil coefficients.
    w : ndarray of float, shape (m, nvec)
        Neighbor stencil coefficients aligned with ``vec``.
    """
    p_np = np.asarray(p, dtype=np.float64)
    vec_np = np.asarray(vec, dtype=np.int64)
    L_np = np.asarray(L, dtype=np.float64).flatten()
    order_val = _parse_spatial_order(spatial_order)
    min_req = int(_min_required_degree_jit(L_np))
    if order_val < min_req:
        raise ValueError(
            f"Operator requires polynomial degree {min_req}, which needs spatial_order=4 "
            f"(got spatial_order={order_val})."
        )
    bc_arr, norm_arr, has_neu = _prepare_bc_and_normals(p_np.shape[0], bc_types, normals)
    diag, w, row_degrees = _compute_cloud_stencil_jit(
        p_np,
        vec_np,
        L_np,
        bc_arr,
        norm_arr,
        has_neu,
        order_val,
        int(diag_sign_guard),
        float(neumann_lebesgue_max),
        bool(allow_deg3_o2),
    )
    failed_idx = np.where(row_degrees == -1)[0]
    if failed_idx.size > 0:
        raise _format_failed_nodes_error(failed_idx, min_req, "compact stencil assembly")
    _record_stencil_diagnostics(diagnostics, row_degrees, expanded_nodes=0, min_req=min_req)
    return diag, w


def compute_K_matvec(
    p: np.ndarray,
    vec: np.ndarray,
    L: np.ndarray,
    bc_types: Optional[np.ndarray] = None,
    normals: Optional[np.ndarray] = None,
    spatial_order: int = 2,
    diagnostics: Optional[Dict[str, Any]] = None,
    max_scaled_weight: Optional[float] = 3e4,
) -> Callable[[np.ndarray], np.ndarray]:
    """
    Build a matrix-free callable computing ``K @ x`` via Numba JIT.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    vec : ndarray of int, shape (m, nvec)
        Neighbor indices per node padded with ``-1``.
    L : ndarray of float, shape (k,)
        Differential operator vector.
    bc_types : ndarray of int32, shape (m,), optional
        Boundary classification flags.
    normals : ndarray of float, shape (m, 2), optional
        Unit outward boundary normals.
    spatial_order : {2, 4}, default=2
        Spatial Taylor reconstruction order.
    diagnostics : dict, optional
        Mutable dictionary populated with stencil degree, expansion, and weight-norm diagnostics.
    max_scaled_weight : float or None, default=3e4
        Dimensionless trigger on ``R^r * ||row||_1 / ||L_r||_2`` for selective star enlargement
        on direct 3rd-/4th-order operators (``min_required_degree >= 3``). Keeps the best
        improvement across wider stars even if it still exceeds the trigger. Pass ``None`` to
        disable enlargement.

    Returns
    -------
    matvec : callable
        Function ``matvec(x) -> ndarray`` evaluating ``K @ x`` without assembling
        a sparse matrix.
    """
    # 1. Precompute interior-enhanced neighbor stars, stencils, and expanded fallback rows.
    order_val = _parse_spatial_order(spatial_order)
    p_np = np.asarray(p, dtype=np.float64)
    L_np = np.asarray(L, dtype=np.float64).flatten()
    min_req = int(_min_required_degree_jit(L_np))
    if order_val < min_req:
        raise ValueError(
            f"Operator requires polynomial degree {min_req}, which needs spatial_order=4 "
            f"(got spatial_order={order_val})."
        )
    vec_eff = _populate_neumann_interior_stars(p_np, np.asarray(vec, dtype=np.int64), bc_types)
    bc_arr, norm_arr, has_neu = _prepare_bc_and_normals(p_np.shape[0], bc_types, normals)
    diag, w, row_degrees = _compute_cloud_stencil_jit(
        p_np,
        vec_eff,
        L_np,
        bc_arr,
        norm_arr,
        has_neu,
        order_val,
        0,
        float(NEUMANN_LEBESGUE_MAX),
        True,
    )
    expanded_rows = _expand_failed_stars(
        p_np, vec_eff, L_np, row_degrees, order_val, min_req, False, "compact matvec assembly"
    )
    max_raw_wn, max_norm_wn, max_wn_node, weight_expanded, weight_expanded_rows = (
        _apply_weight_growth_guard(
            p_np,
            vec_eff,
            L_np,
            diag,
            w,
            row_degrees,
            expanded_rows,
            min_req,
            max_scaled_weight,
            diagnostics,
        )
    )
    _record_stencil_diagnostics(
        diagnostics,
        row_degrees,
        expanded_nodes=len(expanded_rows),
        min_req=min_req,
        max_scaled_weight_norm=max_raw_wn if max_wn_node >= 0 else None,
        max_normalized_weight_norm=max_norm_wn if max_wn_node >= 0 else None,
        max_scaled_weight_node=max_wn_node if max_wn_node >= 0 else None,
        weight_expanded_nodes=weight_expanded,
        max_scaled_weight=max_scaled_weight,
        weight_expanded_rows=weight_expanded_rows,
    )

    # 2. Wrap the compiled Numba matvec kernel (with expanded-row overrides) in a closure.
    def matvec(x: np.ndarray) -> np.ndarray:
        """
        Apply the matrix-free GFD operator ``K @ x`` using compiled stencil arrays.

        Parameters
        ----------
        x : ndarray of float, shape (m,)
            Input nodal vector.

        Returns
        -------
        y : ndarray of float, shape (m,)
            Result of applying the stencil operator ``K`` to ``x``.
        """
        x_arr = np.asarray(x, dtype=np.float64)
        y = _compute_K_matvec_numba(x_arr, diag, w, vec_eff)
        if expanded_rows:
            for i_node, (nb_arr, yy_exp, diag_val) in expanded_rows.items():
                y[i_node] = diag_val * x_arr[i_node] + float(np.dot(yy_exp, x_arr[nb_arr]))
        return y

    return matvec


def compute_sparse_matrix(
    p: np.ndarray,
    vec: np.ndarray,
    L: np.ndarray,
    symmetric: bool = False,
    bc_types: Optional[np.ndarray] = None,
    normals: Optional[np.ndarray] = None,
    spatial_order: int = 2,
    diag_sign_guard: int = 0,
    diagnostics: Optional[Dict[str, Any]] = None,
    max_scaled_weight: Optional[float] = 3e4,
) -> csr_matrix:
    """
    Assemble the sparse CSR operator matrix ``K`` from GFD stencils.

    Supports optional conservative interior-block graph-Laplacian symmetrization
    (``symmetric=True``) while preserving full interior-to-boundary coupling.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    vec : ndarray of int, shape (m, nvec)
        Neighbor indices per node padded with ``-1``.
    L : ndarray of float, shape (k,)
        Differential operator vector (5, 6, 14, or 15 entries).
    symmetric : bool, default=False
        Apply conservative interior-block symmetrization when ``True``.
    bc_types : ndarray of int32, shape (m,), optional
        Node classification (``0`` interior, ``1`` Dirichlet, ``2`` Neumann).
    normals : ndarray of float, shape (m, 2), optional
        Unit outward boundary normals.
    spatial_order : {2, 4}, default=2
        Spatial Taylor reconstruction order.
    diag_sign_guard : int, default=0
        Optional 4th-order diagonal sign guard (``0`` auto, ``-1`` negative, ``+1`` positive).
    diagnostics : dict, optional
        Mutable dictionary populated with ``degree_counts``, ``expanded_nodes``,
        ``min_required_degree``, ``weight_expanded_nodes``, and scaled weight-norm
        diagnostics (``max_scaled_weight_norm``, ``max_normalized_weight_norm``,
        ``max_scaled_weight_node``).
    max_scaled_weight : float or None, default=3e4
        Dimensionless trigger on ``R^r * ||row||_1 / ||L_r||_2`` for selective
        star enlargement on direct 3rd-/4th-order operators
        (``min_required_degree >= 3``). Retains the candidate with the smallest
        normalized weight norm across wider stars even if it still exceeds the
        trigger. Pass ``None`` to disable enlargement.

    Returns
    -------
    K_mat : scipy.sparse.csr_matrix
        Sparse ``(m, m)`` operator matrix.
    """
    # 1. Stencil calculation (Neumann nodes use dedicated inward interior stars;
    # conservative symmetric wave matrices keep monotone Neumann coupling).
    order_val = _parse_spatial_order(spatial_order)
    p_np = np.asarray(p, dtype=np.float64)
    L_np = np.asarray(L, dtype=np.float64).flatten()
    min_req = int(_min_required_degree_jit(L_np))
    if order_val < min_req:
        raise ValueError(
            f"Operator requires polynomial degree {min_req}, which needs spatial_order=4 "
            f"(got spatial_order={order_val})."
        )
    vec_eff = _populate_neumann_interior_stars(p_np, np.asarray(vec, dtype=np.int64), bc_types)
    neu_leb = NEUMANN_SYMMETRIC_LEBESGUE_MAX if symmetric else NEUMANN_LEBESGUE_MAX
    bc_arr, norm_arr, has_neu = _prepare_bc_and_normals(p_np.shape[0], bc_types, normals)
    diag, w, row_degrees = _compute_cloud_stencil_jit(
        p_np,
        vec_eff,
        L_np,
        bc_arr,
        norm_arr,
        has_neu,
        order_val,
        int(diag_sign_guard),
        float(neu_leb),
        bool(not symmetric),
    )
    m = p_np.shape[0]
    nvec = vec_eff.shape[1]

    # 1b. Expand stars for interior rows that failed moment reproduction / rank checks
    expanded_rows = _expand_failed_stars(
        p_np, vec_eff, L_np, row_degrees, order_val, min_req, symmetric, "sparse operator assembly"
    )

    # 1c. Measure scaled weight growth R^r * ||row||_1 and selectively enlarge extreme
    # high-order (min_req >= 3) rows when normalized growth exceeds max_scaled_weight.
    max_raw_wn, max_norm_wn, max_wn_node, weight_expanded, weight_expanded_rows = (
        _apply_weight_growth_guard(
            p_np,
            vec_eff,
            L_np,
            diag,
            w,
            row_degrees,
            expanded_rows,
            min_req,
            max_scaled_weight,
            diagnostics,
        )
    )

    _record_stencil_diagnostics(
        diagnostics,
        row_degrees,
        expanded_nodes=len(expanded_rows),
        min_req=min_req,
        max_scaled_weight_norm=max_raw_wn if max_wn_node >= 0 else None,
        max_normalized_weight_norm=max_norm_wn if max_wn_node >= 0 else None,
        max_scaled_weight_node=max_wn_node if max_wn_node >= 0 else None,
        weight_expanded_nodes=weight_expanded,
        max_scaled_weight=max_scaled_weight,
        weight_expanded_rows=weight_expanded_rows,
    )

    # 2. Sparse CSR assembly
    valid = vec_eff != -1
    if expanded_rows:
        for i_node in expanded_rows:
            valid[i_node, :] = False
    base_rows = np.repeat(np.arange(m), nvec).reshape(m, -1)[valid]
    base_cols = vec_eff[valid]
    base_data = w[valid]

    diag_mask = np.ones(m, dtype=bool)
    row_parts = [base_rows]
    col_parts = [base_cols]
    data_parts = [base_data]
    if expanded_rows:
        for i_node, (nb_arr, yy_exp, diag_val) in expanded_rows.items():
            diag_mask[i_node] = False
            row_parts.append(np.full(nb_arr.size + 1, i_node, dtype=np.int64))
            col_parts.append(np.concatenate([nb_arr, np.array([i_node], dtype=np.int64)]))
            data_parts.append(np.concatenate([yy_exp, np.array([diag_val], dtype=np.float64)]))

    diag_idx = np.where(diag_mask)[0]
    row_parts.append(diag_idx)
    col_parts.append(diag_idx)
    data_parts.append(diag[diag_idx])
    K_mat = csr_matrix(
        (np.concatenate(data_parts), (np.concatenate(row_parts), np.concatenate(col_parts))),
        shape=(m, m),
    )

    # 3. Conservative interior-block symmetrization (optional, used for O(h^2) waves).
    # Symmetrizing only K_{Omega,Omega} enforces real non-positive eigenvalues while
    # preserving 100% of the interior-to-boundary coupling K_{Omega,Gamma}.
    if symmetric:
        L_flat = np.asarray(L, dtype=float).flatten()
        F_react = (
            L_flat[14] if L_flat.shape[0] >= 15 else (L_flat[5] if L_flat.shape[0] == 6 else 0.0)
        )
        K_off = K_mat.copy()
        K_off.setdiag(0.0)
        K_off.eliminate_zeros()
        if order_val == 2:
            K_off.data = np.maximum(0.0, K_off.data)

        if bc_types is not None:
            bc_arr = np.asarray(bc_types, dtype=np.int32)
            is_inner = bc_arr == 0
            is_diri = bc_arr == 1
            is_neu = bc_arr == 2
        else:
            is_inner = p[:, 2] == 0
            is_diri = ~is_inner
            is_neu = np.zeros(m, dtype=bool)

        Id_in = diags(is_inner.astype(float))
        Id_bd = diags((~is_inner).astype(float))
        K_in_off = Id_in @ K_off
        W_in = 0.5 * ((K_in_off @ Id_in) + (K_in_off @ Id_in).T) + (K_in_off @ Id_bd)
        diag_in = -np.array(W_in.sum(axis=1)).flatten() * is_inner.astype(float)
        if F_react != 0.0:
            diag_in += F_react * is_inner.astype(float)

        K_out = W_in + diags(diag_in) + diags(is_diri.astype(float))
        if np.any(is_neu):
            K_out = K_out + diags(is_neu.astype(float)) @ K_mat
        return K_out.tocsr()

    return K_mat


def assemble_operator_matrix(
    p: np.ndarray,
    L: np.ndarray,
    nvec: int,
    vec: Optional[np.ndarray] = None,
    upwind: bool = False,
    vel_sign: float = -1.0,
    symmetric: bool = False,
    bc_types: Optional[np.ndarray] = None,
    normals: Optional[np.ndarray] = None,
    spatial_order: int = 2,
    diagnostics: Optional[Dict[str, Any]] = None,
) -> Tuple[csr_matrix, np.ndarray]:
    """
    Assemble sparse GFD matrix ``K`` with optional operator-split upwinding.

    When ``upwind=True`` and both diffusive and advective terms are present,
    diffusive, reactive, and boundary rows assemble on balanced isotropic stars
    while first-order advective terms assemble on upstream stars.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud coordinates and boundary flags.
    L : ndarray of float, shape (k,)
        Differential operator vector (5, 6, 14, or 15 entries).
    nvec : int
        Target neighbor count per star.
    vec : ndarray of int, shape (m, nvec), optional
        Precomputed balanced neighbor array.
    upwind : bool, default=False
        Use directional upwind stencils for first-order advection terms.
    vel_sign : float, default=-1.0
        Velocity sign convention (``+1.0`` stationary, ``-1.0`` transient).
    symmetric : bool, default=False
        Apply conservative symmetrization to the diffusive block.
    bc_types : ndarray of int32, shape (m,), optional
        Node classification (``0`` interior, ``1`` Dirichlet, ``2`` Neumann).
    normals : ndarray of float, shape (m, 2), optional
        Unit outward boundary normals.
    spatial_order : {2, 4}, default=2
        Spatial Taylor reconstruction order.
    diagnostics : dict, optional
        Mutable dictionary populated with ``degree_counts``, ``expanded_nodes``,
        and ``min_required_degree``.

    Returns
    -------
    K : scipy.sparse.csr_matrix
        Assembled global sparse operator matrix.
    vec_out : ndarray of int, shape (m, nvec)
        Primary neighbor matrix used for assembly.
    """
    from mGFD.spatial import neighbors as Neighbors

    L_flat = np.asarray(L, dtype=np.float64).ravel()
    order_v = _parse_spatial_order(spatial_order)
    vel_a = float(vel_sign) * float(L_flat[0])
    vel_b = float(vel_sign) * float(L_flat[1])
    has_adv = bool(upwind) and (vel_a != 0.0 or vel_b != 0.0)
    has_diff = bool(np.any(L_flat[2:5] != 0.0)) or (
        L_flat.size >= 14 and bool(np.any(L_flat[5:14] != 0.0))
    )
    min_nb = min(int(nvec), 20) if order_v == 4 else (9 if symmetric else min(int(nvec), 14))

    # 1. Pure isotropic / non-upwind path
    if not has_adv:
        vec_use = Neighbors.compute_neighbors(p, nvec, min_neighbors=min_nb) if vec is None else vec
        K_mat = compute_sparse_matrix(
            p,
            vec_use,
            L_flat,
            symmetric=symmetric,
            bc_types=bc_types,
            normals=normals,
            spatial_order=order_v,
            diagnostics=diagnostics,
        )
        return K_mat, vec_use

    adv_guard = 1 if vel_sign > 0.0 else -1

    # 2. Pure advection upwind path (no diffusive/higher-order terms)
    if not has_diff:
        vec_upw = Neighbors.compute_upwind_neighbors(p, vel_a, vel_b, nvec) if vec is None else vec
        K_adv = compute_sparse_matrix(
            p,
            vec_upw,
            L_flat,
            symmetric=False,
            bc_types=bc_types,
            normals=normals,
            spatial_order=order_v,
            diag_sign_guard=adv_guard,
            diagnostics=diagnostics,
        )
        return K_adv, vec_upw

    # 3. Mixed advection-diffusion split path (balanced diffusion + upwind advection)
    vec_bal = Neighbors.compute_neighbors(p, nvec, min_neighbors=min_nb) if vec is None else vec
    vec_upw = Neighbors.compute_upwind_neighbors(p, vel_a, vel_b, nvec)
    L_diff = L_flat.copy()
    L_diff[0] = 0.0
    L_diff[1] = 0.0
    L_adv = np.zeros_like(L_flat)
    L_adv[0] = L_flat[0]
    L_adv[1] = L_flat[1]

    K_diff = compute_sparse_matrix(
        p,
        vec_bal,
        L_diff,
        symmetric=symmetric,
        bc_types=bc_types,
        normals=normals,
        spatial_order=order_v,
        diagnostics=diagnostics,
    )
    K_adv = compute_sparse_matrix(
        p,
        vec_upw,
        L_adv,
        symmetric=False,
        bc_types=None,
        normals=None,
        spatial_order=order_v,
        diag_sign_guard=adv_guard,
    )

    is_inner = (
        (np.asarray(bc_types, dtype=np.int32) == 0) if bc_types is not None else (p[:, 2] == 0)
    )
    K_split = (K_diff + diags(is_inner.astype(np.float64), format="csr") @ K_adv).tocsr()
    return K_split, vec_bal
