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

from typing import Callable, Optional, Tuple, Union

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.spatial import cKDTree

from mGFD.spatial.stencils import (
    NEUMANN_LEBESGUE_MAX,
    NEUMANN_SYMMETRIC_LEBESGUE_MAX,
    _compute_cloud_stencil_jit,
    _compute_K_matvec_numba,
    _parse_spatial_order,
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
    bc_arr, norm_arr, has_neu = _prepare_bc_and_normals(p_np.shape[0], bc_types, normals)
    return _compute_cloud_stencil_jit(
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


def compute_K_matvec(
    p: np.ndarray,
    vec: np.ndarray,
    L: np.ndarray,
    bc_types: Optional[np.ndarray] = None,
    normals: Optional[np.ndarray] = None,
    spatial_order: int = 2,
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

    Returns
    -------
    matvec : callable
        Function ``matvec(x) -> ndarray`` evaluating ``K @ x`` without assembling
        a sparse matrix.
    """
    # 1. Precompute interior-enhanced neighbor stars and GFD stencil coefficients.
    p_np = np.asarray(p, dtype=np.float64)
    vec_eff = _populate_neumann_interior_stars(p_np, np.asarray(vec, dtype=np.int64), bc_types)
    diag, w = CloudStencil(
        p_np,
        vec_eff,
        L,
        bc_types=bc_types,
        normals=normals,
        spatial_order=spatial_order,
    )

    # 2. Wrap the compiled Numba matvec kernel in a closure over the stencil arrays.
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
        return _compute_K_matvec_numba(np.asarray(x, dtype=np.float64), diag, w, vec_eff)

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

    Returns
    -------
    K_mat : scipy.sparse.csr_matrix
        Sparse ``(m, m)`` operator matrix.
    """
    # 1. Stencil calculation (Neumann nodes use dedicated inward interior stars;
    # conservative symmetric wave matrices keep monotone Neumann coupling).
    order_val = _parse_spatial_order(spatial_order)
    p_np = np.asarray(p, dtype=np.float64)
    vec_eff = _populate_neumann_interior_stars(p_np, np.asarray(vec, dtype=np.int64), bc_types)
    neu_leb = NEUMANN_SYMMETRIC_LEBESGUE_MAX if symmetric else NEUMANN_LEBESGUE_MAX
    diag, w = CloudStencil(
        p_np,
        vec_eff,
        L,
        bc_types=bc_types,
        normals=normals,
        spatial_order=order_val,
        diag_sign_guard=diag_sign_guard,
        neumann_lebesgue_max=neu_leb,
        allow_deg3_o2=not symmetric,
    )
    m = p_np.shape[0]

    # 2. Sparse CSR assembly
    valid = vec_eff != -1
    rows = np.concatenate(
        [np.repeat(np.arange(m), vec_eff.shape[1]).reshape(m, -1)[valid], np.arange(m)]
    )
    cols = np.concatenate([vec_eff[valid], np.arange(m)])
    data = np.concatenate([w[valid], diag])
    K_mat = csr_matrix((data, (rows, cols)), shape=(m, m))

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
