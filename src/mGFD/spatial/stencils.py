"""
mGFD.spatial.stencils - Numba JIT Taylor and Neumann Stencil Solvers

Overview:
    Contains the compiled Numba JIT routines that compute parameter-free Generalized Finite
    Difference (GFD) stencil coefficients for 2D unstructured point clouds:
      - Unified row-scaled Moore-Penrose SVD Taylor stencils at O(h^2), O(h^3), and O(h^4)
      - Spectral Lebesgue stability cascade for 4th-order stars (O(h^4) -> O(h^3) -> O(h^2))
      - Directional Neumann normal-derivative stencils with cycle-free inward-ray fallback
      - Compact stencil assembly (diag, w) and matrix-free K @ x evaluation

Public API:
    SUPPORTED_SPATIAL_ORDERS        Supported Taylor reconstruction orders (2, 4).
    ORDER4_LEBESGUE_MAX             Lebesgue stability limit for interior 4th-order diffusive stars.
    ORDER4_NEUMANN_LEBESGUE_MAX     Tighter Lebesgue limit on stars touching Neumann boundary nodes.
    _parse_spatial_order            Validate spatial_order in {2, 4}.
    _min_required_degree_jit        Return lowest Taylor degree needed for nonzero terms in L.
    _solve_taylor_stencil_jit       Unified row-scaled SVD solver for Taylor degree 2, 3, or 4.
    _solve_high_order_stencil_jit   Lebesgue-stabilized O(h^4) -> O(h^3) cascade solver.
    _solve_neumann_stencil_jit      Directional Neumann boundary normal-derivative stencil solver.
    _compute_cloud_stencil_jit      Parallel compact stencil builder returning (diag, w, degrees).
    _compute_K_matvec_numba         Parallel matrix-free stencil application y = K @ x.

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

from typing import Tuple

import numba as nb
import numpy as np

# Spatial Taylor order and Lebesgue stability constants.
SUPPORTED_SPATIAL_ORDERS: Tuple[int, ...] = (2, 4)
ORDER2_DEG3_LEBESGUE_MAX: float = 3.0
ORDER4_LEBESGUE_MAX: float = 6.0
ORDER4_NEUMANN_LEBESGUE_MAX: float = 1.5
NEUMANN_LEBESGUE_MAX: float = 2.5
NEUMANN_SYMMETRIC_LEBESGUE_MAX: float = 1.2


def _parse_spatial_order(spatial_order: int) -> int:
    """
    Validate the requested spatial Taylor reconstruction order (``2`` or ``4``).

    Parameters
    ----------
    spatial_order : int
        Requested spatial Taylor order.

    Returns
    -------
    order_int : int
        Validated spatial order as a Python integer.
    """
    if isinstance(spatial_order, bool) or not isinstance(spatial_order, (int, np.integer)):
        raise ValueError(
            f"spatial_order must be an integer in {SUPPORTED_SPATIAL_ORDERS}, "
            f"got {type(spatial_order).__name__}."
        )
    order_int = int(spatial_order)
    if order_int not in SUPPORTED_SPATIAL_ORDERS:
        raise ValueError(
            f"Unsupported spatial_order={order_int}. Supported orders: {SUPPORTED_SPATIAL_ORDERS}"
        )
    return order_int


@nb.njit(cache=True)
def _min_required_degree_jit(L: np.ndarray) -> int:
    """
    Return the minimum Taylor polynomial degree needed to represent all nonzero terms in ``L``.

    Parameters
    ----------
    L : ndarray of float, shape (k,)
        Differential operator vector (5, 6, 14, or 15 entries).

    Returns
    -------
    min_degree : int
        Minimum polynomial degree in ``{1, 2, 3, 4}``.
    """
    n_len = L.shape[0]
    if n_len >= 14:
        for k in range(9, 14):
            if L[k] != 0.0:
                return 4
    if n_len >= 9:
        for k in range(5, 9):
            if L[k] != 0.0:
                return 3
    if n_len >= 5:
        for k in range(2, 5):
            if L[k] != 0.0:
                return 2
    return 1


@nb.njit(cache=True, fastmath=True)
def _solve_taylor_stencil_jit(
    dx: np.ndarray, dy: np.ndarray, L: np.ndarray, degree: int = 2
) -> Tuple[np.ndarray, bool]:
    """
    Compute row-scaled Moore-Penrose SVD Taylor stencil coefficients.

    Supports polynomial degrees 1 (2 terms), 2 (5 terms), 3 (9 terms), and
    4 (14 terms). Scaling local offsets by ``r_max = max_j sqrt(dx_j^2 + dy_j^2)``
    preserves the exact minimum-norm pseudoinverse ``M^+ L`` with ``O(1)``
    conditioning across arbitrary domain scales.

    Parameters
    ----------
    dx : ndarray of float, shape (nvec_i,)
        Neighbor x-offsets relative to central node.
    dy : ndarray of float, shape (nvec_i,)
        Neighbor y-offsets relative to central node.
    L : ndarray of float, shape (k,)
        Operator coefficients ``[D, E, A, B, C(, F)]`` or 14/15-term 4th-order vector.
    degree : {1, 2, 3, 4}, default=2
        Taylor polynomial degree.

    Returns
    -------
    YY : ndarray of float, shape (nvec_i,)
        Computed neighbor stencil coefficients.
    ok : bool
        ``True`` if SVD succeeded with finite coefficients.
    """
    nvec_i = dx.shape[0]
    YY_out = np.zeros(nvec_i, dtype=np.float64)
    n_terms = 2 if degree == 1 else (5 if degree == 2 else (9 if degree == 3 else 14))
    min_nb = 2 if degree == 1 else (1 if degree == 2 else (n_terms + 1))
    if nvec_i < min_nb:
        return YY_out, False

    # 1. Enclosing star radius r_max for scale-invariant row scaling
    r_max = 0.0
    for j in range(nvec_i):
        rj = np.sqrt(dx[j] * dx[j] + dy[j] * dy[j])
        if rj > r_max:
            r_max = rj
    if r_max <= 1e-15:
        return YY_out, False

    inv_R = 1.0 / r_max
    inv_R2 = inv_R * inv_R
    inv_R3 = inv_R2 * inv_R
    inv_R4 = inv_R2 * inv_R2

    # 2. Assemble dimensionless Taylor basis Mh (n_terms x nvec_i)
    Mh = np.empty((n_terms, nvec_i), dtype=np.float64)
    for j in range(nvec_i):
        xh = dx[j] * inv_R
        yh = dy[j] * inv_R
        Mh[0, j] = xh
        Mh[1, j] = yh
        if degree >= 2:
            xh2 = xh * xh
            yh2 = yh * yh
            Mh[2, j] = xh2
            Mh[3, j] = xh * yh
            Mh[4, j] = yh2
            if degree >= 3:
                xh3 = xh2 * xh
                yh3 = yh2 * yh
                Mh[5, j] = xh3
                Mh[6, j] = xh2 * yh
                Mh[7, j] = xh * yh2
                Mh[8, j] = yh3
                if degree == 4:
                    Mh[9, j] = xh3 * xh
                    Mh[10, j] = xh3 * yh
                    Mh[11, j] = xh2 * yh2
                    Mh[12, j] = xh * yh3
                    Mh[13, j] = yh3 * yh

    # 3. Scale target operator L by matching inverse powers of r_max
    Lh = np.zeros(n_terms, dtype=np.float64)
    Lh[0] = L[0] * inv_R
    Lh[1] = L[1] * inv_R
    if degree >= 2:
        Lh[2] = L[2] * inv_R2
        Lh[3] = L[3] * inv_R2
        Lh[4] = L[4] * inv_R2
        if degree >= 3 and L.shape[0] >= 9:
            for k in range(5, 9):
                Lh[k] = L[k] * inv_R3
        if degree == 4 and L.shape[0] >= 14:
            for k in range(9, 14):
                Lh[k] = L[k] * inv_R4

    # 4. Thin SVD Moore-Penrose pseudoinverse Mh^+ Lh
    U, S, Vt = np.linalg.svd(Mh, full_matrices=False)
    n_sv = S.shape[0]
    if n_sv == 0 or S[0] <= 0.0:
        return YY_out, False
    if degree >= 3 and (n_sv < n_terms or (S[n_terms - 1] / S[0]) <= 1e-8):
        return YY_out, False

    tol_s = 1e-12 * S[0]
    tmp = np.dot(U.T, Lh)
    for k in range(n_sv):
        tmp[k] = tmp[k] / S[k] if S[k] > tol_s else 0.0
    YY_raw = np.dot(Vt.T, tmp)

    for j in range(nvec_i):
        if not np.isfinite(YY_raw[j]):
            return YY_out, False

    # 5. Verify scaled moment reproduction residual for all accepted degrees
    lh_sq = 0.0
    res_sq = 0.0
    for k in range(n_terms):
        lh_sq += Lh[k] * Lh[k]
        mk = 0.0
        for j in range(nvec_i):
            mk += Mh[k, j] * YY_raw[j]
        diff = mk - Lh[k]
        res_sq += diff * diff
    lh_norm = np.sqrt(lh_sq)
    if np.sqrt(res_sq) > 1e-6 * max(lh_norm, 1e-30):
        return YY_out, False

    for j in range(nvec_i):
        YY_out[j] = YY_raw[j]
    return YY_out, True


@nb.njit(cache=True, fastmath=True)
def _passes_lebesgue_jit(YY: np.ndarray, req_sign: float, max_lebesgue: float) -> bool:
    """
    Check diagonal sign and Lebesgue ratio stability for a stencil coefficient vector.

    Parameters
    ----------
    YY : ndarray of float, shape (nvec_i,)
        Neighbor stencil coefficients.
    req_sign : float
        Required sign (``-1.0`` or ``+1.0``) for the central coefficient ``-sum(YY)``.
    max_lebesgue : float
        Maximum allowed Lebesgue ratio ``sum(|YY|) / |sum(YY)|``.

    Returns
    -------
    passed : bool
        ``True`` when the central coefficient matches ``req_sign`` and the
        Lebesgue ratio does not exceed ``max_lebesgue``.
    """
    diag_val = -np.sum(YY)
    if (diag_val * req_sign) <= 0.0:
        return False
    l1_norm = 0.0
    for j in range(YY.shape[0]):
        l1_norm += abs(YY[j])
    return (l1_norm / abs(diag_val)) <= max_lebesgue


@nb.njit(cache=True, fastmath=True)
def _solve_high_order_stencil_jit(
    dx: np.ndarray,
    dy: np.ndarray,
    L: np.ndarray,
    max_lebesgue: float = ORDER4_LEBESGUE_MAX,
    diag_sign_guard: int = 0,
) -> Tuple[np.ndarray, int]:
    """
    Solve high-order Taylor stencil coefficients with spectral Lebesgue cascading.

    Attempts a 4th-order (14-monomial) stencil and steps down to 3rd-order
    (9-monomial) on unstable one-sided stars only when the operator does not
    contain nonzero 4th-derivative terms. Returns ``deg_used=0`` on failure.

    Parameters
    ----------
    dx : ndarray of float, shape (nvec_i,)
        Neighbor x-offsets relative to the central node.
    dy : ndarray of float, shape (nvec_i,)
        Neighbor y-offsets relative to the central node.
    L : ndarray of float, shape (k,)
        Differential operator vector (5, 6, 14, or 15 entries).
    max_lebesgue : float, default=6.0
        Maximum allowed Lebesgue ratio for high-order stencils.
    diag_sign_guard : int, default=0
        Optional diagonal sign check (``0`` auto, ``-1`` negative, ``+1`` positive).

    Returns
    -------
    YY : ndarray of float, shape (nvec_i,)
        Computed neighbor stencil coefficients (zeros on failure).
    deg_used : int
        Polynomial degree achieved (``4``, ``3``, or ``0`` on failure).
    """
    # Determine whether the Lebesgue stability guard applies (positive-elliptic
    # operators require a negative diagonal; explicit upwind advection sets diag_sign_guard).
    if diag_sign_guard != 0:
        check_lebesgue = True
        req_sign = 1.0 if diag_sign_guard > 0 else -1.0
    else:
        check_lebesgue = (
            (L.shape[0] <= 6)
            and (L[2] >= 0.0)
            and (L[4] >= 0.0)
            and (L[3] == 0.0)
            and ((L[2] + L[4]) > 0.0)
        )
        req_sign = -1.0

    min_req = _min_required_degree_jit(L)

    # 1. Attempt 4th-order (14-monomial) stencil
    YY_o4, ok_o4 = _solve_taylor_stencil_jit(dx, dy, L, 4)
    if ok_o4 and ((not check_lebesgue) or _passes_lebesgue_jit(YY_o4, req_sign, max_lebesgue)):
        return YY_o4, 4

    # 2. Step down to 3rd-order (9-monomial) only if no 4th-derivative terms exist
    if min_req <= 3 and (check_lebesgue or min_req == 3):
        YY_o3, ok_o3 = _solve_taylor_stencil_jit(dx, dy, L, 3)
        if ok_o3 and ((not check_lebesgue) or _passes_lebesgue_jit(YY_o3, req_sign, max_lebesgue)):
            return YY_o3, 3

    return np.zeros(dx.shape[0], dtype=np.float64), 0


@nb.njit(cache=True, fastmath=True)
def _solve_neumann_stencil_jit(
    dx: np.ndarray,
    dy: np.ndarray,
    neigh_indices: np.ndarray,
    p_flags: np.ndarray,
    bc_types: np.ndarray,
    has_neumann: bool,
    nx_i: float,
    ny_i: float,
    spatial_order: int = 2,
    max_lebesgue: float = NEUMANN_LEBESGUE_MAX,
) -> Tuple[float, np.ndarray]:
    """
    Compute directional normal-derivative stencil coefficients for a Neumann node.

    Reuses the parameter-free, row-scaled Moore-Penrose SVD Taylor solver
    (``L = [nx, ny, 0, 0, 0, 0]``) over strictly inward non-Neumann neighbors
    with a Lebesgue stability cascade (degree 4 -> 3 -> 2 -> 1) and a
    cycle-free closest-inward-ray two-point fallback.

    Parameters
    ----------
    dx : ndarray of float, shape (nvec_i,)
        Neighbor x-offsets relative to the Neumann boundary node.
    dy : ndarray of float, shape (nvec_i,)
        Neighbor y-offsets relative to the Neumann boundary node.
    neigh_indices : ndarray of int, shape (nvec_i,)
        Global node indices aligned with ``dx`` and ``dy``.
    p_flags : ndarray of float, shape (m,)
        Boundary classification flags from column 2 of the point cloud.
    bc_types : ndarray of int32, shape (m,)
        Per-node BC flags (``0`` interior, ``1`` Dirichlet, ``2`` Neumann).
    has_neumann : bool
        ``True`` when Neumann boundary nodes exist in the problem.
    nx_i : float
        Outward unit normal x-component at the Neumann node.
    ny_i : float
        Outward unit normal y-component at the Neumann node.
    spatial_order : {2, 4}, default=2
        Spatial Taylor reconstruction order.
    max_lebesgue : float, default=2.5
        Maximum Lebesgue ratio accepted in the directional cascade.

    Returns
    -------
    w_diag : float
        Central stencil coefficient for the Neumann node.
    w_out : ndarray of float, shape (nvec_i,)
        Neighbor stencil coefficients aligned with ``neigh_indices``.
    """
    nvec_i = dx.shape[0]
    w_out = np.zeros(nvec_i, dtype=np.float64)

    # 1. Collect strictly inward non-Neumann neighbors (dx * nx + dy * ny < 0)
    # so points across narrow bays or other Neumann boundary nodes never enter
    # the one-sided directional star.
    k_valid = 0
    for j in range(nvec_i):
        v1 = neigh_indices[j]
        if (not (has_neumann and bc_types[v1] == 2)) and (dx[j] * nx_i + dy[j] * ny_i) < -1e-6:
            k_valid += 1

    if k_valid >= 2:
        sub_dx = np.empty(k_valid, dtype=np.float64)
        sub_dy = np.empty(k_valid, dtype=np.float64)
        sub_map = np.empty(k_valid, dtype=np.int64)
        idx = 0
        for j in range(nvec_i):
            v1 = neigh_indices[j]
            if (not (has_neumann and bc_types[v1] == 2)) and (dx[j] * nx_i + dy[j] * ny_i) < -1e-6:
                sub_dx[idx] = dx[j]
                sub_dy[idx] = dy[j]
                sub_map[idx] = j
                idx += 1

        L_neu = np.array([nx_i, ny_i, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)

        # 2. High-order Taylor SVD cascade (degree 4 -> 3 -> 2 for O4, degree 2 for O2).
        # Conservative symmetric wave runs pass max_lebesgue = 1.2 so boundary
        # coupling remains near-monotone without Schur-complement amplification.
        if spatial_order == 4 and k_valid >= 15:
            YY4, ok4 = _solve_taylor_stencil_jit(sub_dx, sub_dy, L_neu, 4)
            if ok4 and _passes_lebesgue_jit(YY4, 1.0, max_lebesgue):
                for m_i in range(k_valid):
                    w_out[sub_map[m_i]] = YY4[m_i]
                return float(-np.sum(w_out)), w_out

        if spatial_order == 4 and k_valid >= 10:
            YY3, ok3 = _solve_taylor_stencil_jit(sub_dx, sub_dy, L_neu, 3)
            if ok3 and _passes_lebesgue_jit(YY3, 1.0, max_lebesgue):
                for m_i in range(k_valid):
                    w_out[sub_map[m_i]] = YY3[m_i]
                return float(-np.sum(w_out)), w_out

        if k_valid >= 6:
            YY2, ok2 = _solve_taylor_stencil_jit(sub_dx, sub_dy, L_neu, 2)
            if ok2 and _passes_lebesgue_jit(YY2, 1.0, max_lebesgue):
                for m_i in range(k_valid):
                    w_out[sub_map[m_i]] = YY2[m_i]
                return float(-np.sum(w_out)), w_out

        # 3. Local linear 2-term Taylor SVD fallback using only the closest <= 3
        # inward neighbors (strictly first interior layer) so minimum-norm SVD
        # preserves 1/h local resolution with monotone Lebesgue ratio <= 1.15.
        k_lin = 3 if k_valid > 3 else k_valid
        YY1, ok1 = _solve_taylor_stencil_jit(sub_dx[:k_lin], sub_dy[:k_lin], L_neu, 1)
        if ok1 and _passes_lebesgue_jit(YY1, 1.0, 1.15):
            for m_i in range(k_lin):
                w_out[sub_map[m_i]] = YY1[m_i]
            return float(-np.sum(w_out)), w_out

    # 4. Fallback: exact two-point directional difference (u_i - u_j) / (d * cos(theta))
    # along the closest strongly inward ray, heavily penalizing other Neumann boundary
    # nodes so boundary rows never form singular cycles.
    w_out[:] = 0.0
    best_j = 0
    min_score = 1e9
    for j in range(nvec_i):
        v1 = neigh_indices[j]
        dist_j = np.sqrt(dx[j] * dx[j] + dy[j] * dy[j] + 1e-14)
        cos_j = -(dx[j] * nx_i + dy[j] * ny_i) / dist_j
        is_other_neu = has_neumann and (bc_types[v1] == 2)
        penalty = 1000.0 if is_other_neu else (0.0 if p_flags[v1] == 0.0 else 10.0)
        geom_score = (dist_j / max(cos_j, 0.25)) if cos_j > 1e-4 else (100.0 + dist_j)
        score = geom_score + penalty
        if score < min_score:
            min_score, best_j = score, j

    dist = np.sqrt(dx[best_j] * dx[best_j] + dy[best_j] * dy[best_j] + 1e-14)
    cos_theta = max(-(dx[best_j] * nx_i + dy[best_j] * ny_i) / dist, 0.5)
    w_diag = 1.0 / (dist * cos_theta)
    w_out[best_j] = -w_diag
    return w_diag, w_out


@nb.njit(cache=True, fastmath=True, parallel=True)
def _compute_cloud_stencil_jit(
    p: np.ndarray,
    vec: np.ndarray,
    L: np.ndarray,
    bc_types: np.ndarray,
    normals: np.ndarray,
    has_neumann: bool,
    spatial_order: int = 2,
    diag_sign_guard: int = 0,
    neumann_lebesgue_max: float = NEUMANN_LEBESGUE_MAX,
    allow_deg3_o2: bool = True,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute the compact stencil representation ``(diag, w, row_degrees)`` for all nodes.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    vec : ndarray of int, shape (m, nvec)
        Neighbor indices per node padded with ``-1``.
    L : ndarray of float, shape (k,)
        Operator coefficients ``[D, E, A, B, C(, F)]`` or 14/15-term vector.
    bc_types : ndarray of int32, shape (m,)
        Node classification (``0`` interior, ``1`` Dirichlet, ``2`` Neumann).
    normals : ndarray of float, shape (m, 2)
        Unit outward boundary normal vectors.
    has_neumann : bool
        ``True`` if any Neumann boundary nodes exist.
    spatial_order : {2, 4}, default=2
        Spatial Taylor reconstruction order.
    diag_sign_guard : int, default=0
        Optional high-order diagonal sign guard (``0`` auto, ``-1`` negative, ``+1`` positive).
    neumann_lebesgue_max : float, default=2.5
        Maximum Lebesgue ratio accepted for Neumann directional stencils.
    allow_deg3_o2 : bool, default=True
        Allow degree-3 (9-monomial) cubic error cancellation on ``spatial_order=2`` stars.

    Returns
    -------
    diag : ndarray of float, shape (m,)
        Central stencil coefficients.
    w : ndarray of float, shape (m, nvec)
        Neighbor stencil coefficients ordered to match ``vec`` indices.
    row_degrees : ndarray of int32, shape (m,)
        Taylor polynomial degree used per interior row (``-1`` if required degree failed).
    """
    # 1. Initialize output stencil arrays and diagonal-sign guard
    m = p.shape[0]
    nvec = vec.shape[1]
    diag = np.zeros(m, dtype=np.float64)
    w = np.zeros((m, nvec), dtype=np.float64)
    row_degrees = np.zeros(m, dtype=np.int32)
    p_flags = p[:, 2]
    min_req = _min_required_degree_jit(L)
    F_react = L[14] if L.shape[0] >= 15 else (L[5] if L.shape[0] == 6 else 0.0)

    if diag_sign_guard != 0:
        check_leb_o2 = True
        req_sign_o2 = 1.0 if diag_sign_guard > 0 else -1.0
    else:
        check_leb_o2 = (
            (L.shape[0] <= 6)
            and (L[2] >= 0.0)
            and (L[4] >= 0.0)
            and (L[3] == 0.0)
            and ((L[2] + L[4]) > 0.0)
        )
        req_sign_o2 = -1.0

    # 2. Evaluate node stencils independently in parallel across CPU threads
    for i in nb.prange(m):  # type: ignore
        is_neumann = has_neumann and (bc_types[i] == 2)
        if p[i, 2] == 0 or is_neumann:
            # 3. Pack non-padded (-1) neighbor coordinate offsets for star i
            nvec_i = 0
            for j in range(nvec):
                if vec[i, j] != -1:
                    nvec_i += 1

            if nvec_i == 0:
                diag[i] = 0.0 if (min_req >= 3 and not is_neumann) else 1.0
                row_degrees[i] = -1 if (min_req >= 3 and not is_neumann) else 0
                continue

            dx = np.empty(nvec_i, dtype=np.float64)
            dy = np.empty(nvec_i, dtype=np.float64)
            neigh_indices = np.empty(nvec_i, dtype=np.int64)
            idx = 0
            for j in range(nvec):
                v1 = vec[i, j]
                if v1 != -1:
                    dx[idx] = p[v1, 0] - p[i, 0]
                    dy[idx] = p[v1, 1] - p[i, 1]
                    neigh_indices[idx] = v1
                    idx += 1

            # 4. Solve Neumann or interior Taylor stencil coefficients
            if is_neumann:
                # Neumann boundary row: discrete outward normal derivative du/dn
                diag_val, YY = _solve_neumann_stencil_jit(
                    dx,
                    dy,
                    neigh_indices,
                    p_flags,
                    bc_types,
                    has_neumann,
                    normals[i, 0],
                    normals[i, 1],
                    spatial_order,
                    neumann_lebesgue_max,
                )
                valid_YY = True
            else:
                # Interior PDE row: try O(h^4) -> O(h^3) cascade first when requested,
                # tightening the Lebesgue bound on stars touching Neumann nodes to
                # prevent Schur-complement amplification at concave inlets.
                valid_YY = False
                row_deg = -1
                YY = np.zeros(nvec_i, dtype=np.float64)
                if spatial_order == 4:
                    leb_cap = ORDER4_LEBESGUE_MAX
                    if has_neumann:
                        for j in range(nvec_i):
                            if bc_types[neigh_indices[j]] == 2:
                                leb_cap = ORDER4_NEUMANN_LEBESGUE_MAX
                                break
                    YY_o4, deg_used = _solve_high_order_stencil_jit(
                        dx, dy, L, leb_cap, diag_sign_guard
                    )
                    if deg_used > 0:
                        YY, valid_YY, row_deg = YY_o4, True, deg_used
                elif allow_deg3_o2 and nvec_i >= 10:
                    # Use degree-3 (9-monomial) Taylor SVD on spatial_order=2 to
                    # cancel O(h^3) * O(h^-2) = O(h^1) cubic error on irregular clouds.
                    leb_cap = ORDER2_DEG3_LEBESGUE_MAX
                    if has_neumann:
                        for j in range(nvec_i):
                            if bc_types[neigh_indices[j]] == 2:
                                leb_cap = ORDER4_NEUMANN_LEBESGUE_MAX
                                break
                    YY_o3, ok_o3 = _solve_taylor_stencil_jit(dx, dy, L, 3)
                    if ok_o3 and (
                        (not check_leb_o2) or _passes_lebesgue_jit(YY_o3, req_sign_o2, leb_cap)
                    ):
                        YY, valid_YY, row_deg = YY_o3, True, 3

                # Fall back to exact 2nd-order row-scaled SVD ONLY when operator
                # contains no nonzero 3rd- or 4th-derivative terms.
                if (not valid_YY) and (min_req <= 2):
                    YY_o2, ok_o2 = _solve_taylor_stencil_jit(dx, dy, L, 2)
                    if ok_o2:
                        YY, valid_YY, row_deg = YY_o2, True, 2
                if (not valid_YY) and (min_req == 1):
                    YY_o1, ok_o1 = _solve_taylor_stencil_jit(dx, dy, L, 1)
                    if ok_o1:
                        YY, valid_YY, row_deg = YY_o1, True, 1
                row_degrees[i] = row_deg
                diag_val = (-np.sum(YY) + F_react) if valid_YY else 0.0

            # 5. Scatter compact neighbor coefficients back into the padded (m, nvec) layout
            diag[i] = diag_val
            if valid_YY:
                idx = 0
                for j in range(nvec):
                    if vec[i, j] != -1:
                        w[i, j] = YY[idx]
                        idx += 1
        elif p[i, 2] == 1 or p[i, 2] == 2:
            # Dirichlet boundary node: identity row enforcing u_i = g_D(p_i)
            diag[i] = 1.0

    return diag, w, row_degrees


@nb.njit(cache=True, fastmath=True, parallel=True)
def _compute_K_matvec_numba(
    x: np.ndarray, diag: np.ndarray, w: np.ndarray, vec: np.ndarray
) -> np.ndarray:
    """
    Apply compact stencil representation ``(diag, w, vec)`` to vector ``x`` in parallel.

    Parameters
    ----------
    x : ndarray of float, shape (m,)
        Input nodal vector.
    diag : ndarray of float, shape (m,)
        Central stencil coefficients.
    w : ndarray of float, shape (m, nvec)
        Neighbor stencil coefficients aligned with ``vec``.
    vec : ndarray of int, shape (m, nvec)
        Neighbor indices per node padded with ``-1``.

    Returns
    -------
    y : ndarray of float, shape (m,)
        Resulting nodal vector ``K @ x``.
    """
    m = x.shape[0]
    nvec = vec.shape[1]
    y = np.empty(m, dtype=np.float64)
    for i in nb.prange(m):  # type: ignore
        acc = diag[i] * x[i]
        for j in range(nvec):
            v_idx = vec[i, j]
            if v_idx != -1:
                acc += w[i, j] * x[v_idx]
        y[i] = acc
    return y
