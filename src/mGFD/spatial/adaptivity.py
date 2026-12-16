"""
mGFD.spatial.adaptivity - Meshless A Posteriori Error Estimation and Local Node Refinement

Overview:
    Provides meshless gradient/Hessian recovery, a posteriori error indicators, and dynamic local
    interior node insertion (h-adaptivity) without remeshing or polygonal mesh reconstruction.
    Refinement strictly preserves existing boundary nodes and uses outward boundary normal checks
    to prevent exterior node leakage on non-convex domains and multi-connected regions.

Public API:
    SUPPORTED_ERROR_INDICATORS  Tuple of supported a posteriori error indicator method names.
    compute_gradient            Evaluate discrete spatial derivatives (u_x, u_y) via GFD stencils.
    compute_error_indicator     Compute local a posteriori error indicators at interior nodes.
    refine_cloud                Insert interior nodes around high-error regions without remeshing.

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

from typing import Callable, List, Optional, Tuple, Union

import numpy as np
from scipy.spatial import KDTree

import mGFD.spatial.gammas as Gammas
import mGFD.spatial.neighbors as Neighbors
from mGFD.spatial.normals import estimate_cloud_normals

# Supported a posteriori error indicator methods.
SUPPORTED_ERROR_INDICATORS: Tuple[str, ...] = (
    "gradient",
    "curvature",
    "residual",
    "combined",
)


def _parse_error_indicator(method: str) -> str:
    """
    Validate and normalize the requested a posteriori error indicator method name.

    Parameters
    ----------
    method : str
        Error indicator identifier.

    Returns
    -------
    normalized : str
        Canonical lowercase indicator name.
    """
    if not isinstance(method, str):
        raise ValueError(
            f"Unsupported error indicator '{method}'. "
            f"Supported methods: {SUPPORTED_ERROR_INDICATORS}."
        )
    normalized = method.strip().lower()
    if normalized not in SUPPORTED_ERROR_INDICATORS:
        raise ValueError(
            f"Unsupported error indicator '{method}'. "
            f"Supported methods: {SUPPORTED_ERROR_INDICATORS}."
        )
    return normalized


def _local_node_spacing(p_xy: np.ndarray) -> np.ndarray:
    """
    Compute the nearest-neighbor Euclidean spacing ``h_i`` for every 2D cloud node.

    Parameters
    ----------
    p_xy : ndarray of float, shape (m, 2)
        2D node coordinates ``[x, y]``.

    Returns
    -------
    h : ndarray of float, shape (m,)
        Distance to the closest distinct node for each point.
    """
    m = p_xy.shape[0]
    if m < 2:
        return np.zeros(m, dtype=np.float64)
    tree = KDTree(p_xy)
    distances, _ = tree.query(p_xy, k=2, workers=-1)
    return np.asarray(distances[:, 1], dtype=np.float64)


def _evaluate_source_array(
    p: np.ndarray, source: Optional[Union[Callable, np.ndarray, float, int]]
) -> np.ndarray:
    """
    Evaluate a stationary PDE source specification at all cloud nodes.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    source : callable, ndarray, float, or int, optional
        Forcing function ``f(x, y)``, 1D array, scalar, or ``None``.

    Returns
    -------
    f_vec : ndarray of float, shape (m,)
        Evaluated source values at all nodes.
    """
    m = p.shape[0]
    if source is None:
        return np.zeros(m, dtype=np.float64)
    if callable(source):
        try:
            val = np.asarray(source(p[:, 0], p[:, 1]), dtype=np.float64)
        except TypeError:
            val = np.asarray(source(p[:, 0], p[:, 1], 0.0), dtype=np.float64)
        if val.ndim == 0:
            return np.full(m, float(val), dtype=np.float64)
        return val.reshape(m)
    if isinstance(source, np.ndarray):
        arr = np.asarray(source, dtype=np.float64)
        if arr.ndim == 1 and arr.shape[0] == m:
            return arr
        if arr.ndim == 2 and arr.shape[0] == m:
            return arr[:, -1]
        raise ValueError(f"Source array shape {arr.shape} is incompatible with cloud size {m}.")
    return np.full(m, float(source), dtype=np.float64)


def compute_gradient(
    p: np.ndarray, vec: Optional[np.ndarray], u: np.ndarray, spatial_order: int = 2
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Evaluate discrete spatial partial derivatives ``(du/dx, du/dy)`` on a cloud.

    Supports both stationary 1D fields ``(m,)`` and transient 2D fields ``(m, t)``.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    vec : ndarray of int, shape (m, nvec), optional
        Neighbor indices per node (computed automatically when ``None``).
    u : ndarray of float, shape (m,) or (m, t)
        Scalar field values at cloud nodes.
    spatial_order : {2, 4}, default=2
        Spatial Taylor reconstruction order.

    Returns
    -------
    u_x, u_y : ndarray of float, shape (m,) or (m, t)
        Discrete partial derivatives matching the shape of ``u``.
    """
    # 1. Input validation and normalization
    p_np = np.asarray(p, dtype=np.float64)
    u_np = np.asarray(u, dtype=np.float64)
    order_val = Gammas._parse_spatial_order(spatial_order)
    if p_np.ndim != 2 or p_np.shape[1] < 3:
        raise ValueError("Point cloud 'p' must be a 2D array with shape (m, 3).")
    m = p_np.shape[0]
    if u_np.shape[0] != m:
        raise ValueError(
            f"Solution leading dimension ({u_np.shape[0]}) does not match cloud size ({m})."
        )

    # 2. Resolve neighbor matrix if omitted
    if vec is None:
        nvec_use = 25 if order_val == 4 else 15
        min_nb = min(nvec_use, 20) if order_val == 4 else 9
        vec_use = Neighbors.compute_neighbors(p_np, nvec_use, min_neighbors=min_nb)
    else:
        vec_use = np.asarray(vec, dtype=np.int64)

    # 3. Assemble first-derivative sparse operators on all nodes
    p_all_inner = p_np.copy()
    p_all_inner[:, 2] = 0.0
    L_x = np.array([1.0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    L_y = np.array([0.0, 1.0, 0.0, 0.0, 0.0], dtype=np.float64)

    K_x = Gammas.compute_sparse_matrix(p_all_inner, vec_use, L_x, spatial_order=order_val)
    K_y = Gammas.compute_sparse_matrix(p_all_inner, vec_use, L_y, spatial_order=order_val)

    # 4. Apply derivative matrices to 1D or 2D solution field
    u_x = np.asarray(K_x @ u_np, dtype=np.float64)
    u_y = np.asarray(K_y @ u_np, dtype=np.float64)
    return u_x, u_y


def compute_error_indicator(
    p: np.ndarray,
    vec: Optional[np.ndarray],
    u: np.ndarray,
    operator: Optional[np.ndarray] = None,
    source: Optional[Union[Callable, np.ndarray, float, int]] = None,
    method: str = "combined",
) -> np.ndarray:
    """
    Compute a physically scaled local a posteriori error indicator at each node.

    Boundary nodes receive ``0.0`` so refinement strictly targets interior
    regions. For transient solutions ``(m, t)``, the indicator takes the
    temporal maximum envelope across all steps.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    vec : ndarray of int, shape (m, nvec), optional
        Neighbor indices per node (computed automatically when ``None``).
    u : ndarray of float, shape (m,) or (m, t)
        Numerical solution field.
    operator : ndarray of float, shape (k,), optional
        PDE spatial operator vector (required for ``method='residual'``).
    source : callable, ndarray, float, or int, optional
        Stationary forcing term ``f(x, y)``.
    method : {'gradient', 'curvature', 'residual', 'combined'}, default='combined'
        Error indicator formula:

        - `'gradient'`: $h_i \\|\\nabla u_i\\|_2$
        - `'curvature'`: $\\frac{1}{2} h_i^2 \\|H(u_i)\\|_F$
        - `'residual'`: $h_i^2 |r_i| / s_{\\text{op}}$ using a 4th-order defect
        - `'combined'`: root-sum-square combining curvature, residual, and scaled gradient

    Returns
    -------
    eta : ndarray of float, shape (m,)
        Non-negative local error indicators (zero on boundaries).
    """
    # 1. Input validation and geometric spacing
    method_norm = _parse_error_indicator(method)
    p_np = np.asarray(p, dtype=np.float64)
    u_np = np.asarray(u, dtype=np.float64)
    if p_np.ndim != 2 or p_np.shape[1] < 3:
        raise ValueError("Point cloud 'p' must be a 2D array with shape (m, 3).")
    m = p_np.shape[0]
    if u_np.shape[0] != m:
        raise ValueError(
            f"Solution leading dimension ({u_np.shape[0]}) does not match cloud size ({m})."
        )
    if method_norm == "residual" and operator is None:
        raise ValueError("Method 'residual' requires 'operator' to be provided.")

    inner_mask = p_np[:, 2] == 0.0
    h_local = _local_node_spacing(p_np[:, :2])
    is_trans = u_np.ndim == 2 and u_np.shape[1] > 1
    u_2d = u_np if is_trans else u_np.reshape(m, 1)

    if vec is None:
        vec_use = Neighbors.compute_neighbors(p_np, 15, min_neighbors=9)
    else:
        vec_use = np.asarray(vec, dtype=np.int64)

    # 2. Gradient indicator: h_i * ||grad u_i||_2
    eta_grad = np.zeros(m, dtype=np.float64)
    if method_norm in ("gradient", "combined"):
        ux, uy = compute_gradient(p_np, vec_use, u_2d, spatial_order=2)
        grad_mag = np.sqrt(ux * ux + uy * uy)
        grad_env = np.max(grad_mag, axis=1)
        eta_grad = h_local * grad_env
        eta_grad[~inner_mask] = 0.0

    # 3. Curvature indicator: 0.5 * h_i^2 * ||H(u_i)||_F
    eta_curv = np.zeros(m, dtype=np.float64)
    if method_norm in ("curvature", "combined"):
        L_xx = np.array([0.0, 0.0, 2.0, 0.0, 0.0], dtype=np.float64)
        L_xy = np.array([0.0, 0.0, 0.0, 1.0, 0.0], dtype=np.float64)
        L_yy = np.array([0.0, 0.0, 0.0, 0.0, 2.0], dtype=np.float64)

        K_xx = Gammas.compute_sparse_matrix(p_np, vec_use, L_xx, spatial_order=2)
        K_xy = Gammas.compute_sparse_matrix(p_np, vec_use, L_xy, spatial_order=2)
        K_yy = Gammas.compute_sparse_matrix(p_np, vec_use, L_yy, spatial_order=2)

        u_xx = np.asarray(K_xx @ u_2d, dtype=np.float64)
        u_xy = np.asarray(K_xy @ u_2d, dtype=np.float64)
        u_yy = np.asarray(K_yy @ u_2d, dtype=np.float64)

        hess_frob = np.sqrt(u_xx * u_xx + 2.0 * u_xy * u_xy + u_yy * u_yy)
        hess_env = np.max(hess_frob, axis=1)
        eta_curv = 0.5 * (h_local * h_local) * hess_env
        eta_curv[~inner_mask] = 0.0

    # 4. Hierarchical 4th-order defect residual indicator: h_i^2 * |r_i| / s_op
    eta_res = np.zeros(m, dtype=np.float64)
    if method_norm == "residual" or (method_norm == "combined" and operator is not None):
        op_arr = np.asarray(operator, dtype=np.float64).flatten()
        # Verify sufficient neighbor count for 4th-order operator evaluation
        has_o4_stars = (
            vec_use.shape[1] >= 15
            and np.any(inner_mask)
            and int(np.median(np.sum(vec_use[inner_mask] != -1, axis=1))) >= 15
        )
        vec4 = (
            vec_use
            if has_o4_stars
            else Neighbors.compute_neighbors(
                p_np, min(25, max(m - 1, 1)), min_neighbors=min(20, max(m - 1, 1))
            )
        )

        K4 = Gammas.compute_sparse_matrix(p_np, vec4, op_arr, spatial_order=4)
        K4_u = np.asarray(K4 @ u_2d, dtype=np.float64)

        # Compute operator magnitude scale so indicator keeps physical units of u
        h_char = float(np.median(h_local[inner_mask])) if np.any(inner_mask) else 1.0
        diff_mag = abs(op_arr[2]) + abs(op_arr[3]) + abs(op_arr[4])
        adv_mag = h_char * (abs(op_arr[0]) + abs(op_arr[1]))
        op_scale = max(diff_mag, adv_mag, 1.0)

        use_hierarchical_diff = is_trans or (source is None)
        if not use_hierarchical_diff:
            f_vec = _evaluate_source_array(p_np, source).reshape(m, 1)
            defect_raw = np.abs(K4_u - f_vec)
            ref_scale = (
                max(
                    float(np.max(np.abs(f_vec[inner_mask]))),
                    float(np.max(np.abs(K4_u[inner_mask]))),
                    1.0,
                )
                if np.any(inner_mask)
                else 1.0
            )
            if np.any(inner_mask) and float(np.max(defect_raw[inner_mask])) <= 1e-10 * ref_scale:
                use_hierarchical_diff = True
            else:
                res_env = np.max(defect_raw, axis=1)

        if use_hierarchical_diff:
            K2 = Gammas.compute_sparse_matrix(p_np, vec_use, op_arr, spatial_order=2)
            K2_u = np.asarray(K2 @ u_2d, dtype=np.float64)
            res_env = np.max(np.abs(K4_u - K2_u), axis=1)

        eta_res = (h_local * h_local) * res_env / op_scale
        eta_res[~inner_mask] = 0.0

    # 5. Return requested error indicator
    if method_norm == "gradient":
        return eta_grad
    if method_norm == "curvature":
        return eta_curv
    if method_norm == "residual":
        return eta_res

    eta_comb = np.sqrt(eta_curv * eta_curv + eta_res * eta_res + (0.25 * eta_grad) ** 2)
    eta_comb[~inner_mask] = 0.0
    return eta_comb


def refine_cloud(
    p: np.ndarray,
    indicator: np.ndarray,
    refine_fraction: float = 0.15,
    dorfler_theta: Optional[float] = None,
    min_spacing_factor: float = 0.50,
    max_new_points: Optional[int] = None,
    normals: Optional[np.ndarray] = None,
) -> np.ndarray:
    """
    Adaptively insert new interior nodes around high-error regions without remeshing.

    Marks interior nodes by top fraction or Dorfler bulk marking, applies 2:1
    gradation closure, inserts local void centroids certified to lie strictly
    inside non-convex boundaries and outside interior islands, and appends the
    new interior nodes (``flag = 0.0``) without modifying original node indices.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Original point cloud ``[x, y, flag]``.
    indicator : ndarray of float, shape (m,)
        Non-negative per-node error indicator vector.
    refine_fraction : float, default=0.15
        Fraction of active interior nodes marked in ``(0, 1]`` when
        ``dorfler_theta`` is ``None``.
    dorfler_theta : float, optional
        Bulk marking threshold in ``(0, 1]`` overriding ``refine_fraction``.
    min_spacing_factor : float, default=0.50
        Minimum allowed spacing ratio relative to local ``h_i``.
    max_new_points : int, optional
        Optional cap on the number of newly inserted interior nodes.
    normals : ndarray of float, shape (m, 2), optional
        Outward unit boundary normals (estimated automatically if ``None``).

    Returns
    -------
    p_new : ndarray of float, shape (m_new, 3)
        Refined point cloud preserving all original nodes first.
    """
    # 1. Input validation
    p_np = np.asarray(p, dtype=np.float64)
    eta_np = np.asarray(indicator, dtype=np.float64).flatten()
    if p_np.ndim != 2 or p_np.shape[1] < 3:
        raise ValueError("Point cloud 'p' must be a 2D array with shape (m, 3).")
    m = p_np.shape[0]
    if eta_np.shape[0] != m:
        raise ValueError(f"Indicator length ({eta_np.shape[0]}) does not match cloud size ({m}).")
    if dorfler_theta is not None:
        if not (0.0 < float(dorfler_theta) <= 1.0):
            raise ValueError(f"dorfler_theta must be in (0, 1], received {dorfler_theta}.")
    else:
        if not (0.0 < float(refine_fraction) <= 1.0):
            raise ValueError(f"refine_fraction must be in (0, 1], received {refine_fraction}.")
    if not (0.0 < float(min_spacing_factor) < 1.0):
        raise ValueError(f"min_spacing_factor must be in (0, 1), received {min_spacing_factor}.")
    if max_new_points is not None and int(max_new_points) <= 0:
        return p_np.copy()

    # 2. Identify active interior nodes and apply marking criterion
    inner_idx = np.where((p_np[:, 2] == 0.0) & np.isfinite(eta_np) & (eta_np > 0.0))[0]
    if len(inner_idx) == 0 or m < 3:
        return p_np.copy()

    order_desc = np.array(
        sorted(
            inner_idx.tolist(),
            key=lambda idx: (
                -round(float(eta_np[idx]), 11),
                round(float(p_np[idx, 0]), 11),
                round(float(p_np[idx, 1]), 11),
            ),
        ),
        dtype=np.int64,
    )
    if dorfler_theta is not None:
        eta_sq = eta_np[order_desc] ** 2
        total_sq = float(np.sum(eta_sq))
        if total_sq <= 0.0:
            return p_np.copy()
        cum_sq = np.cumsum(eta_sq)
        cutoff = int(np.searchsorted(cum_sq, float(dorfler_theta) * total_sq, side="left")) + 1
        marked_list = order_desc[: min(cutoff, len(order_desc))].tolist()
    else:
        n_mark = max(1, int(np.ceil(float(refine_fraction) * len(order_desc))))
        marked_list = order_desc[:n_mark].tolist()

    # 3. Spatial trees, local spacings, 2:1 smooth gradation closure, and boundary normals
    pts_xy = p_np[:, :2]
    all_tree = KDTree(pts_xy)
    k_q = min(9, m)
    dists_all, nbrs_all = all_tree.query(pts_xy, k=k_q, workers=-1)
    if k_q == 1:
        dists_all = dists_all[:, None]
        nbrs_all = nbrs_all[:, None]
    h_all = dists_all[:, 1] if k_q > 1 else np.zeros(m, dtype=np.float64)

    marked_set = set(marked_list)
    queue = list(marked_list)
    while queue:
        i_curr = queue.pop()
        h_curr = float(h_all[i_curr])
        for slot in range(1, k_q):
            j_nbr = int(nbrs_all[i_curr, slot])
            h_nbr = float(h_all[j_nbr])
            if (
                p_np[j_nbr, 2] == 0.0
                and j_nbr not in marked_set
                and h_nbr > 1.35 * h_curr
                and float(dists_all[i_curr, slot]) <= 2.4 * h_nbr
            ):
                marked_set.add(j_nbr)
                queue.append(j_nbr)

    marked_idx = np.array(
        sorted(
            marked_set,
            key=lambda idx: (
                -round(float(eta_np[idx]), 11),
                round(float(pts_xy[idx, 0]), 11),
                round(float(pts_xy[idx, 1]), 11),
            ),
        ),
        dtype=np.int64,
    )

    boun_mask = p_np[:, 2] != 0.0
    has_boun = bool(np.any(boun_mask))
    boun_xy = pts_xy[boun_mask] if has_boun else np.empty((0, 2), dtype=np.float64)
    boun_tree = KDTree(boun_xy) if has_boun else None
    if has_boun:
        normals_all = (
            np.asarray(normals, dtype=np.float64)
            if normals is not None
            else estimate_cloud_normals(p_np)
        )
        boun_norms = normals_all[boun_mask]
        if boun_xy.shape[0] >= 2 and boun_tree is not None:
            b_dists, _ = boun_tree.query(boun_xy, k=2, workers=-1)
            boun_h = np.asarray(b_dists[:, 1], dtype=np.float64)
        else:
            boun_h = np.zeros(boun_xy.shape[0], dtype=np.float64)
    else:
        boun_norms = np.empty((0, 2), dtype=np.float64)
        boun_h = np.empty(0, dtype=np.float64)

    # 4. Generate isotropic local void centroids and filter strictly inside the domain
    buf_cap = max(
        64,
        min(
            len(marked_idx) * 4,
            int(max_new_points) if max_new_points is not None else len(marked_idx) * 4,
        ),
    )
    acc_buf = np.empty((buf_cap, 2), dtype=np.float64)
    n_acc = 0
    cap = int(max_new_points) if max_new_points is not None else -1

    for i_node in marked_idx:
        if cap > 0 and n_acc >= cap:
            break
        h_i = float(h_all[i_node])
        if h_i <= 1e-14:
            continue
        xi, yi = float(pts_xy[i_node, 0]), float(pts_xy[i_node, 1])

        # Gather local angularly sorted neighbor ring
        ring: List[Tuple[float, int, float]] = []
        for slot in range(1, k_q):
            d_ij = float(dists_all[i_node, slot])
            if 1e-14 < d_ij <= 1.85 * h_i:
                j_node = int(nbrs_all[i_node, slot])
                ang = float(np.arctan2(pts_xy[j_node, 1] - yi, pts_xy[j_node, 0] - xi))
                ring.append((ang, j_node, d_ij))

        candidates: List[Tuple[float, float]] = []
        n_ring = len(ring)
        if n_ring >= 3:
            ring.sort(key=lambda item: item[0])
            for s in range(n_ring):
                a1, j1, d1 = ring[s]
                a2, j2, _ = ring[(s + 1) % n_ring]
                d_ang = (a2 - a1) % (2.0 * np.pi)
                if 0.25 <= d_ang <= 2.3:
                    x1, y1 = float(pts_xy[j1, 0]), float(pts_xy[j1, 1])
                    x2, y2 = float(pts_xy[j2, 0]), float(pts_xy[j2, 1])
                    if float(np.hypot(x2 - x1, y2 - y1)) <= 2.2 * h_i:
                        candidates.append(((xi + x1 + x2) / 3.0, (yi + y1 + y2) / 3.0))
                if d1 > 1.2 * h_i:
                    x1, y1 = float(pts_xy[j1, 0]), float(pts_xy[j1, 1])
                    candidates.append((0.5 * (xi + x1), 0.5 * (yi + y1)))
        else:
            for slot in range(1, k_q):
                d_ij = float(dists_all[i_node, slot])
                if 1e-14 < d_ij <= 2.4 * h_i:
                    j_node = int(nbrs_all[i_node, slot])
                    candidates.append(
                        (
                            0.5 * (xi + float(pts_xy[j_node, 0])),
                            0.5 * (yi + float(pts_xy[j_node, 1])),
                        )
                    )

        r_min = float(min_spacing_factor) * h_i
        r_min_sq = r_min * r_min

        for qx, qy in candidates:
            if cap > 0 and n_acc >= cap:
                break

            # 4a. Check minimum clearance from existing cloud nodes
            d_exist, _ = all_tree.query((qx, qy), k=1)
            if float(d_exist) < r_min:
                continue

            # 4b. Check boundary clearance and outward-normal strict interior certification
            if boun_tree is not None:
                d_bnd_val, b_idx = boun_tree.query((qx, qy), k=1)
                d_bnd = float(d_bnd_val)
                min_bnd_clear = max(0.28 * h_i, 0.35 * float(boun_h[b_idx]))
                if d_bnd < min_bnd_clear:
                    continue
                if d_bnd < 2.5 * h_i:
                    bx, by = float(boun_xy[b_idx, 0]), float(boun_xy[b_idx, 1])
                    nx, ny = float(boun_norms[b_idx, 0]), float(boun_norms[b_idx, 1])
                    dot_n = (qx - bx) * nx + (qy - by) * ny
                    if dot_n >= -0.05 * d_bnd:
                        continue

            # 4c. Check minimum spacing against already-accepted new points
            if n_acc > 0:
                dx_new = acc_buf[:n_acc, 0] - qx
                dy_new = acc_buf[:n_acc, 1] - qy
                if float(np.min(dx_new * dx_new + dy_new * dy_new)) < r_min_sq:
                    continue

            if n_acc >= buf_cap:
                buf_cap *= 2
                grown = np.empty((buf_cap, 2), dtype=np.float64)
                grown[:n_acc, :] = acc_buf[:n_acc, :]
                acc_buf = grown
            acc_buf[n_acc, 0] = qx
            acc_buf[n_acc, 1] = qy
            n_acc += 1

    # 5. Concatenate new interior nodes (flag = 0.0) to original cloud
    if n_acc == 0:
        return p_np.copy()

    new_pts = np.zeros((n_acc, 3), dtype=np.float64)
    new_pts[:, :2] = acc_buf[:n_acc, :]
    return np.vstack([p_np, new_pts])
