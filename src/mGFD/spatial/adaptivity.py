"""
Adaptivity - Meshless A Posteriori Error Estimation and Local Node Refinement

Overview:
    Provides meshless gradient/Hessian recovery, a posteriori error indicators, and dynamic local
    interior node insertion (h-adaptivity) without remeshing or polygonal mesh reconstruction.
    Refinement strictly preserves existing boundary nodes and uses outward boundary normal checks
    to prevent exterior node leakage on non-convex domains and multi-connected regions.

Public API:
    SUPPORTED_ERROR_INDICATORS  Tuple of supported a posteriori error indicator method names.
    compute_gradient            Evaluate discrete spatial derivatives (u_x, u_y) via GFD stencils.
    compute_error_indicator     Compute local a posteriori error indicators at interior nodes.
    refine_cloud                Insert new interior nodes around high-error regions without remeshing.

Credits:
    All the codes presented below were developed by:
        Dr. Gerardo Tinoco-Guerrero
        Dr. Francisco Javier Domínguez-Mota
        Dr. José Alberto Guzmán-Torres
        Universidad Michoacana de San Nicolás de Hidalgo
        gerardo.tinoco@umich.mx
    With the funding of:
        Secretary of Science, Humanities, Technology and Innovation, SECIHTI (Secretaria de Ciencia, Humanidades, Tecnología e Innovación). México.
        Coordination of Scientific Research, CIC-UMSNH (Coordinación de la Investigación Científica de la Universidad Michoacana de San Nicolás de Hidalgo, CIC-UMSNH). México.
        Aula CIMNE-Morelia. México.
        SIIIA-MATH: Soluciones de Ingeniería. México.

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

## Library importation.
import numpy as np                                                                                                                      # Core numerical operations.

from scipy.spatial import KDTree                                                                                                        # Fast nearest-neighbor spatial queries.
from typing import Callable, List, Optional, Tuple, Union                                                                               # Type hinting interfaces.

import mGFD.spatial.gammas as Gammas                                                                                                    # GFD stencil matrix assembly.
import mGFD.spatial.neighbors as Neighbors                                                                                              # Balanced neighborhood generation.
from mGFD.spatial.normals import estimate_cloud_normals                                                                                 # Outward boundary normal estimation.

## Supported a posteriori error indicator methods.
SUPPORTED_ERROR_INDICATORS: Tuple[str, ...] = (                                                                                         # Valid error indicator method names.
    "gradient",                                                                                                                         # Local gradient variation h_i ||grad u_i||.
    "curvature",                                                                                                                        # Local Hessian curvature 0.5 h_i^2 ||H u_i||_F.
    "residual",                                                                                                                         # Hierarchical 4th-order PDE defect residual.
    "combined",                                                                                                                         # Multi-component physical error estimator.
)                                                                                                                                       # End of supported indicator tuple.

def _parse_error_indicator(method: str) -> str:                                                                                         # Validate error indicator method name.
    """
    _parse_error_indicator
    Validate and normalize the requested a posteriori error indicator method name.

    Input:
        method                      str             Error indicator identifier.

    Output:
        normalized                  str             Canonical lowercase indicator name.
    """
    if not isinstance(method, str):                                                                                                     # Enforce string type.
        raise ValueError(                                                                                                               # Raise clear validation error.
            f"Unsupported error indicator '{method}'. Supported methods: {SUPPORTED_ERROR_INDICATORS}."                                 # Descriptive error message.
        )                                                                                                                               # End ValueError.
    normalized = method.strip().lower()                                                                                                 # Normalize whitespace and casing.
    if normalized not in SUPPORTED_ERROR_INDICATORS:                                                                                    # Reject unknown method names.
        raise ValueError(                                                                                                               # Raise clear validation error.
            f"Unsupported error indicator '{method}'. Supported methods: {SUPPORTED_ERROR_INDICATORS}."                                 # Descriptive error message.
        )                                                                                                                               # End ValueError.
    return normalized                                                                                                                   # Return validated indicator name.

def _local_node_spacing(p_xy: np.ndarray) -> np.ndarray:                                                                                # Compute per-node nearest-neighbor spacing.
    """
    _local_node_spacing
    Compute the nearest-neighbor Euclidean spacing h_i for every node in a 2D point cloud.

    Input:
        p_xy        m x 2           ndarray         2D node coordinates [x, y].

    Output:
        h           m               ndarray         Distance to the closest distinct node for each point.
    """
    m = p_xy.shape[0]                                                                                                                   # Total number of nodes.
    if m < 2:                                                                                                                           # Guard degenerate single-node cloud.
        return np.zeros(m, dtype=np.float64)                                                                                            # Return zero spacing vector.
    tree         = KDTree(p_xy)                                                                                                         # Construct KDTree on node coordinates.
    distances, _ = tree.query(p_xy, k=2, workers=-1)                                                                                    # Query self (0) and closest neighbor (1).
    return np.asarray(distances[:, 1], dtype=np.float64)                                                                                # Return nearest-neighbor spacings.

def _evaluate_source_array(p: np.ndarray,                                                                                               # Evaluate forcing source at cloud nodes.
                           source: Optional[Union[Callable, np.ndarray, float, int]]) -> np.ndarray:                                    # Return 1D source vector of length m.
    """
    _evaluate_source_array
    Evaluate a stationary PDE source specification (callable, array, or scalar) at all cloud nodes.

    Input:
        p           m x 3           ndarray         Point cloud array [x, y, flag].
        source                      Optional        Forcing function f(x, y), 1D array, scalar, or None.

    Output:
        f_vec       m               ndarray         Evaluated source values at all nodes.
    """
    m = p.shape[0]                                                                                                                      # Total number of nodes.
    if source is None:                                                                                                                  # Default zero forcing.
        return np.zeros(m, dtype=np.float64)                                                                                            # Return zero array.
    if callable(source):                                                                                                                # Callable forcing function.
        try:                                                                                                                            # Attempt vectorized 2-argument call f(x, y).
            val = np.asarray(source(p[:, 0], p[:, 1]), dtype=np.float64)                                                                # Evaluate f(x, y).
        except TypeError:                                                                                                               # Fallback for 3-argument callable f(x, y, 0).
            val = np.asarray(source(p[:, 0], p[:, 1], 0.0), dtype=np.float64)                                                           # Evaluate at t = 0.0.
        if val.ndim == 0:                                                                                                               # Scalar return value from callable.
            return np.full(m, float(val), dtype=np.float64)                                                                             # Broadcast scalar to all nodes.
        return val.reshape(m)                                                                                                           # Enforce 1D vector shape (m,).
    if isinstance(source, np.ndarray):                                                                                                  # Precomputed NumPy array.
        arr = np.asarray(source, dtype=np.float64)                                                                                      # Convert to float64.
        if arr.ndim == 1 and arr.shape[0] == m:                                                                                         # Matching 1D array.
            return arr                                                                                                                  # Return directly.
        if arr.ndim == 2 and arr.shape[0] == m:                                                                                         # 2D array: take final snapshot.
            return arr[:, -1]                                                                                                           # Return final time column.
        raise ValueError(f"Source array shape {arr.shape} is incompatible with cloud size {m}.")                                        # Reject incompatible shape.
    return np.full(m, float(source), dtype=np.float64)                                                                                  # Broadcast numeric scalar.

def compute_gradient(p: np.ndarray,                                                                                                     # Compute spatial gradient via GFD stencils.
                     vec: Optional[np.ndarray],                                                                                         # Precomputed neighbor matrix or None.
                     u: np.ndarray,                                                                                                     # Scalar field (m,) or transient (m, t).
                     weight_kernel: str = "wendland_c2",                                                                                # Radial weight kernel for GFD recovery.
                     spatial_order: int = 2) -> Tuple[np.ndarray, np.ndarray]:                                                          # Return (u_x, u_y) partial derivatives.
    """
    compute_gradient
    Evaluate discrete spatial partial derivatives (du/dx, du/dy) on a 2D point cloud via GFD stencils.

    Supports both stationary 1D fields (m,) and transient 2D fields (m, t). All nodes (interior and
    boundary) receive local Taylor-consistent derivative estimates using the neighbor matrix vec.

    Input:
        p               m x 3           ndarray         Point cloud array [x, y, flag].
        vec             m x nvec        Optional        Neighbor indices per node (computed if None).
        u               m or m x t      ndarray         Scalar solution field at cloud nodes.
        weight_kernel                   str             Radial weight kernel name (default: 'wendland_c2').
        spatial_order                   int             Spatial Taylor order (2 or 4, default: 2).

    Output:
        u_x             m or m x t      ndarray         Discrete partial derivative du/dx.
        u_y             m or m x t      ndarray         Discrete partial derivative du/dy.
    """
    # 1. Input validation and normalization
    p_np      = np.asarray(p, dtype=np.float64)                                                                                         # Enforce float64 point cloud.
    u_np      = np.asarray(u, dtype=np.float64)                                                                                         # Enforce float64 solution array.
    order_val = Gammas._parse_spatial_order(spatial_order)                                                                              # Validate spatial order.
    Gammas._parse_weight_kernel(weight_kernel)                                                                                          # Validate radial weight kernel.
    if p_np.ndim != 2 or p_np.shape[1] < 3:                                                                                             # Validate cloud array shape.
        raise ValueError("Point cloud 'p' must be a 2D array with shape (m, 3).")                                                       # Raise descriptive error.
    m = p_np.shape[0]                                                                                                                   # Total number of nodes.
    if u_np.shape[0] != m:                                                                                                              # Validate leading dimension match.
        raise ValueError(f"Solution leading dimension ({u_np.shape[0]}) does not match cloud size ({m}).")                              # Raise dimension mismatch error.

    # 2. Resolve neighbor matrix if omitted
    if vec is None:                                                                                                                     # Build balanced neighbors automatically.
        nvec_use = 25 if order_val == 4 else 15                                                                                         # Select stencil width by order.
        min_nb   = min(nvec_use, 20) if order_val == 4 else 9                                                                           # Enforce minimum star size.
        vec_use  = Neighbors.compute_neighbors(p_np, nvec_use, min_neighbors=min_nb)                                                    # Compute balanced neighbors.
    else:                                                                                                                               # Reuse provided neighbor matrix.
        vec_use  = np.asarray(vec, dtype=np.int64)                                                                                      # Enforce int64 indices.

    # 3. Assemble first-derivative sparse operators on all nodes
    p_all_inner       = p_np.copy()                                                                                                     # Copy coordinates to compute boundary gradients too.
    p_all_inner[:, 2] = 0.0                                                                                                             # Mark all rows for derivative stencil assembly.
    L_x               = np.array([1.0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)                                                           # Operator for du/dx.
    L_y               = np.array([0.0, 1.0, 0.0, 0.0, 0.0], dtype=np.float64)                                                           # Operator for du/dy.

    K_x = Gammas.compute_sparse_matrix(                                                                                                 # Assemble sparse d/dx matrix.
        p_all_inner, vec_use, L_x, weight_kernel=weight_kernel, spatial_order=order_val                                                 # Pass kernel and spatial order.
    )                                                                                                                                   # Sparse du/dx operator.
    K_y = Gammas.compute_sparse_matrix(                                                                                                 # Assemble sparse d/dy matrix.
        p_all_inner, vec_use, L_y, weight_kernel=weight_kernel, spatial_order=order_val                                                 # Pass kernel and spatial order.
    )                                                                                                                                   # Sparse du/dy operator.

    # 4. Apply derivative matrices to 1D or 2D solution field
    u_x = np.asarray(K_x @ u_np, dtype=np.float64)                                                                                      # Compute du/dx.
    u_y = np.asarray(K_y @ u_np, dtype=np.float64)                                                                                      # Compute du/dy.
    return u_x, u_y                                                                                                                     # Return discrete spatial gradient components.

def compute_error_indicator(p: np.ndarray,                                                                                              # Compute local a posteriori error indicator.
                            vec: Optional[np.ndarray],                                                                                  # Neighbor indices matrix or None.
                            u: np.ndarray,                                                                                              # Numerical solution (m,) or (m, t).
                            operator: Optional[np.ndarray] = None,                                                                      # Optional PDE operator for residual estimator.
                            source: Optional[Union[Callable, np.ndarray, float, int]] = None,                                           # Optional stationary forcing term f(x, y).
                            method: str = "combined",                                                                                   # Indicator method name.
                            weight_kernel: str = "wendland_c2") -> np.ndarray:                                                          # Radial weight kernel for derivative recovery.
    """
    compute_error_indicator
    Compute a physically scaled, grid-convergent local error indicator eta_i at every cloud node.

    Boundary nodes receive eta_i = 0.0 so that adaptive refinement targets interior regions strictly.
    For transient solutions u of shape (m, t), the indicator aggregates the temporal maximum envelope
    across time steps so traveling features and localized peaks are captured cleanly.

    Available methods:
        'gradient'      eta_i = h_i * ||grad u_i||_2 (captures steep fronts and boundary layers).
        'curvature'     eta_i = 0.5 * h_i^2 * ||H(u_i)||_F (Hessian Frobenius norm, O(h^2) Taylor bound).
        'residual'      eta_i = h_i^2 * |r_i| / s_op using a hierarchical 4th-order PDE defect
                        r = K_4 u - f (or r = (K_4 - K_2) u for transient / 4th-order solutions).
        'combined'      Physical root-sum-square combining curvature, residual (when operator is
                        provided), and weighted gradient indicators.

    Input:
        p               m x 3           ndarray         Point cloud array [x, y, flag].
        vec             m x nvec        Optional        Neighbor indices per node (computed if None).
        u               m or m x t      ndarray         Numerical solution array.
        operator        5, 6, 14 or 15  Optional        PDE spatial operator coefficients.
        source                          Optional        Stationary forcing term f(x, y), array, or scalar.
        method                          str             Indicator type: 'gradient', 'curvature', 'residual', 'combined'.
        weight_kernel                   str             Radial weight kernel for recovery stencils (default: 'wendland_c2').

    Output:
        eta             m               ndarray         Non-negative error indicator vector (zero on boundaries).
    """
    # 1. Input validation and geometric spacing
    method_norm = _parse_error_indicator(method)                                                                                        # Validate indicator method name.
    Gammas._parse_weight_kernel(weight_kernel)                                                                                          # Validate radial weight kernel.
    p_np = np.asarray(p, dtype=np.float64)                                                                                              # Enforce float64 point cloud.
    u_np = np.asarray(u, dtype=np.float64)                                                                                              # Enforce float64 solution array.
    if p_np.ndim != 2 or p_np.shape[1] < 3:                                                                                             # Validate cloud shape.
        raise ValueError("Point cloud 'p' must be a 2D array with shape (m, 3).")                                                       # Raise descriptive error.
    m = p_np.shape[0]                                                                                                                   # Total number of nodes.
    if u_np.shape[0] != m:                                                                                                              # Validate dimension match.
        raise ValueError(f"Solution leading dimension ({u_np.shape[0]}) does not match cloud size ({m}).")                              # Raise mismatch error.
    if method_norm == "residual" and operator is None:                                                                                  # Residual mode requires operator.
        raise ValueError("Method 'residual' requires 'operator' to be provided.")                                                       # Raise descriptive error.

    inner_mask = (p_np[:, 2] == 0.0)                                                                                                    # Boolean mask of interior nodes.
    h_local    = _local_node_spacing(p_np[:, :2])                                                                                       # Local nearest-neighbor spacing h_i.
    is_trans   = (u_np.ndim == 2 and u_np.shape[1] > 1)                                                                                 # Detect transient 2D field.
    u_2d       = u_np if is_trans else u_np.reshape(m, 1)                                                                               # Normalize to 2D shape (m, n_steps).

    if vec is None:                                                                                                                     # Build default 2nd-order neighborhood if omitted.
        vec_use = Neighbors.compute_neighbors(p_np, 15, min_neighbors=9)                                                                # Compute balanced 15-neighbor stars.
    else:                                                                                                                               # Reuse caller neighborhood.
        vec_use = np.asarray(vec, dtype=np.int64)                                                                                       # Enforce int64 indices.

    # 2. Gradient indicator: h_i * ||grad u_i||_2
    eta_grad = np.zeros(m, dtype=np.float64)                                                                                            # Preallocate gradient indicator.
    if method_norm in ("gradient", "combined"):                                                                                         # Compute gradient when needed.
        ux, uy    = compute_gradient(p_np, vec_use, u_2d, weight_kernel=weight_kernel, spatial_order=2)                                 # Evaluate spatial derivatives.
        grad_mag  = np.sqrt(ux * ux + uy * uy)                                                                                          # Euclidean gradient norm per step.
        grad_env  = np.max(grad_mag, axis=1)                                                                                            # Temporal maximum envelope.
        eta_grad  = h_local * grad_env                                                                                                  # Physically scaled gradient indicator.
        eta_grad[~inner_mask] = 0.0                                                                                                     # Zero boundary entries.

    # 3. Curvature indicator: 0.5 * h_i^2 * ||H(u_i)||_F
    eta_curv = np.zeros(m, dtype=np.float64)                                                                                            # Preallocate curvature indicator.
    if method_norm in ("curvature", "combined"):                                                                                        # Compute Hessian when needed.
        L_xx = np.array([0.0, 0.0, 2.0, 0.0, 0.0], dtype=np.float64)                                                                    # Operator for u_xx (M[2] = dx^2 -> L[2] = 2).
        L_xy = np.array([0.0, 0.0, 0.0, 1.0, 0.0], dtype=np.float64)                                                                    # Operator for u_xy (M[3] = dx*dy -> L[3] = 1).
        L_yy = np.array([0.0, 0.0, 0.0, 0.0, 2.0], dtype=np.float64)                                                                    # Operator for u_yy (M[4] = dy^2 -> L[4] = 2).

        K_xx = Gammas.compute_sparse_matrix(p_np, vec_use, L_xx, weight_kernel=weight_kernel, spatial_order=2)                          # Sparse d^2/dx^2 operator.
        K_xy = Gammas.compute_sparse_matrix(p_np, vec_use, L_xy, weight_kernel=weight_kernel, spatial_order=2)                          # Sparse d^2/dxdy operator.
        K_yy = Gammas.compute_sparse_matrix(p_np, vec_use, L_yy, weight_kernel=weight_kernel, spatial_order=2)                          # Sparse d^2/dy^2 operator.

        u_xx = np.asarray(K_xx @ u_2d, dtype=np.float64)                                                                                # Evaluate u_xx.
        u_xy = np.asarray(K_xy @ u_2d, dtype=np.float64)                                                                                # Evaluate u_xy.
        u_yy = np.asarray(K_yy @ u_2d, dtype=np.float64)                                                                                # Evaluate u_yy.

        hess_frob = np.sqrt(u_xx * u_xx + 2.0 * u_xy * u_xy + u_yy * u_yy)                                                              # Frobenius norm of local Hessian tensor.
        hess_env  = np.max(hess_frob, axis=1)                                                                                           # Temporal maximum envelope.
        eta_curv  = 0.5 * (h_local * h_local) * hess_env                                                                                # O(h^2) Taylor curvature indicator.
        eta_curv[~inner_mask] = 0.0                                                                                                     # Zero boundary entries.

    # 4. Hierarchical 4th-order defect residual indicator: h_i^2 * |r_i| / s_op
    eta_res = np.zeros(m, dtype=np.float64)                                                                                             # Preallocate residual indicator.
    if method_norm == "residual" or (method_norm == "combined" and operator is not None):                                               # Compute hierarchical defect when requested.
        op_arr = np.asarray(operator, dtype=np.float64).flatten()                                                                       # Flatten PDE operator array.
        # Ensure sufficient neighbor count for 4th-order operator evaluation
        has_o4_stars = (                                                                                                                # Check whether vec_use supports 14-term stars.
            vec_use.shape[1] >= 15                                                                                                      # Column width sufficient.
            and np.any(inner_mask)                                                                                                      # At least one interior node.
            and int(np.median(np.sum(vec_use[inner_mask] != -1, axis=1))) >= 15                                                         # Median interior star has >= 15 neighbors.
        )                                                                                                                               # End 4th-order star check.
        vec4 = vec_use if has_o4_stars else Neighbors.compute_neighbors(p_np, min(25, max(m - 1, 1)), min_neighbors=min(20, max(m - 1, 1)))  # Build 4th-order neighbor matrix.

        K4   = Gammas.compute_sparse_matrix(p_np, vec4, op_arr, weight_kernel=weight_kernel, spatial_order=4)                           # 4th-order differential operator K_4.
        K4_u = np.asarray(K4 @ u_2d, dtype=np.float64)                                                                                  # Apply K_4 to solution.

        # Compute operator magnitude scale so indicator keeps physical units of u
        h_char   = float(np.median(h_local[inner_mask])) if np.any(inner_mask) else 1.0                                                 # Characteristic interior spacing.
        diff_mag = abs(op_arr[2]) + abs(op_arr[3]) + abs(op_arr[4])                                                                     # Second-order operator scale.
        adv_mag  = h_char * (abs(op_arr[0]) + abs(op_arr[1]))                                                                           # First-order operator scale.
        op_scale = max(diff_mag, adv_mag, 1.0)                                                                                          # Safe positive normalization scale.

        use_hierarchical_diff = is_trans or (source is None)                                                                            # Use (K_4 - K_2)u for transient or sourceless cases.
        if not use_hierarchical_diff:                                                                                                   # Stationary problem with source f provided.
            f_vec      = _evaluate_source_array(p_np, source).reshape(m, 1)                                                             # Evaluate exact stationary forcing f(x, y).
            defect_raw = np.abs(K4_u - f_vec)                                                                                           # Evaluate 4th-order PDE defect |K_4 u - f|.
            ref_scale  = max(float(np.max(np.abs(f_vec[inner_mask]))), float(np.max(np.abs(K4_u[inner_mask]))), 1.0) if np.any(inner_mask) else 1.0  # Scale reference.
            if np.any(inner_mask) and float(np.max(defect_raw[inner_mask])) <= 1e-10 * ref_scale:                                       # Solution already satisfies K_4 u = f.
                use_hierarchical_diff = True                                                                                            # Switch to hierarchical (K_4 - K_2)u defect.
            else:                                                                                                                       # Non-trivial 4th-order defect against exact f.
                res_env = np.max(defect_raw, axis=1)                                                                                    # Extract 1D defect vector.

        if use_hierarchical_diff:                                                                                                       # Hierarchical defect |(K_4 - K_2) u|.
            K2      = Gammas.compute_sparse_matrix(p_np, vec_use, op_arr, weight_kernel=weight_kernel, spatial_order=2)                 # 2nd-order differential operator K_2.
            K2_u    = np.asarray(K2 @ u_2d, dtype=np.float64)                                                                           # Apply K_2 to solution.
            res_env = np.max(np.abs(K4_u - K2_u), axis=1)                                                                               # Temporal max of hierarchical spatial defect.

        eta_res = (h_local * h_local) * res_env / op_scale                                                                              # Physically scaled residual error indicator.
        eta_res[~inner_mask] = 0.0                                                                                                      # Zero boundary entries.

    # 5. Return requested error indicator
    if method_norm == "gradient":                                                                                                       # Pure gradient indicator.
        return eta_grad                                                                                                                 # Return gradient vector.
    if method_norm == "curvature":                                                                                                      # Pure curvature indicator.
        return eta_curv                                                                                                                 # Return curvature vector.
    if method_norm == "residual":                                                                                                       # Pure hierarchical residual indicator.
        return eta_res                                                                                                                  # Return residual vector.

    eta_comb = np.sqrt(eta_curv * eta_curv + eta_res * eta_res + (0.25 * eta_grad) ** 2)                                                # Physical RMS combination of indicators.
    eta_comb[~inner_mask] = 0.0                                                                                                         # Strictly zero boundary entries.
    return eta_comb                                                                                                                     # Return combined error indicator.

def refine_cloud(p: np.ndarray,                                                                                                         # Dynamically refine point cloud locally.
                 indicator: np.ndarray,                                                                                                 # Local per-node error indicator vector.
                 refine_fraction: float = 0.15,                                                                                         # Top fraction of interior nodes to mark.
                 dorfler_theta: Optional[float] = None,                                                                                 # Optional Dörfler bulk marking threshold.
                 min_spacing_factor: float = 0.50,                                                                                      # Minimum allowed spacing ratio vs local h_i.
                 max_new_points: Optional[int] = None,                                                                                  # Optional hard cap on inserted nodes.
                 normals: Optional[np.ndarray] = None) -> np.ndarray:                                                                   # Optional precomputed outward boundary normals.
    """
    refine_cloud
    Adaptively insert new interior nodes around high-error regions of a 2D point cloud without remeshing.

    High-error interior nodes are marked either by top fraction (refine_fraction) or by Dörfler bulk
    marking (dorfler_theta), followed by a 2:1 smooth gradation closure so coarse-to-fine transition
    zones preserve well-conditioned stencils. Around each marked node p_i, isotropic local void
    centroids q = (p_i + p_j + p_k) / 3 (and diagonal cell centers where applicable) are generated
    from the angularly sorted local neighbor ring and filtered through:
        1. Strict interior containment via outward boundary normal half-space certification.
        2. Boundary clearance guard preventing degenerate boundary-sliver stencils.
        3. Minimum spacing enforcement (min_spacing_factor * h_i) against existing and new nodes.

    All original nodes (including exact boundary coordinates and flags) are preserved unchanged at
    their original indices, and newly inserted interior nodes (flag = 0.0) are appended at the end.

    Input:
        p                   m x 3       ndarray         Original point cloud [x, y, flag].
        indicator           m           ndarray         Non-negative per-node error indicator vector.
        refine_fraction                 float           Fraction of active interior nodes to mark (0, 1]. Default is 0.15.
        dorfler_theta                   Optional[float] If set in (0, 1], uses Dörfler marking instead of refine_fraction.
        min_spacing_factor              float           Minimum spacing ratio relative to local h_i. Default is 0.50.
        max_new_points                  Optional[int]   Maximum number of new interior nodes to insert.
        normals             m x 2       Optional        Outward unit boundary normals (estimated automatically if None).

    Output:
        p_refined           m_new x 3   ndarray         Refined point cloud with original nodes + new interior nodes.
    """
    # 1. Input validation
    p_np   = np.asarray(p, dtype=np.float64)                                                                                            # Enforce float64 point cloud.
    eta_np = np.asarray(indicator, dtype=np.float64).flatten()                                                                          # Enforce 1D float64 indicator array.
    if p_np.ndim != 2 or p_np.shape[1] < 3:                                                                                             # Validate cloud shape.
        raise ValueError("Point cloud 'p' must be a 2D array with shape (m, 3).")                                                       # Raise descriptive error.
    m = p_np.shape[0]                                                                                                                   # Original node count.
    if eta_np.shape[0] != m:                                                                                                            # Validate indicator length.
        raise ValueError(f"Indicator length ({eta_np.shape[0]}) does not match cloud size ({m}).")                                      # Raise length mismatch error.
    if dorfler_theta is not None:                                                                                                       # Validate Dörfler threshold.
        if not (0.0 < float(dorfler_theta) <= 1.0):                                                                                     # Check strict bounds.
            raise ValueError(f"dorfler_theta must be in (0, 1], received {dorfler_theta}.")                                             # Raise descriptive error.
    else:                                                                                                                               # Validate fraction threshold.
        if not (0.0 < float(refine_fraction) <= 1.0):                                                                                   # Check strict bounds.
            raise ValueError(f"refine_fraction must be in (0, 1], received {refine_fraction}.")                                         # Raise descriptive error.
    if not (0.0 < float(min_spacing_factor) < 1.0):                                                                                     # Validate spacing factor.
        raise ValueError(f"min_spacing_factor must be in (0, 1), received {min_spacing_factor}.")                                       # Raise descriptive error.
    if max_new_points is not None and int(max_new_points) <= 0:                                                                         # Zero or negative node budget.
        return p_np.copy()                                                                                                              # Return unmodified copy.

    # 2. Identify active interior nodes and apply marking criterion
    inner_idx = np.where((p_np[:, 2] == 0.0) & np.isfinite(eta_np) & (eta_np > 0.0))[0]                                                 # Eligible interior indices.
    if len(inner_idx) == 0 or m < 3:                                                                                                    # Nothing to refine.
        return p_np.copy()                                                                                                              # Return unmodified copy.

    order_desc = np.array(                                                                                                              # Interior indices sorted by descending error (deterministic ties).
        sorted(                                                                                                                         # Deterministic geometric tie-breaker.
            inner_idx.tolist(),                                                                                                         # Eligible interior indices.
            key=lambda idx: (-round(float(eta_np[idx]), 11), round(float(p_np[idx, 0]), 11), round(float(p_np[idx, 1]), 11)),           # Sort by (-eta, x, y).
        ),                                                                                                                              # End deterministic sort.
        dtype=np.int64,                                                                                                                 # Integer index array.
    )                                                                                                                                   # Sorted eligible interior indices.
    if dorfler_theta is not None:                                                                                                       # Dörfler bulk marking criterion.
        eta_sq   = eta_np[order_desc] ** 2                                                                                              # Squared error contributions.
        total_sq = float(np.sum(eta_sq))                                                                                                # Total squared error indicator.
        if total_sq <= 0.0:                                                                                                             # Zero total energy guard.
            return p_np.copy()                                                                                                          # Return unmodified copy.
        cum_sq      = np.cumsum(eta_sq)                                                                                                 # Cumulative squared error sum.
        cutoff      = int(np.searchsorted(cum_sq, float(dorfler_theta) * total_sq, side="left")) + 1                                    # Minimal prefix reaching theta fraction.
        marked_list = order_desc[:min(cutoff, len(order_desc))].tolist()                                                                # Selected marked interior nodes.
    else:                                                                                                                               # Top-fraction marking criterion.
        n_mark      = max(1, int(np.ceil(float(refine_fraction) * len(order_desc))))                                                    # Number of nodes to mark.
        marked_list = order_desc[:n_mark].tolist()                                                                                      # Top high-error interior nodes.

    # 3. Spatial trees, local spacings, 2:1 smooth gradation closure, and boundary normals
    pts_xy              = p_np[:, :2]                                                                                                   # 2D coordinate view.
    all_tree            = KDTree(pts_xy)                                                                                                # KDTree over all original nodes.
    k_q                 = min(9, m)                                                                                                     # Self + up to 8 closest neighbors.
    dists_all, nbrs_all = all_tree.query(pts_xy, k=k_q, workers=-1)                                                                     # Query local neighborhoods for all nodes.
    if k_q == 1:                                                                                                                        # Normalize shape if degenerate.
        dists_all = dists_all[:, None]                                                                                                  # Ensure 2D distance matrix.
        nbrs_all  = nbrs_all[:, None]                                                                                                   # Ensure 2D index matrix.
    h_all = dists_all[:, 1] if k_q > 1 else np.zeros(m, dtype=np.float64)                                                               # Nearest-neighbor spacing per node.

    marked_set = set(marked_list)                                                                                                       # Set of marked interior nodes.
    queue      = list(marked_list)                                                                                                      # BFS queue for 2:1 smooth gradation closure.
    while queue:                                                                                                                        # Propagate smooth transition to coarser neighbors.
        i_curr = queue.pop()                                                                                                            # Dequeue marked node index.
        h_curr = float(h_all[i_curr])                                                                                                   # Local spacing of marked node.
        for slot in range(1, k_q):                                                                                                      # Inspect local neighbors of i_curr.
            j_nbr = int(nbrs_all[i_curr, slot])                                                                                         # Neighbor global index.
            h_nbr = float(h_all[j_nbr])                                                                                                 # Neighbor local spacing.
            if (                                                                                                                        # Enforce 2:1 gradation across transition ring.
                p_np[j_nbr, 2] == 0.0                                                                                                   # Interior neighbor only.
                and j_nbr not in marked_set                                                                                             # Not already marked.
                and h_nbr > 1.35 * h_curr                                                                                               # Neighbor is significantly coarser.
                and float(dists_all[i_curr, slot]) <= 2.4 * h_nbr                                                                       # Geometrically adjacent neighbor.
            ):                                                                                                                          # Mark coarse transition neighbor.
                marked_set.add(j_nbr)                                                                                                   # Add to marked set.
                queue.append(j_nbr)                                                                                                     # Continue BFS propagation.

    marked_idx = np.array(                                                                                                              # Process highest-error marked nodes first (deterministic ties).
        sorted(                                                                                                                         # Deterministic geometric tie-breaker.
            marked_set,                                                                                                                 # Marked interior node set.
            key=lambda idx: (-round(float(eta_np[idx]), 11), round(float(pts_xy[idx, 0]), 11), round(float(pts_xy[idx, 1]), 11)),       # Sort by (-eta, x, y).
        ),                                                                                                                              # End deterministic sort.
        dtype=np.int64,                                                                                                                 # Integer index array.
    )                                                                                                                                   # Deterministic processing order.

    boun_mask = (p_np[:, 2] != 0.0)                                                                                                     # Boundary node boolean mask.
    has_boun  = bool(np.any(boun_mask))                                                                                                 # Detect presence of boundary nodes.
    boun_xy   = pts_xy[boun_mask] if has_boun else np.empty((0, 2), dtype=np.float64)                                                   # Boundary coordinates.
    boun_tree = KDTree(boun_xy) if has_boun else None                                                                                   # KDTree over boundary nodes.
    if has_boun:                                                                                                                        # Resolve outward unit normals and spacing.
        normals_all = np.asarray(normals, dtype=np.float64) if normals is not None else estimate_cloud_normals(p_np)                    # Compute normals if omitted.
        boun_norms  = normals_all[boun_mask]                                                                                            # Slice normals at boundary nodes.
        if boun_xy.shape[0] >= 2 and boun_tree is not None:                                                                             # Compute boundary-to-boundary spacing h_b.
            b_dists, _ = boun_tree.query(boun_xy, k=2, workers=-1)                                                                      # Query nearest boundary neighbor per b-node.
            boun_h     = np.asarray(b_dists[:, 1], dtype=np.float64)                                                                    # Local boundary spacing h_b.
        else:                                                                                                                           # Single boundary point fallback.
            boun_h = np.zeros(boun_xy.shape[0], dtype=np.float64)                                                                       # Zero spacing fallback.
    else:                                                                                                                               # No boundary present.
        boun_norms = np.empty((0, 2), dtype=np.float64)                                                                                 # Empty normal buffer.
        boun_h     = np.empty(0, dtype=np.float64)                                                                                      # Empty boundary spacing buffer.

    # 4. Generate isotropic local void centroids and filter strictly inside the domain
    buf_cap = max(64, min(len(marked_idx) * 4, int(max_new_points) if max_new_points is not None else len(marked_idx) * 4))             # Initial buffer capacity.
    acc_buf = np.empty((buf_cap, 2), dtype=np.float64)                                                                                  # Growable buffer for accepted points.
    n_acc   = 0                                                                                                                         # Accepted new node counter.
    cap     = int(max_new_points) if max_new_points is not None else -1                                                                 # Optional insertion cap.

    for i_node in marked_idx:                                                                                                           # Iterate marked nodes from highest error down.
        if cap > 0 and n_acc >= cap:                                                                                                    # Stop when node budget is exhausted.
            break                                                                                                                       # Exit outer loop.
        h_i = float(h_all[i_node])                                                                                                      # Local spacing h_i at marked node.
        if h_i <= 1e-14:                                                                                                                # Skip degenerate duplicate point.
            continue                                                                                                                    # Advance to next marked node.
        xi, yi = float(pts_xy[i_node, 0]), float(pts_xy[i_node, 1])                                                                     # Marked node coordinates.

        # Gather local angularly sorted neighbor ring
        ring: List[Tuple[float, int, float]] = []                                                                                       # Ring entries: (angle, node_idx, dist).
        for slot in range(1, k_q):                                                                                                      # Collect nearby ring neighbors.
            d_ij = float(dists_all[i_node, slot])                                                                                       # Distance from i to neighbor j.
            if 1e-14 < d_ij <= 1.85 * h_i:                                                                                              # Include immediate 1-ring (6-hex or 8-grid).
                j_node = int(nbrs_all[i_node, slot])                                                                                    # Neighbor global index.
                ang    = float(np.arctan2(pts_xy[j_node, 1] - yi, pts_xy[j_node, 0] - xi))                                              # Polar angle around p_i.
                ring.append((ang, j_node, d_ij))                                                                                        # Store ring neighbor.

        candidates: List[Tuple[float, float]] = []                                                                                      # Candidate coordinates around p_i.
        n_ring = len(ring)                                                                                                              # Number of ring neighbors.
        if n_ring >= 3:                                                                                                                 # Build angular sector void centroids.
            ring.sort(key=lambda item: item[0])                                                                                         # Sort neighbors counterclockwise by angle.
            for s in range(n_ring):                                                                                                     # Iterate consecutive angular sectors.
                a1, j1, d1 = ring[s]                                                                                                    # Sector start neighbor.
                a2, j2, _  = ring[(s + 1) % n_ring]                                                                                     # Sector end neighbor.
                d_ang      = (a2 - a1) % (2.0 * np.pi)                                                                                  # Positive angular sector span.
                if 0.25 <= d_ang <= 2.3:                                                                                                # Skip acute slivers or wide concave gaps.
                    x1, y1 = float(pts_xy[j1, 0]), float(pts_xy[j1, 1])                                                                 # First neighbor coordinates.
                    x2, y2 = float(pts_xy[j2, 0]), float(pts_xy[j2, 1])                                                                 # Second neighbor coordinates.
                    if float(np.hypot(x2 - x1, y2 - y1)) <= 2.2 * h_i:                                                                  # Reject oversized cross-gap triangles.
                        candidates.append(((xi + x1 + x2) / 3.0, (yi + y1 + y2) / 3.0))                                                 # Local Voronoi-style void centroid.
                if d1 > 1.2 * h_i:                                                                                                      # Diagonal cell center on regular grids.
                    x1, y1 = float(pts_xy[j1, 0]), float(pts_xy[j1, 1])                                                                 # Diagonal neighbor coordinates.
                    candidates.append((0.5 * (xi + x1), 0.5 * (yi + y1)))                                                               # Cell-center midpoint candidate.
        else:                                                                                                                           # Fallback for sparse local neighborhoods.
            for slot in range(1, k_q):                                                                                                  # Propose edge midpoints.
                d_ij = float(dists_all[i_node, slot])                                                                                   # Distance to neighbor.
                if 1e-14 < d_ij <= 2.4 * h_i:                                                                                           # Guard against cross-gap edges.
                    j_node = int(nbrs_all[i_node, slot])                                                                                # Neighbor global index.
                    candidates.append((0.5 * (xi + float(pts_xy[j_node, 0])), 0.5 * (yi + float(pts_xy[j_node, 1]))))                   # Edge midpoint candidate.

        r_min    = float(min_spacing_factor) * h_i                                                                                      # Minimum spacing threshold for candidates.
        r_min_sq = r_min * r_min                                                                                                        # Squared spacing threshold.

        for qx, qy in candidates:                                                                                                       # Filter each candidate through geometric guards.
            if cap > 0 and n_acc >= cap:                                                                                                # Check budget inside candidate loop.
                break                                                                                                                   # Exit candidate loop.

            # 4a. Check minimum clearance from existing cloud nodes
            d_exist, _ = all_tree.query((qx, qy), k=1)                                                                                  # Nearest existing cloud node distance.
            if float(d_exist) < r_min:                                                                                                  # Too close to an existing node.
                continue                                                                                                                # Reject candidate.

            # 4b. Check boundary clearance and outward-normal strict interior certification
            if boun_tree is not None:                                                                                                   # Domain has explicit boundary nodes.
                d_bnd_val, b_idx = boun_tree.query((qx, qy), k=1)                                                                       # Nearest boundary node distance and index.
                d_bnd            = float(d_bnd_val)                                                                                     # Scalar distance to boundary.
                min_bnd_clear    = max(0.28 * h_i, 0.35 * float(boun_h[b_idx]))                                                         # Prevent high-aspect-ratio wall slivers.
                if d_bnd < min_bnd_clear:                                                                                               # Too close to an unrefined boundary wall.
                    continue                                                                                                            # Reject candidate.
                if d_bnd < 2.5 * h_i:                                                                                                   # Near boundary: certify inward half-space.
                    bx, by = float(boun_xy[b_idx, 0]), float(boun_xy[b_idx, 1])                                                         # Nearest boundary coordinates.
                    nx, ny = float(boun_norms[b_idx, 0]), float(boun_norms[b_idx, 1])                                                   # Outward unit normal at boundary node.
                    dot_n  = (qx - bx) * nx + (qy - by) * ny                                                                            # Signed outward projection.
                    if dot_n >= -0.05 * d_bnd:                                                                                          # Outside or grazing exterior side.
                        continue                                                                                                        # Reject candidate to guarantee zero leakage.

            # 4c. Check minimum spacing against already-accepted new points
            if n_acc > 0:                                                                                                               # Compare against previously accepted points.
                dx_new = acc_buf[:n_acc, 0] - qx                                                                                        # X-offsets to accepted nodes.
                dy_new = acc_buf[:n_acc, 1] - qy                                                                                        # Y-offsets to accepted nodes.
                if float(np.min(dx_new * dx_new + dy_new * dy_new)) < r_min_sq:                                                         # Too close to another new node.
                    continue                                                                                                            # Reject duplicate/clustered point.

            if n_acc >= buf_cap:                                                                                                        # Grow buffer geometrically if needed.
                buf_cap *= 2                                                                                                            # Double capacity.
                grown            = np.empty((buf_cap, 2), dtype=np.float64)                                                             # Allocate larger buffer.
                grown[:n_acc, :] = acc_buf[:n_acc, :]                                                                                   # Copy accepted points.
                acc_buf          = grown                                                                                                # Swap buffer reference.
            acc_buf[n_acc, 0] = qx                                                                                                      # Store accepted x-coordinate.
            acc_buf[n_acc, 1] = qy                                                                                                      # Store accepted y-coordinate.
            n_acc            += 1                                                                                                       # Increment accepted counter.

    # 5. Concatenate new interior nodes (flag = 0.0) to original cloud
    if n_acc == 0:                                                                                                                      # No candidates passed all geometric guards.
        return p_np.copy()                                                                                                              # Return unmodified copy.

    new_pts        = np.zeros((n_acc, 3), dtype=np.float64)                                                                             # Allocate new interior node block.
    new_pts[:, :2] = acc_buf[:n_acc, :]                                                                                                 # Populate (x, y) coordinates; flag remains 0.0.
    return np.vstack([p_np, new_pts])                                                                                                   # Return refined cloud preserving original order.
