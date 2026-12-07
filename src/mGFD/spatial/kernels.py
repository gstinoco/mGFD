"""
Radial Weight Kernels and Spatial Order Validation - mGFD Spatial

Overview:
    Provides compactly supported smooth radial weight kernels (Wendland C2/C4, cubic B-spline,
    GFDM quartic spline), classical inverse-distance weighting, and scale-invariant dimensionless
    normalization helpers for Numba-accelerated GFD stencil solvers.

Public API:
    SUPPORTED_WEIGHT_KERNELS    Tuple of canonical radial weight kernel names.
    SUPPORTED_SPATIAL_ORDERS    Tuple of supported Taylor reconstruction spatial orders (2, 4).
    evaluate_weight_kernel      Evaluate radial weight kernel w(r / R) analytically for given radii.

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
import numba as nb                                                                                                                      # JIT compiler.

from typing import Optional, Tuple, Union                                                                                               # Type hinting interfaces.

## Radial weight kernel constants for Numba JIT routines.
KERNEL_UNWEIGHTED: int                 = 0                                                                                              # Unweighted Moore-Penrose / NNLS mGFD.
KERNEL_INVERSE_DISTANCE: int           = 1                                                                                              # Classical inverse distance squared 1/r^2.
KERNEL_WENDLAND_C2: int                = 2                                                                                              # Compactly supported Wendland C2 kernel.
KERNEL_WENDLAND_C4: int                = 3                                                                                              # Compactly supported Wendland C4 kernel.
KERNEL_CUBIC_SPLINE: int               = 4                                                                                              # Compactly supported C2 cubic B-spline kernel.
KERNEL_QUARTIC_SPLINE: int             = 5                                                                                              # Compactly supported GFDM quartic spline.
DEFAULT_SUPPORT_SCALE: float           = 1.2                                                                                            # Support radius factor R = alpha * r_max.
ORDER4_SUPPORT_SCALE: float            = 1.25                                                                                           # Support radius factor for 4th-order stars.
ORDER4_LEBESGUE_MAX: float             = 6.0                                                                                            # Max L1/|diag| ratio before O(h^3)/O(h^2) fallback.
SUPPORTED_SPATIAL_ORDERS: Tuple[int, ...] = (2, 4)                                                                                      # Supported Taylor spatial orders.
SUPPORTED_WEIGHT_KERNELS: Tuple[str, ...] = (                                                                                           # Canonical public weight kernel names.
    "unweighted",                                                                                                                       # Uniform unit weights (legacy default).
    "inverse_distance",                                                                                                                 # Scale-invariant 1/r^2 radial decay.
    "wendland_c2",                                                                                                                      # Wendland C2 compactly supported kernel.
    "wendland_c4",                                                                                                                      # Wendland C4 compactly supported kernel.
    "cubic_spline",                                                                                                                     # Piecewise cubic B-spline C2 kernel.
    "quartic_spline",                                                                                                                   # Classical GFDM quartic spline kernel.
)                                                                                                                                       # End of supported weight kernel tuple.

def _parse_weight_kernel(weight_kernel: Optional[str]) -> int:                                                                          # Map kernel string to JIT int code.
    """
    _parse_weight_kernel
    Maps a string weight kernel identifier to its integer code for Numba JIT-compiled routines.

    Input:
        weight_kernel   Optional[str]   Kernel name ('unweighted', 'inverse_distance', 'wendland_c2',
                                        'wendland_c4', 'cubic_spline', 'quartic_spline') or None.

    Output:
        kernel_code     int             Integer constant corresponding to the selected radial weight kernel.
    """
    # 0. Input validation
    if weight_kernel is None:                                                                                                           # Treat None as default unweighted mGFD.
        return KERNEL_UNWEIGHTED                                                                                                        # Return unweighted code 0.
    if not isinstance(weight_kernel, str):                                                                                              # Reject non-string kernel specifications.
        raise ValueError(f"weight_kernel must be a string or None, got {type(weight_kernel).__name__}.")                                # Raise clear type error.

    # 1. Alias resolution
    kernel_lower = weight_kernel.lower().strip()                                                                                        # Normalize input string.
    if kernel_lower in ("none", "unweighted", "uniform"):                                                                               # Unweighted default aliases.
        return KERNEL_UNWEIGHTED                                                                                                        # Unweighted code 0.
    if kernel_lower in ("inverse_distance", "inv_dist", "1/r^2", "1/r2"):                                                               # Classical inverse distance aliases.
        return KERNEL_INVERSE_DISTANCE                                                                                                  # Inverse distance code 1.
    if kernel_lower in ("wendland_c2", "wendland2", "c2"):                                                                              # Wendland C2 aliases.
        return KERNEL_WENDLAND_C2                                                                                                       # Wendland C2 code 2.
    if kernel_lower in ("wendland_c4", "wendland4", "c4"):                                                                              # Wendland C4 aliases.
        return KERNEL_WENDLAND_C4                                                                                                       # Wendland C4 code 3.
    if kernel_lower in ("cubic_spline", "spline", "b_spline", "bspline"):                                                               # Cubic B-spline aliases.
        return KERNEL_CUBIC_SPLINE                                                                                                      # Cubic spline code 4.
    if kernel_lower in ("quartic_spline", "quartic"):                                                                                   # Quartic spline aliases.
        return KERNEL_QUARTIC_SPLINE                                                                                                    # Quartic spline code 5.

    raise ValueError(                                                                                                                   # Reject unrecognized kernel names.
        f"Unknown weight_kernel '{weight_kernel}'. Supported kernels: {SUPPORTED_WEIGHT_KERNELS}"                                       # Format descriptive error message.
    )                                                                                                                                   # End ValueError.

def _parse_spatial_order(spatial_order: int) -> int:                                                                                    # Validate Taylor spatial order.
    """
    _parse_spatial_order
    Validate the requested spatial Taylor reconstruction order (2 or 4).

    Input:
        spatial_order   int             Spatial order of the Taylor basis (2 for 5 terms, 4 for 14 terms).

    Output:
        order           int             Validated spatial order (2 or 4).
    """
    if isinstance(spatial_order, bool) or not isinstance(spatial_order, (int, np.integer)):                                             # Reject booleans and non-integers.
        raise ValueError(f"spatial_order must be an integer in {SUPPORTED_SPATIAL_ORDERS}, got {type(spatial_order).__name__}.")        # Raise clear type error.
    order_int = int(spatial_order)                                                                                                      # Convert to native Python int.
    if order_int not in SUPPORTED_SPATIAL_ORDERS:                                                                                       # Check against supported orders.
        raise ValueError(f"Unsupported spatial_order={order_int}. Supported orders: {SUPPORTED_SPATIAL_ORDERS}")                        # Raise ValueError on invalid order.
    return order_int                                                                                                                    # Return validated order.

def evaluate_weight_kernel(r: Union[np.ndarray, float],                                                                                 # Radial distance values.
                           support_radius: float,                                                                                       # Compact support radius R.
                           weight_kernel: str = "wendland_c2") -> np.ndarray:                                                           # Radial weight kernel name.
    """
    evaluate_weight_kernel
    Evaluate an analytical radial weight kernel w(r / R) for non-negative distances r and support radius R.

    Supported kernels (with dimensionless radius q = |r| / R):
        - 'unweighted':       w(q) = 1
        - 'inverse_distance': w(q) = 1 / max(q, 1e-12)^2
        - 'wendland_c2':      w(q) = (1 - q)_+^4 * (4q + 1)
        - 'wendland_c4':      w(q) = (1 - q)_+^6 * ((35/3)q^2 + 6q + 1)
        - 'cubic_spline':     w(q) = 1 - 6q^2 + 6q^3 (q <= 0.5), 2(1 - q)^3 (0.5 < q < 1), 0 (q >= 1)
        - 'quartic_spline':   w(q) = (1 - q)_+^3 * (3q + 1) = (1 - 6q^2 + 8q^3 - 3q^4)_+

    Input:
        r               ndarray | float     Radial distances from the central node.
        support_radius  float               Compact support radius R > 0.
        weight_kernel   str                 Radial weight kernel name.

    Output:
        weights         ndarray             Evaluated non-negative kernel weights with shape matching r.
    """
    # 0. Input validation
    if not isinstance(support_radius, (int, float)) or support_radius <= 0.0:                                                           # Validate strictly positive radius.
        raise ValueError("support_radius must be a strictly positive real number.")                                                     # Raise ValueError on invalid radius.

    kernel_code = _parse_weight_kernel(weight_kernel)                                                                                   # Parse and validate kernel name.
    r_arr       = np.asarray(r, dtype=np.float64)                                                                                       # Convert distances to float64 array.
    q           = np.abs(r_arr) / float(support_radius)                                                                                 # Dimensionless radial coordinate q = r / R.

    # 1. Kernel evaluation
    if kernel_code == KERNEL_UNWEIGHTED:                                                                                                # Uniform unweighted kernel.
        return np.ones_like(q, dtype=np.float64)                                                                                        # Return constant ones.
    if kernel_code == KERNEL_INVERSE_DISTANCE:                                                                                          # Dimensionless inverse distance squared.
        q_safe = np.maximum(q, 1e-12)                                                                                                   # Guard against zero distance singularity.
        return 1.0 / (q_safe * q_safe)                                                                                                  # Return 1 / q^2.
    if kernel_code == KERNEL_WENDLAND_C2:                                                                                               # Wendland psi_{3,1} C2 kernel.
        t = np.maximum(1.0 - q, 0.0)                                                                                                    # Truncated support factor (1 - q)_+.
        return (t ** 4) * (4.0 * q + 1.0)                                                                                               # Return Wendland C2 weights.
    if kernel_code == KERNEL_WENDLAND_C4:                                                                                               # Wendland psi_{3,2} C4 kernel.
        t = np.maximum(1.0 - q, 0.0)                                                                                                    # Truncated support factor (1 - q)_+.
        return (t ** 6) * ((35.0 / 3.0) * (q * q) + 6.0 * q + 1.0)                                                                      # Return Wendland C4 weights.
    if kernel_code == KERNEL_CUBIC_SPLINE:                                                                                              # Piecewise C2 cubic B-spline kernel.
        return np.where(                                                                                                                # Evaluate piecewise regions.
            q <= 0.5,                                                                                                                   # Inner half-support region.
            1.0 - 6.0 * (q * q) + 6.0 * (q * q * q),                                                                                    # Inner cubic branch.
            np.where(q < 1.0, 2.0 * ((1.0 - q) ** 3), 0.0),                                                                             # Outer cubic tail and compact cutoff.
        )                                                                                                                               # Return cubic spline weights.
    t = np.maximum(1.0 - q, 0.0)                                                                                                        # Quartic spline truncated factor.
    return (t ** 3) * (3.0 * q + 1.0)                                                                                                   # Return GFDM quartic spline weights.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Compile scalar kernel evaluation via JIT.
def _eval_smooth_kernel_scalar_jit(q: float, kernel_code: int) -> float:                                                                # Evaluate smooth compact kernel at q.
    """
    _eval_smooth_kernel_scalar_jit
    Evaluate a compactly supported smooth radial kernel at dimensionless radius q = r / R.

    Input:
        q               float           Dimensionless radial distance r / R >= 0.
        kernel_code     int             Integer kernel identifier (2=C2, 3=C4, 4=cubic, 5=quartic).

    Output:
        val             float           Kernel weight value in [0, 1].
    """
    if q >= 1.0:                                                                                                                        # Outside compact support.
        return 0.0                                                                                                                      # Strictly zero outside support.
    t = 1.0 - q                                                                                                                         # Complement distance (1 - q).
    if kernel_code == KERNEL_WENDLAND_C2:                                                                                               # Wendland C2 kernel.
        t2 = t * t                                                                                                                      # Square of (1 - q).
        return (t2 * t2) * (4.0 * q + 1.0)                                                                                              # (1 - q)^4 (4q + 1).
    if kernel_code == KERNEL_WENDLAND_C4:                                                                                               # Wendland C4 kernel.
        t2 = t * t                                                                                                                      # Square of (1 - q).
        return (t2 * t2 * t2) * ((35.0 / 3.0) * q * q + 6.0 * q + 1.0)                                                                  # (1 - q)^6 ((35/3)q^2 + 6q + 1).
    if kernel_code == KERNEL_CUBIC_SPLINE:                                                                                              # Piecewise cubic B-spline kernel.
        if q <= 0.5:                                                                                                                    # Inner polynomial segment.
            q2 = q * q                                                                                                                  # Square of q.
            return 1.0 - 6.0 * q2 + 6.0 * q2 * q                                                                                        # 1 - 6q^2 + 6q^3.
        return 2.0 * t * t * t                                                                                                          # 2(1 - q)^3 outer segment.
    if kernel_code == KERNEL_QUARTIC_SPLINE:                                                                                            # Classical GFDM quartic spline.
        return (t * t * t) * (3.0 * q + 1.0)                                                                                            # (1 - q)^3 (3q + 1).
    return 1.0                                                                                                                          # Fallback uniform weight.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Compile radial weight vector helper via JIT.
def _compute_radial_weights_jit(dx: np.ndarray, dy: np.ndarray,                                                                         # Neighbor relative offsets.
                                kernel_code: int,                                                                                       # Integer kernel identifier.
                                support_scale: float = DEFAULT_SUPPORT_SCALE) -> Tuple[np.ndarray, float]:                              # Return normalized weights and R.
    """
    _compute_radial_weights_jit
    Compute scale-invariant normalized radial weights w_j in (0, 1] and support radius R for a local star.

    Input:
        dx              nvec_i          ndarray         Neighbor x-offsets relative to central node.
        dy              nvec_i          ndarray         Neighbor y-offsets relative to central node.
        kernel_code                     int             Integer kernel identifier.
        support_scale                   float           Support radius multiplier R = support_scale * r_max (> 1).

    Output:
        w               nvec_i          ndarray         Normalized radial weights with max(w) = 1.0.
        R                               float           Effective compact support radius for dimensionless scaling.
    """
    # 1. Radial distance computation
    n     = dx.shape[0]                                                                                                                 # Number of neighbors in local star.
    r     = np.empty(n, dtype=np.float64)                                                                                               # Radial distance array.
    r_max = 0.0                                                                                                                         # Maximum neighbor distance.
    for j in range(n):                                                                                                                  # Compute Euclidean distances.
        rj   = np.sqrt(dx[j] * dx[j] + dy[j] * dy[j])                                                                                   # Distance to neighbor j.
        r[j] = rj                                                                                                                       # Store distance.
        if rj > r_max:                                                                                                                  # Track maximum radius.
            r_max = rj                                                                                                                  # Update r_max.

    w = np.ones(n, dtype=np.float64)                                                                                                    # Initialize weights to unity.
    if r_max <= 1e-15:                                                                                                                  # Degenerate zero-radius star guard.
        return w, 1.0                                                                                                                   # Return unit weights and safe radius.

    R = support_scale * r_max                                                                                                           # Enclosing support radius R > r_max.
    if kernel_code == KERNEL_UNWEIGHTED:                                                                                                # Unweighted mGFD kernel.
        return w, R                                                                                                                     # Return uniform weights and R.

    # 2. Kernel evaluation
    if kernel_code == KERNEL_INVERSE_DISTANCE:                                                                                          # Classical 1/r^2 radial weighting.
        r_floor = 1e-12 * r_max                                                                                                         # Singularity floor proportional to scale.
        r_min   = r_max                                                                                                                 # Minimum distance tracker.
        for j in range(n):                                                                                                              # Find minimum safe distance.
            rs = r[j] if r[j] > r_floor else r_floor                                                                                    # Safe neighbor radius.
            if rs < r_min:                                                                                                              # Update r_min.
                r_min = rs                                                                                                              # Store new minimum distance.
        for j in range(n):                                                                                                              # Evaluate normalized (r_min / r)^2.
            rs    = r[j] if r[j] > r_floor else r_floor                                                                                 # Safe neighbor radius.
            ratio = r_min / rs                                                                                                          # Dimensionless inverse radius ratio.
            w[j]  = ratio * ratio                                                                                                       # Squared inverse distance weight.
        return w, R                                                                                                                     # Already normalized so max(w) == 1.0.

    max_w = 0.0                                                                                                                         # Track maximum weight for normalization.
    for j in range(n):                                                                                                                  # Evaluate smooth compact kernel.
        q    = r[j] / R                                                                                                                 # Dimensionless radius q in [0, 1/alpha].
        wj   = _eval_smooth_kernel_scalar_jit(q, kernel_code)                                                                           # Compute scalar kernel value.
        w[j] = wj                                                                                                                       # Store raw weight.
        if wj > max_w:                                                                                                                  # Track peak weight.
            max_w = wj                                                                                                                  # Update max_w.

    # 3. Scale-invariant normalization
    if max_w > 0.0:                                                                                                                     # Normalize positive weights.
        inv_max_w = 1.0 / max_w                                                                                                         # Reciprocal peak weight.
        for j in range(n):                                                                                                              # Rescale weights to (0, 1].
            w[j] *= inv_max_w                                                                                                           # Normalize entry j.
    else:                                                                                                                               # Safety fallback for degenerate weights.
        for j in range(n):                                                                                                              # Reset to uniform weights.
            w[j] = 1.0                                                                                                                  # Assign unity.

    return w, R                                                                                                                         # Return normalized weights and support R.
