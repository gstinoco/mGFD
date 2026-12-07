"""
Numba JIT Taylor Stencil Solvers - mGFD Spatial

Overview:
    Contains the compiled Numba JIT kernels that solve local Generalized Finite Difference (GFD)
    stencil weights on 2D point clouds:
      - Fourth-order (14-monomial) and third-order (9-monomial) dimensionless weighted SVD solvers
        with spectral Lebesgue stability cascading
      - Second-order Lawson-Hanson NNLS and regularized weighted least squares (WLS)
      - Directional normal-derivative stencils for Neumann boundary conditions
      - Parallel cloud-wide stencil builders and matrix-free matvec kernel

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

from typing import Tuple                                                                                                                # Type hinting interfaces.
from mGFD.spatial.kernels import (                                                                                                      # Radial kernel helpers and constants.
    DEFAULT_SUPPORT_SCALE,                                                                                                              # 2nd-order support radius multiplier.
    KERNEL_UNWEIGHTED,                                                                                                                  # Unweighted kernel code.
    ORDER4_LEBESGUE_MAX,                                                                                                                # 4th-order Lebesgue stability bound.
    ORDER4_SUPPORT_SCALE,                                                                                                               # 4th-order support radius multiplier.
    _compute_radial_weights_jit,                                                                                                        # Scale-invariant radial weights JIT kernel.
)                                                                                                                                       # End kernel imports.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Compile 4th-order SVD stencil solver via JIT.
def _solve_order4_stencil_jit(dx: np.ndarray, dy: np.ndarray, L: np.ndarray,                                                            # Offsets and differential operator.
                              kernel_code: int,                                                                                         # Radial weight kernel identifier.
                              support_scale: float = ORDER4_SUPPORT_SCALE) -> Tuple[np.ndarray, bool]:                                  # Return weights and success flag.
    """
    _solve_order4_stencil_jit
    Compute 4th-order (14-monomial) Taylor stencil weights via dimensionless weighted SVD.

    Input:
        dx              nvec_i          ndarray         Neighbor x-offsets relative to central node.
        dy              nvec_i          ndarray         Neighbor y-offsets relative to central node.
        L               5, 6, 14 or 15  ndarray         Operator coefficients ([D,E,A,B,C(,F)] or full 14/15-term).
        kernel_code                     int             Integer kernel identifier.
        support_scale                   float           Support radius multiplier R = support_scale * r_max.

    Output:
        YY              nvec_i          ndarray         Computed neighbor stencil weights.
        ok                              bool            True if 14-term SVD succeeded and is well-conditioned.
    """
    # 1. Minimum neighbor count guard (14 equations require >= 15 neighbors for overdetermined stability)
    nvec_i = dx.shape[0]                                                                                                                # Number of valid neighbors in local star.
    YY_out = np.zeros(nvec_i, dtype=np.float64)                                                                                         # Output weight buffer.
    if nvec_i < 15:                                                                                                                     # Insufficient neighbors for 14-term basis.
        return YY_out, False                                                                                                            # Trigger 2nd-order fallback.

    # 2. Dimensionless weighted 14-monomial reconstruction matrix
    w_rad, R_supp = _compute_radial_weights_jit(dx, dy, kernel_code, support_scale)                                                     # Evaluate normalized radial weights and support R.
    sw            = np.sqrt(w_rad)                                                                                                      # Square-root weight factors W^(1/2).
    inv_R         = 1.0 / R_supp                                                                                                        # Reciprocal support radius.
    inv_R2        = inv_R * inv_R                                                                                                       # Reciprocal squared support radius.
    inv_R3        = inv_R2 * inv_R                                                                                                      # Reciprocal cubed support radius.
    inv_R4        = inv_R2 * inv_R2                                                                                                     # Reciprocal 4th-power support radius.

    M4 = np.empty((14, nvec_i), dtype=np.float64)                                                                                       # 14 x nvec_i weighted dimensionless basis.
    for j in range(nvec_i):                                                                                                             # Populate columns for each neighbor j.
        xh        = dx[j] * inv_R                                                                                                       # Dimensionless x-offset.
        yh        = dy[j] * inv_R                                                                                                       # Dimensionless y-offset.
        xh2       = xh * xh                                                                                                             # xh^2.
        yh2       = yh * yh                                                                                                             # yh^2.
        xh3       = xh2 * xh                                                                                                            # xh^3.
        yh3       = yh2 * yh                                                                                                            # yh^3.
        sj        = sw[j]                                                                                                               # Square-root radial weight.
        M4[0, j]  = sj * xh                                                                                                             # Degree 1: xh.
        M4[1, j]  = sj * yh                                                                                                             # Degree 1: yh.
        M4[2, j]  = sj * xh2                                                                                                            # Degree 2: xh^2.
        M4[3, j]  = sj * xh * yh                                                                                                        # Degree 2: xh*yh.
        M4[4, j]  = sj * yh2                                                                                                            # Degree 2: yh^2.
        M4[5, j]  = sj * xh3                                                                                                            # Degree 3: xh^3.
        M4[6, j]  = sj * xh2 * yh                                                                                                       # Degree 3: xh^2*yh.
        M4[7, j]  = sj * xh * yh2                                                                                                       # Degree 3: xh*yh^2.
        M4[8, j]  = sj * yh3                                                                                                            # Degree 3: yh^3.
        M4[9, j]  = sj * xh3 * xh                                                                                                       # Degree 4: xh^4.
        M4[10, j] = sj * xh3 * yh                                                                                                       # Degree 4: xh^3*yh.
        M4[11, j] = sj * xh2 * yh2                                                                                                      # Degree 4: xh^2*yh^2.
        M4[12, j] = sj * xh * yh3                                                                                                       # Degree 4: xh*yh^3.
        M4[13, j] = sj * yh3 * yh                                                                                                       # Degree 4: yh^4.

    # 3. Scaled target operator vector (zeros in deg 3 & 4 annihilate leading truncation error)
    Lh    = np.zeros(14, dtype=np.float64)                                                                                              # Scaled 14-term operator vector.
    Lh[0] = L[0] * inv_R                                                                                                                # Scaled D (u_x).
    Lh[1] = L[1] * inv_R                                                                                                                # Scaled E (u_y).
    Lh[2] = L[2] * inv_R2                                                                                                               # Scaled A (u_xx / 2).
    Lh[3] = L[3] * inv_R2                                                                                                               # Scaled B (u_xy).
    Lh[4] = L[4] * inv_R2                                                                                                               # Scaled C (u_yy / 2).
    if L.shape[0] >= 14:                                                                                                                # Optional explicit 3rd/4th-order operators.
        Lh[5]  = L[5] * inv_R3                                                                                                          # Scaled deg-3 x^3 term.
        Lh[6]  = L[6] * inv_R3                                                                                                          # Scaled deg-3 x^2 y term.
        Lh[7]  = L[7] * inv_R3                                                                                                          # Scaled deg-3 x y^2 term.
        Lh[8]  = L[8] * inv_R3                                                                                                          # Scaled deg-3 y^3 term.
        Lh[9]  = L[9] * inv_R4                                                                                                          # Scaled deg-4 x^4 term.
        Lh[10] = L[10] * inv_R4                                                                                                         # Scaled deg-4 x^3 y term.
        Lh[11] = L[11] * inv_R4                                                                                                         # Scaled deg-4 x^2 y^2 term.
        Lh[12] = L[12] * inv_R4                                                                                                         # Scaled deg-4 x y^3 term.
        Lh[13] = L[13] * inv_R4                                                                                                         # Scaled deg-4 y^4 term.

    # 4. SVD minimum-norm weighted least squares with singular-value conditioning guard
    U, S, Vt = np.linalg.svd(M4, full_matrices=False)                                                                                   # Thin SVD of 14 x nvec_i basis matrix.
    if S[0] <= 0.0 or (S[13] / S[0]) <= 1e-8:                                                                                           # Rank-deficient or severely ill-conditioned star.
        return YY_out, False                                                                                                            # Trigger 2nd-order fallback.

    tmp = np.dot(U.T, Lh)                                                                                                               # Project target operator onto left singular vectors.
    for k in range(14):                                                                                                                 # Invert singular values safely.
        tmp[k] /= S[k]                                                                                                                  # Divide component k by singular value S[k].
    YY_tilde = np.dot(Vt.T, tmp)                                                                                                        # Minimum-norm solution in weighted space.
    for j in range(nvec_i):                                                                                                             # Recover physical stencil weights.
        val = sw[j] * YY_tilde[j]                                                                                                       # Gamma_j = sqrt(w_j) * y_tilde_j.
        if not np.isfinite(val):                                                                                                        # Guard against numerical overflow/NaN.
            return YY_out, False                                                                                                        # Trigger 2nd-order fallback.
        YY_out[j] = val                                                                                                                 # Store valid weight.

    return YY_out, True                                                                                                                 # Return 4th-order weights and success flag.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Compile 3rd-order SVD stencil solver via JIT.
def _solve_order3_stencil_jit(dx: np.ndarray, dy: np.ndarray, L: np.ndarray,                                                            # Offsets and differential operator.
                              kernel_code: int,                                                                                         # Radial weight kernel identifier.
                              support_scale: float = ORDER4_SUPPORT_SCALE) -> Tuple[np.ndarray, bool]:                                  # Return weights and success flag.
    """
    _solve_order3_stencil_jit
    Compute 3rd-order (9-monomial) Taylor stencil weights via dimensionless weighted SVD.

    Input:
        dx              nvec_i          ndarray         Neighbor x-offsets relative to central node.
        dy              nvec_i          ndarray         Neighbor y-offsets relative to central node.
        L               5 or 6          ndarray         Operator coefficients [D, E, A, B, C(, F)].
        kernel_code                     int             Integer kernel identifier.
        support_scale                   float           Support radius multiplier R = support_scale * r_max.

    Output:
        YY              nvec_i          ndarray         Computed neighbor stencil weights.
        ok                              bool            True if 9-term SVD succeeded and is well-conditioned.
    """
    # 1. Minimum neighbor count guard (9 equations require >= 10 neighbors)
    nvec_i = dx.shape[0]                                                                                                                # Number of valid neighbors in local star.
    YY_out = np.zeros(nvec_i, dtype=np.float64)                                                                                         # Output weight buffer.
    if nvec_i < 10:                                                                                                                     # Insufficient neighbors for 9-term basis.
        return YY_out, False                                                                                                            # Trigger 2nd-order fallback.

    # 2. Dimensionless weighted 9-monomial reconstruction matrix
    w_rad, R_supp = _compute_radial_weights_jit(dx, dy, kernel_code, support_scale)                                                     # Evaluate normalized radial weights and support R.
    sw            = np.sqrt(w_rad)                                                                                                      # Square-root weight factors W^(1/2).
    inv_R         = 1.0 / R_supp                                                                                                        # Reciprocal support radius.
    inv_R2        = inv_R * inv_R                                                                                                       # Reciprocal squared support radius.

    M3 = np.empty((9, nvec_i), dtype=np.float64)                                                                                        # 9 x nvec_i weighted dimensionless basis.
    for j in range(nvec_i):                                                                                                             # Populate columns for each neighbor j.
        xh       = dx[j] * inv_R                                                                                                        # Dimensionless x-offset.
        yh       = dy[j] * inv_R                                                                                                        # Dimensionless y-offset.
        xh2      = xh * xh                                                                                                              # xh^2.
        yh2      = yh * yh                                                                                                              # yh^2.
        sj       = sw[j]                                                                                                                # Square-root radial weight.
        M3[0, j] = sj * xh                                                                                                              # Degree 1: xh.
        M3[1, j] = sj * yh                                                                                                              # Degree 1: yh.
        M3[2, j] = sj * xh2                                                                                                             # Degree 2: xh^2.
        M3[3, j] = sj * xh * yh                                                                                                         # Degree 2: xh*yh.
        M3[4, j] = sj * yh2                                                                                                             # Degree 2: yh^2.
        M3[5, j] = sj * xh2 * xh                                                                                                        # Degree 3: xh^3.
        M3[6, j] = sj * xh2 * yh                                                                                                        # Degree 3: xh^2*yh.
        M3[7, j] = sj * xh * yh2                                                                                                        # Degree 3: xh*yh^2.
        M3[8, j] = sj * yh2 * yh                                                                                                        # Degree 3: yh^3.

    # 3. Scaled target operator vector
    Lh    = np.zeros(9, dtype=np.float64)                                                                                               # Scaled 9-term operator vector.
    Lh[0] = L[0] * inv_R                                                                                                                # Scaled D (u_x).
    Lh[1] = L[1] * inv_R                                                                                                                # Scaled E (u_y).
    Lh[2] = L[2] * inv_R2                                                                                                               # Scaled A (u_xx / 2).
    Lh[3] = L[3] * inv_R2                                                                                                               # Scaled B (u_xy).
    Lh[4] = L[4] * inv_R2                                                                                                               # Scaled C (u_yy / 2).

    # 4. SVD minimum-norm weighted least squares with singular-value conditioning guard
    U, S, Vt = np.linalg.svd(M3, full_matrices=False)                                                                                   # Thin SVD of 9 x nvec_i basis matrix.
    if S[0] <= 0.0 or (S[8] / S[0]) <= 1e-8:                                                                                            # Rank-deficient or severely ill-conditioned star.
        return YY_out, False                                                                                                            # Trigger 2nd-order fallback.

    tmp = np.dot(U.T, Lh)                                                                                                               # Project target operator onto left singular vectors.
    for k in range(9):                                                                                                                  # Invert singular values safely.
        tmp[k] /= S[k]                                                                                                                  # Divide component k by singular value S[k].
    YY_tilde = np.dot(Vt.T, tmp)                                                                                                        # Minimum-norm solution in weighted space.
    for j in range(nvec_i):                                                                                                             # Recover physical stencil weights.
        val = sw[j] * YY_tilde[j]                                                                                                       # Gamma_j = sqrt(w_j) * y_tilde_j.
        if not np.isfinite(val):                                                                                                        # Guard against numerical overflow/NaN.
            return YY_out, False                                                                                                        # Trigger 2nd-order fallback.
        YY_out[j] = val                                                                                                                 # Store valid weight.

    return YY_out, True                                                                                                                 # Return 3rd-order weights and success flag.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Compile O(h^4) -> O(h^3) cascade helper via JIT.
def _solve_high_order_stencil_jit(dx: np.ndarray, dy: np.ndarray, L: np.ndarray,                                                        # Offsets and differential operator.
                                  kernel_code: int,                                                                                     # Radial weight kernel identifier.
                                  support_scale: float = ORDER4_SUPPORT_SCALE,                                                          # Support radius scale factor.
                                  max_lebesgue: float = ORDER4_LEBESGUE_MAX,                                                            # Lebesgue stability ceiling.
                                  diag_sign_guard: int = 0) -> Tuple[np.ndarray, bool]:                                                 # Diagonal sign guard (0=auto, -1/<0, +1/>0).
    """
    _solve_high_order_stencil_jit
    Solve high-order Taylor stencil weights with spectral Lebesgue stability protection.

    Input:
        dx              nvec_i          ndarray         Neighbor x-offsets relative to central node.
        dy              nvec_i          ndarray         Neighbor y-offsets relative to central node.
        L               5, 6, 14 or 15  ndarray         Operator coefficients.
        kernel_code                     int             Integer kernel identifier.
        support_scale                   float           Support radius multiplier R = support_scale * r_max.
        max_lebesgue                    float           Upper bound on sum(|Gamma_j|) / |Gamma_0|.
        diag_sign_guard                 int             0=auto positive-elliptic, -1=enforce diag<0, +1=enforce diag>0.

    Output:
        YY              nvec_i          ndarray         Stabilized high-order neighbor stencil weights.
        ok                              bool            True if O(h^4) or stabilized O(h^3) succeeded.
    """
    if diag_sign_guard != 0:                                                                                                            # Explicit diagonal-sign & Lebesgue guard.
        check_lebesgue = True                                                                                                           # Enable O4 -> O3 -> O2 stability cascade.
        req_sign       = 1.0 if diag_sign_guard > 0 else -1.0                                                                           # Required central diagonal sign.
    else:                                                                                                                               # Auto positive-elliptic guard check.
        check_lebesgue = (                                                                                                              # Apply spectral guard to positive-elliptic 2nd-order PDEs.
            (L.shape[0] <= 6)                                                                                                           # Standard 2nd-order operator (not Biharmonic).
            and (L[2] >= 0.0)                                                                                                           # Non-negative u_xx coefficient.
            and (L[4] >= 0.0)                                                                                                           # Non-negative u_yy coefficient.
            and (L[3] == 0.0)                                                                                                           # Zero cross-derivative u_xy coefficient.
            and ((L[2] + L[4]) > 0.0)                                                                                                   # Strictly positive diffusion trace.
        )                                                                                                                               # End positive-elliptic guard check.
        req_sign = -1.0                                                                                                                 # Diffusive operators require negative diagonal.

    # 1. Attempt 4th-order (14-monomial) stencil
    YY_o4, ok_o4 = _solve_order4_stencil_jit(dx, dy, L, kernel_code, support_scale)                                                     # Solve 14-term weighted SVD.
    if ok_o4:                                                                                                                           # Candidate 4th-order weights finite and well-conditioned.
        if not check_lebesgue:                                                                                                          # Non-elliptic or explicit 4th-order operator.
            return YY_o4, True                                                                                                          # Accept 4th-order weights directly.
        diag_o4 = -np.sum(YY_o4)                                                                                                        # Central coefficient without reaction.
        if (diag_o4 * req_sign) > 0.0:                                                                                                  # Required central diagonal sign satisfied.
            l1_o4 = 0.0                                                                                                                 # Accumulate off-diagonal L1 norm.
            for j in range(YY_o4.shape[0]):                                                                                             # Sum absolute neighbor weights.
                l1_o4 += abs(YY_o4[j])                                                                                                  # Add |Gamma_j|.
            if (l1_o4 / abs(diag_o4)) <= max_lebesgue:                                                                                  # Bounded Lebesgue overshoot ratio.
                return YY_o4, True                                                                                                      # Accept spectrally stable 4th-order weights.

    # 2. Step down to 3rd-order (9-monomial) stencil on unstable one-sided stars
    if check_lebesgue:                                                                                                                  # Attempt 3rd-order intermediate stabilization tier.
        YY_o3, ok_o3 = _solve_order3_stencil_jit(dx, dy, L, kernel_code, support_scale)                                                 # Solve 9-term weighted SVD.
        if ok_o3:                                                                                                                       # Candidate 3rd-order weights valid.
            diag_o3 = -np.sum(YY_o3)                                                                                                    # Central coefficient without reaction.
            if (diag_o3 * req_sign) > 0.0:                                                                                              # Required central diagonal sign satisfied.
                l1_o3 = 0.0                                                                                                             # Accumulate off-diagonal L1 norm.
                for j in range(YY_o3.shape[0]):                                                                                         # Sum absolute neighbor weights.
                    l1_o3 += abs(YY_o3[j])                                                                                              # Add |Gamma_j|.
                if (l1_o3 / abs(diag_o3)) <= max_lebesgue:                                                                              # Bounded Lebesgue overshoot ratio.
                    return YY_o3, True                                                                                                  # Accept spectrally stable 3rd-order weights.

    return np.zeros(dx.shape[0], dtype=np.float64), False                                                                               # Trigger 2nd-order M-matrix fallback.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Compile NNLS solver via JIT.
def _nnls_numba(A: np.ndarray, b: np.ndarray, max_iter: int = 100) -> np.ndarray:                                                       # NNLS solver via Lawson-Hanson.
    """
    _nnls_numba
    Non-Negative Least Squares solver using Lawson-Hanson algorithm, compiled with Numba JIT.

    Input:
        A           m x n           ndarray             Design matrix.
        b           m               ndarray             Right-hand side vector.
        max_iter                    int                 Maximum number of iterations.

    Output:
        x           n               ndarray             Solution vector with non-negative constraints.
    """
    # 1. Variable initialization
    m, n       = A.shape                                                                                                                # Matrix dimensions.
    P          = np.zeros(n, dtype=np.bool_)                                                                                            # Active set mask (positive).
    Z          = np.ones(n, dtype=np.bool_)                                                                                             # Inactive set mask (zero).
    x          = np.zeros(n, dtype=np.float64)                                                                                          # Solution vector.
    w          = np.dot(A.T, (b - np.dot(A, x)))                                                                                        # Dual vector (gradient).
    iter_count = 0                                                                                                                      # Iteration counter.

    # 2. Main iterative loop
    while np.any(Z) and iter_count < max_iter:                                                                                          # While there are inactive variables.
        w_z = w.copy()                                                                                                                  # Copy gradient.
        for i in range(n):                                                                                                              # Iterate over all variables.
            if not Z[i]:                                                                                                                # If variable is active.
                w_z[i] = -1e9                                                                                                           # Penalize active variables to ignore them.

        max_w = np.max(w_z)                                                                                                             # Find maximum gradient in inactive set.
        if max_w <= 1e-10:                                                                                                              # If optimal condition met.
            break                                                                                                                       # Exit loop.

        j    = np.argmax(w_z)                                                                                                           # Index of maximum gradient.
        P[j] = True                                                                                                                     # Move to active set.
        Z[j] = False                                                                                                                    # Remove from inactive set.

        while True:                                                                                                                     # Inner loop for active set optimization.
            P_count = 0                                                                                                                 # Count active variables.
            for i in range(n):                                                                                                          # Iterate over all variables.
                if P[i]:                                                                                                                # If active.
                    P_count += 1                                                                                                        # Increment count.

            A_P     = np.zeros((m, P_count), dtype=np.float64)                                                                          # Allocate submatrix.
            col_idx = 0                                                                                                                 # Column index.
            for i in range(n):                                                                                                          # Iterate over all variables.
                if P[i]:                                                                                                                # If active.
                    A_P[:, col_idx] = A[:, i]                                                                                           # Copy column.
                    col_idx        += 1                                                                                                 # Increment column index.

            if A_P.shape[1] == 0:                                                                                                       # Degenerate case.
                break                                                                                                                   # Exit inner loop.

            z_P     = np.dot(np.linalg.pinv(A_P), b)                                                                                    # Solve least squares for active set.
            z       = np.zeros(n, dtype=np.float64)                                                                                     # Allocate full vector.
            col_idx = 0                                                                                                                 # Column index.
            for i in range(n):                                                                                                          # Iterate over all variables.
                if P[i]:                                                                                                                # If active.
                    z[i]     = z_P[col_idx]                                                                                             # Copy solution.
                    col_idx += 1                                                                                                        # Increment column index.

            all_pos = True                                                                                                              # Check if all active variables are positive.
            for i in range(n):                                                                                                          # Iterate over all variables.
                if P[i] and z[i] <= 0:                                                                                                  # If active and negative.
                    all_pos = False                                                                                                     # Flag as not all positive.
                    break                                                                                                               # Stop checking.

            if all_pos:                                                                                                                 # If feasible.
                x = z                                                                                                                   # Update solution.
                break                                                                                                                   # Exit inner loop.

            alpha = 1.0                                                                                                                 # Initialization of step size.
            for i in range(n):                                                                                                          # Iterate over all variables.
                if P[i] and z[i] <= 0:                                                                                                  # If active and negative.
                    alpha_i = x[i] / (x[i] - z[i])                                                                                      # Compute max step size.
                    if alpha_i < alpha:                                                                                                 # If smaller than current step size.
                        alpha = alpha_i                                                                                                 # Update step size.

            x = x + alpha * (z - x)                                                                                                     # Apply step.
            for i in range(n):                                                                                                          # Iterate over all variables.
                if P[i] and abs(x[i]) < 1e-12:                                                                                          # If active and zero.
                    P[i] = False                                                                                                        # Remove from active set.
                    Z[i] = True                                                                                                         # Move to inactive set.

        w           = np.dot(A.T, (b - np.dot(A, x)))                                                                                   # Update gradient.
        iter_count += 1                                                                                                                 # Increment iteration counter.

    return x                                                                                                                            # Return solution.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Compile shared Neumann boundary stencil via JIT.
def _solve_neumann_stencil_jit(dx: np.ndarray, dy: np.ndarray, neigh_indices: np.ndarray,                                               # Local neighbor geometry and indices.
                               p_flags: np.ndarray, bc_types: np.ndarray, has_neumann: bool,                                            # Node classification arrays.
                               nx_i: float, ny_i: float) -> Tuple[float, np.ndarray]:                                                   # Return (diag_val, neighbor_weights).
    """
    _solve_neumann_stencil_jit
    Compute directional normal-derivative stencil weights for a Neumann boundary node using
    2x2 inward-interior WLS with a cycle-free inward-ray fallback.

    Input:
        dx              nvec_i          ndarray         Neighbor x-offsets relative to boundary node i.
        dy              nvec_i          ndarray         Neighbor y-offsets relative to boundary node i.
        neigh_indices   nvec_i          ndarray[int64]  Global node indices for each local neighbor.
        p_flags         m               ndarray         Node boundary flags (0.0 for interior).
        bc_types        m               ndarray[int32]  Boundary classification (2 for Neumann).
        has_neumann                     bool            True when Neumann boundary nodes exist.
        nx_i, ny_i                      float           Unit outward normal components at node i.

    Output:
        diag_val                        float           Central diagonal weight for boundary node i.
        w_out           nvec_i          ndarray         Directional weights ordered to match neigh_indices.
    """
    nvec_i       = dx.shape[0]                                                                                                          # Local neighbor count.
    w_out        = np.zeros(nvec_i, dtype=np.float64)                                                                                   # Output neighbor weights buffer.
    inward_count = 0                                                                                                                    # Count of strictly inward interior neighbors.
    for j in range(nvec_i):                                                                                                             # First pass: count inward interior nodes.
        if p_flags[neigh_indices[j]] == 0.0 and (dx[j] * nx_i + dy[j] * ny_i) < -1e-5:                                                  # Strictly inward interior neighbor.
            inward_count += 1                                                                                                           # Increment inward count.

    if inward_count >= 2:                                                                                                               # Attempt 2x2 weighted normal equations.
        s00 = 0.0                                                                                                                       # Metric tensor S_00 = sum W dx^2.
        s01 = 0.0                                                                                                                       # Metric tensor S_01 = sum W dx dy.
        s11 = 0.0                                                                                                                       # Metric tensor S_11 = sum W dy^2.
        for j in range(nvec_i):                                                                                                         # Accumulate 2x2 metric tensor.
            if p_flags[neigh_indices[j]] == 0.0 and (dx[j] * nx_i + dy[j] * ny_i) < -1e-5:                                              # Strictly inward interior neighbor.
                w_d  = 1.0 / (dx[j] * dx[j] + dy[j] * dy[j] + 1e-14)                                                                    # Inverse distance squared weight.
                s00 += w_d * dx[j] * dx[j]                                                                                              # Accumulate dx^2 term.
                s01 += w_d * dx[j] * dy[j]                                                                                              # Accumulate dx*dy term.
                s11 += w_d * dy[j] * dy[j]                                                                                              # Accumulate dy^2 term.

        det  = s00 * s11 - s01 * s01                                                                                                    # Determinant of 2x2 metric tensor.
        cond = (s00 + s11) / (2.0 * np.sqrt(max(det, 1e-14)))                                                                           # Condition number estimate.
        if det > 1e-8 and cond < 30.0:                                                                                                  # Well-conditioned 2x2 normal system.
            c0    = (s11 * nx_i - s01 * ny_i) / det                                                                                     # Normal equation multiplier for dx.
            c1    = (-s01 * nx_i + s00 * ny_i) / det                                                                                    # Normal equation multiplier for dy.
            sum_w = 0.0                                                                                                                 # Neighbor weight sum accumulator.
            for j in range(nvec_i):                                                                                                     # Compute directional derivative weights.
                if p_flags[neigh_indices[j]] == 0.0 and (dx[j] * nx_i + dy[j] * ny_i) < -1e-5:                                          # Active inward neighbor.
                    w_d      = 1.0 / (dx[j] * dx[j] + dy[j] * dy[j] + 1e-14)                                                            # Inverse distance squared weight.
                    w_j      = w_d * (c0 * dx[j] + c1 * dy[j])                                                                          # Directional weight for neighbor j.
                    w_out[j] = w_j                                                                                                      # Store weight.
                    sum_w   += w_j                                                                                                      # Accumulate row sum.
            diag_val = -sum_w                                                                                                           # Zero-sum central diagonal coefficient.
            if diag_val > 0.0:                                                                                                          # Positive diagonal M-matrix check.
                all_valid = True                                                                                                        # Track off-diagonal sign consistency.
                for j in range(nvec_i):                                                                                                 # Verify M-matrix signs.
                    if w_out[j] > 0.05 * diag_val:                                                                                      # Off-diagonal significantly positive.
                        all_valid = False                                                                                               # Reject 2x2 WLS stencil.
                        break                                                                                                           # Stop checking.
                if all_valid:                                                                                                           # Accept verified 2x2 WLS stencil.
                    return diag_val, w_out                                                                                              # Return central and neighbor weights.

    # Fallback: single best inward ray avoiding Neumann-to-Neumann boundary cycles
    for j in range(nvec_i):                                                                                                             # Clear any rejected candidate weights.
        w_out[j] = 0.0                                                                                                                  # Reset neighbor weight.
    best_j    = 0                                                                                                                       # Optimal neighbor index.
    min_score = 1e9                                                                                                                     # Best inward ray score.
    for j in range(nvec_i):                                                                                                             # Scan all local neighbors.
        v1           = neigh_indices[j]                                                                                                 # Global index of neighbor j.
        is_inner_nb  = (p_flags[v1] == 0.0)                                                                                             # Interior check.
        dot_val      = dx[j] * nx_i + dy[j] * ny_i                                                                                      # Projection along outward normal.
        is_other_neu = has_neumann and (bc_types[v1] == 2)                                                                              # Neighbor is also Neumann.
        penalty      = 1000.0 if is_other_neu else (0.0 if is_inner_nb else 10.0)                                                       # Penalize Neumann-to-Neumann cycles.
        score        = dot_val + penalty                                                                                                # Lower score favors inward interior rays.
        if score < min_score:                                                                                                           # Better candidate found.
            min_score = score                                                                                                           # Update best score.
            best_j    = j                                                                                                               # Update best neighbor index.

    dist          = np.sqrt(dx[best_j] * dx[best_j] + dy[best_j] * dy[best_j] + 1e-14)                                                  # Euclidean distance to best ray.
    dot_best      = dx[best_j] * nx_i + dy[best_j] * ny_i                                                                               # Projection of best ray.
    cos_theta     = max(-dot_best / dist, 0.2)                                                                                          # Directional cosine with safety floor.
    w_diag        = cos_theta / dist                                                                                                    # Strictly positive diagonal weight.
    w_out[best_j] = -w_diag                                                                                                             # Balanced negative interior weight.
    return w_diag, w_out                                                                                                                # Return fallback Neumann stencil.

@nb.njit(cache=True, fastmath=True, parallel=True)                                                                                      # Compile dense stencil calculation via Numba.
def _compute_cloud_dense_jit(p: np.ndarray, vec: np.ndarray, L: np.ndarray,                                                             # Geometry, neighbors, and operator.
                             bc_types: np.ndarray, normals: np.ndarray, has_neumann: bool,                                              # Boundary classification and normals.
                             kernel_code: int = KERNEL_UNWEIGHTED,                                                                      # Radial weight kernel code.
                             spatial_order: int = 2) -> np.ndarray:                                                                     # Taylor spatial order (2 or 4).
    """
    _compute_cloud_dense_jit
    Assemble a full dense stencil matrix K for a 2D point cloud, compiled with Numba JIT.

    Input:
        p               m x 3       ndarray             Point cloud [x, y, flag].
        vec             m x nvec    ndarray[int]        Neighbor indices per node (padded with -1).
        L               5,6,14,15   ndarray             Operator coefficients [D, E, A, B, C(, F)] or 14/15-term.
        bc_types        m           ndarray[int32]      Node classification (0=inner, 1=Dirichlet, 2=Neumann).
        normals         m x 2       ndarray             Unit outward normal vectors.
        has_neumann                 bool                True if any Neumann boundary nodes exist.
        kernel_code                 int                 Radial weight kernel identifier.
        spatial_order               int                 Spatial Taylor reconstruction order (2 or 4).

    Output:
        K               m x m       ndarray             Dense matrix with stencil weights.
    """
    m       = p.shape[0]                                                                                                                # Total number of nodes in the cloud.
    nvec    = vec.shape[1]                                                                                                              # Maximum neighbors per node.
    K       = np.zeros((m, m), dtype=np.float64)                                                                                        # Dense stencil matrix allocation.
    p_flags = p[:, 2]                                                                                                                   # Boundary flags view.

    for i in nb.prange(m):                                                                                                              # type: ignore
        is_neumann = has_neumann and (bc_types[i] == 2)                                                                                 # Check if current node is Neumann.
        if p[i, 2] == 0 or is_neumann:                                                                                                  # Interior or Neumann boundary node.
            nvec_i = 0                                                                                                                  # Count valid neighbors.
            for j in range(nvec):                                                                                                       # Scan neighbor slots.
                if vec[i, j] != -1:                                                                                                     # Valid neighbor slot.
                    nvec_i += 1                                                                                                         # Increment count.

            if nvec_i == 0:                                                                                                             # Degenerate isolated node.
                K[i, i] = 1.0                                                                                                           # Fallback to identity row.
            else:                                                                                                                       # Assemble local star stencil.
                dx            = np.empty(nvec_i, dtype=np.float64)                                                                      # Neighbor x-offsets.
                dy            = np.empty(nvec_i, dtype=np.float64)                                                                      # Neighbor y-offsets.
                neigh_indices = np.empty(nvec_i, dtype=np.int64)                                                                        # Global neighbor indices.
                idx           = 0                                                                                                       # Local compact index.
                for j in range(nvec):                                                                                                   # Populate local arrays.
                    if vec[i, j] != -1:                                                                                                 # Valid neighbor slot.
                        v1                 = vec[i, j]                                                                                  # Fetch neighbor index.
                        dx[idx]            = p[v1, 0] - p[i, 0]                                                                         # Relative x-offset.
                        dy[idx]            = p[v1, 1] - p[i, 1]                                                                         # Relative y-offset.
                        neigh_indices[idx] = v1                                                                                         # Store neighbor index.
                        idx               += 1                                                                                          # Advance compact index.

                if is_neumann:                                                                                                          # Neumann directional derivative row.
                    diag_n, w_n = _solve_neumann_stencil_jit(                                                                           # Solve Neumann stencil via shared JIT helper.
                        dx, dy, neigh_indices, p_flags, bc_types, has_neumann, normals[i, 0], normals[i, 1]                             # Pass local star and outward normal.
                    )                                                                                                                   # Retrieve diagonal and weights.
                    K[i, i] = diag_n                                                                                                    # Assign central weight.
                    for j in range(nvec_i):                                                                                             # Scatter neighbor weights.
                        K[i, neigh_indices[j]] = w_n[j]                                                                                 # Set entry in row i.
                else:                                                                                                                   # Interior PDE stencil.
                    L_derivatives = L[:5]                                                                                               # 2nd-order derivative coefficients.
                    if L.shape[0] >= 15:                                                                                                # 15-element operator with reaction.
                        F_react = L[14]                                                                                                 # Extract reaction coefficient.
                    elif L.shape[0] == 6:                                                                                               # 6-element operator with reaction.
                        F_react = L[5]                                                                                                  # Extract reaction coefficient.
                    else:                                                                                                               # No reaction term provided.
                        F_react = 0.0                                                                                                   # Default zero reaction.

                    solved_o4 = False                                                                                                   # Track 4th-order completion.
                    YY        = np.zeros(nvec_i, dtype=np.float64)                                                                      # Neighbor weights buffer.
                    if spatial_order == 4:                                                                                              # Attempt stabilized 4th-order SVD stencil.
                        YY_o4, ok_o4 = _solve_high_order_stencil_jit(dx, dy, L, kernel_code, ORDER4_SUPPORT_SCALE)                      # Compute stabilized high-order weights.
                        if ok_o4:                                                                                                       # Accept high-order stencil.
                            YY        = YY_o4                                                                                           # Store weights.
                            solved_o4 = True                                                                                            # Mark high-order complete.

                    if not solved_o4:                                                                                                   # 2nd-order 5-term reconstruction.
                        if kernel_code == KERNEL_UNWEIGHTED:                                                                            # Unweighted Moore-Penrose pseudoinverse.
                            M = np.empty((5, nvec_i), dtype=np.float64)                                                                 # 5-monomial basis matrix.
                            for j in range(nvec_i):                                                                                     # Populate basis columns.
                                M[0, j] = dx[j]                                                                                         # dx term.
                                M[1, j] = dy[j]                                                                                         # dy term.
                                M[2, j] = dx[j] * dx[j]                                                                                 # dx^2 term.
                                M[3, j] = dx[j] * dy[j]                                                                                 # dx*dy term.
                                M[4, j] = dy[j] * dy[j]                                                                                 # dy^2 term.
                            YY = np.dot(np.linalg.pinv(M), L_derivatives)                                                               # Compute unweighted weights.
                        else:                                                                                                           # Weighted dimensionless least squares.
                            w_rad, R_supp = _compute_radial_weights_jit(dx, dy, kernel_code, DEFAULT_SUPPORT_SCALE)                     # Normalized radial weights and R.
                            sw            = np.sqrt(w_rad)                                                                              # Square-root weight factors.
                            inv_R         = 1.0 / R_supp                                                                                # Inverse support radius.
                            inv_R2        = inv_R * inv_R                                                                               # Inverse squared support radius.
                            Mhw           = np.empty((5, nvec_i), dtype=np.float64)                                                     # Weighted dimensionless matrix.
                            for j in range(nvec_i):                                                                                     # Populate scaled columns.
                                xh        = dx[j] * inv_R                                                                               # Dimensionless x-offset.
                                yh        = dy[j] * inv_R                                                                               # Dimensionless y-offset.
                                sj        = sw[j]                                                                                       # Square-root radial weight.
                                Mhw[0, j] = sj * xh                                                                                     # Weighted xh term.
                                Mhw[1, j] = sj * yh                                                                                     # Weighted yh term.
                                Mhw[2, j] = sj * xh * xh                                                                                # Weighted xh^2 term.
                                Mhw[3, j] = sj * xh * yh                                                                                # Weighted xh*yh term.
                                Mhw[4, j] = sj * yh * yh                                                                                # Weighted yh^2 term.
                            Lh    = np.empty(5, dtype=np.float64)                                                                       # Scaled operator vector.
                            Lh[0] = L_derivatives[0] * inv_R                                                                            # Scaled D term.
                            Lh[1] = L_derivatives[1] * inv_R                                                                            # Scaled E term.
                            Lh[2] = L_derivatives[2] * inv_R2                                                                           # Scaled A term.
                            Lh[3] = L_derivatives[3] * inv_R2                                                                           # Scaled B term.
                            Lh[4] = L_derivatives[4] * inv_R2                                                                           # Scaled C term.
                            YY    = sw * np.dot(np.linalg.pinv(Mhw), Lh)                                                                # Recover WLS neighbor weights.
                    K[i, i] = -np.sum(YY) + F_react                                                                                     # Central weight with reaction term.
                    for j in range(nvec_i):                                                                                             # Scatter neighbor weights.
                        K[i, neigh_indices[j]] = YY[j]                                                                                  # Assign neighbor weight.
        elif p[i, 2] == 1 or p[i, 2] == 2:                                                                                              # Dirichlet boundary identity row.
            K[i, i] = 1.0                                                                                                               # Enforce u_i = boundary value.

    return K                                                                                                                            # Return dense stencil matrix.

@nb.njit(cache=True, fastmath=True, parallel=True)                                                                                      # Compile parallel sparse stencil builder via JIT.
def _compute_cloud_stencil_jit(p: np.ndarray, vec: np.ndarray, L: np.ndarray, reg_factor: float,                                        # Geometry, neighbors, operator, regularization.
                               bc_types: np.ndarray, normals: np.ndarray, has_neumann: bool,                                            # Boundary classification and normals.
                               kernel_code: int = KERNEL_UNWEIGHTED,                                                                    # Radial weight kernel code.
                               spatial_order: int = 2,                                                                                  # Taylor spatial order (2 or 4).
                               diag_sign_guard: int = 0) -> Tuple[np.ndarray, np.ndarray]:                                              # Optional O4 diagonal sign guard.
    """
    _compute_cloud_stencil_jit
    Compute a stencil representation (diag, w) for a 2D point cloud, compiled with Numba JIT.

    Input:
        p               m x 3       ndarray             Point cloud [x, y, flag].
        vec             m x nvec    ndarray[int]        Neighbor indices per node (padded with -1).
        L               5,6,14,15   ndarray             Operator coefficients [D, E, A, B, C(, F)] or 14/15-term.
        reg_factor                  float               Regularization factor.
        bc_types        m           ndarray[int32]      Node classification (0=inner, 1=Dirichlet, 2=Neumann).
        normals         m x 2       ndarray             Unit outward normal vectors.
        has_neumann                 bool                True if any Neumann boundary nodes exist.
        kernel_code                 int                 Radial weight kernel identifier.
        spatial_order               int                 Spatial Taylor reconstruction order (2 or 4).
        diag_sign_guard             int                 Optional O4 diagonal sign guard (0=auto, -1/<0, +1/>0).

    Output:
        diag            m           ndarray             Central weights.
        w               m x nvec    ndarray             Neighbor weights ordered to match vec indices.
    """
    # 1. Variable initialization
    m             = p.shape[0]                                                                                                          # Number of nodes.
    nvec          = vec.shape[1]                                                                                                        # Neighbor slots per node.
    diag          = np.zeros(m, dtype=np.float64)                                                                                       # Central diagonal weights.
    w             = np.zeros((m, nvec), dtype=np.float64)                                                                               # Neighbor weights matching vec.
    p_flags       = p[:, 2]                                                                                                             # Boundary flags view.
    L_derivatives = L[:5]                                                                                                               # 2nd-order derivative coefficients.
    if L.shape[0] >= 15:                                                                                                                # 15-element operator with reaction.
        F_react = L[14]                                                                                                                 # Extract reaction coefficient.
    elif L.shape[0] == 6:                                                                                                               # 6-element operator with reaction.
        F_react = L[5]                                                                                                                  # Extract reaction coefficient.
    else:                                                                                                                               # No reaction term provided.
        F_react = 0.0                                                                                                                   # Default zero reaction.

    # 2. Parallel stencil computation across all nodes
    for i in nb.prange(m):                                                                                                              # type: ignore
        is_neumann = has_neumann and (bc_types[i] == 2)                                                                                 # Check if current node is Neumann.
        if p[i, 2] == 0 or is_neumann:                                                                                                  # Interior or Neumann boundary node.
            nvec_i = 0                                                                                                                  # Count valid neighbors.
            for j in range(nvec):                                                                                                       # Scan neighbor slots.
                if vec[i, j] != -1:                                                                                                     # Valid neighbor slot.
                    nvec_i += 1                                                                                                         # Increment count.

            if nvec_i == 0:                                                                                                             # Degenerate isolated node.
                diag[i] = 1.0                                                                                                           # Fallback to identity row.
            else:                                                                                                                       # Compute local stencil weights.
                dx            = np.empty(nvec_i, dtype=np.float64)                                                                      # Neighbor x-offsets.
                dy            = np.empty(nvec_i, dtype=np.float64)                                                                      # Neighbor y-offsets.
                neigh_indices = np.empty(nvec_i, dtype=np.int64)                                                                        # Global neighbor indices.
                idx           = 0                                                                                                       # Local compact index.
                for j in range(nvec):                                                                                                   # Populate local neighbor arrays.
                    if vec[i, j] != -1:                                                                                                 # Valid neighbor slot.
                        v1                 = vec[i, j]                                                                                  # Fetch neighbor index.
                        dx[idx]            = p[v1, 0] - p[i, 0]                                                                         # Compute dx offset.
                        dy[idx]            = p[v1, 1] - p[i, 1]                                                                         # Compute dy offset.
                        neigh_indices[idx] = v1                                                                                         # Store neighbor index.
                        idx               += 1                                                                                          # Advance compact index.

                if is_neumann:                                                                                                          # Neumann directional derivative stencil.
                    diag_n, w_n = _solve_neumann_stencil_jit(                                                                           # Solve Neumann stencil via shared JIT helper.
                        dx, dy, neigh_indices, p_flags, bc_types, has_neumann, normals[i, 0], normals[i, 1]                             # Pass local star and outward normal.
                    )                                                                                                                   # Retrieve central and neighbor weights.
                    diag[i] = diag_n                                                                                                    # Assign central diagonal weight.
                    idx     = 0                                                                                                         # Compact index tracker.
                    for j in range(nvec):                                                                                               # Scatter weights into vec slots.
                        if vec[i, j] != -1:                                                                                             # Valid neighbor slot.
                            w[i, j] = w_n[idx]                                                                                          # Store neighbor weight.
                            idx    += 1                                                                                                 # Advance compact index.
                else:                                                                                                                   # Interior PDE stencil.
                    YY       = np.zeros(nvec_i, dtype=np.float64)                                                                       # Neighbor weights buffer.
                    valid_YY = False                                                                                                    # Validity flag.

                    # 3. High-order attempt (O(h^4) -> O(h^3) cascade)
                    if spatial_order == 4:                                                                                              # Attempt stabilized 4th-order SVD stencil.
                        YY_o4, ok_o4 = _solve_high_order_stencil_jit(                                                                   # Compute stabilized high-order weights.
                            dx, dy, L, kernel_code, ORDER4_SUPPORT_SCALE, ORDER4_LEBESGUE_MAX, diag_sign_guard                          # Pass explicit stability and sign guard args.
                        )                                                                                                               # Retrieve candidate weights.
                        if ok_o4:                                                                                                       # Accept well-conditioned high-order stencil.
                            YY       = YY_o4                                                                                            # Assign high-order weights.
                            valid_YY = True                                                                                             # Mark complete.

                    # 4. Standard 2nd-order reconstruction (unweighted or radial-weighted)
                    if not valid_YY and kernel_code == KERNEL_UNWEIGHTED:                                                               # Unweighted legacy mGFD path.
                        M = np.empty((5, nvec_i), dtype=np.float64)                                                                     # 5-monomial reconstruction matrix.
                        for j in range(nvec_i):                                                                                         # Populate basis columns.
                            M[0, j] = dx[j]                                                                                             # dx term.
                            M[1, j] = dy[j]                                                                                             # dy term.
                            M[2, j] = dx[j] * dx[j]                                                                                     # dx^2 term.
                            M[3, j] = dx[j] * dy[j]                                                                                     # dx*dy term.
                            M[4, j] = dy[j] * dy[j]                                                                                     # dy^2 term.

                        M_Mt         = np.dot(M, M.T)                                                                                   # Normal matrix.
                        G_trace      = np.trace(M_Mt)                                                                                   # Trace of normal matrix.
                        lam          = (1e-12 + reg_factor * G_trace) if G_trace > 0.0 else 1e-12                                       # Adaptive regularization parameter.
                        A_aug        = np.zeros((5 + nvec_i, nvec_i), dtype=np.float64)                                                 # Augmented matrix for NNLS.
                        A_aug[:5, :] = M                                                                                                # Inject reconstruction matrix.
                        sqrt_lam     = np.sqrt(lam)                                                                                     # Square root of lambda.
                        for j in range(nvec_i):                                                                                         # Inject regularization diagonal.
                            A_aug[5 + j, j] = sqrt_lam                                                                                  # Diagonal regularization entry.
                        b_aug     = np.zeros(5 + nvec_i, dtype=np.float64)                                                              # Augmented RHS vector.
                        b_aug[:5] = L_derivatives                                                                                       # Inject operator coefficients.
                        YY_nnls   = _nnls_numba(A_aug, b_aug)                                                                           # Try non-negative least squares solve.

                        if np.sum(YY_nnls) >= 1e-10:                                                                                    # Accept non-trivial M-matrix solution.
                            YY       = YY_nnls                                                                                          # Store NNLS weights.
                            valid_YY = True                                                                                             # Flag valid.

                        if not valid_YY:                                                                                                # Fallback to regularized least squares.
                            c        = np.linalg.solve(M_Mt + lam * np.eye(5), L_derivatives)                                           # Solve regularized normal equations.
                            YY_ls    = np.dot(M.T, c)                                                                                   # Recover neighbor weights.
                            valid_YY = True                                                                                             # Assume valid until checked.
                            for j in range(nvec_i):                                                                                     # Check finiteness.
                                if not np.isfinite(YY_ls[j]):                                                                           # Invalid entry found.
                                    valid_YY = False                                                                                    # Reject solution.
                                    break                                                                                               # Stop checking.
                            if valid_YY:                                                                                                # Accept finite WLS solution.
                                YY = YY_ls                                                                                              # Assign weights.

                        if not valid_YY:                                                                                                # Absolute fallback to pseudoinverse.
                            YY_pinv  = np.dot(np.linalg.pinv(M), L_derivatives)                                                         # Direct Moore-Penrose weights.
                            valid_YY = True                                                                                             # Assume valid until checked.
                            for j in range(nvec_i):                                                                                     # Check finiteness.
                                if not np.isfinite(YY_pinv[j]):                                                                         # Invalid entry found.
                                    valid_YY = False                                                                                    # Reject solution.
                                    break                                                                                               # Stop checking.
                            if valid_YY:                                                                                                # Accept finite pseudoinverse solution.
                                YY = YY_pinv                                                                                            # Assign weights.
                    elif not valid_YY:                                                                                                  # Weighted scale-invariant radial kernel path.
                        w_rad, R_supp = _compute_radial_weights_jit(dx, dy, kernel_code, DEFAULT_SUPPORT_SCALE)                         # Normalized radial weights and R.
                        sw            = np.sqrt(w_rad)                                                                                  # Square-root weight factors.
                        inv_R         = 1.0 / R_supp                                                                                    # Inverse support radius.
                        inv_R2        = inv_R * inv_R                                                                                   # Inverse squared support radius.
                        Mhw           = np.empty((5, nvec_i), dtype=np.float64)                                                         # Weighted dimensionless basis matrix.
                        for j in range(nvec_i):                                                                                         # Populate scaled columns.
                            xh        = dx[j] * inv_R                                                                                   # Dimensionless x-offset.
                            yh        = dy[j] * inv_R                                                                                   # Dimensionless y-offset.
                            sj        = sw[j]                                                                                           # Square-root radial weight.
                            Mhw[0, j] = sj * xh                                                                                         # Weighted xh term.
                            Mhw[1, j] = sj * yh                                                                                         # Weighted yh term.
                            Mhw[2, j] = sj * xh * xh                                                                                    # Weighted xh^2 term.
                            Mhw[3, j] = sj * xh * yh                                                                                    # Weighted xh*yh term.
                            Mhw[4, j] = sj * yh * yh                                                                                    # Weighted yh^2 term.

                        Lh      = np.empty(5, dtype=np.float64)                                                                         # Scaled operator RHS vector.
                        Lh[0]   = L_derivatives[0] * inv_R                                                                              # Scaled D term.
                        Lh[1]   = L_derivatives[1] * inv_R                                                                              # Scaled E term.
                        Lh[2]   = L_derivatives[2] * inv_R2                                                                             # Scaled A term.
                        Lh[3]   = L_derivatives[3] * inv_R2                                                                             # Scaled B term.
                        Lh[4]   = L_derivatives[4] * inv_R2                                                                             # Scaled C term.
                        lh_norm = np.sqrt(Lh[0]*Lh[0] + Lh[1]*Lh[1] + Lh[2]*Lh[2] + Lh[3]*Lh[3] + Lh[4]*Lh[4])                          # Euclidean norm of scaled operator.

                        if lh_norm == 0.0:                                                                                              # Pure zero spatial derivative operator.
                            valid_YY = True                                                                                             # Zero neighbor weights are exact.
                        else:                                                                                                           # Non-zero differential operator.
                            M_Mt    = np.dot(Mhw, Mhw.T)                                                                                # Weighted dimensionless normal matrix.
                            G_trace = np.trace(M_Mt)                                                                                    # Trace of weighted normal matrix.
                            lam     = (1e-12 + reg_factor * G_trace) if G_trace > 0.0 else 1e-12                                        # Scale-invariant regularization parameter.

                            is_pos_elliptic = (                                                                                         # Positive diffusive/elliptic operator check.
                                (L_derivatives[2] >= 0.0)                                                                               # Non-negative u_xx coefficient.
                                and (L_derivatives[4] >= 0.0)                                                                           # Non-negative u_yy coefficient.
                                and (L_derivatives[3] == 0.0)                                                                           # Zero cross-derivative u_xy coefficient.
                                and ((L_derivatives[2] + L_derivatives[4]) > 0.0)                                                       # Strictly positive diffusion trace.
                            )                                                                                                           # End positive elliptic check.

                            if is_pos_elliptic:                                                                                         # Enforce discrete maximum principle via NNLS.
                                Lh_unit      = Lh / lh_norm                                                                             # Unit-norm scaled RHS for NNLS stability.
                                A_aug        = np.zeros((5 + nvec_i, nvec_i), dtype=np.float64)                                         # Augmented matrix for weighted NNLS.
                                A_aug[:5, :] = Mhw                                                                                      # Inject weighted reconstruction matrix.
                                sqrt_lam     = np.sqrt(lam)                                                                             # Square root of lambda.
                                for j in range(nvec_i):                                                                                 # Inject regularization diagonal.
                                    A_aug[5 + j, j] = sqrt_lam                                                                          # Diagonal regularization entry.
                                b_aug     = np.zeros(5 + nvec_i, dtype=np.float64)                                                      # Augmented RHS vector.
                                b_aug[:5] = Lh_unit                                                                                     # Inject unit-norm scaled operator.
                                YY_nnls   = _nnls_numba(A_aug, b_aug)                                                                   # Attempt non-negative weighted solve.

                                if np.sum(YY_nnls) >= 1e-10:                                                                            # Accept non-trivial M-matrix stencil.
                                    for j in range(nvec_i):                                                                             # Recover unscaled stencil weights.
                                        YY[j] = sw[j] * YY_nnls[j] * lh_norm                                                            # Gamma_j = sqrt(w_j) * y_tilde_j * ||Lh||.
                                    valid_YY = True                                                                                     # Flag valid.

                            if not valid_YY:                                                                                            # Fallback to weighted regularized least squares.
                                c        = np.linalg.solve(M_Mt + lam * np.eye(5), Lh)                                                  # Solve regularized weighted normal equations.
                                YY_ls    = sw * np.dot(Mhw.T, c)                                                                        # Recover WLS neighbor weights.
                                valid_YY = True                                                                                         # Assume valid until checked.
                                for j in range(nvec_i):                                                                                 # Check finiteness.
                                    if not np.isfinite(YY_ls[j]):                                                                       # Invalid entry found.
                                        valid_YY = False                                                                                # Reject solution.
                                        break                                                                                           # Stop checking.
                                if valid_YY:                                                                                            # Accept finite WLS solution.
                                    YY = YY_ls                                                                                          # Assign weights.

                            if not valid_YY:                                                                                            # Absolute fallback to weighted pseudoinverse.
                                YY_pinv  = sw * np.dot(np.linalg.pinv(Mhw), Lh)                                                         # Direct weighted pseudoinverse weights.
                                valid_YY = True                                                                                         # Assume valid until checked.
                                for j in range(nvec_i):                                                                                 # Check finiteness.
                                    if not np.isfinite(YY_pinv[j]):                                                                     # Invalid entry found.
                                        valid_YY = False                                                                                # Reject solution.
                                        break                                                                                           # Stop checking.
                                if valid_YY:                                                                                            # Accept finite pseudoinverse solution.
                                    YY = YY_pinv                                                                                        # Assign weights.

                    # 5. Store interior stencil row
                    if not valid_YY:                                                                                                    # Fallback if all solvers failed.
                        diag[i] = 1.0                                                                                                   # Identity diagonal.
                    else:                                                                                                               # Store computed central and neighbor weights.
                        diag[i] = -np.sum(YY) + F_react                                                                                 # Central weight with reaction term.
                        idx     = 0                                                                                                     # Local compact index.
                        for j in range(nvec):                                                                                           # Scatter into vec slot positions.
                            if vec[i, j] != -1:                                                                                         # Valid neighbor slot.
                                w[i, j] = YY[idx]                                                                                       # Store weight aligned to vec order.
                                idx    += 1                                                                                             # Advance compact index.
        elif p[i, 2] == 1 or p[i, 2] == 2:                                                                                              # Boundary node: identity row.
            diag[i] = 1.0                                                                                                               # Enforce u_i = boundary value.

    return diag, w                                                                                                                      # Return stencil representation.

@nb.njit(cache=True, fastmath=True, parallel=True)                                                                                      # Compile matrix-free matvec kernel via JIT.
def _compute_K_matvec_numba(x: np.ndarray, diag: np.ndarray, w: np.ndarray, vec: np.ndarray) -> np.ndarray:                             # Matrix-vector multiplication helper.
    """
    _compute_K_matvec_numba
    Parallel Numba kernel to apply stencil (diag, w, vec) directly to vector x.

    Input:
        x               m               ndarray         Input nodal vector.
        diag            m               ndarray         Central diagonal weights.
        w               m x nvec        ndarray         Neighbor weights ordered to match vec.
        vec             m x nvec        ndarray[int]    Neighbor index array (padded with -1).

    Output:
        y               m               ndarray         Result vector y = K @ x.
    """
    m    = x.shape[0]                                                                                                                   # Total nodes.
    nvec = vec.shape[1]                                                                                                                 # Neighbor slot width.
    y    = np.empty(m, dtype=np.float64)                                                                                                # Output vector buffer.
    for i in nb.prange(m):                                                                                                              # type: ignore
        acc = diag[i] * x[i]                                                                                                            # Central node contribution.
        for j in range(nvec):                                                                                                           # Loop over neighbor slots.
            v_idx = vec[i, j]                                                                                                           # Neighbor global index.
            if v_idx != -1:                                                                                                             # Skip padding slots.
                acc += w[i, j] * x[v_idx]                                                                                               # Accumulate neighbor product.
        y[i] = acc                                                                                                                      # Store result for node i.
    return y                                                                                                                            # Return K @ x vector.
