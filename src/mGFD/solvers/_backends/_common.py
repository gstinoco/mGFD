"""
Shared Backend Utilities - mGFD Solvers

Overview:
    Centralizes the boundary classification, space-time condition evaluators, explicit Neumann
    update, and pure-Neumann gauge pinning shared across all six CPU and CUDA solver backends
    (`stationary`, `time_derivative1`, `time_derivative2`) so every backend shares one
    implementation and identical input validation across hardware targets.

Public API:
    classify_nodes                  Classify interior, Dirichlet, and Neumann node masks.
    apply_pure_neumann_gauge        Pin reference node u(p_0) = 0 for pure Neumann systems.
    evaluate_stationary_dirichlet   Evaluate stationary Dirichlet values on boundary nodes.
    evaluate_initial_condition      Evaluate initial state u(x, y, t_0) across all nodes.
    evaluate_dirichlet_history      Evaluate Dirichlet boundary history over t > t_0.
    evaluate_neumann_history        Evaluate normal flux history g_N(x, y, t, n) over all steps.
    evaluate_initial_velocity       Evaluate initial velocity u_t(x, y, t_0) for 2nd-order PDEs.
    evaluate_source_history         Evaluate forcing source F(x, y, t) across space and time.
    enforce_explicit_neumann        Update Neumann boundary values explicitly from K_spatial rows.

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
import logging                                                                                                                          # Structured logging support.
import numpy as np                                                                                                                      # Core numerical arrays.

from scipy.sparse import csr_matrix                                                                                                     # Sparse CSR matrix type.
from typing import Any, Optional, Tuple                                                                                                 # Type hinting interfaces.
from mGFD.exceptions import DimensionMismatchError                                                                                      # Standardized shape mismatch exception.

def classify_nodes(p: np.ndarray,                                                                                                       # Point cloud [x, y, flag].
                   bc_types: Optional[np.ndarray]) -> Tuple[np.ndarray, np.ndarray, bool, np.ndarray, np.ndarray, np.ndarray]:          # Return boundary/interior masks and flag.
    """
    classify_nodes
    Classify point-cloud nodes into interior, Dirichlet, and Neumann boolean masks.

    Input:
        p               m x 3           ndarray             Point cloud [x, y, flag].
        bc_types        m               Optional[ndarray]   Boundary classification (0=in, 1=Diri, 2=Neu).

    Output:
        boun_n          m               ndarray[bool]       Legacy boundary mask (flag in {1, 2}).
        inne_n          m               ndarray[bool]       Legacy interior mask (flag == 0).
        has_neumann                     bool                True if any node has bc_types == 2.
        is_diri         m               ndarray[bool]       Dirichlet boundary mask.
        is_neu          m               ndarray[bool]       Neumann boundary mask.
        is_inner        m               ndarray[bool]       Interior node mask.
    """
    m           = int(p.shape[0])                                                                                                       # Total node count.
    boun_n      = (p[:, 2] == 1) | (p[:, 2] == 2)                                                                                       # Boundary node mask.
    inne_n      = (p[:, 2] == 0)                                                                                                        # Interior node mask.
    has_neumann = bool(bc_types is not None and np.any(bc_types == 2))                                                                  # Detect Neumann boundary nodes.
    if has_neumann and bc_types is not None:                                                                                            # Composite Dirichlet/Neumann masks.
        bc_arr   = np.asarray(bc_types, dtype=np.int32)                                                                                 # Ensure integer array.
        is_diri  = (bc_arr == 1)                                                                                                        # Dirichlet boundary nodes.
        is_neu   = (bc_arr == 2)                                                                                                        # Neumann boundary nodes.
        is_inner = (bc_arr == 0)                                                                                                        # Interior nodes.
    else:                                                                                                                               # Pure Dirichlet fallback.
        is_diri  = np.asarray(boun_n, dtype=bool)                                                                                       # All boundary nodes are Dirichlet.
        is_neu   = np.zeros(m, dtype=bool)                                                                                              # No Neumann nodes.
        is_inner = np.asarray(inne_n, dtype=bool)                                                                                       # All flag==0 nodes are interior.
    return boun_n, inne_n, has_neumann, is_diri, is_neu, is_inner                                                                       # Return masks and Neumann flag.

def apply_pure_neumann_gauge(K: csr_matrix, R: np.ndarray,                                                                              # Sparse matrix and RHS vector.
                             has_neumann: bool, is_diri: np.ndarray,                                                                    # Neumann/Dirichlet presence flags.
                             verbose: bool = False,                                                                                     # Optional verbosity flag.
                             log: Optional[logging.Logger] = None) -> Tuple[csr_matrix, np.ndarray]:                                    # Return gauge-fixed (K, R).
    """
    apply_pure_neumann_gauge
    Pin gauge u(p_0) = 0 on row 0 when a stationary problem has pure Neumann boundaries (no Dirichlet
    nodes) to eliminate the 1D constant nullspace.

    Input:
        K               m x m           csr_matrix          Assembled sparse operator matrix.
        R               m               ndarray             Right-hand side vector (updated in-place).
        has_neumann                     bool                True if Neumann nodes exist.
        is_diri         m               ndarray[bool]       Dirichlet node mask.
        verbose                         bool                Log gauge pinning when True.
        log                             Optional[Logger]    Target logger for verbose message.

    Output:
        K_out           m x m           csr_matrix          Non-singular gauge-fixed sparse matrix.
        R_out           m               ndarray             Gauge-fixed RHS vector.
    """
    if has_neumann and not np.any(is_diri):                                                                                             # Pure Neumann nullspace detected.
        if verbose and log is not None:                                                                                                 # Emit structured log if requested.
            log.info("\tPure Neumann problem detected: pinning gauge u(p_0) = 0.0 to fix nullspace.")                                   # Progress info.
        K_lil        = K.tolil()                                                                                                        # Convert to LIL for row rewrite.
        K_lil[0, :]  = 0.0                                                                                                              # Clear row 0 entries.
        K_lil[0, 0]  = 1.0                                                                                                              # Pin u(p_0) = 0.
        R[0]         = 0.0                                                                                                              # Set pinned RHS value.
        return K_lil.tocsr(), R                                                                                                         # Return gauge-fixed CSR and RHS.
    return K, R                                                                                                                         # Unchanged when Dirichlet nodes exist.

def evaluate_stationary_dirichlet(p: np.ndarray, is_diri: np.ndarray, phi: Any, u_ap: np.ndarray) -> None:                              # Fill stationary Dirichlet entries.
    """
    evaluate_stationary_dirichlet
    Evaluate stationary Dirichlet boundary condition phi onto u_ap[is_diri] in-place.

    Input:
        p               m x 3           ndarray             Point cloud [x, y, flag].
        is_diri         m               ndarray[bool]       Dirichlet node mask.
        phi                             Any                 Callable phi(x, y), nodal array, or scalar.
        u_ap            m               ndarray             Output solution buffer (modified in-place).

    Output:
        None
    """
    if not np.any(is_diri):                                                                                                             # No Dirichlet nodes to assign.
        return                                                                                                                          # Exit early.
    if callable(phi):                                                                                                                   # Callable phi(x, y).
        u_ap[is_diri] = np.asarray(phi(p[is_diri, 0], p[is_diri, 1]))                                                                   # Evaluate function on boundary.
    elif isinstance(phi, np.ndarray):                                                                                                   # Pre-evaluated nodal array.
        u_ap[is_diri] = phi[is_diri]                                                                                                    # Copy Dirichlet values.
    elif isinstance(phi, (int, float, np.number)):                                                                                      # Scalar constant.
        u_ap[is_diri] = float(phi)                                                                                                      # Broadcast constant.

def evaluate_initial_condition(p: np.ndarray, t0: float, coef: Any, ic_use: Any) -> np.ndarray:                                         # Evaluate initial state u(x, y, t0).
    """
    evaluate_initial_condition
    Evaluate initial state u(x, y, t_0) across all m nodes from a callable, array, or scalar.

    Input:
        p               m x 3           ndarray             Point cloud [x, y, flag].
        t0                              float               Initial physical time T[0].
        coef                            Any                 Physical coefficients tuple/list.
        ic_use                          Any                 Initial condition callable, array, or scalar.

    Output:
        u0              m               ndarray             Initial nodal field vector.
    """
    m              = int(p.shape[0])                                                                                                    # Total nodes.
    u0: np.ndarray = np.zeros(m, dtype=np.float64)                                                                                      # Output buffer.
    if callable(ic_use):                                                                                                                # Callable initial condition.
        try:                                                                                                                            # Try 4-arg (x, y, t, coef).
            u0 = np.asarray(ic_use(p[:, 0], p[:, 1], t0, coef), dtype=np.float64)                                                       # Evaluate 4-arg IC.
        except TypeError:                                                                                                               # Fallback to 2-arg (x, y).
            u0 = np.asarray(ic_use(p[:, 0], p[:, 1]), dtype=np.float64)                                                                 # Evaluate 2-arg IC.
    elif isinstance(ic_use, np.ndarray):                                                                                                # Pre-evaluated array.
        if ic_use.ndim == 2 and ic_use.shape[0] == m:                                                                                   # 2D space-time array -> column 0.
            u0 = np.asarray(ic_use[:, 0], dtype=np.float64)                                                                             # Extract t=0 slice.
        elif ic_use.ndim == 1 and ic_use.shape[0] == m:                                                                                 # 1D spatial vector.
            u0 = np.asarray(ic_use, dtype=np.float64)                                                                                   # Copy vector.
    elif isinstance(ic_use, (int, float, np.number)):                                                                                   # Scalar constant.
        u0[:] = float(ic_use)                                                                                                           # Broadcast scalar.
    return u0                                                                                                                           # Return initial state vector.

def evaluate_dirichlet_history(p: np.ndarray, T: np.ndarray, coef: Any,                                                                 # Space-time grid and coefficients.
                               is_diri: np.ndarray, bc_use: Any, u_ap: np.ndarray) -> None:                                             # Populate u_ap[is_diri, 1:] in-place.
    """
    evaluate_dirichlet_history
    Evaluate Dirichlet boundary values across Dirichlet nodes for all time steps t > t_0.

    Input:
        p               m x 3           ndarray             Point cloud [x, y, flag].
        T               t               ndarray             Discrete physical time vector.
        coef                            Any                 Physical coefficients tuple/list.
        is_diri         m               ndarray[bool]       Dirichlet boundary mask.
        bc_use                          Any                 Dirichlet callable, array, or scalar.
        u_ap            m x t           ndarray             Solution array (u_ap[is_diri, 1:] updated in-place).

    Output:
        None
    """
    m      = int(p.shape[0])                                                                                                            # Total nodes.
    t      = int(T.shape[0])                                                                                                            # Number of time steps.
    n_diri = int(np.sum(is_diri))                                                                                                       # Count of Dirichlet nodes.
    if n_diri == 0 or bc_use is None or t <= 1:                                                                                         # Nothing to evaluate.
        return                                                                                                                          # Exit early.

    if callable(bc_use):                                                                                                                # Callable Dirichlet boundary condition.
        try:                                                                                                                            # Attempt vectorized 2D evaluation.
            res = np.asarray(bc_use(p[is_diri, 0, None], p[is_diri, 1, None], T[None, 1:], coef))                                       # Evaluate over (n_diri, t - 1).
            if res.shape == (n_diri, t - 1):                                                                                            # Exact 2D shape match.
                u_ap[is_diri, 1:] = res                                                                                                 # Assign 2D history.
            elif res.shape == (n_diri, 1):                                                                                              # Static spatial column.
                u_ap[is_diri, 1:] = np.broadcast_to(res, (n_diri, t - 1))                                                               # Broadcast across time.
            else:                                                                                                                       # Unexpected shape -> fallback.
                raise ValueError("Shape mismatch")                                                                                      # Trigger fallback branch.
        except Exception:                                                                                                               # Fallback evaluation tiers.
            try:                                                                                                                        # Attempt static 1D (x, y, T[0], coef).
                bc_nodes = np.asarray(bc_use(p[is_diri, 0], p[is_diri, 1], T[0], coef))                                                 # Single-step test evaluation.
                if bc_nodes.ndim == 1 and bc_nodes.shape[0] == n_diri:                                                                  # Static 1D match.
                    u_ap[is_diri, 1:] = bc_nodes[:, None]                                                                               # Broadcast across time.
                else:                                                                                                                   # Time-dependent per-step loop.
                    for k in range(1, t):                                                                                               # Loop over time steps.
                        u_ap[is_diri, k] = np.asarray(bc_use(p[is_diri, 0], p[is_diri, 1], T[k], coef))                                 # Evaluate step k.
            except TypeError:                                                                                                           # 2-arg lambda (x, y).
                bc_nodes          = np.asarray(bc_use(p[is_diri, 0], p[is_diri, 1]))                                                    # Evaluate static spatial BC.
                u_ap[is_diri, 1:] = bc_nodes[:, None]                                                                                   # Broadcast across time.
            except Exception:                                                                                                           # General per-step fallback loop.
                for k in range(1, t):                                                                                                   # Loop over time steps.
                    u_ap[is_diri, k] = np.asarray(bc_use(p[is_diri, 0], p[is_diri, 1], T[k], coef))                                     # Evaluate step k.
    elif isinstance(bc_use, np.ndarray):                                                                                                # Pre-evaluated array BC.
        if bc_use.ndim == 2 and bc_use.shape == (m, t):                                                                                 # Full space-time array.
            u_ap[is_diri, 1:] = bc_use[is_diri, 1:]                                                                                     # Copy slice.
        elif bc_use.ndim == 1 and bc_use.shape[0] == m:                                                                                 # Static 1D nodal array.
            u_ap[is_diri, 1:] = bc_use[is_diri, None]                                                                                   # Broadcast across time.
        else:                                                                                                                           # Invalid array dimensions.
            raise DimensionMismatchError(f"Data array 'bc' must have shape ({m}, {t}) or ({m},).")                                      # Raise clear shape error.
    elif isinstance(bc_use, (int, float, np.number)):                                                                                   # Scalar constant BC.
        u_ap[is_diri, 1:] = float(bc_use)                                                                                               # Broadcast scalar.

def evaluate_neumann_history(p: np.ndarray, T: np.ndarray, coef: Any,                                                                   # Space-time grid and coefficients.
                             is_neu: np.ndarray, has_neumann: bool,                                                                     # Neumann mask and presence flag.
                             neumann_val: Any, normals: Optional[np.ndarray]) -> np.ndarray:                                            # Flux spec and outward normals.
    """
    evaluate_neumann_history
    Evaluate Neumann boundary flux matrix g_N_mat (m x t) across all time steps.

    Input:
        p               m x 3           ndarray             Point cloud [x, y, flag].
        T               t               ndarray             Discrete physical time vector.
        coef                            Any                 Physical coefficients tuple/list.
        is_neu          m               ndarray[bool]       Neumann boundary mask.
        has_neumann                     bool                True if Neumann nodes exist.
        neumann_val                     Any                 Callable, array, scalar, or None.
        normals         m x 2           Optional[ndarray]   Unit outward boundary normals.

    Output:
        g_N_mat         m x t           ndarray             Evaluated Neumann boundary flux matrix.
    """
    m       = int(p.shape[0])                                                                                                           # Total nodes.
    t       = int(T.shape[0])                                                                                                           # Total time steps.
    g_N_mat = np.zeros((m, t), dtype=np.float64)                                                                                        # Allocate flux matrix.
    if not has_neumann or neumann_val is None:                                                                                          # No Neumann flux to evaluate.
        return g_N_mat                                                                                                                  # Return zero matrix.

    if isinstance(neumann_val, np.ndarray):                                                                                             # Pre-evaluated flux array.
        if neumann_val.ndim == 2 and neumann_val.shape == (m, t):                                                                       # Full 2D space-time array.
            return np.asarray(neumann_val, dtype=np.float64)                                                                            # Return array directly.
        if neumann_val.ndim == 1 and neumann_val.shape[0] == m:                                                                         # Static 1D spatial flux.
            g_N_mat[is_neu, :] = neumann_val[is_neu, None]                                                                              # Broadcast across time.
        return g_N_mat                                                                                                                  # Return flux matrix.

    if isinstance(neumann_val, (int, float, np.number)):                                                                                # Scalar constant flux.
        g_N_mat[is_neu, :] = float(neumann_val)                                                                                         # Broadcast constant.
        return g_N_mat                                                                                                                  # Return flux matrix.

    if callable(neumann_val):                                                                                                           # Callable flux function.
        nx_neu = normals[is_neu, 0] if normals is not None else None                                                                    # Outward normal x components.
        ny_neu = normals[is_neu, 1] if normals is not None else None                                                                    # Outward normal y components.
        x_neu  = p[is_neu, 0]                                                                                                           # Neumann node x coordinates.
        y_neu  = p[is_neu, 1]                                                                                                           # Neumann node y coordinates.
        for k_step in range(t):                                                                                                         # Evaluate each time step.
            tk = T[k_step]                                                                                                              # Current physical time.
            if nx_neu is not None and ny_neu is not None:                                                                               # Normal-aware signatures.
                try:                                                                                                                    # Signature (x, y, t, coef, nx, ny).
                    g_N_mat[is_neu, k_step] = neumann_val(x_neu, y_neu, tk, coef, nx_neu, ny_neu)                                       # Evaluate with coef and normals.
                except TypeError:                                                                                                       # Fallback 1: (x, y, t, nx, ny).
                    try:                                                                                                                # Try 5-arg signature.
                        g_N_mat[is_neu, k_step] = neumann_val(x_neu, y_neu, tk, nx_neu, ny_neu)                                         # Evaluate with time and normals.
                    except TypeError:                                                                                                   # Fallback 2: (x, y, nx, ny).
                        try:                                                                                                            # Try 4-arg static signature.
                            g_N_mat[is_neu, k_step] = neumann_val(x_neu, y_neu, nx_neu, ny_neu)                                         # Evaluate static normal flux.
                        except TypeError:                                                                                               # Fallback 3: (x, y, t).
                            g_N_mat[is_neu, k_step] = neumann_val(x_neu, y_neu, tk)                                                     # Evaluate time-only flux.
            else:                                                                                                                       # Without outward normals.
                g_N_mat[is_neu, k_step] = neumann_val(x_neu, y_neu, tk)                                                                 # Evaluate (x, y, t).
    return g_N_mat                                                                                                                      # Return assembled flux matrix.

def evaluate_initial_velocity(p: np.ndarray, t0: float, coef: Any, g: Any) -> np.ndarray:                                               # Evaluate initial velocity g(x, y).
    """
    evaluate_initial_velocity
    Evaluate initial velocity vector u_t(x, y, t_0) for 2nd-order hyperbolic PDEs.

    Input:
        p               m x 3           ndarray             Point cloud [x, y, flag].
        t0                              float               Initial physical time T[0].
        coef                            Any                 Physical coefficients tuple/list.
        g                               Any                 Callable, 1D array of length m, or scalar.

    Output:
        g_eval          m               ndarray             Evaluated initial velocity vector.
    """
    m = int(p.shape[0])                                                                                                                 # Total nodes.
    if callable(g):                                                                                                                     # Callable velocity function.
        try:                                                                                                                            # Try 4-arg (x, y, t, coef).
            return np.asarray(g(p[:, 0], p[:, 1], t0, coef), dtype=np.float64)                                                          # Evaluate 4-arg velocity.
        except TypeError:                                                                                                               # Fallback to 2-arg (x, y).
            return np.asarray(g(p[:, 0], p[:, 1]), dtype=np.float64)                                                                    # Evaluate 2-arg velocity.
    if isinstance(g, np.ndarray):                                                                                                       # Pre-evaluated 1D array.
        if g.ndim == 1 and g.shape[0] == m:                                                                                             # Valid nodal length.
            return np.asarray(g, dtype=np.float64)                                                                                      # Return velocity array.
        raise DimensionMismatchError(f"Data array 'g' must have shape ({m},).")                                                         # Raise clear shape error.
    return np.full(m, float(g), dtype=np.float64)                                                                                       # Broadcast scalar velocity.

def evaluate_source_history(p: np.ndarray, T: np.ndarray, coef: Any, source: Any) -> Optional[np.ndarray]:                              # Evaluate source matrix F(x, y, t).
    """
    evaluate_source_history
    Evaluate independent forcing source term F(x, y, t) into an (m, t) matrix, or None if absent.

    Input:
        p               m x 3           ndarray             Point cloud [x, y, flag].
        T               t               ndarray             Discrete physical time vector.
        coef                            Any                 Physical coefficients tuple/list.
        source                          Any                 Callable, array, scalar, or None.

    Output:
        F_mat           m x t           Optional[ndarray]   Evaluated source forcing matrix or None.
    """
    if source is None:                                                                                                                  # No source term supplied.
        return None                                                                                                                     # Return None.

    m     = int(p.shape[0])                                                                                                             # Total nodes.
    t     = int(T.shape[0])                                                                                                             # Total time steps.
    F_mat = np.zeros((m, t), dtype=np.float64)                                                                                          # Allocate source matrix.
    if callable(source):                                                                                                                # Callable source function.
        try:                                                                                                                            # Attempt 2D vectorized evaluation.
            res = np.asarray(source(p[:, 0, None], p[:, 1, None], T[None, :], coef))                                                    # Evaluate over (m, t).
            if res.shape == (m, t):                                                                                                     # Exact 2D shape match.
                return np.asarray(res, dtype=np.float64)                                                                                # Return matrix directly.
            if res.shape == (m, 1):                                                                                                     # Single spatial column.
                return np.broadcast_to(res, (m, t)).astype(np.float64, copy=True)                                                       # Broadcast across time.
            if res.shape == (m,):                                                                                                       # 1D nodal vector.
                return np.broadcast_to(res[:, None], (m, t)).astype(np.float64, copy=True)                                              # Broadcast across time.
            raise ValueError("Shape mismatch")                                                                                          # Trigger fallback branch.
        except Exception:                                                                                                               # Fallback evaluation tiers.
            try:                                                                                                                        # Attempt static 1D (x, y, T[0], coef).
                src_nodes = np.asarray(source(p[:, 0], p[:, 1], T[0], coef))                                                            # Single-step test.
                if src_nodes.ndim == 1 and src_nodes.shape[0] == m:                                                                     # Static 1D match.
                    F_mat[:, :] = src_nodes[:, None]                                                                                    # Broadcast across time.
                else:                                                                                                                   # Time-dependent per-step loop.
                    for k in range(t):                                                                                                  # Loop over steps.
                        F_mat[:, k] = np.asarray(source(p[:, 0], p[:, 1], T[k], coef))                                                  # Evaluate step k.
            except TypeError:                                                                                                           # 2-arg lambda (x, y).
                src_nodes   = np.asarray(source(p[:, 0], p[:, 1]))                                                                      # Evaluate static source.
                F_mat[:, :] = src_nodes[:, None]                                                                                        # Broadcast across time.
            except Exception:                                                                                                           # General per-step fallback.
                for k in range(t):                                                                                                      # Loop over steps.
                    F_mat[:, k] = np.asarray(source(p[:, 0], p[:, 1], T[k], coef))                                                      # Evaluate step k.
    elif isinstance(source, np.ndarray):                                                                                                # Pre-evaluated array source.
        if source.ndim == 2 and source.shape == (m, t):                                                                                 # Full 2D array.
            return np.asarray(source, dtype=np.float64)                                                                                 # Return directly.
        if source.ndim == 1 and source.shape[0] == m:                                                                                   # Static 1D array.
            F_mat[:, :] = source[:, None]                                                                                               # Broadcast across time.
    elif isinstance(source, (int, float, np.number)):                                                                                   # Scalar constant source.
        F_mat[:, :] = float(source)                                                                                                     # Broadcast constant.
    return F_mat                                                                                                                        # Return source matrix.

def enforce_explicit_neumann(u_curr: np.ndarray, K_csr: csr_matrix,                                                                     # Current state and CSR operator.
                             neu_idx: np.ndarray, g_N_col: np.ndarray) -> None:                                                         # Neumann indices and target flux.
    """
    enforce_explicit_neumann
    Update Neumann boundary nodal values explicitly in-place by solving each scalar row equation
    diag_i * u_i + sum_{j != i} K_{ij} u_j = g_N[i].

    Input:
        u_curr          m               ndarray             Current time-step state vector (updated in-place).
        K_csr           m x m           csr_matrix          Spatial CSR matrix containing Neumann rows.
        neu_idx         n_neu           ndarray[int]        Indices of Neumann boundary nodes.
        g_N_col         m               ndarray             Neumann flux values at current time step.

    Output:
        None
    """
    for n_node in neu_idx:                                                                                                              # Loop over Neumann boundary nodes.
        row_start, row_end = K_csr.indptr[n_node], K_csr.indptr[n_node + 1]                                                             # Row slice bounds.
        cols               = K_csr.indices[row_start:row_end]                                                                           # Column indices in row.
        data               = K_csr.data[row_start:row_end]                                                                              # Entry values in row.
        diag_mask          = (cols == n_node)                                                                                           # Diagonal entry mask.
        diag_val           = data[diag_mask][0] if np.any(diag_mask) else 1.0                                                           # Diagonal weight.
        off_sum            = float(np.sum(data[~diag_mask] * u_curr[cols[~diag_mask]]))                                                 # Off-diagonal dot product.
        u_curr[n_node]     = (g_N_col[n_node] - off_sum) / diag_val                                                                     # Update Neumann boundary node.
