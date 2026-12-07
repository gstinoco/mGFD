"""
TimeDerivative2 - CPU Backend for Second-order Transient PDEs

Overview:
    CPU implementation for solving hyperbolic PDEs (like the Wave equation) using pre-factorized direct sparse solvers.

Public API:
    solve_cpu                   Core CPU execution routine for the hyperbolic solver.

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
    May, 2024.
Last Modification:
    August, 2026.
"""

## Library importation.
import logging                                                                                                                          # Standard logging module.
import numpy as np                                                                                                                      # Core numerical operations.

from scipy.sparse import diags, eye                                                                                                     # SciPy sparse matrices.
from scipy.sparse.linalg import factorized                                                                                              # Direct pre-factorized sparse LU solver.
from typing import Any, Callable, Dict, Optional, Tuple, List, Union                                                                    # Type hinting.

import mGFD.spatial.gammas as Gammas                                                                                                    # Gammas calculation and sparse matrix builder.
from mGFD.solvers._backends._common import (                                                                                            # Shared transient evaluation helpers.
    classify_nodes,                                                                                                                     # Interior/Dirichlet/Neumann masks.
    enforce_explicit_neumann,                                                                                                           # Explicit Neumann row update.
    evaluate_dirichlet_history,                                                                                                         # Space-time Dirichlet boundary evaluation.
    evaluate_initial_condition,                                                                                                         # Initial state evaluation.
    evaluate_initial_velocity,                                                                                                          # Initial velocity evaluation.
    evaluate_neumann_history,                                                                                                           # Space-time Neumann flux evaluation.
    evaluate_source_history,                                                                                                            # Space-time source forcing evaluation.
)                                                                                                                                       # End shared backend imports.
from mGFD.solvers.linear_solvers import LinearSystemSolver, _parse_linear_solver                                                        # Iterative Krylov & AMG solvers.

logger = logging.getLogger(__name__)                                                                                                    # Module level logger.

def solve_cpu(p: np.ndarray,                                                                                                            # Function definition.
              f: Optional[Union[Callable, np.ndarray, float, int]],                                                                     # Execute statement.
              g: Union[Callable, np.ndarray, float, int],                                                                               # Execute statement.
              t: int,                                                                                                                   # Execute statement.
              coef: List[float],                                                                                                        # Execute statement.
              operator: np.ndarray,                                                                                                     # Execute statement.
              upwind: bool,                                                                                                             # Execute statement.
              vec: Optional[np.ndarray],                                                                                                # Execute statement.
              nvec: int,                                                                                                                # Execute statement.
              implicit: bool,                                                                                                           # Execute statement.
              lam: float,                                                                                                               # Execute statement.
              verbose: bool = True,                                                                                                     # Assign verbose: bool.
              ic: Optional[Union[Callable, np.ndarray, float, int]] = None,                                                             # Assign ic: Optional[Union[Callable, np.ndarray, float, int]].
              bc: Optional[Union[Callable, np.ndarray, float, int]] = None,                                                             # Assign bc: Optional[Union[Callable, np.ndarray, float, int]].
              source: Optional[Union[Callable, np.ndarray, float, int]] = None,                                                         # Assign source: Optional[Union[Callable, np.ndarray, float, int]].
              t_span: Tuple[float, float] = (0.0, 1.0),                                                                                 # Assign t_span: Tuple[float, float].
              damping: float = 0.0,                                                                                                     # Assign damping: float (velocity damping eta).
              alpha: float = 0.0,                                                                                                       # Assign alpha: float (HHT-alpha high-frequency dissipation).
              symmetric: bool = True,                                                                                                   # Enforce conservative spatial operator symmetrization.
              bc_types: Optional[np.ndarray] = None,                                                                                    # Boundary condition classification.
              normals: Optional[np.ndarray] = None,                                                                                     # Unit outward normal vectors.
              neumann_val: Optional[Union[Callable, np.ndarray, float, int]] = None,                                                    # Neumann boundary flux values.
              weight_kernel: str = "unweighted",                                                                                        # Radial weight kernel name.
              spatial_order: int = 2,                                                                                                   # Spatial Taylor reconstruction order (2 or 4).
              linear_solver: str = "spsolve",                                                                                           # Linear solver ('spsolve', 'cg', 'bicgstab', 'gmres', 'amg').
              preconditioner: Optional[str] = None,                                                                                     # Preconditioner ('none', 'jacobi', 'ilu', 'amg').
              tol: float = 1e-10,                                                                                                       # Relative residual tolerance for iterative solvers.
              max_iter: Optional[int] = None,                                                                                           # Maximum iterations per step for Krylov/AMG solvers.
              amg_backend: str = "auto",                                                                                                # AMG backend ('auto', 'pyamg', 'native').
              stats: Optional[Dict[str, Any]] = None) -> Tuple[np.ndarray, np.ndarray, bool]:                                           # Optional mutable dict for solver diagnostics.
    """
    solve_cpu
    CPU backend execution routine for hyperbolic/second-order transient PDEs (direct LU, Krylov, or AMG).

    Input:
        p           m x 3           ndarray         Point cloud array [x, y, flag].
        f                           Optional        Legacy/unified initial condition function or array.
        g                           Union           Initial velocity function, array, or scalar.
        t                           int             Total number of time steps.
        coef                        List            Physical coefficients for problem formulation.
        operator    6 x 1           ndarray         Differential operator coefficients [D, E, A, B, C, F_react].
        upwind                      bool            If True, uses upwind neighbor stencil.
        vec         m x nvec        ndarray         Cached neighbor matrix (optional).
        nvec                        int             Maximum number of neighbors per node.
        implicit                    bool            If True, uses implicit time-stepping scheme.
        lam                         float           Theta parameter for implicit scheme.
        verbose                     bool            If True, prints execution logs.
        ic                          Optional        Initial condition function, array, or scalar.
        bc                          Optional        Boundary condition function, array, or scalar (Dirichlet).
        source                      Optional        Independent forcing source term F(x, y, t).
        t_span      Tuple[float]                    Physical time domain tuple (t_start, t_end).
        damping                     float           Velocity damping factor (eta).
        alpha                       float           HHT-alpha dissipation parameter.
        symmetric                   bool            If True, enforces conservative spatial operator symmetrization.
        bc_types    m               ndarray         Classification flags (0=inner, 1=Dirichlet, 2=Neumann).
        normals     m x 2           ndarray         Unit outward normal vectors for boundary nodes.
        neumann_val                 Optional        Neumann boundary flux function, array, or scalar.
        weight_kernel               str             Radial weight kernel for GFD stencils (default: 'unweighted').
        spatial_order               int             Spatial Taylor reconstruction order (2 or 4, default: 2).
        linear_solver               str             Linear solver ('spsolve', 'cg', 'bicgstab', 'gmres', 'amg').
        preconditioner              Optional[str]   Preconditioner ('none', 'jacobi', 'ilu', 'amg').
        tol                         float           Iterative solver relative tolerance (default: 1e-10).
        max_iter                    Optional[int]   Maximum Krylov/AMG iterations per step (default: auto).
        amg_backend                 str             AMG backend ('auto', 'pyamg', 'native').
        stats                       Optional[dict]  Optional output dict populated with iteration telemetry.

    Output:
        u_ap        m x t           ndarray         Approximate solution matrix over time.
        vec         m x nvec        ndarray         Computed/cached neighbor matrix.
        converged                   bool            Solver convergence status flag.
    """

    m      = p.shape[0]                                                                                                                 # Total number of nodes.
    if verbose: logger.info(f"Solving Hyperbolic problem ({t} steps) for {m} nodes on CPU...")                                          # Evaluate condition.
        
    T      = np.linspace(t_span[0], t_span[1], t)                                                                                       # Physical time discretization array across t_span.
    dt     = T[1] - T[0]                                                                                                                # Time step size.
    u_ap   = np.zeros([m, t])                                                                                                           # Numerical approximation matrix.
    _, _, has_neumann, is_diri, is_neu, is_inner = classify_nodes(p, bc_types)                                                          # Classify interior/Dirichlet/Neumann nodes.

    inne_idx = np.where(is_inner)[0]                                                                                                    # Integer index array for interior nodes.
    diri_idx = np.where(is_diri)[0]                                                                                                     # Integer index array for Dirichlet nodes.
    neu_idx  = np.where(is_neu)[0]                                                                                                      # Integer index array for Neumann nodes.

    ic_use = f if ic is None else ic                                                                                                    # Initial condition fallback to f.
    bc_use = f if bc is None else bc                                                                                                    # Boundary condition fallback to f.

    # 1. Evaluate initial state, initial velocity, boundary histories, and source forcing
    u_ap[:, 0] = evaluate_initial_condition(p, T[0], coef, ic_use)                                                                      # Evaluate initial displacement u(x, y, t_0).
    evaluate_dirichlet_history(p, T, coef, is_diri, bc_use, u_ap)                                                                       # Populate Dirichlet values for t > t_0.
    g_N_mat    = evaluate_neumann_history(p, T, coef, is_neu, has_neumann, neumann_val, normals)                                        # Evaluate Neumann flux history.
    g_eval     = evaluate_initial_velocity(p, T[0], coef, g)                                                                            # Evaluate initial velocity u_t(x, y, t_0).
    F_mat      = evaluate_source_history(p, T, coef, source)                                                                            # Evaluate space-time forcing term.
    
    L              = np.asarray(operator, dtype=float).flatten()                                                                        # Flatten operator weights (5 or 6 elements).
    use_sym        = symmetric and (spatial_order == 2) and (L[0] == 0.0 and L[1] == 0.0)                                               # Graph-Laplacian symmetry only for non-negative O(h^2) stars.
    K_spatial, vec = Gammas.assemble_operator_matrix(                                                                                   # Build operator (split upwind when mixed).
        p, L, nvec, vec=vec, upwind=upwind, vel_sign=-1.0, symmetric=use_sym, bc_types=bc_types, normals=normals,                       # Transient velocity sign -1, symmetry, BCs.
        weight_kernel=weight_kernel, spatial_order=spatial_order,                                                                       # Forward radial weight kernel and spatial order.
    )                                                                                                                                   # Assemble sparse spatial operator.
    K              = (dt**2) * K_spatial                                                                                                # Scale by time step squared.
    
    # Calculate HHT-alpha and Newmark parameters
    if alpha != 0.0:                                                                                                                    # HHT-alpha specified.
        gamma_n = 0.5 - alpha                                                                                                           # Compute HHT gamma.
        beta_n  = 0.25 * ((1.0 - alpha) ** 2)                                                                                           # Compute HHT beta.
    else:                                                                                                                               # Standard Newmark-beta.
        gamma_n = 0.5                                                                                                                   # Standard gamma.
        beta_n  = lam                                                                                                                   # Standard beta (lam).

    damp_scale = damping * dt                                                                                                           # Dimensionless velocity damping scale.

    all_converged = True                                                                                                                # Track global convergence across steps.
    total_iters   = 0                                                                                                                   # Cumulative linear iteration counter.

    if not implicit:                                                                                                                    # Explicit scheme.
        K2     = eye(m) + (1/2)*K                                                                                                       # Explicit matrix for k = 1.
        K4     = (2.0 - damp_scale)*eye(m) + K                                                                                          # Explicit matrix for k = 2, ..., t with damping.
        K_prev = (damp_scale - 1.0)*eye(m)                                                                                              # Previous step matrix for k >= 2.
        
        for k in range(1, t):                                                                                                           # Loop over all time steps.
            if k == 1:                                                                                                                  # Initial time step (k=1).
                g_val = g_eval                                                                                                          # Use pre-evaluated initial velocity vector.
                un    = K2.dot(u_ap[:, k - 1]) + dt*g_val                                                                               # New time level (k=1).
                if F_mat is not None:                                                                                                   # Evaluate condition.
                    un[inne_idx] += (dt**2 / 2) * F_mat[inne_idx, k-1]                                                                  # Source term for k=1.
                u_ap[inne_idx, k] = un[inne_idx]                                                                                        # Update interior nodes.
            else:                                                                                                                       # Execute fallback branch.
                un              = K4.dot(u_ap[:, k - 1]) + K_prev.dot(u_ap[:, k - 2])                                                   # New time level (k>=2) with damping.
                if F_mat is not None:                                                                                                   # Evaluate condition.
                    un[inne_idx] += (dt**2) * F_mat[inne_idx, k-1]                                                                      # Source term for k>=2.
                u_ap[inne_idx, k] = un[inne_idx]                                                                                        # Update interior nodes.
            if len(neu_idx) > 0:                                                                                                        # If Neumann nodes present in explicit scheme.
                enforce_explicit_neumann(u_ap[:, k], K_spatial.tocsr(), neu_idx, g_N_mat[:, k])                                         # Solve explicit Neumann boundary rows.
    else:                                                                                                                               # Implicit HHT-alpha / Newmark scheme.
        Id_inner = diags(is_inner.astype(float))                                                                                        # Diagonal mask for inner nodes.
        Id_diri  = diags(is_diri.astype(float))                                                                                         # Diagonal mask for Dirichlet nodes.
        Id_neu   = diags(is_neu.astype(float))                                                                                          # Diagonal mask for Neumann nodes.
        
        coef_lhs = (1.0 + gamma_n * damp_scale)                                                                                         # LHS Identity coefficient.
        coef_b1  = (1.0 + (gamma_n - 1.0) * damp_scale)                                                                                 # B1 Identity coefficient.
        coef_b2  = (2.0 + (2.0 * gamma_n - 1.0) * damp_scale)                                                                           # B2 Identity coefficient.
        coef_c2  = (1.0 + (gamma_n - 1.0) * damp_scale)                                                                                 # C2 Identity coefficient.
        
        beta_alpha_factor = beta_n * (1.0 + alpha)                                                                                      # Beta-alpha factor.

        A        = Id_inner @ (coef_lhs * eye(m) - beta_alpha_factor * K) + Id_diri + Id_neu @ K_spatial                                # Unified LHS Matrix.
        B1       = (Id_inner @ (coef_b1 * eye(m) + (0.5 - beta_alpha_factor) * K)).tocsr()                                              # RHS Matrix for k=1 in fast CSR format.
        B2       = (Id_inner @ (coef_b2 * eye(m) + (1.0 + alpha - 2.0 * beta_alpha_factor) * K)).tocsr()                                # RHS Matrix for k>=2 in fast CSR format.
        C2       = (Id_inner @ (coef_c2 * eye(m) - beta_alpha_factor * K)).tocsr()                                                      # RHS Matrix for k-2 term in fast CSR format.

        solver_name = _parse_linear_solver(linear_solver)                                                                               # Normalize linear solver identifier.
        if solver_name == "spsolve":                                                                                                    # Pre-factorized SuperLU path.
            solve_direct: Optional[Callable[[np.ndarray], np.ndarray]] = factorized(A.tocsc())                                          # Pre-factorize LHS ONCE for all steps.
            lin_solver: Optional[LinearSystemSolver] = None                                                                             # No iterative solver needed.
        else:                                                                                                                           # Preconditioned Krylov / AMG path.
            solve_direct = None                                                                                                         # No direct factor used.
            lin_solver   = LinearSystemSolver(                                                                                          # Build preconditioner / AMG hierarchy ONCE.
                A, method=solver_name, preconditioner=preconditioner, device="cpu",                                                     # Pass LHS matrix, method, preconditioner.
                tol=tol, max_iter=max_iter, amg_backend=amg_backend, verbose=verbose,                                                   # Pass tolerances and AMG backend.
            )                                                                                                                           # Reusable iterative/AMG solver.

        RHS = np.empty(m, dtype=float)                                                                                                  # Pre-allocated RHS buffer.
            
        for k in range(1, t):                                                                                                           # Loop over all time steps.
            if k == 1:                                                                                                                  # Initial time step logic (k=1).
                g_val  = g_eval                                                                                                         # Use pre-evaluated initial velocity vector.
                RHS[:] = B1.dot(u_ap[:, k - 1])                                                                                         # Right-hand side from previous step.
                RHS[inne_idx] += dt*g_val[inne_idx]                                                                                     # Add initial velocity term on interior.
                if F_mat is not None:                                                                                                   # Evaluate condition.
                    term1 = beta_alpha_factor * F_mat[inne_idx, k] + (0.5 - beta_alpha_factor) * F_mat[inne_idx, k-1]                   # Compute HHT forcing term k=1.
                    RHS[inne_idx] += (dt**2) * term1                                                                                    # Source term for k=1.
            else:                                                                                                                       # Execute fallback branch.
                RHS[:]  = B2.dot(u_ap[:, k - 1])                                                                                        # Multiply B2 by u^(k-1).
                RHS    -= C2.dot(u_ap[:, k - 2])                                                                                        # Subtract C2 by u^(k-2).
                if F_mat is not None:                                                                                                   # Evaluate condition.
                    F_k = (beta_alpha_factor * F_mat[inne_idx, k] +                                                                     # HHT source component at step k.
                           (1.0 + alpha - 2.0 * beta_alpha_factor) * F_mat[inne_idx, k-1] +                                             # HHT source component at step k-1.
                           beta_alpha_factor * F_mat[inne_idx, k-2])                                                                    # HHT source component at step k-2.
                    RHS[inne_idx] += (dt**2) * F_k                                                                                      # Source term for k>=2.

            if len(diri_idx) > 0:                                                                                                       # If Dirichlet nodes present.
                RHS[diri_idx] = u_ap[diri_idx, k]                                                                                       # Inject exact boundary condition.
            if len(neu_idx) > 0:                                                                                                        # If Neumann nodes present.
                RHS[neu_idx] = g_N_mat[neu_idx, k]                                                                                      # Inject exact Neumann flux.

            if solve_direct is not None:                                                                                                # Direct pre-factorized solve.
                u_ap[:, k]   = solve_direct(RHS)                                                                                        # O(1) triangular substitution.
                total_iters += 1                                                                                                        # Count step solve.
            else:                                                                                                                       # Warm-started iterative / AMG solve.
                assert lin_solver is not None                                                                                           # Guaranteed by else branch.
                u_k, step_ok, n_it = lin_solver.solve(RHS, x0=u_ap[:, k - 1])                                                           # Warm start with previous step.
                u_ap[:, k]         = u_k                                                                                                # Store updated solution.
                all_converged      = all_converged and step_ok                                                                          # Track global convergence.
                total_iters       += n_it                                                                                               # Accumulate Krylov iterations.

    if stats is not None:                                                                                                               # Record solver telemetry when requested.
        stats["iterations"] = int(total_iters)                                                                                          # Store cumulative iteration count.
                    
    if verbose: logger.info("\tCPU Solver finished successfully.")                                                                      # Evaluate condition.
    
    return u_ap, vec, all_converged                                                                                                     # Return output values.
