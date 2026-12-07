"""
TimeDerivative1 - CPU Backend for First-order Transient PDEs

Overview:
    CPU implementation for solving parabolic PDEs (like the Heat equation) using pre-factorized direct sparse solvers.

Public API:
    solve_cpu                   Core CPU execution routine for the parabolic solver.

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
    evaluate_neumann_history,                                                                                                           # Space-time Neumann flux evaluation.
    evaluate_source_history,                                                                                                            # Space-time source forcing evaluation.
)                                                                                                                                       # End shared backend imports.
from mGFD.solvers.linear_solvers import LinearSystemSolver, _parse_linear_solver                                                        # Iterative Krylov & AMG solvers.

logger = logging.getLogger(__name__)                                                                                                    # Module level logger.

def solve_cpu(p: np.ndarray,                                                                                                            # Function definition.
              f: Optional[Union[Callable, np.ndarray, float, int]],                                                                     # Execute statement.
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
    CPU backend execution routine for parabolic/first-order transient PDEs (direct LU, Krylov, or AMG).

    Input:
        p           m x 3           ndarray         Point cloud array [x, y, flag].
        f                           Optional        Legacy/unified forcing function or array.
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
    if verbose: logger.info(f"Solving Transient problem ({t} steps) for {m} nodes on CPU...")                                           # Evaluate condition.
        
    T      = np.linspace(t_span[0], t_span[1], t)                                                                                       # Physical time discretization array across t_span.
    dt     = T[1] - T[0]                                                                                                                # Time step size.
    u_ap   = np.zeros([m, t])                                                                                                           # Numerical approximation matrix.
    _, _, has_neumann, is_diri, is_neu, is_inner = classify_nodes(p, bc_types)                                                          # Classify interior/Dirichlet/Neumann nodes.

    inne_idx = np.where(is_inner)[0]                                                                                                    # Integer index array for interior nodes.
    diri_idx = np.where(is_diri)[0]                                                                                                     # Integer index array for Dirichlet nodes.
    neu_idx  = np.where(is_neu)[0]                                                                                                      # Integer index array for Neumann nodes.

    ic_use = f if ic is None else ic                                                                                                    # Initial condition fallback to f.
    bc_use = f if bc is None else bc                                                                                                    # Boundary condition fallback to f.

    # 1. Evaluate initial condition, boundary histories, and source forcing
    u_ap[:, 0] = evaluate_initial_condition(p, T[0], coef, ic_use)                                                                      # Evaluate initial state u(x, y, t_0).
    evaluate_dirichlet_history(p, T, coef, is_diri, bc_use, u_ap)                                                                       # Populate Dirichlet values for t > t_0.
    g_N_mat    = evaluate_neumann_history(p, T, coef, is_neu, has_neumann, neumann_val, normals)                                        # Evaluate Neumann flux history.
    F_mat      = evaluate_source_history(p, T, coef, source)                                                                            # Evaluate space-time forcing term.
    
    L              = operator.flatten()                                                                                                 # Flatten operator coefficients (5 or 6 elements).
    K_spatial, vec = Gammas.assemble_operator_matrix(                                                                                   # Build operator (split upwind when mixed).
        p, L, nvec, vec=vec, upwind=upwind, vel_sign=-1.0, bc_types=bc_types, normals=normals,                                          # Transient velocity sign -1, BCs, normals.
        weight_kernel=weight_kernel, spatial_order=spatial_order,                                                                       # Forward weight kernel and spatial order.
    )                                                                                                                                   # Assemble sparse spatial operator.
    K              = dt * K_spatial                                                                                                     # Scale by time step.
    
    all_converged = True                                                                                                                # Track solver convergence across all steps.
    total_iters   = 0                                                                                                                   # Cumulative linear iteration counter.

    if not implicit:                                                                                                                    # Explicit Time Integration.
        K2 = eye(m) + K                                                                                                                 # LHS Explicit Matrix.
        for k in range(1, t):                                                                                                           # Loop over all time steps.
            un = K2.dot(u_ap[:, k-1])                                                                                                   # Explicit matrix-vector multiplication.
            if F_mat is not None:                                                                                                       # Evaluate condition.
                un[inne_idx] += dt * F_mat[inne_idx, k-1]                                                                               # Inject source term F^(k-1).
            u_ap[inne_idx, k] = un[inne_idx]                                                                                            # Update interior nodes for time level k.
            if len(neu_idx) > 0:                                                                                                        # If Neumann nodes present in explicit scheme.
                enforce_explicit_neumann(u_ap[:, k], K_spatial.tocsr(), neu_idx, g_N_mat[:, k])                                         # Solve explicit Neumann boundary rows.
    else:                                                                                                                               # Implicit Time Integration.
        Id_inner = diags(is_inner.astype(float))                                                                                        # Diagonal mask for inner nodes.
        Id_diri  = diags(is_diri.astype(float))                                                                                         # Diagonal mask for Dirichlet nodes.
        Id_neu   = diags(is_neu.astype(float))                                                                                          # Diagonal mask for Neumann nodes.
        
        A        = Id_inner @ (eye(m) - lam * K) + Id_diri + Id_neu @ K_spatial                                                         # LHS Matrix.
        B        = Id_inner @ (eye(m) + (1 - lam) * K)                                                                                  # RHS Matrix.
        
        solver_name = _parse_linear_solver(linear_solver)                                                                               # Normalize linear solver identifier.
        if solver_name == "spsolve":                                                                                                    # Pre-factorized SuperLU path.
            solve_direct: Optional[Callable[[np.ndarray], np.ndarray]] = factorized(A.tocsc())                                          # Pre-factorize LHS ONCE for fast solves.
            lin_solver: Optional[LinearSystemSolver] = None                                                                             # No iterative solver needed.
        else:                                                                                                                           # Preconditioned Krylov / AMG path.
            solve_direct = None                                                                                                         # No direct factor used.
            lin_solver   = LinearSystemSolver(                                                                                          # Build preconditioner / AMG hierarchy ONCE.
                A, method=solver_name, preconditioner=preconditioner, device="cpu",                                                     # Pass LHS matrix, method, preconditioner.
                tol=tol, max_iter=max_iter, amg_backend=amg_backend, verbose=verbose,                                                   # Pass tolerances and AMG backend.
            )                                                                                                                           # Reusable iterative/AMG solver.

        RHS = np.empty(m, dtype=float)                                                                                                  # Pre-allocated RHS buffer.
            
        for k in range(1, t):                                                                                                           # Loop over all time steps.
            RHS[:] = B.dot(u_ap[:, k-1])                                                                                                # Right-hand side from previous step.
            if F_mat is not None:                                                                                                       # Evaluate condition.
                RHS[inne_idx] += dt * (lam * F_mat[inne_idx, k] + (1 - lam) * F_mat[inne_idx, k-1])                                     # Inject theta-weighted source term.
            if len(diri_idx) > 0:                                                                                                       # If Dirichlet nodes present.
                RHS[diri_idx] = u_ap[diri_idx, k]                                                                                       # Inject exact Dirichlet boundary values.
            if len(neu_idx) > 0:                                                                                                        # If Neumann nodes present.
                RHS[neu_idx] = g_N_mat[neu_idx, k]                                                                                      # Inject exact Neumann flux values.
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
