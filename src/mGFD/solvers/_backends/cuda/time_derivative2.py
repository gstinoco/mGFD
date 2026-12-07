"""
TimeDerivative2 - CUDA Backend for Second-order Transient PDEs

Overview:
    CUDA implementation for solving hyperbolic PDEs (like the Wave equation) using pre-factorized direct cuSOLVER sparse solvers.

Public API:
    solve_cuda                  Core CUDA execution routine for the hyperbolic solver.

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
from mGFD.solvers.linear_solvers import LinearSystemSolver, _parse_linear_solver, _parse_preconditioner                                 # Iterative Krylov & AMG solvers.

logger = logging.getLogger(__name__)                                                                                                    # Module level logger.

def solve_cuda(p: np.ndarray,                                                                                                           # Function definition.
               f: Optional[Union[Callable, np.ndarray, float, int]],                                                                    # Execute statement.
               g: Union[Callable, np.ndarray, float, int],                                                                              # Execute statement.
               t: int,                                                                                                                  # Execute statement.
               coef: List[float],                                                                                                       # Execute statement.
               operator: np.ndarray,                                                                                                    # Execute statement.
               upwind: bool,                                                                                                            # Execute statement.
               vec: Optional[np.ndarray],                                                                                               # Execute statement.
               nvec: int,                                                                                                               # Execute statement.
               implicit: bool,                                                                                                          # Execute statement.
               lam: float,                                                                                                              # Execute statement.
               verbose: bool = True,                                                                                                    # Assign verbose: bool.
               ic: Optional[Union[Callable, np.ndarray, float, int]] = None,                                                            # Assign ic: Optional[Union[Callable, np.ndarray, float, int]].
               bc: Optional[Union[Callable, np.ndarray, float, int]] = None,                                                            # Assign bc: Optional[Union[Callable, np.ndarray, float, int]].
               source: Optional[Union[Callable, np.ndarray, float, int]] = None,                                                        # Assign source: Optional[Union[Callable, np.ndarray, float, int]].
               t_span: Tuple[float, float] = (0.0, 1.0),                                                                                # Assign t_span: Tuple[float, float].
               damping: float = 0.0,                                                                                                    # Assign damping: float (velocity damping eta).
               alpha: float = 0.0,                                                                                                      # Assign alpha: float (HHT-alpha high-frequency dissipation).
               symmetric: bool = True,                                                                                                  # Enforce conservative spatial operator symmetrization.
               bc_types: Optional[np.ndarray] = None,                                                                                   # Boundary condition classification.
               normals: Optional[np.ndarray] = None,                                                                                    # Unit outward normal vectors.
               neumann_val: Optional[Union[Callable, np.ndarray, float, int]] = None,                                                   # Neumann boundary flux values.
               weight_kernel: str = "unweighted",                                                                                       # Radial weight kernel name.
               spatial_order: int = 2,                                                                                                  # Spatial Taylor reconstruction order (2 or 4).
               linear_solver: str = "spsolve",                                                                                          # Linear solver ('spsolve', 'cg', 'bicgstab', 'gmres', 'amg').
               preconditioner: Optional[str] = None,                                                                                    # Preconditioner ('none', 'jacobi', 'ilu', 'amg').
               tol: float = 1e-10,                                                                                                      # Relative residual tolerance for iterative solvers.
               max_iter: Optional[int] = None,                                                                                          # Maximum iterations per step for Krylov/AMG solvers.
               amg_backend: str = "auto",                                                                                               # AMG backend ('auto', 'pyamg', 'native').
               stats: Optional[Dict[str, Any]] = None) -> Tuple[np.ndarray, np.ndarray, bool]:                                          # Optional mutable dict for solver diagnostics.
    """
    solve_cuda
    GPU backend for TimeDerivative2 solver (CuPy BiCGSTAB, preconditioned Krylov, or VRAM AMG).

    Input:
        p               m x 3           ndarray         Point cloud coordinate array [x, y, flag].
        f               1 or m          Union           Source term function or vector.
        g               1 or m          Union           Initial velocity condition function or vector.
        t               1               int             Number of discrete time steps.
        coef            3               List[float]     Time integration weights [beta, gamma, theta].
        operator        6 x 1           ndarray         Differential operator coefficients.
        upwind          1               bool            Enable direction-dependent upwind stencils.
        vec             m x nvec        Optional        Pre-computed neighbor indices.
        nvec            1               int             Maximum number of neighbors per node.
        implicit        1               bool            Use implicit time-stepping scheme.
        lam             1               float           Relaxation or CFL parameter.
        verbose         1               bool            Enable detailed runtime logging.
        ic              1 or m          Optional        Initial condition values.
        bc              1 or m          Optional        Boundary condition Dirichlet values.
        source          1 or m          Optional        Time-dependent external source term.
        t_span          2               Tuple[float]    Temporal interval (t_0, t_end).
        damping         1               float           Velocity damping coefficient (eta).
        alpha           1               float           HHT-alpha high-frequency numerical dissipation parameter.
        symmetric       1               bool            Enforce conservative spatial operator symmetrization.
        bc_types        m               Optional        Boundary node classification flags.
        normals         m x 2           Optional        Unit outward boundary normals.
        neumann_val     1 or m          Optional        Neumann boundary condition values.
        weight_kernel   1               str             Radial weight kernel for GFD stencils (default: 'unweighted').
        spatial_order   1               int             Spatial Taylor reconstruction order (2 or 4, default: 2).
        linear_solver   1               str             Linear solver ('spsolve', 'cg', 'bicgstab', 'gmres', 'amg').
        preconditioner  1               Optional[str]   Preconditioner ('none', 'jacobi', 'ilu', 'amg').
        tol             1               float           Iterative solver relative tolerance (default: 1e-10).
        max_iter        1               Optional[int]   Maximum Krylov/AMG iterations per step (default: auto).
        amg_backend     1               str             AMG backend ('auto', 'pyamg', 'native').
        stats           1               Optional[dict]  Optional output dict populated with iteration telemetry.

    Output:
        u               m x (t + 1)     ndarray         Transient wave solution history across all time steps.
        p               m x 3           ndarray         Point cloud coordinate array.
        flag            1               bool            Execution success and convergence flag.
    """

    try:                                                                                                                                # Attempt CuPy import.
        import cupy as cp                                                                                                               # CuPy GPU array operations.
        from cupyx.scipy.sparse import csr_matrix as cp_csr_matrix, csc_matrix as cp_csc_matrix                                         # CuPy sparse matrices.
        from cupyx.scipy.sparse.linalg import factorized as cp_factorized                                                               # CuPy direct sparse factorized solver.
    except ImportError:                                                                                                                 # Catch missing CuPy.
        raise ImportError("CuPy is not installed. Please install it with 'pip install mGFD[gpu]'.")                                     # Friendly error message.

    m      = p.shape[0]                                                                                                                 # Total number of nodes.
    if verbose: logger.info(f"Solving Hyperbolic problem ({t} steps) for {m} nodes on CUDA...")                                         # Evaluate condition.
        
    T      = np.linspace(t_span[0], t_span[1], t)                                                                                       # Physical time discretization array across t_span.
    dt     = T[1] - T[0]                                                                                                                # Time step size.
    u_ap   = np.zeros([m, t])                                                                                                           # Numerical approximation matrix.
    _, _, has_neumann, is_diri, is_neu, is_inner = classify_nodes(p, bc_types)                                                          # Classify interior/Dirichlet/Neumann nodes.

    neu_idx = np.where(is_neu)[0]                                                                                                       # Integer index array for Neumann nodes.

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
    
    u_ap_gpu     = cp.asarray(u_ap)                                                                                                     # Transfer solution matrix to VRAM.
    F_mat_gpu    = cp.asarray(F_mat) if F_mat is not None else None                                                                     # Transfer source matrix to VRAM.
    g_N_mat_gpu  = cp.asarray(g_N_mat) if has_neumann else None                                                                         # Transfer Neumann flux matrix to VRAM.
    diri_idx_gpu = cp.where(cp.asarray(is_diri))[0]                                                                                     # Integer index array for Dirichlet nodes on GPU.
    neu_idx_gpu  = cp.where(cp.asarray(is_neu))[0] if has_neumann else None                                                             # Integer index array for Neumann nodes on GPU.
    inne_idx_gpu = cp.where(cp.asarray(is_inner))[0]                                                                                    # Integer index array for interior nodes on GPU.
    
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

    if not implicit:                                                                                                                    # Explicit scheme on GPU.
        K2_gpu     = cp_csr_matrix(eye(m) + (1/2)*K)                                                                                    # Transfer explicit matrix k=1.
        K4_gpu     = cp_csr_matrix((2.0 - damp_scale)*eye(m) + K)                                                                       # Transfer explicit matrix k>=2.
        K_prev_gpu = cp_csr_matrix((damp_scale - 1.0)*eye(m))                                                                           # Previous step matrix on GPU.
        
        for k in range(1, t):                                                                                                           # Loop over all time steps.
            if k == 1:                                                                                                                  # Initial time step (k=1).
                g_val     = g_eval                                                                                                      # Use pre-evaluated initial velocity vector.
                g_val_gpu = cp.asarray(g_val)                                                                                           # Transfer velocity array to VRAM.
                un        = K2_gpu.dot(u_ap_gpu[:, k - 1]) + dt*g_val_gpu                                                               # New time level (k=1).
                if F_mat_gpu is not None:                                                                                               # Evaluate condition.
                    un[inne_idx_gpu]   += (dt**2 / 2) * F_mat_gpu[inne_idx_gpu, k-1]                                                    # GPU source term for k=1.
                u_ap_gpu[inne_idx_gpu, k] = un[inne_idx_gpu]                                                                            # Update interior nodes.
            else:                                                                                                                       # Execute fallback branch.
                un                      = K4_gpu.dot(u_ap_gpu[:, k - 1]) + K_prev_gpu.dot(u_ap_gpu[:, k - 2])                           # New time level (k>=2) with damping.
                if F_mat_gpu is not None:                                                                                               # Evaluate condition.
                    un[inne_idx_gpu]   += (dt**2) * F_mat_gpu[inne_idx_gpu, k-1]                                                        # GPU source term for k>=2.
                u_ap_gpu[inne_idx_gpu, k] = un[inne_idx_gpu]                                                                            # Update interior nodes.
            if neu_idx_gpu is not None and len(neu_idx_gpu) > 0:                                                                        # If Neumann nodes present in explicit scheme.
                u_curr = cp.asnumpy(u_ap_gpu[:, k])                                                                                     # Copy current state to host.
                enforce_explicit_neumann(u_curr, K_spatial.tocsr(), neu_idx, g_N_mat[:, k])                                             # Solve explicit Neumann boundary rows.
                u_ap_gpu[:, k] = cp.asarray(u_curr)                                                                                     # Transfer updated values back to VRAM.
    else:                                                                                                                               # Implicit GPU Iterative Solver with Warm Start.
        from cupyx.scipy.sparse.linalg import bicgstab as cp_bicgstab                                                                   # GPU iterative BiCGSTAB solver.

        Id_inner = diags(is_inner.astype(float))                                                                                        # Diagonal mask for inner nodes.
        Id_diri  = diags(is_diri.astype(float))                                                                                         # Diagonal mask for Dirichlet nodes.
        Id_neu   = diags(is_neu.astype(float))                                                                                          # Diagonal mask for Neumann nodes.
        
        coef_lhs = (1.0 + gamma_n * damp_scale)                                                                                         # LHS Identity coefficient.
        coef_b1  = (1.0 + (gamma_n - 1.0) * damp_scale)                                                                                 # B1 Identity coefficient.
        coef_b2  = (2.0 + (2.0 * gamma_n - 1.0) * damp_scale)                                                                           # B2 Identity coefficient.
        coef_c2  = (1.0 + (gamma_n - 1.0) * damp_scale)                                                                                 # C2 Identity coefficient.
        
        beta_alpha_factor = beta_n * (1.0 + alpha)                                                                                      # Beta-alpha factor.

        A_mat    = Id_inner @ (coef_lhs * eye(m) - beta_alpha_factor * K) + Id_diri + Id_neu @ K_spatial                                # Unified LHS Matrix.
        B1_gpu   = cp_csr_matrix(Id_inner @ (coef_b1 * eye(m) + (0.5 - beta_alpha_factor) * K))                                         # RHS Matrix k=1 CSR.
        B2_gpu   = cp_csr_matrix(Id_inner @ (coef_b2 * eye(m) + (1.0 + alpha - 2.0 * beta_alpha_factor) * K))                           # RHS Matrix k>=2 CSR.
        C2_gpu   = cp_csr_matrix(Id_inner @ (coef_c2 * eye(m) - beta_alpha_factor * K))                                                 # RHS Matrix k-2 CSR.

        solver_name = _parse_linear_solver(linear_solver)                                                                               # Normalize linear solver identifier.
        precond_val = _parse_preconditioner(preconditioner)                                                                             # Normalize preconditioner identifier.
        use_legacy  = (solver_name == "spsolve" and precond_val == "none")                                                              # Default unpreconditioned GPU BiCGSTAB path.

        if use_legacy:                                                                                                                  # Legacy fast GPU BiCGSTAB setup.
            A_gpu                                    = cp_csr_matrix(A_mat)                                                             # Unified LHS Matrix on GPU.
            lin_solver: Optional[LinearSystemSolver] = None                                                                             # Legacy path active.
        else:                                                                                                                           # Preconditioned Krylov / VRAM AMG path.
            A_gpu      = None                                                                                                           # Managed internally by LinearSystemSolver.
            eff_method = "bicgstab" if solver_name == "spsolve" else solver_name                                                        # Use BiCGSTAB when only preconditioner set.
            lin_solver = LinearSystemSolver(                                                                                            # Build GPU preconditioner / AMG ONCE in VRAM.
                A_mat, method=eff_method, preconditioner=precond_val, device="cuda",                                                    # Pass LHS matrix, method, preconditioner.
                tol=tol, max_iter=max_iter, amg_backend=amg_backend, verbose=verbose,                                                   # Pass tolerances and AMG backend.
            )                                                                                                                           # VRAM-resident reusable solver.
        
        x_iter   = cp.copy(u_ap_gpu[:, 0])                                                                                              # Initialize warm start solution vector.
            
        for k in range(1, t):                                                                                                           # Loop over all time steps in VRAM.
            if k == 1:                                                                                                                  # Initial time step (k=1).
                g_val     = g_eval                                                                                                      # Use pre-evaluated initial velocity vector.
                g_val_gpu = cp.asarray(g_val)                                                                                           # Transfer velocity array to VRAM.
                RHS       = B1_gpu.dot(u_ap_gpu[:, k - 1])                                                                              # Right-hand side from previous step.
                RHS[inne_idx_gpu] += dt * g_val_gpu[inne_idx_gpu]                                                                       # Add initial velocity on interior.
                if F_mat_gpu is not None:                                                                                               # Evaluate condition.
                    baf       = beta_alpha_factor                                                                                       # Alias beta-alpha factor.
                    term1_gpu = baf * F_mat_gpu[inne_idx_gpu, k] + (0.5 - baf) * F_mat_gpu[inne_idx_gpu, k-1]                           # GPU forcing term k=1.
                    RHS[inne_idx_gpu] += (dt**2) * term1_gpu                                                                            # GPU source term for k=1.
                
                if len(diri_idx_gpu) > 0:                                                                                               # If Dirichlet nodes present.
                    RHS[diri_idx_gpu] = u_ap_gpu[diri_idx_gpu, k]                                                                       # Inject exact Dirichlet values.
                if g_N_mat_gpu is not None and neu_idx_gpu is not None and len(neu_idx_gpu) > 0:                                        # If Neumann nodes present.
                    RHS[neu_idx_gpu]  = g_N_mat_gpu[neu_idx_gpu, k]                                                                     # Inject exact Neumann flux.
                if use_legacy:                                                                                                          # Legacy unpreconditioned GPU BiCGSTAB.
                    x_iter, info  = cp_bicgstab(A_gpu, RHS, x0=x_iter, rtol=tol, atol=tol, maxiter=50 if max_iter is None else max_iter)  # GPU BiCGSTAB solve for k=1.
                    all_converged = all_converged and (int(info) == 0)                                                                  # Track convergence.
                else:                                                                                                                   # VRAM-resident preconditioned Krylov / AMG.
                    assert lin_solver is not None                                                                                       # Guaranteed by else branch.
                    x_iter, step_ok, n_it = lin_solver.solve(RHS, x0=x_iter)                                                            # Solve in VRAM with warm start.
                    all_converged         = all_converged and step_ok                                                                   # Track convergence.
                    total_iters          += n_it                                                                                        # Accumulate iterations.
                u_ap_gpu[:, k]        = x_iter                                                                                          # Direct update across all nodes.
            else:                                                                                                                       # Execute fallback branch.
                RHS                   = B2_gpu.dot(u_ap_gpu[:, k - 1]) - C2_gpu.dot(u_ap_gpu[:, k - 2])                                 # Right-hand side for k>=2.
                if F_mat_gpu is not None:                                                                                               # Evaluate condition.
                    F_k_gpu = (beta_alpha_factor * F_mat_gpu[inne_idx_gpu, k] +                                                         # GPU source component at step k.
                               (1.0 + alpha - 2.0 * beta_alpha_factor) * F_mat_gpu[inne_idx_gpu, k-1] +                                 # GPU source component at step k-1.
                               beta_alpha_factor * F_mat_gpu[inne_idx_gpu, k-2])                                                        # GPU source component at step k-2.
                    RHS[inne_idx_gpu] += (dt**2) * F_k_gpu                                                                              # GPU source term for k>=2.
                
                if len(diri_idx_gpu) > 0:                                                                                               # If Dirichlet nodes present.
                    RHS[diri_idx_gpu] = u_ap_gpu[diri_idx_gpu, k]                                                                       # Inject exact Dirichlet values.
                if g_N_mat_gpu is not None and neu_idx_gpu is not None and len(neu_idx_gpu) > 0:                                        # If Neumann nodes present.
                    RHS[neu_idx_gpu]  = g_N_mat_gpu[neu_idx_gpu, k]                                                                     # Inject exact Neumann flux.
                if use_legacy:                                                                                                          # Legacy unpreconditioned GPU BiCGSTAB.
                    x_iter, info  = cp_bicgstab(A_gpu, RHS, x0=x_iter, rtol=tol, atol=tol, maxiter=50 if max_iter is None else max_iter)  # GPU BiCGSTAB solve for k>=2.
                    all_converged = all_converged and (int(info) == 0)                                                                  # Track convergence.
                else:                                                                                                                   # VRAM-resident preconditioned Krylov / AMG.
                    assert lin_solver is not None                                                                                       # Guaranteed by else branch.
                    x_iter, step_ok, n_it = lin_solver.solve(RHS, x0=x_iter)                                                            # Solve in VRAM with warm start.
                    all_converged         = all_converged and step_ok                                                                   # Track convergence.
                    total_iters          += n_it                                                                                        # Accumulate iterations.
                u_ap_gpu[:, k]        = x_iter                                                                                          # Direct update across all nodes.

    if stats is not None:                                                                                                               # Record solver telemetry when requested.
        stats["iterations"] = int(total_iters)                                                                                          # Store cumulative iteration count.
                    
    u_ap = u_ap_gpu.get()                                                                                                               # Pull final solution array to CPU RAM.
    cp.get_default_memory_pool().free_all_blocks()                                                                                      # Free CuPy VRAM blocks to prevent pool fragmentation across dataset sweeps.
    
    if verbose: logger.info("\tCUDA Solver finished successfully.")                                                                     # Evaluate condition.
    
    return u_ap, vec, all_converged                                                                                                     # Return output values.
