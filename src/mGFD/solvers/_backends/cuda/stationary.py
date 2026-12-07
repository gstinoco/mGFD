"""
Stationary - CUDA Backend for Stationary PDEs

Overview:
    CUDA implementation for solving stationary PDEs using CuPy sparse direct solvers (cuSOLVER).

Public API:
    solve_cuda                  Core CUDA execution routine for the stationary solver.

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

from typing import Any, Callable, Dict, Optional, Tuple, Union                                                                          # Type hinting.

import mGFD.spatial.gammas as Gammas                                                                                                    # Gammas calculation and sparse matrix builder.
from mGFD.solvers._backends._common import (                                                                                            # Shared node classification & gauge helpers.
    apply_pure_neumann_gauge,                                                                                                           # Pure Neumann nullspace gauge pinning.
    classify_nodes,                                                                                                                     # Interior/Dirichlet/Neumann masks.
    evaluate_stationary_dirichlet,                                                                                                      # Stationary Dirichlet boundary evaluation.
)                                                                                                                                       # End shared backend imports.
from mGFD.solvers.linear_solvers import LinearSystemSolver, _parse_linear_solver                                                        # Iterative Krylov & AMG solvers.

logger = logging.getLogger(__name__)                                                                                                    # Module level logger.

def solve_cuda(p: np.ndarray,                                                                                                           # Function definition.
               phi: Union[Callable, np.ndarray, float, int],                                                                            # Execute statement.
               f: Union[Callable, np.ndarray, float, int],                                                                              # Execute statement.
               operator: np.ndarray,                                                                                                    # Execute statement.
               upwind: bool,                                                                                                            # Execute statement.
               vec: Optional[np.ndarray],                                                                                               # Execute statement.
               nvec: int,                                                                                                               # Execute statement.
               verbose: bool = True,                                                                                                    # Assign verbose: bool.
               bc_types: Optional[np.ndarray] = None,                                                                                   # Boundary condition classification.
               normals: Optional[np.ndarray] = None,                                                                                    # Unit outward normal vectors.
               neumann_val: Optional[Union[Callable, np.ndarray, float, int]] = None,                                                   # Neumann boundary flux values.
               weight_kernel: str = "unweighted",                                                                                       # Radial weight kernel name.
               spatial_order: int = 2,                                                                                                  # Spatial Taylor reconstruction order (2 or 4).
               linear_solver: str = "spsolve",                                                                                          # Linear solver ('spsolve', 'cg', 'bicgstab', 'gmres', 'amg').
               preconditioner: Optional[str] = None,                                                                                    # Preconditioner ('none', 'jacobi', 'ilu', 'amg').
               tol: float = 1e-10,                                                                                                      # Relative residual tolerance for iterative solvers.
               max_iter: Optional[int] = None,                                                                                          # Maximum iterations for Krylov/AMG solvers.
               amg_backend: str = "auto",                                                                                               # AMG backend ('auto', 'pyamg', 'native').
               stats: Optional[Dict[str, Any]] = None) -> Tuple[np.ndarray, np.ndarray, bool]:                                          # Optional mutable dict for solver diagnostics.
    """
    solve_cuda
    GPU backend for Stationary PDE solver (cuSOLVER direct LU, preconditioned Krylov, or VRAM AMG).

    Input:
        p               m x 3           ndarray         Point cloud coordinate array [x, y, flag].
        phi             1 or m          Union           Boundary condition (Dirichlet values).
        f               1 or m          Union           Right-hand side source term.
        operator        5, 6, 14 or 15  ndarray         Differential operator coefficients.
        upwind          1               bool            Enable direction-dependent upwind stencils.
        vec             m x nvec        Optional        Pre-computed neighbor indices.
        nvec            1               int             Maximum number of neighbors per node.
        verbose         1               bool            Enable detailed runtime logging.
        bc_types        m               Optional        Boundary node classification flags.
        normals         m x 2           Optional        Unit outward boundary normals.
        neumann_val     1 or m          Optional        Neumann boundary condition values.
        weight_kernel   1               str             Radial weight kernel for GFD stencils (default: 'unweighted').
        spatial_order   1               int             Spatial Taylor reconstruction order (2 or 4, default: 2).
        linear_solver   1               str             Linear solver ('spsolve', 'cg', 'bicgstab', 'gmres', 'amg').
        preconditioner  1               Optional[str]   Preconditioner ('none', 'jacobi', 'ilu', 'amg').
        tol             1               float           Iterative solver relative tolerance (default: 1e-10).
        max_iter        1               Optional[int]   Maximum Krylov/AMG iterations (default: auto).
        amg_backend     1               str             AMG backend ('auto', 'pyamg', 'native').
        stats           1               Optional[dict]  Optional output dict populated with iteration telemetry.

    Output:
        u               m               ndarray         Computed steady-state solution vector.
        p               m x 3           ndarray         Point cloud coordinate array.
        flag            1               bool            Execution success and convergence flag.
    """
    
    # 1. Dependency validation and hardware preparation
    try:                                                                                                                                # Import CuPy libraries.
        import cupy as cp                                                                                                               # Core CuPy arrays.
        from cupyx.scipy.sparse import csr_matrix as cp_csr_matrix                                                                      # Sparse CuPy matrix.
        from cupyx.scipy.sparse.linalg import spsolve as cp_spsolve                                                                     # Direct solver.
    except ImportError:                                                                                                                 # Catch missing dependency.
        raise ImportError("CuPy is not installed. Please install it with 'pip install mGFD[gpu]' to use device='cuda'.")                # Raise clear error.

    # 2. Variable initialization and boundary classification
    m = len(p[:, 0])                                                                                                                    # Total nodes.
    if verbose:                                                                                                                         # Verbosity.
        logger.info(f"Solving Stationary problem for {m} nodes on CUDA...")                                                             # Progress info.

    u_ap                                                   = np.zeros(m, dtype=np.float64)                                              # Solution buffer init.
    boun_n, inne_n, has_neumann, is_diri, is_neu, is_inner = classify_nodes(p, bc_types)                                                # Classify interior/Dirichlet/Neumann nodes.

    # 3. Dirichlet boundary condition evaluation
    evaluate_stationary_dirichlet(p, is_diri, phi, u_ap)                                                                                # Assign stationary Dirichlet boundary values.

    # 4. Spatial neighborhood resolution and operator-split sparse assembly on CPU
    L      = operator                                                                                                                   # Full operator passed to Gammas.
    K, vec = Gammas.assemble_operator_matrix(                                                                                           # Assemble operator (split upwind when mixed).
        p, L, nvec, vec=vec, upwind=upwind, vel_sign=1.0, bc_types=bc_types, normals=normals,                                           # Stationary velocity sign +1, BCs, normals.
        weight_kernel=weight_kernel, spatial_order=spatial_order,                                                                       # Forward weight kernel and spatial order.
    )                                                                                                                                   # Retrieve assembled CSR matrix and neighbors.
    R      = Gammas.RHS(p, boun_n, inne_n, phi, f, bc_types=bc_types, neumann_val=neumann_val)                                          # RHS on CPU.

    # 5. Pure Neumann gauge fixing (nullspace constraint)
    K, R   = apply_pure_neumann_gauge(K, R, has_neumann, is_diri, verbose=verbose, log=logger)                                          # Pin u(p_0) = 0 on pure Neumann problems.
    
    # 8. GPU transfer and sparse linear solve (direct cuSOLVER, preconditioned Krylov, or VRAM AMG)
    solver_name = _parse_linear_solver(linear_solver)                                                                                   # Normalize linear solver identifier.
    if solver_name == "spsolve":                                                                                                        # Direct cuSOLVER sparse LU path.
        K_gpu     = cp_csr_matrix(K)                                                                                                    # Transfer matrix to GPU.
        R_gpu     = cp.asarray(R)                                                                                                       # Transfer vector to GPU.
        un_gpu    = cp_spsolve(K_gpu, R_gpu)                                                                                            # CuPy direct spsolve.
        un        = un_gpu.get()                                                                                                        # Pull from GPU.
        converged = True                                                                                                                # Direct solve converged.
        n_iters   = 1                                                                                                                   # Single direct factorization.
    else:                                                                                                                               # GPU preconditioned Krylov / VRAM AMG path.
        lin_solver = LinearSystemSolver(                                                                                                # Build GPU iterative / AMG solver in VRAM.
            K, method=solver_name, preconditioner=preconditioner, device="cuda",                                                        # Pass matrix, method, preconditioner, device.
            tol=tol, max_iter=max_iter, amg_backend=amg_backend, verbose=verbose,                                                       # Pass tolerances and AMG backend.
        )                                                                                                                               # Initialized GPU linear solver.
        un, converged, n_iters = lin_solver.solve(R)                                                                                    # Execute VRAM-resident iterative solve.
        cp.get_default_memory_pool().free_all_blocks()                                                                                  # Release temporary VRAM blocks.

    if stats is not None:                                                                                                               # Record solver telemetry when requested.
        stats["iterations"] = int(n_iters)                                                                                              # Store iteration count.

    if has_neumann:                                                                                                                     # If Neumann boundaries present.
        u_ap[is_inner | is_neu] = un[is_inner | is_neu]                                                                                 # Unpack solution to interior and Neumann nodes.
    else:                                                                                                                               # Standard Dirichlet branch.
        u_ap[inne_n] = un[inne_n]                                                                                                       # Unpack to interior.
    
    if verbose: logger.info("\tCUDA Solver finished successfully.")                                                                     # Success.
    
    return u_ap, vec, converged                                                                                                         # Return core data.
