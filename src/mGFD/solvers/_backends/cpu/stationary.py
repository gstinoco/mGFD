"""
Stationary - CPU Backend for Stationary PDEs

Overview:
    CPU implementation for solving stationary PDEs using SciPy sparse solvers (SuperLU direct solver).

Public API:
    solve_cpu                   Core CPU execution routine for the stationary solver.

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

from scipy.sparse.linalg import spsolve                                                                                                 # Direct sparse linear solver.
from typing import Any, Callable, Dict, Optional, Tuple, Union                                                                          # Type hinting.

import mGFD.spatial.gammas as Gammas                                                                                                    # Gammas calculation and sparse matrix builder.
from mGFD.solvers._backends._common import (                                                                                            # Shared node classification & gauge helpers.
    apply_pure_neumann_gauge,                                                                                                           # Pure Neumann nullspace gauge pinning.
    classify_nodes,                                                                                                                     # Interior/Dirichlet/Neumann masks.
    evaluate_stationary_dirichlet,                                                                                                      # Stationary Dirichlet boundary evaluation.
)                                                                                                                                       # End shared backend imports.
from mGFD.solvers.linear_solvers import LinearSystemSolver, _parse_linear_solver                                                        # Iterative Krylov & AMG solvers.

logger = logging.getLogger(__name__)                                                                                                    # Module level logger.

def solve_cpu(p: np.ndarray,                                                                                                            # Function definition.
              phi: Union[Callable, np.ndarray, float, int],                                                                             # Execute statement.
              f: Union[Callable, np.ndarray, float, int],                                                                               # Execute statement.
              operator: np.ndarray,                                                                                                     # Execute statement.
              upwind: bool,                                                                                                             # Execute statement.
              vec: Optional[np.ndarray],                                                                                                # Execute statement.
              nvec: int,                                                                                                                # Execute statement.
              verbose: bool = True,                                                                                                     # Assign verbose: bool.
              bc_types: Optional[np.ndarray] = None,                                                                                    # Boundary condition classification.
              normals: Optional[np.ndarray] = None,                                                                                     # Unit outward normal vectors.
              neumann_val: Optional[Union[Callable, np.ndarray, float, int]] = None,                                                    # Neumann boundary flux values.
              weight_kernel: str = "unweighted",                                                                                        # Radial weight kernel name.
              spatial_order: int = 2,                                                                                                   # Spatial Taylor reconstruction order (2 or 4).
              linear_solver: str = "spsolve",                                                                                           # Linear solver ('spsolve', 'cg', 'bicgstab', 'gmres', 'amg').
              preconditioner: Optional[str] = None,                                                                                     # Preconditioner ('none', 'jacobi', 'ilu', 'amg').
              tol: float = 1e-10,                                                                                                       # Relative residual tolerance for iterative solvers.
              max_iter: Optional[int] = None,                                                                                           # Maximum iterations for Krylov/AMG solvers.
              amg_backend: str = "auto",                                                                                                # AMG backend ('auto', 'pyamg', 'native').
              stats: Optional[Dict[str, Any]] = None) -> Tuple[np.ndarray, np.ndarray, bool]:                                           # Optional mutable dict for solver diagnostics.
    """
    solve_cpu
    CPU backend execution routine for Stationary solver (direct sparse LU, preconditioned Krylov, or AMG).

    Input:
        p           m x 3           ndarray         Point cloud array [x, y, flag].
        phi                         Union           Boundary condition function, array, or scalar (Dirichlet).
        f                           Union           Right-hand side forcing function, array, or scalar.
        operator    5, 6, 14 or 15  ndarray         Differential operator coefficients [D, E, A, B, C(, F)] or 14/15-term.
        upwind                      bool            If True, uses upwind neighbor stencil.
        vec         m x nvec        ndarray         Cached neighbor matrix (optional).
        nvec                        int             Maximum number of neighbors per node.
        verbose                     bool            If True, prints execution logs.
        bc_types    m               ndarray         Optional classification array (0=interior, 1=Dirichlet, 2=Neumann).
        normals     m x 2           ndarray         Optional outward unit normals for boundary nodes.
        neumann_val                 Union           Optional Neumann boundary flux function, array, or scalar.
        weight_kernel               str             Radial weight kernel for GFD stencils (default: 'unweighted').
        spatial_order               int             Spatial Taylor reconstruction order (2 or 4, default: 2).
        linear_solver               str             Linear solver ('spsolve', 'cg', 'bicgstab', 'gmres', 'amg').
        preconditioner              Optional[str]   Preconditioner ('none', 'jacobi', 'ilu', 'amg').
        tol                         float           Iterative solver relative tolerance (default: 1e-10).
        max_iter                    Optional[int]   Maximum Krylov/AMG iterations (default: auto).
        amg_backend                 str             AMG backend ('auto', 'pyamg', 'native').
        stats                       Optional[dict]  Optional output dict populated with iteration telemetry.

    Output:
        u_ap        m               ndarray         Approximate solution evaluated at all nodes.
        vec         m x nvec        ndarray         Computed/cached neighbor matrix.
        converged                   bool            Solver convergence status flag (True for direct solver).
    """
    
    # 1. Variable initialization and boundary classification
    m = len(p[:, 0])                                                                                                                    # Total nodes.
    if verbose:                                                                                                                         # Verbosity.
        logger.info(f"Solving Stationary problem for {m} nodes on CPU...")                                                              # Progress info.

    u_ap                                                      = np.zeros(m, dtype=np.float64)                                           # Solution buffer init.
    boun_n, inne_n, has_neumann, is_diri, is_neu, is_inner    = classify_nodes(p, bc_types)                                             # Classify interior/Dirichlet/Neumann nodes.

    # 2. Dirichlet boundary condition evaluation
    evaluate_stationary_dirichlet(p, is_diri, phi, u_ap)                                                                                # Assign stationary Dirichlet boundary values.

    # 3. Spatial neighborhood resolution and operator-split sparse assembly
    L      = operator                                                                                                                   # Full operator passed to Gammas.
    K, vec = Gammas.assemble_operator_matrix(                                                                                           # Assemble operator (split upwind when mixed).
        p, L, nvec, vec=vec, upwind=upwind, vel_sign=1.0, bc_types=bc_types, normals=normals,                                           # Stationary velocity sign +1, BCs, normals.
        weight_kernel=weight_kernel, spatial_order=spatial_order,                                                                       # Forward weight kernel and spatial order.
    )                                                                                                                                   # Retrieve assembled CSR matrix and neighbors.
    R      = Gammas.RHS(p, boun_n, inne_n, phi, f, bc_types=bc_types, neumann_val=neumann_val)                                          # Right-hand side vector.

    # 4. Pure Neumann gauge fixing (nullspace constraint)
    K, R   = apply_pure_neumann_gauge(K, R, has_neumann, is_diri, verbose=verbose, log=logger)                                          # Pin u(p_0) = 0 on pure Neumann problems.
    
    # 7. Sparse linear system solve (direct LU, preconditioned Krylov, or AMG)
    solver_name = _parse_linear_solver(linear_solver)                                                                                   # Normalize linear solver identifier.
    if solver_name == "spsolve":                                                                                                        # Direct SuperLU factorization path.
        un        = spsolve(K, R)                                                                                                       # SciPy direct spsolve.
        converged = True                                                                                                                # Direct solve converged.
        n_iters   = 1                                                                                                                   # Single direct factorization.
    else:                                                                                                                               # Preconditioned Krylov / AMG path.
        lin_solver = LinearSystemSolver(                                                                                                # Build iterative / AMG solver and preconditioner.
            K, method=solver_name, preconditioner=preconditioner, device="cpu",                                                         # Pass matrix, method, preconditioner, device.
            tol=tol, max_iter=max_iter, amg_backend=amg_backend, verbose=verbose,                                                       # Pass tolerances and AMG backend.
        )                                                                                                                               # Initialized linear solver.
        un, converged, n_iters = lin_solver.solve(R)                                                                                    # Solve K u = R iteratively.

    if stats is not None:                                                                                                               # Record solver telemetry when requested.
        stats["iterations"] = int(n_iters)                                                                                              # Store iteration count.

    if has_neumann:                                                                                                                     # If Neumann boundaries present.
        u_ap[is_inner | is_neu] = un[is_inner | is_neu]                                                                                 # Unpack solution to interior and Neumann nodes.
    else:                                                                                                                               # Standard Dirichlet branch.
        u_ap[inne_n] = un[inne_n]                                                                                                       # Unpack to interior.
    
    if verbose: logger.info("\tCPU Solver finished successfully.")                                                                      # Success.
    
    return u_ap, vec, converged                                                                                                         # Return core data.
