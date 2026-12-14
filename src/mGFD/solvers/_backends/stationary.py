"""
Stationary Backend - Unified CPU/CUDA Solver for Elliptic/Stationary PDEs

Overview:
    Unified CPU and CUDA execution routine for stationary PDEs (L u = f) using direct sparse LU,
    preconditioned Krylov (PCG, BiCGSTAB, GMRES), or Algebraic Multigrid (NativeAMG / PyAMG).

Public API:
    solve_stationary            Execute stationary PDE solve on CPU or CUDA.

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

import logging
from typing import Any, Dict, Optional, Tuple

import numpy as np
from scipy.sparse.linalg import spsolve

import mGFD.spatial.gammas as Gammas
from mGFD.solvers._backends._common import (
    LinearSolverConfig,
    apply_pure_neumann_gauge,
    classify_nodes,
    evaluate_stationary_dirichlet,
    import_cupy,
)
from mGFD.solvers.linear_solvers import LinearSystemSolver, _parse_linear_solver

logger = logging.getLogger(__name__)


def solve_stationary(
    p: np.ndarray,
    phi: Any,
    source: Any,
    operator: np.ndarray,
    upwind: bool,
    vec: Optional[np.ndarray],
    nvec: int,
    cfg: LinearSolverConfig,
    bc_types: Optional[np.ndarray] = None,
    normals: Optional[np.ndarray] = None,
    neumann_val: Optional[Any] = None,
    spatial_order: int = 2,
    stats: Optional[Dict[str, Any]] = None,
) -> Tuple[np.ndarray, np.ndarray, bool]:
    """
    solve_stationary
    Assemble and solve the stationary PDE system K u = R on CPU or CUDA.
    """
    is_cuda = cfg.device == "cuda"
    cp = cp_csr_matrix = cp_spsolve = None
    if is_cuda:
        cp, cp_csr_matrix, cp_spsolve, _, _ = import_cupy()

    m = int(p.shape[0])
    if cfg.verbose:
        logger.info(f"Solving Stationary problem for {m} nodes on {cfg.device.upper()}...")

    # 1. Classify nodes, assign Dirichlet values, and assemble K u = R
    u_ap = np.zeros(m, dtype=np.float64)
    boun_n, inne_n, has_neumann, is_diri, is_neu, is_inner = classify_nodes(p, bc_types)
    evaluate_stationary_dirichlet(p, is_diri, phi, u_ap)

    use_ghost = has_neumann and (normals is not None) and Gammas.supports_ghost_neumann(operator)
    K, vec = Gammas.assemble_operator_matrix(
        p,
        operator,
        nvec,
        vec=vec,
        upwind=upwind,
        vel_sign=1.0,
        bc_types=None if use_ghost else bc_types,
        normals=None if use_ghost else normals,
        spatial_order=spatial_order,
    )
    c_neu = np.zeros(m, dtype=np.float64)
    is_ghost_pde = np.zeros(m, dtype=bool)
    if use_ghost:
        K, c_neu, is_ghost_pde = Gammas.apply_ghost_neumann(
            K,
            p,
            vec,
            operator,
            bc_types,
            normals,
            spatial_order=spatial_order,
            upwind=upwind,
        )

    R = Gammas.RHS(p, boun_n, inne_n, phi, source, bc_types=bc_types, neumann_val=neumann_val)
    if np.any(is_ghost_pde):
        # Ghost-eliminated rows satisfy K_eff u + c_neu g_N = f  =>  K_eff u = f - c_neu g_N.
        g_n_ghost = R[is_ghost_pde].copy()
        f_ghost = np.zeros(m, dtype=np.float64)
        Gammas._assign_rhs_segment(f_ghost, is_ghost_pde, p, source)
        R[is_ghost_pde] = f_ghost[is_ghost_pde] - c_neu[is_ghost_pde] * g_n_ghost

    K, R = apply_pure_neumann_gauge(K, R, has_neumann, is_diri, verbose=cfg.verbose, log=logger)

    # 2. Solve K u = R via direct sparse LU, preconditioned Krylov, or AMG
    solver_name = _parse_linear_solver(cfg.method)
    if solver_name == "spsolve":
        if is_cuda:
            assert cp is not None and cp_csr_matrix is not None and cp_spsolve is not None
            un = cp_spsolve(cp_csr_matrix(K), cp.asarray(R)).get()
        else:
            un = spsolve(K, R)
        converged, n_iters = True, 1
    else:
        lin_solver = LinearSystemSolver(
            K,
            method=solver_name,
            preconditioner=cfg.preconditioner,
            device=cfg.device,
            tol=cfg.tol,
            max_iter=cfg.max_iter,
            amg_backend=cfg.amg_backend,
            verbose=cfg.verbose,
        )
        un, converged, n_iters = lin_solver.solve(R)
        if is_cuda and cp is not None:
            cp.get_default_memory_pool().free_all_blocks()

    if stats is not None:
        stats["iterations"] = int(n_iters)

    active = (is_inner | is_neu) if has_neumann else inne_n
    u_ap[active] = un[active]

    if cfg.verbose:
        logger.info(f"\t{cfg.device.upper()} Solver finished successfully.")
    return u_ap, vec, converged
