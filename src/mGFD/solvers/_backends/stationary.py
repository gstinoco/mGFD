"""
mGFD.solvers._backends.stationary - Unified CPU/CUDA Backend for Stationary PDEs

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
import warnings
from typing import Any, Dict, Optional, Tuple

import numpy as np
from scipy.sparse.linalg import spsolve

import mGFD.spatial.gammas as Gammas
from mGFD.solvers._backends._common import (
    LinearSolverConfig,
    apply_pure_neumann_gauge,
    classify_nodes,
    evaluate_stationary_dirichlet,
    has_constant_nullspace,
    import_cupy,
)
from mGFD.solvers.linear_solvers import LinearSystemSolver, _parse_linear_solver

logger = logging.getLogger(__name__)


def _compute_dirichlet_reduced_residual(A: Any, u: np.ndarray, b: np.ndarray) -> float:
    """
    Compute relative residual on the Dirichlet-reduced active block of ``A u = b``.

    Canonicalizes a private CSR copy (summing duplicates and dropping explicit zeros)
    before identifying exact identity Dirichlet rows ``u_i = b_i``.
    """
    A_csr = A.tocsr().astype(np.float64, copy=True)
    A_csr.sum_duplicates()
    A_csr.eliminate_zeros()
    nnz_row = np.diff(A_csr.indptr)
    diag_full = np.asarray(A_csr.diagonal(), dtype=np.float64)
    is_diri = (nnz_row == 1) & (np.abs(diag_full - 1.0) < 1e-13)
    active_mask = ~is_diri
    if not np.any(active_mask):
        return 0.0
    b_act = b[active_mask]
    if np.any(is_diri):
        b_act = b_act - A_csr[active_mask][:, is_diri] @ b[is_diri]
    A_act = A_csr[active_mask][:, active_mask]
    r_act = A_act @ u[active_mask] - b_act
    return float(np.linalg.norm(r_act) / max(float(np.linalg.norm(b_act)), 1e-30))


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
    Assemble and solve the stationary PDE system ``K u = R`` on CPU or CUDA.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    phi : callable, float, or ndarray of float, shape (m,)
        Dirichlet boundary specification.
    source : callable, float, ndarray of float, shape (m,), or None
        Right-hand side forcing field.
    operator : ndarray of float, shape (5,), (6,), (14,), or (15,)
        Differential operator coefficient vector (5, 6, 14, or 15 entries).
    upwind : bool
        Enable operator-split upwind stencils for first-order advection.
    vec : ndarray of int, shape (m, nvec), optional
        Precomputed neighbor matrix.
    nvec : int
        Target number of neighbors per node.
    cfg : LinearSolverConfig
        Linear solver, preconditioner, device, and tolerance settings.
    bc_types : ndarray of int, shape (m,), optional
        Per-node boundary classification (``0`` interior, ``1`` Dirichlet, ``2`` Neumann).
    normals : ndarray of float, shape (m, 2), optional
        Outward unit normal vectors for Neumann nodes.
    neumann_val : callable, float, or ndarray of float, shape (m,), optional
        Prescribed Neumann normal flux values.
    spatial_order : {2, 4}, default=2
        Spatial Taylor reconstruction order.
    stats : dict, optional
        Mutable dictionary populated with solver telemetry (such as ``iterations``).

    Returns
    -------
    u_ap : ndarray of float, shape (m,)
        Computed stationary nodal solution.
    vec : ndarray of int, shape (m, nvec)
        Neighbor matrix used during assembly.
    converged : bool
        ``True`` if the linear solve converged within tolerance.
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
    stencil_diag: Dict[str, Any] = {}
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
        diagnostics=stencil_diag,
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

    K_orig = K
    R_orig = R.copy()
    gauge_pinned = (
        has_neumann and (not np.any(is_diri)) and has_constant_nullspace(K_orig, operator=operator)
    )
    K, R = apply_pure_neumann_gauge(
        K, R, has_neumann, is_diri, verbose=cfg.verbose, log=logger, operator=operator
    )

    # 2. Solve K u = R via direct sparse LU, preconditioned Krylov, or AMG
    solver_name = _parse_linear_solver(cfg.method)
    eff_method = solver_name
    eff_precond = "none" if solver_name == "spsolve" else str(cfg.preconditioner)
    amg_engine: Optional[str] = None
    cuda_graph_captured = False
    cuda_graph_replays = 0
    max_coarse_size: Optional[int] = None
    reduced_rel_res: Optional[float] = None
    cuda_pool_peak_bytes: Optional[int] = None
    cuda_pool_used_bytes: Optional[int] = None

    if solver_name == "spsolve":
        if is_cuda:
            assert cp is not None and cp_csr_matrix is not None and cp_spsolve is not None
            un = cp_spsolve(cp_csr_matrix(K), cp.asarray(R)).get()
            pool = cp.get_default_memory_pool()
            cuda_pool_peak_bytes = int(pool.total_bytes())
            cuda_pool_used_bytes = int(pool.used_bytes())
        else:
            un = spsolve(K, R)
        n_iters = 1
        un_arr = np.asarray(un, dtype=np.float64)
        res_vec = K_orig @ un_arr - R_orig
        r_norm = max(float(np.linalg.norm(R_orig)), 1e-30)
        orig_rel_res = float(np.linalg.norm(res_vec) / r_norm)
        pinned_rel_res = float(
            np.linalg.norm(K @ un_arr - R) / max(float(np.linalg.norm(R)), 1e-30)
        )
        reduced_rel_res = _compute_dirichlet_reduced_residual(K, un_arr, R)
        converged = bool(
            np.all(np.isfinite(un_arr)) and (pinned_rel_res <= max(cfg.tol * 1e3, 1e-6))
        )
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
        un_arr = np.asarray(un, dtype=np.float64)
        eff_method = getattr(lin_solver, "effective_method", solver_name)
        eff_precond = getattr(lin_solver, "effective_preconditioner", str(cfg.preconditioner))
        amg_engine = getattr(lin_solver, "amg_engine", None)
        cuda_graph_captured = bool(getattr(lin_solver, "cuda_graph_captured", False))
        cuda_graph_replays = int(getattr(lin_solver, "cuda_graph_replays", 0))
        max_coarse_size = getattr(lin_solver, "max_coarse_size", None)
        reduced_rel_res = getattr(lin_solver, "last_reduced_residual", None)
        res_vec = K_orig @ un_arr - R_orig
        r_norm = max(float(np.linalg.norm(R_orig)), 1e-30)
        orig_rel_res = float(np.linalg.norm(res_vec) / r_norm)
        pinned_rel_res = float(
            np.linalg.norm(K @ un_arr - R) / max(float(np.linalg.norm(R)), 1e-30)
        )
        if is_cuda and cp is not None:
            pool = cp.get_default_memory_pool()
            cuda_pool_peak_bytes = int(pool.total_bytes())
            cuda_pool_used_bytes = int(pool.used_bytes())
            pool.free_all_blocks()

    compat_tol = max(float(cfg.tol) * 1e4, 1e-4)
    is_compatible = True
    gauge_row0_res: Optional[float] = None
    if gauge_pinned:
        gauge_row0_res = float(abs(res_vec[0]) / r_norm)
        is_compatible = bool(orig_rel_res <= compat_tol)
        if not is_compatible:
            warnings.warn(
                f"Pure-Neumann system appears incompatible: original relative residual "
                f"{orig_rel_res:.3e} (pinned row-0 residual {gauge_row0_res:.3e}) exceeds "
                f"compatibility tolerance {compat_tol:.1e}.",
                RuntimeWarning,
                stacklevel=2,
            )

    # 3. Record solver telemetry and write active nodal values into u_ap
    if stats is not None:
        stats["iterations"] = int(n_iters)
        stats["residual"] = orig_rel_res
        stats["pinned_residual"] = pinned_rel_res
        stats["reduced_residual"] = reduced_rel_res
        stats["compatible"] = is_compatible
        stats["compatibility_tolerance"] = compat_tol
        stats["gauge_pinned"] = bool(gauge_pinned)
        if gauge_row0_res is not None:
            stats["gauge_row0_residual"] = gauge_row0_res
        stats["effective_linear_solver"] = eff_method
        stats["effective_preconditioner"] = eff_precond
        stats["amg_engine"] = amg_engine
        stats["stencil_degree_counts"] = stencil_diag.get("degree_counts", {})
        stats["stencil_expanded_nodes"] = stencil_diag.get("expanded_nodes", 0)
        stats["weight_expanded_nodes"] = stencil_diag.get("weight_expanded_nodes", 0)
        if "max_scaled_weight_norm" in stencil_diag:
            stats["max_scaled_weight_norm"] = stencil_diag["max_scaled_weight_norm"]
        if "max_normalized_weight_norm" in stencil_diag:
            stats["max_normalized_weight_norm"] = stencil_diag["max_normalized_weight_norm"]
        if "max_scaled_weight_node" in stencil_diag:
            stats["max_scaled_weight_node"] = stencil_diag["max_scaled_weight_node"]
        stats["cuda_graph_captured"] = cuda_graph_captured
        stats["cuda_graph_replays"] = cuda_graph_replays
        stats["max_coarse_size"] = max_coarse_size
        if cuda_pool_peak_bytes is not None:
            stats["cuda_pool_peak_bytes"] = cuda_pool_peak_bytes
            stats["cuda_pool_used_bytes"] = cuda_pool_used_bytes

    active = (is_inner | is_neu) if has_neumann else inne_n
    u_ap[active] = un_arr[active]

    if cfg.verbose:
        logger.info(f"\t{cfg.device.upper()} Solver finished successfully.")
    return u_ap, vec, converged
