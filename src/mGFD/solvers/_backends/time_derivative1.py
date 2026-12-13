"""
TimeDerivative1 Backend - Unified CPU/CUDA Solver for Parabolic PDEs

Overview:
    Unified CPU and CUDA execution routine for first-order transient PDEs (u_t = L u + F) using
    explicit Euler or the implicit theta-method with pre-factorized LU, Krylov, or AMG solvers.

Public API:
    solve_time_derivative1      Execute first-order transient PDE solve on CPU or CUDA.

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

import logging
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.sparse import diags, eye

import mGFD.spatial.gammas as Gammas
from mGFD.solvers._backends._common import (
    LinearSolverConfig,
    classify_nodes,
    enforce_explicit_neumann,
    evaluate_nodal_field,
    evaluate_space_time_field,
    import_cupy,
    make_step_solver,
)

logger = logging.getLogger(__name__)


def solve_time_derivative1(
    p: np.ndarray,
    t: int,
    coef: List[float],
    operator: np.ndarray,
    upwind: bool,
    vec: Optional[np.ndarray],
    nvec: int,
    implicit: bool,
    lam: float,
    cfg: LinearSolverConfig,
    ic: Optional[Any] = None,
    bc: Optional[Any] = None,
    source: Optional[Any] = None,
    t_span: Tuple[float, float] = (0.0, 1.0),
    bc_types: Optional[np.ndarray] = None,
    normals: Optional[np.ndarray] = None,
    neumann_val: Optional[Any] = None,
    spatial_order: int = 2,
    stats: Optional[Dict[str, Any]] = None,
) -> Tuple[np.ndarray, np.ndarray, bool]:
    """
    solve_time_derivative1
    Integrate u_t = L u + F over t_span on CPU or CUDA via explicit Euler or implicit theta-method.
    """
    is_cuda = cfg.device == "cuda"
    cp = cp_csr_matrix = None
    if is_cuda:
        cp, cp_csr_matrix, _, _, _ = import_cupy()

    m = int(p.shape[0])
    if cfg.verbose:
        logger.info(
            f"Solving Transient problem ({t} steps) for {m} nodes on {cfg.device.upper()}..."
        )

    # 1. Time grid, node masks, initial state, boundary histories, and source forcing
    T = np.linspace(t_span[0], t_span[1], t)
    dt = float(T[1] - T[0])
    u_ap = np.zeros((m, t), dtype=np.float64)
    _, _, has_neumann, is_diri, is_neu, is_inner = classify_nodes(p, bc_types)

    inne_idx = np.where(is_inner)[0]
    diri_idx = np.where(is_diri)[0]
    neu_idx = np.where(is_neu)[0]

    u_ap[:, 0] = evaluate_nodal_field(ic, p, float(T[0]), coef, name="ic")
    if len(diri_idx) > 0 and bc is not None and t > 1:
        u_ap[is_diri, 1:] = evaluate_space_time_field(
            bc,
            p,
            T,
            coef,
            mask=is_diri,
            t_start_idx=1,
            strict_array=True,
            name="bc",
        )

    g_N_mat = np.zeros((m, t), dtype=np.float64)
    if has_neumann and neumann_val is not None:
        g_N_mat[is_neu, :] = evaluate_space_time_field(
            neumann_val, p, T, coef, mask=is_neu, normals=normals
        )
    F_mat = evaluate_space_time_field(source, p, T, coef) if source is not None else None

    # 2. Assemble spatial operator K_spatial and scale by dt
    K_spatial, vec = Gammas.assemble_operator_matrix(
        p,
        operator.flatten(),
        nvec,
        vec=vec,
        upwind=upwind,
        vel_sign=-1.0,
        bc_types=bc_types,
        normals=normals,
        spatial_order=spatial_order,
    )
    K_sp_csr = K_spatial.tocsr()
    K = dt * K_spatial

    # 3. Map active arrays and operators onto CPU (NumPy) or CUDA (CuPy VRAM)
    to_arr = cp.asarray if (is_cuda and cp is not None) else np.asarray
    to_csr = cp_csr_matrix if (is_cuda and cp_csr_matrix is not None) else (lambda M: M.tocsr())
    u_dev = to_arr(u_ap)
    F_dev = to_arr(F_mat) if F_mat is not None else None
    g_N_dev = to_arr(g_N_mat) if has_neumann else None
    inne_dev = to_arr(inne_idx)
    diri_dev = to_arr(diri_idx)
    neu_dev = to_arr(neu_idx)

    all_converged = True
    total_iters = 0

    # 4. Time integration loop (shared across CPU and CUDA)
    if not implicit:
        # Explicit Euler: u^{k} = (I + dt K) u^{k-1} + dt F^{k-1}
        K2_dev = to_csr(eye(m) + K)
        for k in range(1, t):
            un = K2_dev.dot(u_dev[:, k - 1])
            if F_dev is not None:
                un[inne_dev] = un[inne_dev] + dt * F_dev[inne_dev, k - 1]
            u_dev[inne_dev, k] = un[inne_dev]
            if len(neu_idx) > 0:
                u_curr = cp.asnumpy(u_dev[:, k]) if (is_cuda and cp is not None) else u_dev[:, k]
                enforce_explicit_neumann(u_curr, K_sp_csr, neu_idx, g_N_mat[:, k])
                if is_cuda and cp is not None:
                    u_dev[:, k] = cp.asarray(u_curr)
    else:
        # Implicit theta-method: (I - theta dt K) u^{k} = (I + (1 - theta) dt K) u^{k-1} + dt F
        # with exact identity rows on Dirichlet boundaries and flux rows on Neumann boundaries.
        Id_inner = diags(is_inner.astype(float))
        Id_diri = diags(is_diri.astype(float))
        Id_neu = diags(is_neu.astype(float))
        A = (Id_inner @ (eye(m) - lam * K) + Id_diri + Id_neu @ K_spatial).tocsr()
        B_dev = to_csr(Id_inner @ (eye(m) + (1.0 - lam) * K))
        step_solve = make_step_solver(A, cfg)
        x_prev = u_dev[:, 0].copy()

        for k in range(1, t):
            RHS = B_dev.dot(x_prev)
            if F_dev is not None:
                RHS[inne_dev] = RHS[inne_dev] + dt * (
                    lam * F_dev[inne_dev, k] + (1.0 - lam) * F_dev[inne_dev, k - 1]
                )
            if len(diri_idx) > 0:
                RHS[diri_dev] = u_dev[diri_dev, k]
            if g_N_dev is not None and len(neu_idx) > 0:
                RHS[neu_dev] = g_N_dev[neu_dev, k]

            x_prev, step_ok, n_it = step_solve(RHS, x_prev)
            u_dev[:, k] = x_prev
            all_converged = all_converged and step_ok
            total_iters += n_it

    if stats is not None:
        stats["iterations"] = int(total_iters)

    if is_cuda and cp is not None:
        u_ap = cp.asnumpy(u_dev)
        cp.get_default_memory_pool().free_all_blocks()

    if cfg.verbose:
        logger.info(f"\t{cfg.device.upper()} Solver finished successfully.")
    return u_ap, vec, all_converged
