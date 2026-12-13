"""
TimeDerivative2 Backend - Unified CPU/CUDA Solver for Hyperbolic PDEs

Overview:
    Unified CPU and CUDA execution routine for second-order transient PDEs (u_tt + eta u_t = L u + F)
    using explicit leapfrog or exact Hilber-Hughes-Taylor (HHT-alpha) / Newmark-beta integration
    with pre-factorized LU, Krylov, or Algebraic Multigrid solvers.

Public API:
    solve_time_derivative2      Execute second-order transient PDE solve on CPU or CUDA.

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


def solve_time_derivative2(
    p: np.ndarray,
    g: Any,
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
    damping: float = 0.0,
    alpha: float = 0.0,
    symmetric: bool = True,
    bc_types: Optional[np.ndarray] = None,
    normals: Optional[np.ndarray] = None,
    neumann_val: Optional[Any] = None,
    spatial_order: int = 2,
    stats: Optional[Dict[str, Any]] = None,
) -> Tuple[np.ndarray, np.ndarray, bool]:
    """
    solve_time_derivative2
    Integrate u_tt + eta u_t = L u + F over t_span on CPU or CUDA via explicit leapfrog or exact
    Hilber-Hughes-Taylor (HHT-alpha) / Newmark-beta time stepping.
    """
    is_cuda = cfg.device == "cuda"
    cp = cp_csr_matrix = None
    if is_cuda:
        cp, cp_csr_matrix, _, _, _ = import_cupy()

    m = int(p.shape[0])
    if cfg.verbose:
        logger.info(
            f"Solving Hyperbolic problem ({t} steps) for {m} nodes on {cfg.device.upper()}..."
        )

    # 1. Time grid, node masks, initial state/velocity, boundary histories, and source forcing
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
    g_eval = evaluate_nodal_field(g, p, float(T[0]), coef, allow_2d_col0=False, name="g")
    F_mat = evaluate_space_time_field(source, p, T, coef) if source is not None else None

    # 2. Assemble spatial operator K_spatial (with optional conservative interior symmetrization)
    L = np.asarray(operator, dtype=float).flatten()
    use_sym = symmetric and (spatial_order == 2) and (L[0] == 0.0 and L[1] == 0.0)
    K_spatial, vec = Gammas.assemble_operator_matrix(
        p,
        L,
        nvec,
        vec=vec,
        upwind=upwind,
        vel_sign=-1.0,
        symmetric=use_sym,
        bc_types=bc_types,
        normals=normals,
        spatial_order=spatial_order,
    )
    K_sp_csr = K_spatial.tocsr()
    K = (dt**2) * K_spatial

    # 3. Map active arrays and operators onto CPU (NumPy) or CUDA (CuPy VRAM)
    xp = cp if (is_cuda and cp is not None) else np
    to_arr = xp.asarray
    to_csr = cp_csr_matrix if (is_cuda and cp_csr_matrix is not None) else (lambda M: M.tocsr())
    u_dev = to_arr(u_ap)
    F_dev = to_arr(F_mat) if F_mat is not None else None
    g_N_dev = to_arr(g_N_mat) if has_neumann else None
    inne_dev = to_arr(inne_idx)
    diri_dev = to_arr(diri_idx)
    neu_dev = to_arr(neu_idx)
    boun_dev = to_arr(~is_inner)

    damp_scale = damping * dt
    all_converged = True
    total_iters = 0

    # 4. Time integration loop (shared across CPU and CUDA)
    if not implicit:
        # Explicit central-difference leapfrog with Taylor half-step startup at k = 1
        K2_dev = to_csr(eye(m) + 0.5 * K)
        K4_dev = to_csr((2.0 - damp_scale) * eye(m) + K)
        K_prev_dev = to_csr((damp_scale - 1.0) * eye(m))
        g_dev = to_arr(g_eval)

        for k in range(1, t):
            if k == 1:
                un = K2_dev.dot(u_dev[:, 0]) + dt * g_dev
                if F_dev is not None:
                    un[inne_dev] = un[inne_dev] + (0.5 * dt**2) * F_dev[inne_dev, 0]
            else:
                un = K4_dev.dot(u_dev[:, k - 1]) + K_prev_dev.dot(u_dev[:, k - 2])
                if F_dev is not None:
                    un[inne_dev] = un[inne_dev] + (dt**2) * F_dev[inne_dev, k - 1]
            u_dev[inne_dev, k] = un[inne_dev]
            if len(neu_idx) > 0:
                u_curr = cp.asnumpy(u_dev[:, k]) if (is_cuda and cp is not None) else u_dev[:, k]
                enforce_explicit_neumann(u_curr, K_sp_csr, neu_idx, g_N_mat[:, k])
                if is_cuda and cp is not None:
                    u_dev[:, k] = cp.asarray(u_curr)
    else:
        # Exact Hilber-Hughes-Taylor HHT-alpha / Newmark-beta predictor-corrector.
        # Stiffness and forcing coefficients sum to (1 + alpha) - alpha = 1 so wave speed
        # remains invariant across alpha in [-1/3, 0] (alpha = 0 gives trapezoidal Newmark).
        gamma_n = (0.5 - alpha) if alpha != 0.0 else 0.5
        beta_n = (0.25 * (1.0 - alpha) ** 2) if alpha != 0.0 else lam
        beta_ef = max(float(beta_n), 1e-12)
        c_lhs = 1.0 + (1.0 + alpha) * gamma_n * damp_scale
        b_dt2 = beta_ef * (dt**2)

        Id_inner = diags(is_inner.astype(float))
        Id_diri = diags(is_diri.astype(float))
        Id_neu = diags(is_neu.astype(float))
        A = (
            Id_inner @ (c_lhs * eye(m) - beta_ef * (1.0 + alpha) * K) + Id_diri + Id_neu @ K_spatial
        ).tocsr()
        K_sp_dev = to_csr(K_spatial)
        step_solve = make_step_solver(A, cfg)

        # Initialize velocity v_0 and PDE-consistent acceleration a_0 = K_sp u_0 - eta v_0 + F_0
        v_curr = to_arr(g_eval.copy())
        a_curr = K_sp_dev.dot(u_dev[:, 0]) - damping * v_curr
        if F_dev is not None:
            a_curr = a_curr + F_dev[:, 0]
        a_curr[boun_dev] = 0.0
        x_prev = u_dev[:, 0].copy()

        for k in range(1, t):
            # Newmark kinematic predictors for displacement and velocity
            u_prev = u_dev[:, k - 1]
            u_pred = u_prev + dt * v_curr + (0.5 - beta_ef) * (dt**2) * a_curr
            v_pred = v_curr + (1.0 - gamma_n) * dt * a_curr

            # Assemble HHT-alpha right-hand side combining inertial, damping, stiffness, and forcing
            RHS = xp.zeros(m, dtype=xp.float64)
            rhs_in = c_lhs * u_pred[inne_dev]
            if damping != 0.0:
                rhs_in = rhs_in + b_dt2 * (
                    alpha * damping * v_curr[inne_dev] - (1.0 + alpha) * damping * v_pred[inne_dev]
                )
            if alpha != 0.0:
                rhs_in = rhs_in - (b_dt2 * alpha) * K_sp_dev.dot(u_prev)[inne_dev]
            if F_dev is not None:
                rhs_in = rhs_in + b_dt2 * (
                    (1.0 + alpha) * F_dev[inne_dev, k] - alpha * F_dev[inne_dev, k - 1]
                )
            RHS[inne_dev] = rhs_in

            if len(diri_idx) > 0:
                RHS[diri_dev] = u_dev[diri_dev, k]
            if g_N_dev is not None and len(neu_idx) > 0:
                RHS[neu_dev] = g_N_dev[neu_dev, k]

            x_prev, step_ok, n_it = step_solve(RHS, x_prev)
            u_dev[:, k] = x_prev
            all_converged = all_converged and step_ok
            total_iters += n_it

            # Correct acceleration and velocity from the newly solved displacement
            a_new = xp.zeros(m, dtype=xp.float64)
            a_new[inne_dev] = (x_prev[inne_dev] - u_pred[inne_dev]) / b_dt2
            v_new = v_pred + gamma_n * dt * a_new
            v_new[boun_dev] = (x_prev[boun_dev] - u_prev[boun_dev]) / dt
            v_curr, a_curr = v_new, a_new

    if stats is not None:
        stats["iterations"] = int(total_iters)

    if is_cuda and cp is not None:
        u_ap = cp.asnumpy(u_dev)
        cp.get_default_memory_pool().free_all_blocks()

    if cfg.verbose:
        logger.info(f"\t{cfg.device.upper()} Solver finished successfully.")
    return u_ap, vec, all_converged
