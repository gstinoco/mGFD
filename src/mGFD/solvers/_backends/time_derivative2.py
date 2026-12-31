"""
mGFD.solvers._backends.time_derivative2 - Unified CPU/CUDA Backend for Second-Order Transient PDEs

Overview:
    Unified CPU and CUDA execution routine for second-order transient PDEs
    (u_tt + eta u_t = L u + F) using explicit leapfrog or exact Hilber-Hughes-Taylor
    (HHT-alpha) / Newmark-beta integration with an optional third-order real resolvent
    velocity filter (F_3 = 3R - 3R^2 + R^3) and pre-factorized LU, Krylov, or AMG solvers.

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
from mGFD.solvers.linear_solvers import _parse_linear_solver, _parse_preconditioner
from mGFD.spatial.neighbors import compute_node_spacing

logger = logging.getLogger(__name__)


def _time_deriv4(arr: np.ndarray, dt: float) -> np.ndarray:
    """
    Compute the fourth-order accurate time derivative along axis 1 of ``arr``.

    Parameters
    ----------
    arr : ndarray of float, shape (n_rows, n_t)
        Time-series matrix sampled on a uniform grid with spacing ``dt``.
    dt : float
        Uniform time step size.

    Returns
    -------
    out : ndarray of float, shape (n_rows, n_t)
        Fourth-order finite-difference approximation of ``d(arr)/dt`` along axis 1
        (using lower-order fallbacks when ``n_t < 5``).
    """
    # 1. Handle empty arrays and short histories with lower-order fallbacks
    n_rows, n_t = arr.shape
    if n_rows == 0 or n_t <= 1:
        return np.zeros_like(arr, dtype=np.float64)
    if n_t == 2:
        return np.asarray(np.gradient(arr, dt, axis=1, edge_order=1), dtype=np.float64)
    if n_t < 5:
        return np.asarray(np.gradient(arr, dt, axis=1, edge_order=2), dtype=np.float64)

    # 2. Compute fourth-order interior central differences
    inv_12dt = 1.0 / (12.0 * dt)
    out = np.empty_like(arr, dtype=np.float64)
    out[:, 2:-2] = (-arr[:, 4:] + 8.0 * arr[:, 3:-1] - 8.0 * arr[:, 1:-3] + arr[:, :-4]) * inv_12dt

    # 3. Compute one-sided fourth-order boundary stencils
    out[:, 0] = (
        -25.0 * arr[:, 0] + 48.0 * arr[:, 1] - 36.0 * arr[:, 2] + 16.0 * arr[:, 3] - 3.0 * arr[:, 4]
    ) * inv_12dt
    out[:, 1] = (
        -3.0 * arr[:, 0] - 10.0 * arr[:, 1] + 18.0 * arr[:, 2] - 6.0 * arr[:, 3] + arr[:, 4]
    ) * inv_12dt
    out[:, -2] = (
        -arr[:, -5] + 6.0 * arr[:, -4] - 18.0 * arr[:, -3] + 10.0 * arr[:, -2] + 3.0 * arr[:, -1]
    ) * inv_12dt
    out[:, -1] = (
        3.0 * arr[:, -5]
        - 16.0 * arr[:, -4]
        + 36.0 * arr[:, -3]
        - 48.0 * arr[:, -2]
        + 25.0 * arr[:, -1]
    ) * inv_12dt
    return out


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
    symmetric: bool = False,
    bc_types: Optional[np.ndarray] = None,
    normals: Optional[np.ndarray] = None,
    neumann_val: Optional[Any] = None,
    spatial_order: int = 2,
    stats: Optional[Dict[str, Any]] = None,
    wave_filter: bool = True,
) -> Tuple[np.ndarray, np.ndarray, bool]:
    """
    Integrate ``u_tt + eta u_t = L u + F`` over ``t_span`` on CPU or CUDA.

    Supports explicit leapfrog stepping and implicit Hilber-Hughes-Taylor
    (HHT-alpha) / Newmark-beta integration with an optional third-order real
    resolvent velocity filter ``F_3``.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    g : callable, float, or ndarray of float, shape (m,)
        Initial velocity ``u_t(x, y, t_0)``.
    t : int
        Number of discrete time levels.
    coef : list of float
        Physical PDE coefficients forwarded to legacy 4-argument callables.
    operator : ndarray of float, shape (5,), (6,), (14,), or (15,)
        Differential operator coefficient vector.
    upwind : bool
        Enable operator-split upwind stencils when advective terms are present.
    vec : ndarray of int, shape (m, nvec), optional
        Precomputed neighbor matrix.
    nvec : int
        Target number of neighbors per node.
    implicit : bool
        Use implicit Newmark/HHT-alpha stepping when ``True`` or explicit leapfrog when ``False``.
    lam : float
        Newmark beta parameter (default ``0.25`` for trapezoidal rule).
    cfg : LinearSolverConfig
        Linear solver, preconditioner, device, and tolerance settings.
    ic : callable, float, or ndarray of float, shape (m,) or (m, t), optional
        Initial displacement ``u(x, y, t_0)``.
    bc : callable, float, or ndarray of float, shape (m,) or (m, t), optional
        Dirichlet boundary specification.
    source : callable, float, or ndarray of float, shape (m,) or (m, t), optional
        Forcing term ``F(x, y, t)``.
    t_span : tuple of float, default=(0.0, 1.0)
        Physical time interval ``(t_start, t_end)``.
    damping : float, default=0.0
        Linear viscous damping coefficient ``eta``.
    alpha : float, default=0.0
        HHT-alpha numerical dissipation parameter in ``[-1/3, 0]``.
    symmetric : bool, default=False
        Apply conservative interior-block Laplacian symmetrization (order 2 only).
    bc_types : ndarray of int, shape (m,), optional
        Per-node boundary classification.
    normals : ndarray of float, shape (m, 2), optional
        Outward unit normal vectors for Neumann nodes.
    neumann_val : callable, float, or ndarray of float, shape (m,) or (m, t), optional
        Prescribed Neumann normal flux values.
    spatial_order : {2, 4}, default=2
        Spatial Taylor reconstruction order.
    stats : dict, optional
        Mutable dictionary populated with solver telemetry.
    wave_filter : bool, default=True
        Apply the third-order real resolvent velocity filter after implicit steps.

    Returns
    -------
    u_ap : ndarray of float, shape (m, t)
        Space-time solution array.
    vec : ndarray of int, shape (m, nvec)
        Neighbor matrix used during assembly.
    converged : bool
        ``True`` if every time step converged within tolerance.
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

    diri_idx = np.where(is_diri)[0]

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

    # 2. Assemble spatial operator K_spatial. Conservatively symmetrized order=2 wave
    # operators keep algebraic Neumann flux rows so the symmetric interior energy norm stays
    # bounded for arbitrarily long undamped integrations; high-order (O4) and unsymmetrized
    # wave operators use ghost-node Neumann elimination.
    L = np.asarray(operator, dtype=float).flatten()
    use_sym = symmetric and (spatial_order == 2) and (L[0] == 0.0 and L[1] == 0.0)
    use_ghost = (
        has_neumann and (normals is not None) and (not use_sym) and Gammas.supports_ghost_neumann(L)
    )
    K_spatial, vec = Gammas.assemble_operator_matrix(
        p,
        L,
        nvec,
        vec=vec,
        upwind=upwind,
        vel_sign=-1.0,
        symmetric=use_sym,
        bc_types=None if use_ghost else bc_types,
        normals=None if use_ghost else normals,
        spatial_order=spatial_order,
    )
    c_neu = np.zeros(m, dtype=np.float64)
    is_ghost_pde = np.zeros(m, dtype=bool)
    if use_ghost:
        K_spatial, c_neu, is_ghost_pde = Gammas.apply_ghost_neumann(
            K_spatial,
            p,
            vec,
            L,
            bc_types,
            normals,
            spatial_order=spatial_order,
            upwind=upwind,
        )
    K_sp_csr = K_spatial.tocsr()
    K = (dt**2) * K_spatial

    # Ghost-eliminated Neumann nodes evolve under u_tt + eta u_t = K_spatial u + F + c_neu g_N;
    # Dirichlet and rare algebraic fallback nodes remain constrained on non-PDE rows.
    is_pde = is_inner | is_ghost_pde
    is_fb = is_neu & (~is_ghost_pde)
    pde_idx = np.where(is_pde)[0]
    fb_idx = np.where(is_fb)[0]

    F_eff_mat: Optional[np.ndarray]
    if np.any(is_ghost_pde):
        F_eff_mat = F_mat.copy() if F_mat is not None else np.zeros((m, t), dtype=np.float64)
        F_eff_mat[is_ghost_pde, :] += c_neu[is_ghost_pde, None] * g_N_mat[is_ghost_pde, :]
    else:
        F_eff_mat = F_mat

    # 3. Map active arrays and operators onto CPU (NumPy) or CUDA (CuPy VRAM)
    xp = cp if (is_cuda and cp is not None) else np
    to_arr = xp.asarray
    to_csr = cp_csr_matrix if (is_cuda and cp_csr_matrix is not None) else (lambda M: M.tocsr())
    u_dev = to_arr(u_ap)
    F_dev = to_arr(F_eff_mat) if F_eff_mat is not None else None
    g_N_dev = to_arr(g_N_mat) if has_neumann else None
    pde_dev = to_arr(pde_idx)
    diri_dev = to_arr(diri_idx)
    fb_dev = to_arr(fb_idx)
    non_pde_dev = to_arr(~is_pde)

    damp_scale = damping * dt
    all_converged = True
    total_iters = 0

    # 4. Time integration loop (shared across CPU and CUDA)
    if not implicit:
        # Explicit central-difference leapfrog with centered velocity damping and
        # second-order Taylor startup (q = 0.5 * damping * dt).
        q = 0.5 * damp_scale
        if abs(1.0 + q) < 1e-15:
            raise ValueError(
                "Invalid explicit wave damping: 1 + 0.5 * damping * dt must be nonzero."
            )
        inv_1pq = 1.0 / (1.0 + q)
        K2_dev = to_csr(eye(m) + 0.5 * K)
        K4_dev = to_csr(inv_1pq * (2.0 * eye(m) + K))
        K_prev_dev = to_csr(inv_1pq * (q - 1.0) * eye(m))
        g_dev = to_arr(g_eval)

        for k in range(1, t):
            if k == 1:
                un = K2_dev.dot(u_dev[:, 0]) + dt * (1.0 - q) * g_dev
                if F_dev is not None:
                    un[pde_dev] = un[pde_dev] + (0.5 * dt**2) * F_dev[pde_dev, 0]
            else:
                un = K4_dev.dot(u_dev[:, k - 1]) + K_prev_dev.dot(u_dev[:, k - 2])
                if F_dev is not None:
                    un[pde_dev] = un[pde_dev] + (inv_1pq * dt**2) * F_dev[pde_dev, k - 1]
            u_dev[pde_dev, k] = un[pde_dev]
            if len(fb_idx) > 0:
                u_curr = cp.asnumpy(u_dev[:, k]) if (is_cuda and cp is not None) else u_dev[:, k]
                enforce_explicit_neumann(u_curr, K_sp_csr, fb_idx, g_N_mat[:, k])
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

        Id_pde = diags(is_pde.astype(float))
        Id_diri = diags(is_diri.astype(float))
        Id_fb = diags(is_fb.astype(float))
        A = (
            Id_pde @ (c_lhs * eye(m) - beta_ef * (1.0 + alpha) * K) + Id_diri + Id_fb @ K_spatial
        ).tocsr()
        K_sp_dev = to_csr(K_spatial)
        step_solve = make_step_solver(A, cfg)
        eff_method = getattr(step_solve, "effective_method", cfg.method)
        eff_precond = getattr(step_solve, "effective_preconditioner", str(cfg.preconditioner))
        amg_engine = getattr(step_solve, "amg_engine", None)
        filter_iters = 0
        last_rhs = None
        last_rel_res: Optional[float] = None
        graph_captured = False
        graph_replays = 0
        max_coarse_size: Optional[int] = None
        filt_graph_captured = False
        filt_graph_replays = 0

        # Optional 3rd-order real resolvent velocity filter F_3(v) = 3R v - 3R^2 v + R^3 v,
        # where R = (I - tau_f K_spatial)^{-1} and tau_f = h_avg^2 / c^2. On smooth wave modes
        # F_3(lam) = 1 - O(h^6) per step (preserving full O(h^2)/O(h^4) accuracy), while
        # grid-scale spurious complex modes from non-symmetric k-NN stars are damped at rate O(c/h).
        # Because tau_f ||K|| = O(1) independent of N, A_f has O(1) condition number so iterative
        # CPU/GPU solvers converge in ~6 Jacobi-BiCGSTAB iterations without a second AMG setup.
        c2_wave = 0.25 * abs(float(L[2]) + float(L[4]))
        use_filter = bool(wave_filter) and (not use_sym) and (t > 1) and (c2_wave > 1e-15)
        tau_f = 0.0
        filt_solve = None
        v_diri_dev = None
        dg_N_fb_dev = None
        dF_neu_pde_dev = None
        if use_filter:
            _, h_avg = compute_node_spacing(p)
            tau_f = (float(h_avg) ** 2) / c2_wave
            A_f = (Id_pde @ (eye(m) - tau_f * K_spatial) + Id_diri + Id_fb @ K_spatial).tocsr()
            if is_cuda:
                filt_cfg = LinearSolverConfig(
                    device="cuda",
                    method="spsolve",
                    preconditioner="none",
                    tol=cfg.tol,
                    max_iter=200,
                    verbose=False,
                )
            elif _parse_linear_solver(cfg.method) == "spsolve" and m < 15000:
                filt_cfg = LinearSolverConfig(device="cpu", method="spsolve", verbose=False)
            else:
                # A_f = I - tau_f K has O(1) condition number, so Jacobi-BiCGSTAB avoids a
                # second SuperLU factorization on large clouds. Keep A_f SpMV serial when
                # step_solve invokes SuperLU/ILU to prevent OpenMP-vs-OpenBLAS thread contention.
                main_method = _parse_linear_solver(cfg.method)
                main_precond = _parse_preconditioner(cfg.preconditioner)
                uses_superlu = (main_method == "spsolve") or (main_precond == "ilu")
                filt_tol = min(float(cfg.tol), 1e-10) if main_method == "spsolve" else cfg.tol
                filt_cfg = LinearSolverConfig(
                    device="cpu",
                    method="bicgstab",
                    preconditioner="jacobi",
                    tol=filt_tol,
                    max_iter=200,
                    verbose=False,
                    allow_parallel_spmv=not uses_superlu,
                )
            filt_solve = make_step_solver(A_f, filt_cfg)

            if len(diri_idx) > 0:
                v_diri_dev = to_arr(_time_deriv4(u_ap[diri_idx, :], dt))
            if has_neumann:
                dg_N_full = _time_deriv4(g_N_mat, dt)
                if len(fb_idx) > 0:
                    dg_N_fb_dev = to_arr(dg_N_full[fb_idx, :])
                if np.any(is_ghost_pde):
                    dF_neu_pde_dev = to_arr(c_neu[pde_idx, None] * dg_N_full[pde_idx, :])

        # Initialize velocity v_0 and PDE-consistent acceleration a_0 = K_sp u_0 - eta v_0 + F_eff_0
        v_curr = to_arr(g_eval.copy())
        a_curr = K_sp_dev.dot(u_dev[:, 0]) - damping * v_curr
        if F_dev is not None:
            a_curr = a_curr + F_dev[:, 0]
        a_curr[non_pde_dev] = 0.0
        x_prev = u_dev[:, 0].copy()
        rhs_f = xp.zeros(m, dtype=xp.float64) if use_filter else None

        for k in range(1, t):
            # Newmark kinematic predictors for displacement and velocity
            u_prev = u_dev[:, k - 1]
            u_pred = u_prev + dt * v_curr + (0.5 - beta_ef) * (dt**2) * a_curr
            v_pred = v_curr + (1.0 - gamma_n) * dt * a_curr

            # Assemble HHT-alpha right-hand side combining inertial, damping, stiffness, and forcing
            RHS = xp.zeros(m, dtype=xp.float64)
            rhs_in = c_lhs * u_pred[pde_dev]
            if damping != 0.0:
                rhs_in = rhs_in + b_dt2 * (
                    alpha * damping * v_curr[pde_dev] - (1.0 + alpha) * damping * v_pred[pde_dev]
                )
            if alpha != 0.0:
                rhs_in = rhs_in - (b_dt2 * alpha) * K_sp_dev.dot(u_prev)[pde_dev]
            if F_dev is not None:
                rhs_in = rhs_in + b_dt2 * (
                    (1.0 + alpha) * F_dev[pde_dev, k] - alpha * F_dev[pde_dev, k - 1]
                )
            RHS[pde_dev] = rhs_in

            if len(diri_idx) > 0:
                RHS[diri_dev] = u_dev[diri_dev, k]
            if g_N_dev is not None and len(fb_idx) > 0:
                RHS[fb_dev] = g_N_dev[fb_dev, k]

            last_rhs = RHS
            x_prev, step_ok, n_it = step_solve(RHS, x_prev)
            u_dev[:, k] = x_prev
            all_converged = all_converged and step_ok
            total_iters += n_it

            # Correct acceleration and velocity from the newly solved displacement
            a_new = xp.zeros(m, dtype=xp.float64)
            a_new[pde_dev] = (x_prev[pde_dev] - u_pred[pde_dev]) / b_dt2
            v_new = v_pred + gamma_n * dt * a_new
            v_new[non_pde_dev] = (x_prev[non_pde_dev] - u_prev[non_pde_dev]) / dt

            if use_filter and filt_solve is not None and rhs_f is not None:
                if v_diri_dev is not None:
                    v_new[diri_dev] = v_diri_dev[:, k]
                w_cur = v_new
                w1 = v_new
                w2 = v_new
                w3 = v_new
                for stage_i in range(3):
                    rhs_f.fill(0.0)
                    if dF_neu_pde_dev is not None:
                        rhs_f[pde_dev] = w_cur[pde_dev] + tau_f * dF_neu_pde_dev[:, k]
                    else:
                        rhs_f[pde_dev] = w_cur[pde_dev]
                    if v_diri_dev is not None:
                        rhs_f[diri_dev] = v_diri_dev[:, k]
                    if dg_N_fb_dev is not None:
                        rhs_f[fb_dev] = dg_N_fb_dev[:, k]
                    w_cur, f_ok, f_it = filt_solve(rhs_f, w_cur)
                    all_converged = all_converged and f_ok
                    filter_iters += int(f_it)
                    if stage_i == 0:
                        w1 = w_cur
                    elif stage_i == 1:
                        w2 = w_cur
                    else:
                        w3 = w_cur
                v_new = 3.0 * w1 - 3.0 * w2 + w3
                if v_diri_dev is not None:
                    v_new[diri_dev] = v_diri_dev[:, k]
                a_new = K_sp_dev.dot(x_prev) - damping * v_new
                if F_dev is not None:
                    a_new = a_new + F_dev[:, k]
                a_new[non_pde_dev] = 0.0

            v_curr, a_curr = v_new, a_new

        g_stats_fn = getattr(step_solve, "get_graph_stats", None)
        if g_stats_fn is not None:
            graph_captured, graph_replays, max_coarse_size = g_stats_fn()
        if filt_solve is not None:
            fg_fn = getattr(filt_solve, "get_graph_stats", None)
            if fg_fn is not None:
                filt_graph_captured, filt_graph_replays, _ = fg_fn()
        last_red_res: Optional[float] = None
        red_fn = getattr(step_solve, "get_reduced_residual", None)
        if red_fn is not None:
            last_red_res = red_fn()
        if last_rhs is not None:
            x_h = cp.asnumpy(x_prev) if (is_cuda and cp is not None) else np.asarray(x_prev)
            r_h = cp.asnumpy(last_rhs) if (is_cuda and cp is not None) else np.asarray(last_rhs)
            last_rel_res = float(
                np.linalg.norm(A @ x_h - r_h) / max(float(np.linalg.norm(r_h)), 1e-30)
            )

    # 5. Record solver telemetry and copy GPU solution back to host memory
    cuda_pool_peak_bytes: Optional[int] = None
    cuda_pool_used_bytes: Optional[int] = None
    if is_cuda and cp is not None:
        u_ap = cp.asnumpy(u_dev)
        pool = cp.get_default_memory_pool()
        cuda_pool_peak_bytes = int(pool.total_bytes())
        cuda_pool_used_bytes = int(pool.used_bytes())
        pool.free_all_blocks()

    all_converged = bool(all_converged and np.all(np.isfinite(u_ap)))

    if stats is not None:
        stats["iterations"] = int(total_iters)
        if implicit:
            stats["effective_linear_solver"] = eff_method
            stats["effective_preconditioner"] = eff_precond
            stats["amg_engine"] = amg_engine
            stats["filter_iterations"] = int(filter_iters)
            stats["residual"] = last_rel_res
            stats["reduced_residual"] = last_red_res
            stats["cuda_graph_captured"] = graph_captured
            stats["cuda_graph_replays"] = graph_replays
            stats["filter_cuda_graph_captured"] = filt_graph_captured
            stats["filter_cuda_graph_replays"] = filt_graph_replays
            stats["max_coarse_size"] = max_coarse_size
        if cuda_pool_peak_bytes is not None:
            stats["cuda_pool_peak_bytes"] = cuda_pool_peak_bytes
            stats["cuda_pool_used_bytes"] = cuda_pool_used_bytes

    if cfg.verbose:
        logger.info(f"\t{cfg.device.upper()} Solver finished successfully.")
    return u_ap, vec, all_converged
