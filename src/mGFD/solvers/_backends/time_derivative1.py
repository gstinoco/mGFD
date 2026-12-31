"""
mGFD.solvers._backends.time_derivative1 - Unified CPU/CUDA Backend for First-Order Transient PDEs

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

logger = logging.getLogger(__name__)

# Supported implicit time-integration schemes for first-order transient PDEs.
SUPPORTED_TIME_SCHEMES: Tuple[str, ...] = ("auto", "theta", "bdf2", "bdf3", "bdf4")

# Backward Differentiation Formula coefficients: u^k - beta*dt*(K u^k + F^k) = sum_j c_j u^{k-j}.
_BDF_COEFFS: Dict[int, Tuple[float, Tuple[float, ...]]] = {
    2: (2.0 / 3.0, (4.0 / 3.0, -1.0 / 3.0)),
    3: (6.0 / 11.0, (18.0 / 11.0, -9.0 / 11.0, 2.0 / 11.0)),
    4: (12.0 / 25.0, (48.0 / 25.0, -36.0 / 25.0, 16.0 / 25.0, -3.0 / 25.0)),
}


def _lagrange_basis(t_nodes: np.ndarray, t_eval: np.ndarray) -> np.ndarray:
    """
    Build the Lagrange polynomial interpolation matrix from ``t_nodes`` onto ``t_eval``.

    Parameters
    ----------
    t_nodes : ndarray of float, shape (n,)
        Interpolation node abscissas.
    t_eval : ndarray of float, shape (k,)
        Target evaluation abscissas.

    Returns
    -------
    W : ndarray of float, shape (k, n)
        Lagrange basis weight matrix evaluated at ``t_eval``.
    """
    n = len(t_nodes)
    W = np.ones((len(t_eval), n), dtype=np.float64)
    for j in range(n):
        for r in range(n):
            if r != j:
                W[:, j] *= (t_eval - t_nodes[r]) / (t_nodes[j] - t_nodes[r])
    return W


def _resolve_time_scheme(time_scheme: str, spatial_order: int, lam: float, t: int) -> str:
    """
    Validate and resolve the active implicit time-integration scheme.

    Parameters
    ----------
    time_scheme : str
        Requested scheme identifier (``'auto'``, ``'theta'``, ``'bdf2'``, ``'bdf3'``,
        or ``'bdf4'``).
    spatial_order : {2, 4}
        Spatial Taylor reconstruction order.
    lam : float
        Theta parameter in ``[0, 1]`` for the implicit theta-method.
    t : int
        Number of discrete time levels.

    Returns
    -------
    scheme : {'theta', 'bdf2', 'bdf3', 'bdf4'}
        Resolved implicit time-stepping scheme.
    """
    scheme = time_scheme.strip().lower()
    if scheme not in SUPPORTED_TIME_SCHEMES:
        raise ValueError(
            f"Unsupported time_scheme='{time_scheme}'. Supported: {SUPPORTED_TIME_SCHEMES}."
        )
    if scheme == "auto":
        # Match 4th-order spatial accuracy with 4th-order BDF4 at default lam=0.5.
        if spatial_order == 4 and abs(lam - 0.5) < 1e-12 and t >= 5:
            return "bdf4"
        return "theta"
    if scheme.startswith("bdf"):
        order_t = int(scheme[3:])
        if t < order_t + 1:
            return "theta"
    return scheme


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
    time_scheme: str = "auto",
) -> Tuple[np.ndarray, np.ndarray, bool]:
    """
    Integrate ``u_t = L u + F`` over ``t_span`` on CPU or CUDA.

    Supports explicit Euler, the implicit theta-method (Crank-Nicolson / Backward
    Euler), and high-order implicit Backward Differentiation Formulas (BDF2/3/4).

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    t : int
        Number of discrete time levels.
    coef : list of float
        Physical PDE coefficients forwarded to legacy 4-argument callables.
    operator : ndarray of float, shape (5,), (6,), (14,), or (15,)
        Differential operator coefficient vector.
    upwind : bool
        Enable operator-split upwind stencils for advective terms.
    vec : ndarray of int, shape (m, nvec), optional
        Precomputed neighbor matrix.
    nvec : int
        Target number of neighbors per node.
    implicit : bool
        Use implicit time integration when ``True`` or explicit Euler when ``False``.
    lam : float
        Theta parameter in ``[0, 1]`` for the implicit theta-method.
    cfg : LinearSolverConfig
        Linear solver, preconditioner, device, and tolerance settings.
    ic : callable, float, or ndarray of float, shape (m,) or (m, t), optional
        Initial condition ``u(x, y, t_0)``.
    bc : callable, float, or ndarray of float, shape (m,) or (m, t), optional
        Dirichlet boundary specification.
    source : callable, float, or ndarray of float, shape (m,) or (m, t), optional
        Volumetric source term ``F(x, y, t)``.
    t_span : tuple of float, default=(0.0, 1.0)
        Physical time interval ``(t_start, t_end)``.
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
    time_scheme : str, default="auto"
        Implicit time integration scheme (``'auto'``, ``'theta'``, ``'bdf2'``, ``'bdf3'``,
        or ``'bdf4'``).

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
            f"Solving Transient problem ({t} steps) for {m} nodes on {cfg.device.upper()}..."
        )

    # 1. Time grid, node masks, initial state, boundary histories, and source forcing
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
    F_mat = evaluate_space_time_field(source, p, T, coef) if source is not None else None

    # 2. Assemble spatial operator K_spatial (with ghost-node Neumann elimination) and scale by dt
    op_flat = operator.flatten()
    use_ghost = has_neumann and (normals is not None) and Gammas.supports_ghost_neumann(op_flat)
    K_spatial, vec = Gammas.assemble_operator_matrix(
        p,
        op_flat,
        nvec,
        vec=vec,
        upwind=upwind,
        vel_sign=-1.0,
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
            op_flat,
            bc_types,
            normals,
            spatial_order=spatial_order,
            upwind=upwind,
        )
    K_sp_csr = K_spatial.tocsr()
    K = dt * K_spatial

    # Ghost-eliminated Neumann nodes evolve directly under u_t = K_spatial u + F + c_neu * g_N;
    # only the rare algebraic fallback nodes remain coupled via K_spatial u = g_N.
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
    to_arr = cp.asarray if (is_cuda and cp is not None) else np.asarray
    to_csr = cp_csr_matrix if (is_cuda and cp_csr_matrix is not None) else (lambda M: M.tocsr())
    u_dev = to_arr(u_ap)
    F_dev = to_arr(F_eff_mat) if F_eff_mat is not None else None
    g_N_dev = to_arr(g_N_mat) if has_neumann else None
    pde_dev = to_arr(pde_idx)
    diri_dev = to_arr(diri_idx)
    fb_dev = to_arr(fb_idx)

    all_converged = True
    total_iters = 0
    eff_method: Optional[str] = None
    eff_precond: Optional[str] = None
    amg_engine: Optional[str] = None
    graph_captured = False
    graph_replays = 0
    startup_graph_captured = False
    startup_graph_replays = 0
    max_coarse_size: Optional[int] = None
    last_rel_res: Optional[float] = None
    last_red_res: Optional[float] = None
    active_scheme_used = "explicit"

    # 4. Time integration loop (shared across CPU and CUDA)
    if not implicit:
        # Explicit Euler: u^{k} = (I + dt K) u^{k-1} + dt F_eff^{k-1}
        K2_dev = to_csr(eye(m) + K)
        for k in range(1, t):
            un = K2_dev.dot(u_dev[:, k - 1])
            if F_dev is not None:
                un[pde_dev] = un[pde_dev] + dt * F_dev[pde_dev, k - 1]
            u_dev[pde_dev, k] = un[pde_dev]
            if len(fb_idx) > 0:
                u_curr = cp.asnumpy(u_dev[:, k]) if (is_cuda and cp is not None) else u_dev[:, k]
                enforce_explicit_neumann(u_curr, K_sp_csr, fb_idx, g_N_mat[:, k])
                if is_cuda and cp is not None:
                    u_dev[:, k] = cp.asarray(u_curr)
    else:
        active_scheme = _resolve_time_scheme(time_scheme, spatial_order, lam, t)
        active_scheme_used = active_scheme
        Id_pde = diags(is_pde.astype(float))
        Id_diri = diags(is_diri.astype(float))
        Id_fb = diags(is_fb.astype(float))

        if active_scheme == "theta":
            # Implicit theta-method: (I - theta dt K) u^k = (I + (1 - theta) dt K) u^{k-1}
            # + dt F_eff, with Dirichlet identity rows and algebraic flux rows on fallback nodes.
            A = (Id_pde @ (eye(m) - lam * K) + Id_diri + Id_fb @ K_spatial).tocsr()
            B_dev = to_csr(Id_pde @ (eye(m) + (1.0 - lam) * K))
            step_solve = make_step_solver(A, cfg)
            eff_method = getattr(step_solve, "effective_method", cfg.method)
            eff_precond = getattr(step_solve, "effective_preconditioner", str(cfg.preconditioner))
            amg_engine = getattr(step_solve, "amg_engine", None)
            x_prev = u_dev[:, 0].copy()
            last_rhs = None

            for k in range(1, t):
                RHS = B_dev.dot(x_prev)
                if F_dev is not None:
                    RHS[pde_dev] = RHS[pde_dev] + dt * (
                        lam * F_dev[pde_dev, k] + (1.0 - lam) * F_dev[pde_dev, k - 1]
                    )
                if len(diri_idx) > 0:
                    RHS[diri_dev] = u_dev[diri_dev, k]
                if g_N_dev is not None and len(fb_idx) > 0:
                    RHS[fb_dev] = g_N_dev[fb_dev, k]

                last_rhs = RHS
                x_prev, step_ok, n_it = step_solve(RHS, x_prev)
                u_dev[:, k] = x_prev
                all_converged = all_converged and step_ok
                total_iters += n_it

            g_stats_fn = getattr(step_solve, "get_graph_stats", None)
            if g_stats_fn is not None:
                graph_captured, graph_replays, max_coarse_size = g_stats_fn()
            red_fn = getattr(step_solve, "get_reduced_residual", None)
            if red_fn is not None:
                last_red_res = red_fn()
            if last_rhs is not None:
                x_h = cp.asnumpy(x_prev) if (is_cuda and cp is not None) else np.asarray(x_prev)
                r_h = (
                    cp.asnumpy(last_rhs)
                    if (is_cuda and cp is not None)
                    else np.asarray(last_rhs)
                )
                last_rel_res = float(
                    np.linalg.norm(A @ x_h - r_h) / max(float(np.linalg.norm(r_h)), 1e-30)
                )
        else:
            # High-order implicit BDF(p) (p in {2, 3, 4}): bootstrap steps 1..(p-1)
            # via substepped Crank-Nicolson (with Richardson extrapolation for p in {3, 4}
            # to achieve O(dt^4) starting accuracy), then march with fixed A_bdf.
            order_t = int(active_scheme[3:])
            n_boot = order_t - 1
            n_lag = min(order_t + 1, t)
            t_lag = T[:n_lag]
            u_lag_snap = u_dev[:, :n_lag].copy()
            xp_zeros = cp.zeros if (is_cuda and cp is not None) else np.zeros

            def _run_cn_bootstrap(n_sub: int) -> Tuple[Any, bool, int, bool, int, Optional[int]]:
                """
                March startup levels ``1..n_boot`` via ``n_sub`` Crank-Nicolson substeps per step.
                """
                h_sub = dt / float(n_sub)
                K_sub = h_sub * K_spatial
                A_sub = (Id_pde @ (eye(m) - 0.5 * K_sub) + Id_diri + Id_fb @ K_spatial).tocsr()
                B_sub_dev = to_csr(Id_pde @ (eye(m) + 0.5 * K_sub))
                sub_solve = make_step_solver(A_sub, cfg)

                boot_cols = xp_zeros((m, n_boot), dtype=np.float64)
                x_loc = u_lag_snap[:, 0].copy()
                ok_loc = True
                it_loc = 0
                for k in range(1, n_boot + 1):
                    t_sub = np.linspace(T[k - 1], T[k], n_sub + 1)
                    W_sub_dev = to_arr(_lagrange_basis(t_lag, t_sub))
                    gD_sub = u_lag_snap[diri_dev, :] @ W_sub_dev.T if len(diri_idx) > 0 else None
                    gN_sub = (
                        g_N_dev[fb_dev, :n_lag] @ W_sub_dev.T
                        if (g_N_dev is not None and len(fb_idx) > 0)
                        else None
                    )
                    F_sub = F_dev[pde_dev, :n_lag] @ W_sub_dev.T if F_dev is not None else None
                    for s_i in range(1, n_sub + 1):
                        RHS = B_sub_dev.dot(x_loc)
                        if F_sub is not None:
                            RHS[pde_dev] = RHS[pde_dev] + 0.5 * h_sub * (
                                F_sub[:, s_i] + F_sub[:, s_i - 1]
                            )
                        if gD_sub is not None and len(diri_idx) > 0:
                            RHS[diri_dev] = gD_sub[:, s_i]
                        if gN_sub is not None and len(fb_idx) > 0:
                            RHS[fb_dev] = gN_sub[:, s_i]
                        x_loc, step_ok, n_it = sub_solve(RHS, x_loc)
                        ok_loc = ok_loc and step_ok
                        it_loc += n_it
                    boot_cols[:, k - 1] = x_loc
                sg_cap = False
                sg_rep = 0
                sg_coarse: Optional[int] = None
                sg_fn = getattr(sub_solve, "get_graph_stats", None)
                if sg_fn is not None:
                    sg_cap, sg_rep, sg_coarse = sg_fn()
                return boot_cols, ok_loc, it_loc, bool(sg_cap), int(sg_rep), sg_coarse

            boot_coarse_sz: List[int] = []
            if order_t == 2:
                boot_vals, ok_b, it_b, bc_cap, bc_rep, bc_csz = _run_cn_bootstrap(4)
                all_converged = all_converged and ok_b
                total_iters += it_b
                startup_graph_captured = bc_cap
                startup_graph_replays = bc_rep
                if bc_csz is not None:
                    boot_coarse_sz.append(int(bc_csz))
            else:
                boot_coarse, ok_c, it_c, cc_cap, cc_rep, cc_csz = _run_cn_bootstrap(4)
                boot_fine, ok_f, it_f, cf_cap, cf_rep, cf_csz = _run_cn_bootstrap(8)
                boot_vals = (4.0 * boot_fine - boot_coarse) / 3.0
                if len(diri_idx) > 0:
                    for k in range(1, n_boot + 1):
                        boot_vals[diri_dev, k - 1] = u_lag_snap[diri_dev, k]
                all_converged = all_converged and ok_c and ok_f
                total_iters += it_c + it_f
                startup_graph_captured = cc_cap or cf_cap
                startup_graph_replays = cc_rep + cf_rep
                if cc_csz is not None:
                    boot_coarse_sz.append(int(cc_csz))
                if cf_csz is not None:
                    boot_coarse_sz.append(int(cf_csz))

            for k in range(1, n_boot + 1):
                u_dev[:, k] = boot_vals[:, k - 1]
            x_prev = u_dev[:, n_boot].copy()

            # Main single-matrix BDF(p) loop (1 linear solve per step)
            beta, hist_coeffs = _BDF_COEFFS[order_t]
            A_bdf = (Id_pde @ (eye(m) - beta * K) + Id_diri + Id_fb @ K_spatial).tocsr()
            bdf_solve = make_step_solver(A_bdf, cfg)
            eff_method = getattr(bdf_solve, "effective_method", cfg.method)
            eff_precond = getattr(bdf_solve, "effective_preconditioner", str(cfg.preconditioner))
            amg_engine = getattr(bdf_solve, "amg_engine", None)
            last_rhs = None

            for k in range(order_t, t):
                RHS = xp_zeros(m, dtype=np.float64)
                hist_acc = xp_zeros(len(pde_idx), dtype=np.float64)
                for lag_i, c_lag in enumerate(hist_coeffs, start=1):
                    hist_acc = hist_acc + c_lag * u_dev[pde_dev, k - lag_i]
                if F_dev is not None:
                    hist_acc = hist_acc + (beta * dt) * F_dev[pde_dev, k]
                RHS[pde_dev] = hist_acc
                if len(diri_idx) > 0:
                    RHS[diri_dev] = u_dev[diri_dev, k]
                if g_N_dev is not None and len(fb_idx) > 0:
                    RHS[fb_dev] = g_N_dev[fb_dev, k]

                last_rhs = RHS
                x_prev, step_ok, n_it = bdf_solve(RHS, x_prev)
                u_dev[:, k] = x_prev
                all_converged = all_converged and step_ok
                total_iters += n_it

            g_stats_fn = getattr(bdf_solve, "get_graph_stats", None)
            if g_stats_fn is not None:
                graph_captured, graph_replays, max_coarse_size = g_stats_fn()
            if boot_coarse_sz:
                csz_list = list(boot_coarse_sz)
                if max_coarse_size is not None:
                    csz_list.append(int(max_coarse_size))
                max_coarse_size = max(csz_list)
            red_fn = getattr(bdf_solve, "get_reduced_residual", None)
            if red_fn is not None:
                last_red_res = red_fn()
            if last_rhs is not None:
                x_h = cp.asnumpy(x_prev) if (is_cuda and cp is not None) else np.asarray(x_prev)
                r_h = (
                    cp.asnumpy(last_rhs)
                    if (is_cuda and cp is not None)
                    else np.asarray(last_rhs)
                )
                last_rel_res = float(
                    np.linalg.norm(A_bdf @ x_h - r_h) / max(float(np.linalg.norm(r_h)), 1e-30)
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
        stats["time_scheme"] = active_scheme_used
        if implicit:
            stats["effective_linear_solver"] = eff_method
            stats["effective_preconditioner"] = eff_precond
            stats["amg_engine"] = amg_engine
            stats["residual"] = last_rel_res
            stats["reduced_residual"] = last_red_res
            stats["cuda_graph_captured"] = graph_captured
            stats["cuda_graph_replays"] = graph_replays
            stats["startup_cuda_graph_captured"] = startup_graph_captured
            stats["startup_cuda_graph_replays"] = startup_graph_replays
            stats["max_coarse_size"] = max_coarse_size
        if cuda_pool_peak_bytes is not None:
            stats["cuda_pool_peak_bytes"] = cuda_pool_peak_bytes
            stats["cuda_pool_used_bytes"] = cuda_pool_used_bytes

    if cfg.verbose:
        logger.info(f"\t{cfg.device.upper()} Solver finished successfully.")
    return u_ap, vec, all_converged
