"""
mGFD.solvers._backends._common - Shared CPU and CUDA Backend Utilities

Overview:
    Centralizes the solver configuration, optional CuPy loader, reusable linear-step factory,
    boundary classification, unified callable/array space-time field evaluators, explicit Neumann
    update, and pure-Neumann gauge pinning shared across the stationary and transient solvers.

Public API:
    LinearSolverConfig              Immutable linear-solver and device configuration dataclass.
    import_cupy                     Lazy CuPy importer with actionable GPU install message.
    make_step_solver                Build reusable CPU/CUDA per-step linear solver for transients.
    classify_nodes                  Classify interior, Dirichlet, and Neumann node masks.
    has_constant_nullspace          Check whether a sparse operator annihilates constants.
    apply_pure_neumann_gauge        Pin reference node u(p_0) = 0 for singular Neumann systems.
    call_field_callable             Dispatch (x, y[, t[, coef]][, nx, ny]) user callables cleanly.
    evaluate_stationary_dirichlet   Evaluate stationary Dirichlet values on boundary nodes.
    evaluate_nodal_field            Evaluate initial condition or velocity u(x, y, t_0) on nodes.
    evaluate_space_time_field       Evaluate Dirichlet, Neumann, or source history into (n, n_t).
    enforce_explicit_neumann        Update Neumann boundary values explicitly from K_spatial rows.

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
from dataclasses import dataclass
from typing import Any, Callable, Optional, Tuple

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import factorized

from mGFD.exceptions import DimensionMismatchError
from mGFD.solvers._krylov import CUDAKrylovWorkspace
from mGFD.solvers.linear_solvers import (
    LinearSystemSolver,
    _parse_linear_solver,
    _parse_preconditioner,
)


@dataclass(frozen=True)
class LinearSolverConfig:
    """
    Immutable configuration for hardware device, linear solver, and tolerances.

    Attributes
    ----------
    device : {'cpu', 'cuda'}, default='cpu'
        Target execution device.
    method : str, default='spsolve'
        Linear solver identifier.
    preconditioner : str, optional
        Preconditioner identifier for Krylov methods.
    tol : float, default=1e-10
        Relative residual tolerance for iterative solvers.
    max_iter : int, optional
        Maximum iteration budget for iterative solvers.
    amg_backend : str, default='auto'
        Algebraic multigrid backend selector.
    verbose : bool, default=True
        Emit solver progress logs when ``True``.
    allow_parallel_spmv : bool, default=True
        Permit multithreaded CPU sparse matrix-vector products.
    """

    device: str = "cpu"
    method: str = "spsolve"
    preconditioner: Optional[str] = None
    tol: float = 1e-10
    max_iter: Optional[int] = None
    amg_backend: str = "auto"
    verbose: bool = True
    allow_parallel_spmv: bool = True


def import_cupy() -> Tuple[Any, Any, Any, Any, Any]:
    """
    Lazily import CuPy and its sparse linear algebra helpers.

    Returns
    -------
    cp : module
        The ``cupy`` root module.
    cp_csr_matrix : type
        ``cupyx.scipy.sparse.csr_matrix`` sparse matrix class.
    cp_spsolve : callable
        ``cupyx.scipy.sparse.linalg.spsolve`` direct sparse solver.
    cp_LinearOperator : type
        ``cupyx.scipy.sparse.linalg.LinearOperator`` operator wrapper.
    cp_bicgstab : callable
        ``cupyx.scipy.sparse.linalg.bicgstab`` iterative solver.

    Raises
    ------
    ImportError
        If CuPy is not installed in the current Python environment.
    """
    try:
        import cupy as cp
        from cupyx.scipy.sparse import csr_matrix as cp_csr_matrix
        from cupyx.scipy.sparse.linalg import LinearOperator as cp_LinearOperator
        from cupyx.scipy.sparse.linalg import bicgstab as cp_bicgstab
        from cupyx.scipy.sparse.linalg import spsolve as cp_spsolve

        return cp, cp_csr_matrix, cp_spsolve, cp_LinearOperator, cp_bicgstab
    except ImportError as exc:
        raise ImportError(
            "CuPy is not installed. Please install it with 'pip install mGFD[gpu]' "
            "to use device='cuda'."
        ) from exc


def make_step_solver(
    A: csr_matrix, cfg: LinearSolverConfig
) -> Callable[[Any, Any], Tuple[Any, bool, int]]:
    """
    Build a reusable per-step linear solver for implicit transient stepping on CPU or CUDA.

    Parameters
    ----------
    A : scipy.sparse.csr_matrix, shape (m, m)
        Time-invariant sparse linear system matrix.
    cfg : LinearSolverConfig
        Solver, preconditioner, device, and tolerance configuration.

    Returns
    -------
    step_fn : callable
        Function ``(rhs, x0) -> (solution, converged, n_iter)`` operating on
        NumPy arrays (CPU) or CuPy device arrays (CUDA).
    """
    solver_name = _parse_linear_solver(cfg.method)
    precond_val = _parse_preconditioner(cfg.preconditioner)

    # 1. Prepare reusable solver on CPU (factorized LU or iterative LinearSystemSolver)
    if cfg.device == "cpu":
        if solver_name == "spsolve":
            solve_lu = factorized(A.tocsc())

            def _cpu_lu_step(rhs: Any, _x0: Any) -> Tuple[Any, bool, int]:
                sol = solve_lu(rhs)
                return sol, bool(np.all(np.isfinite(sol))), 1

            setattr(_cpu_lu_step, "effective_method", "spsolve")
            setattr(_cpu_lu_step, "effective_preconditioner", "none")
            setattr(_cpu_lu_step, "amg_engine", None)
            setattr(_cpu_lu_step, "get_graph_stats", lambda: (False, 0, None))
            return _cpu_lu_step
        lin_cpu = LinearSystemSolver(
            A,
            method=solver_name,
            preconditioner=cfg.preconditioner,
            device="cpu",
            tol=cfg.tol,
            max_iter=cfg.max_iter,
            amg_backend=cfg.amg_backend,
            verbose=cfg.verbose,
            allow_parallel_spmv=cfg.allow_parallel_spmv,
        )

        def _cpu_iter_step(rhs: Any, x0: Any) -> Tuple[Any, bool, int]:
            return lin_cpu.solve(rhs, x0=x0)

        setattr(_cpu_iter_step, "effective_method", lin_cpu.effective_method)
        setattr(_cpu_iter_step, "effective_preconditioner", lin_cpu.effective_preconditioner)
        setattr(_cpu_iter_step, "amg_engine", lin_cpu.amg_engine)
        setattr(_cpu_iter_step, "get_reduced_residual", lambda: lin_cpu.last_reduced_residual)
        setattr(
            _cpu_iter_step,
            "get_graph_stats",
            lambda: (lin_cpu.cuda_graph_captured, lin_cpu.cuda_graph_replays, lin_cpu.max_coarse_size),
        )
        return _cpu_iter_step

    # 2. CUDA execution branch (system matrix and iterates remain resident in GPU VRAM).
    # When default spsolve is requested on GPU without a preconditioner, run Jacobi-scaled
    # BiCGSTAB to avoid repeated host/device synchronization and direct-factor fill-in.
    cp, cp_csr_matrix, _, _, _ = import_cupy()
    if solver_name == "spsolve" and precond_val == "none":
        A_gpu = cp_csr_matrix(A)
        diag_A = A.diagonal().astype(np.float64)
        inv_d_gpu = cp.asarray(
            np.where(np.abs(diag_A) > 1e-14, 1.0 / diag_A, 1.0), dtype=cp.float64
        )
        max_it = 200 if cfg.max_iter is None else cfg.max_iter
        gpu_ws = CUDAKrylovWorkspace(
            A_gpu, precond_kind="jacobi", diag_inv_gpu=inv_d_gpu, check_every=4
        )

        def _gpu_bicgstab_step(rhs: Any, x0: Any) -> Tuple[Any, bool, int]:
            """
            Solve one transient GPU step via the pre-allocated CUDA BiCGSTAB workspace.

            Parameters
            ----------
            rhs : cupy.ndarray of float, shape (m,)
                Right-hand side vector resident on the GPU.
            x0 : cupy.ndarray of float, shape (m,)
                Warm-start initial guess vector resident on the GPU.

            Returns
            -------
            sol : cupy.ndarray of float, shape (m,)
                Computed solution vector on the GPU.
            converged : bool
                ``True`` when BiCGSTAB exits with convergence code ``0``.
            n_it : int
                Number of BiCGSTAB iterations executed.
            """
            sol, info, n_it = gpu_ws.solve_bicgstab(rhs, x0, cfg.tol, max_it)
            return sol, (info == 0), n_it

        setattr(_gpu_bicgstab_step, "effective_method", "bicgstab")
        setattr(_gpu_bicgstab_step, "effective_preconditioner", "jacobi")
        setattr(_gpu_bicgstab_step, "amg_engine", None)
        setattr(
            _gpu_bicgstab_step,
            "get_graph_stats",
            lambda: (gpu_ws.cuda_graph_captured, gpu_ws.cuda_graph_replays, None),
        )
        return _gpu_bicgstab_step

    eff_method = "bicgstab" if solver_name == "spsolve" else solver_name
    lin_gpu = LinearSystemSolver(
        A,
        method=eff_method,
        preconditioner=precond_val,
        device="cuda",
        tol=cfg.tol,
        max_iter=cfg.max_iter,
        amg_backend=cfg.amg_backend,
        verbose=cfg.verbose,
    )

    def _gpu_iter_step(rhs: Any, x0: Any) -> Tuple[Any, bool, int]:
        return lin_gpu.solve(rhs, x0=x0)

    setattr(_gpu_iter_step, "effective_method", lin_gpu.effective_method)
    setattr(_gpu_iter_step, "effective_preconditioner", lin_gpu.effective_preconditioner)
    setattr(_gpu_iter_step, "amg_engine", lin_gpu.amg_engine)
    setattr(_gpu_iter_step, "get_reduced_residual", lambda: lin_gpu.last_reduced_residual)
    setattr(
        _gpu_iter_step,
        "get_graph_stats",
        lambda: (lin_gpu.cuda_graph_captured, lin_gpu.cuda_graph_replays, lin_gpu.max_coarse_size),
    )
    return _gpu_iter_step


def classify_nodes(
    p: np.ndarray, bc_types: Optional[np.ndarray]
) -> Tuple[np.ndarray, np.ndarray, bool, np.ndarray, np.ndarray, np.ndarray]:
    """
    Classify point-cloud nodes into interior, Dirichlet, and Neumann boolean masks.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    bc_types : ndarray of int, shape (m,), optional
        Per-node boundary classification (``0`` interior, ``1`` Dirichlet, ``2`` Neumann).

    Returns
    -------
    boun_n : ndarray of bool, shape (m,)
        Mask of all geometric boundary nodes.
    inne_n : ndarray of bool, shape (m,)
        Mask of all geometric interior nodes.
    has_neumann : bool
        ``True`` if at least one Neumann node is present.
    is_diri : ndarray of bool, shape (m,)
        Mask of Dirichlet boundary nodes.
    is_neu : ndarray of bool, shape (m,)
        Mask of Neumann boundary nodes.
    is_int : ndarray of bool, shape (m,)
        Mask of interior PDE nodes.
    """
    m = int(p.shape[0])
    boun_n = (p[:, 2] == 1) | (p[:, 2] == 2)
    inne_n = p[:, 2] == 0
    has_neumann = bool(bc_types is not None and np.any(bc_types == 2))
    if has_neumann and bc_types is not None:
        bc_arr = np.asarray(bc_types, dtype=np.int32)
        return boun_n, inne_n, True, (bc_arr == 1), (bc_arr == 2), (bc_arr == 0)
    return (
        boun_n,
        inne_n,
        False,
        np.asarray(boun_n, dtype=bool),
        np.zeros(m, dtype=bool),
        np.asarray(inne_n, dtype=bool),
    )


def has_constant_nullspace(
    K: csr_matrix,
    operator: Optional[np.ndarray] = None,
    tol: float = 1e-10,
) -> bool:
    """
    Check whether ``K`` has a constant nullspace (``K @ 1 == 0``).

    Parameters
    ----------
    K : scipy.sparse.csr_matrix, shape (m, m)
        Assembled sparse system matrix.
    operator : ndarray of float, optional
        Differential operator coefficient vector used to detect nonzero reaction terms.
    tol : float, default=1e-10
        Relative row-residual tolerance for declaring a constant nullspace.

    Returns
    -------
    is_singular : bool
        ``True`` if no nonzero zero-order reaction term is present and ``K @ 1``
        vanishes within ``tol`` relative to each row's L1 norm.
    """
    if operator is not None:
        op_arr = np.asarray(operator, dtype=np.float64).ravel()
        f_react = (
            float(op_arr[14])
            if op_arr.size >= 15
            else (float(op_arr[5]) if op_arr.size == 6 else 0.0)
        )
        if abs(f_react) > 1e-12:
            return False
    m = int(K.shape[0])
    if m == 0:
        return False
    k_ones = np.abs(np.asarray(K @ np.ones(m, dtype=np.float64), dtype=np.float64).ravel())
    row_l1 = np.asarray(np.abs(K).sum(axis=1), dtype=np.float64).ravel()
    return bool(float(np.max(k_ones / np.maximum(row_l1, 1.0))) <= tol)


def apply_pure_neumann_gauge(
    K: csr_matrix,
    R: np.ndarray,
    has_neumann: bool,
    is_diri: np.ndarray,
    verbose: bool = False,
    log: Optional[logging.Logger] = None,
    operator: Optional[np.ndarray] = None,
) -> Tuple[csr_matrix, np.ndarray]:
    """
    Pin reference gauge ``u(p_0) = 0`` when a pure-Neumann PDE has a constant nullspace.

    Parameters
    ----------
    K : scipy.sparse.csr_matrix, shape (m, m)
        Assembled sparse system matrix.
    R : ndarray of float, shape (m,)
        Right-hand side vector.
    has_neumann : bool
        Whether the domain contains Neumann boundary nodes.
    is_diri : ndarray of bool, shape (m,)
        Boolean mask of Dirichlet boundary nodes.
    verbose : bool, default=False
        Emit an info log when gauge pinning is applied.
    log : logging.Logger, optional
        Logger used when ``verbose=True``.
    operator : ndarray of float, optional
        Differential operator coefficient vector checked for reaction terms.

    Returns
    -------
    K_out : scipy.sparse.csr_matrix, shape (m, m)
        Possibly gauge-pinned sparse matrix.
    R_out : ndarray of float, shape (m,)
        Corresponding right-hand side vector.
    """
    # Pin row 0 only when pure-Neumann boundaries leave a constant nullspace;
    # reaction-damped systems such as (Delta u - u = -1) are uniquely solvable.
    if has_neumann and not np.any(is_diri) and has_constant_nullspace(K, operator=operator):
        if verbose and log is not None:
            log.info(
                "\tPure Neumann constant nullspace detected: pinning gauge u(p_0) = 0.0."
            )
        K_lil = K.tolil()
        K_lil[0, :] = 0.0
        K_lil[0, 0] = 1.0
        R[0] = 0.0
        return K_lil.tocsr(), R
    return K, R


def call_field_callable(
    fn: Callable[..., Any],
    x: Any,
    y: Any,
    t: Any = 0.0,
    coef: Any = None,
    nx: Any = None,
    ny: Any = None,
    allow_static: bool = True,
) -> np.ndarray:
    """
    Invoke a user-supplied PDE field callable across supported argument signatures.

    Parameters
    ----------
    fn : callable
        User-defined boundary, initial condition, or forcing function.
    x : float or ndarray of float, shape (...)
        Spatial x-coordinates.
    y : float or ndarray of float, shape (...)
        Spatial y-coordinates.
    t : float or ndarray of float, shape (...), default=0.0
        Time evaluation point(s).
    coef : any, optional
        Optional physical PDE coefficient passed to 4-argument callables.
    nx : ndarray of float, shape (n_neu,), optional
        Outward unit normal x-components on Neumann nodes.
    ny : ndarray of float, shape (n_neu,), optional
        Outward unit normal y-components on Neumann nodes.
    allow_static : bool, default=True
        Allow fallback to ``fn(x, y)`` when time-dependent signatures raise ``TypeError``.

    Returns
    -------
    values : ndarray of float, shape (...)
        Evaluated nodal field values.
    """
    # 1. Build ordered candidate call signatures (normal-aware, time-dependent, then static)
    attempts = []
    if nx is not None and ny is not None:
        attempts.extend(
            [
                lambda: fn(x, y, t, coef, nx, ny),
                lambda: fn(x, y, t, coef=coef, nx=nx, ny=ny),
                lambda: fn(x, y, t, nx, ny),
                lambda: fn(x, y, nx, ny),
            ]
        )
    if coef is not None:
        attempts.append(lambda: fn(x, y, t, coef))
    attempts.append(lambda: fn(x, y, t))
    if allow_static:
        attempts.append(lambda: fn(x, y))

    # 2. Evaluate candidate signatures in priority order until one succeeds
    last_err: Optional[TypeError] = None
    for attempt in attempts:
        try:
            return np.asarray(attempt(), dtype=np.float64)
        except TypeError as exc:
            last_err = exc
    assert last_err is not None
    raise last_err


def evaluate_stationary_dirichlet(
    p: np.ndarray, is_diri: np.ndarray, phi: Any, u_ap: np.ndarray
) -> None:
    """
    Evaluate stationary Dirichlet boundary values onto ``u_ap[is_diri]`` in place.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    is_diri : ndarray of bool, shape (m,)
        Boolean mask of Dirichlet boundary nodes.
    phi : callable, float, or ndarray of float, shape (m,)
        Dirichlet boundary specification.
    u_ap : ndarray of float, shape (m,)
        Solution buffer updated on Dirichlet indices in place.
    """
    if not np.any(is_diri):
        return
    if callable(phi):
        u_ap[is_diri] = np.asarray(phi(p[is_diri, 0], p[is_diri, 1]), dtype=np.float64)
    elif isinstance(phi, np.ndarray):
        u_ap[is_diri] = phi[is_diri]
    elif isinstance(phi, (int, float, np.number)):
        u_ap[is_diri] = float(phi)


def evaluate_nodal_field(
    spec: Any, p: np.ndarray, t0: float, coef: Any, allow_2d_col0: bool = True, name: str = "field"
) -> np.ndarray:
    """
    Evaluate an initial state ``u(x, y, t_0)`` or initial velocity ``g(x, y, t_0)`` at all nodes.

    Parameters
    ----------
    spec : callable, float, ndarray of float, shape (m,) or (m, t), or None
        Field specification (``None`` evaluates to zeros).
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    t0 : float
        Initial time coordinate.
    coef : any
        Optional physical PDE coefficient.
    allow_2d_col0 : bool, default=True
        Accept a 2D ``(m, t)`` array and slice column ``0``.
    name : str, default="field"
        Field label included in validation error messages.

    Returns
    -------
    values : ndarray of float, shape (m,)
        Evaluated nodal field at ``t = t0``.
    """
    m = int(p.shape[0])
    if spec is None:
        return np.zeros(m, dtype=np.float64)
    if callable(spec):
        res = call_field_callable(spec, p[:, 0], p[:, 1], t=t0, coef=coef)
        return np.broadcast_to(res, (m,)).astype(np.float64, copy=True) if res.ndim == 0 else res
    if isinstance(spec, np.ndarray):
        if allow_2d_col0 and spec.ndim == 2 and spec.shape[0] == m:
            return np.asarray(spec[:, 0], dtype=np.float64)
        if spec.ndim == 1 and spec.shape[0] == m:
            return np.asarray(spec, dtype=np.float64)
        raise DimensionMismatchError(f"Data array '{name}' must have shape ({m},).")
    if isinstance(spec, (int, float, np.number)):
        return np.full(m, float(spec), dtype=np.float64)
    return np.zeros(m, dtype=np.float64)


def evaluate_space_time_field(
    spec: Any,
    p: np.ndarray,
    T: np.ndarray,
    coef: Any,
    mask: Optional[np.ndarray] = None,
    normals: Optional[np.ndarray] = None,
    t_start_idx: int = 0,
    strict_array: bool = False,
    name: str = "field",
) -> np.ndarray:
    """
    Evaluate a Dirichlet, Neumann, or source field over masked nodes and time levels.

    Parameters
    ----------
    spec : callable, float, ndarray of float, shape (m,) or (m, t_full), or None
        Space-time field specification.
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    T : ndarray of float, shape (t_full,)
        Discrete time grid.
    coef : any
        Optional physical PDE coefficient.
    mask : ndarray of bool, shape (m,), optional
        Subset of nodes to evaluate (defaults to all ``m`` nodes).
    normals : ndarray of float, shape (m, 2), optional
        Outward unit normal vectors for normal-aware Neumann callables.
    t_start_idx : int, default=0
        First time index evaluated from ``T``.
    strict_array : bool, default=False
        Raise ``DimensionMismatchError`` if an array input has incompatible shape.
    name : str, default="field"
        Field label included in validation error messages.

    Returns
    -------
    out : ndarray of float, shape (n_masked, n_t)
        Dense space-time matrix of evaluated values.
    """
    # 1. Allocate output buffer and exit early on empty selections or None input
    m = int(p.shape[0])
    t_full = int(T.shape[0])
    T_sub = T[t_start_idx:]
    n_t = int(T_sub.shape[0])
    sel = np.ones(m, dtype=bool) if mask is None else mask
    n_sel = int(np.sum(sel))
    out = np.zeros((n_sel, n_t), dtype=np.float64)
    if n_sel == 0 or n_t == 0 or spec is None:
        return out

    # 2. Slice precomputed array specifications or broadcast constant scalars
    if isinstance(spec, np.ndarray):
        if spec.ndim == 2 and spec.shape == (m, t_full):
            return np.asarray(spec[sel, t_start_idx:], dtype=np.float64)
        if spec.ndim == 1 and spec.shape[0] == m:
            out[:, :] = spec[sel, None]
            return out
        if strict_array:
            raise DimensionMismatchError(
                f"Data array '{name}' must have shape ({m}, {t_full}) or ({m},)."
            )
        return out

    if isinstance(spec, (int, float, np.number)):
        out[:, :] = float(spec)
        return out

    # 3. Evaluate callable fields via vectorized fast path or per-step fallback
    if callable(spec):
        xs = p[sel, 0]
        ys = p[sel, 1]
        nx = normals[sel, 0] if normals is not None else None
        ny = normals[sel, 1] if normals is not None else None

        if nx is None:
            try:
                res = call_field_callable(
                    spec, xs[:, None], ys[:, None], t=T_sub[None, :], coef=coef, allow_static=False
                )
                if res.ndim == 0:
                    out[:, :] = float(res)
                    return out
                if res.shape == (n_sel, n_t):
                    return res
                if res.shape == (n_sel, 1):
                    return np.broadcast_to(res, (n_sel, n_t)).astype(np.float64, copy=True)
                if res.shape == (n_sel,):
                    return np.broadcast_to(res[:, None], (n_sel, n_t)).astype(np.float64, copy=True)
            except Exception:
                pass

        for k in range(n_t):
            out[:, k] = call_field_callable(
                spec, xs, ys, t=float(T_sub[k]), coef=coef, nx=nx, ny=ny
            )
    return out


def enforce_explicit_neumann(
    u_curr: np.ndarray, K_csr: csr_matrix, neu_idx: np.ndarray, g_N_col: np.ndarray
) -> None:
    """
    Update Neumann boundary nodal values explicitly in place from interior neighbors.

    Parameters
    ----------
    u_curr : ndarray of float, shape (m,)
        Current solution vector updated on ``neu_idx`` in place.
    K_csr : scipy.sparse.csr_matrix, shape (m, m)
        Sparse operator matrix holding directional Neumann rows.
    neu_idx : ndarray of int, shape (n_neu,)
        Global indices of Neumann boundary nodes.
    g_N_col : ndarray of float, shape (m,)
        Prescribed normal flux vector at the current time level.
    """
    # Solve each boundary row scalar equation explicitly for u[n_node] using interior values.
    for n_node in neu_idx:
        row_start, row_end = K_csr.indptr[n_node], K_csr.indptr[n_node + 1]
        cols = K_csr.indices[row_start:row_end]
        data = K_csr.data[row_start:row_end]
        diag_mask = cols == n_node
        diag_val = data[diag_mask][0] if np.any(diag_mask) else 1.0
        off_sum = float(np.sum(data[~diag_mask] * u_curr[cols[~diag_mask]]))
        u_curr[n_node] = (g_N_col[n_node] - off_sum) / diag_val
