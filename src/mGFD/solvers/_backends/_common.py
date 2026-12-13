"""
Shared Backend Utilities - mGFD Solvers

Overview:
    Centralizes the solver configuration, optional CuPy loader, reusable linear-step factory,
    boundary classification, unified callable/array space-time field evaluators, explicit Neumann
    update, and pure-Neumann gauge pinning shared across the stationary and transient solvers.

Public API:
    LinearSolverConfig              Immutable linear-solver and device configuration dataclass.
    import_cupy                     Lazy CuPy importer with actionable GPU install message.
    make_step_solver                Build reusable CPU/CUDA per-step linear solver for transients.
    classify_nodes                  Classify interior, Dirichlet, and Neumann node masks.
    apply_pure_neumann_gauge        Pin reference node u(p_0) = 0 for pure Neumann systems.
    call_field_callable             Dispatch (x, y[, t[, coef]][, nx, ny]) user callables cleanly.
    evaluate_stationary_dirichlet   Evaluate stationary Dirichlet values on boundary nodes.
    evaluate_nodal_field            Evaluate initial condition or velocity u(x, y, t_0) at all nodes.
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
from mGFD.solvers.linear_solvers import (
    LinearSystemSolver,
    _parse_linear_solver,
    _parse_preconditioner,
)


@dataclass(frozen=True)
class LinearSolverConfig:
    """Encapsulates hardware device, linear solver, preconditioner, tolerances, and verbosity."""

    device: str = "cpu"
    method: str = "spsolve"
    preconditioner: Optional[str] = None
    tol: float = 1e-10
    max_iter: Optional[int] = None
    amg_backend: str = "auto"
    verbose: bool = True


def import_cupy() -> Tuple[Any, Any, Any, Any, Any]:
    """
    import_cupy
    Lazily import CuPy and its sparse linear algebra helpers, raising a clear ImportError if absent.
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
            "CuPy is not installed. Please install it with 'pip install mGFD[gpu]' to use device='cuda'."
        ) from exc


def make_step_solver(
    A: csr_matrix, cfg: LinearSolverConfig
) -> Callable[[Any, Any], Tuple[Any, bool, int]]:
    """
    make_step_solver
    Build a reusable per-step linear solver for implicit transient stepping on CPU or CUDA.
    For CPU, inputs and outputs are NumPy vectors; for CUDA, they stay resident in GPU VRAM.
    """
    solver_name = _parse_linear_solver(cfg.method)
    precond_val = _parse_preconditioner(cfg.preconditioner)

    # 1. Prepare reusable solver on CPU (factorized LU or iterative LinearSystemSolver)
    if cfg.device == "cpu":
        if solver_name == "spsolve":
            solve_lu = factorized(A.tocsc())
            return lambda rhs, _x0: (solve_lu(rhs), True, 1)
        lin_cpu = LinearSystemSolver(
            A,
            method=solver_name,
            preconditioner=cfg.preconditioner,
            device="cpu",
            tol=cfg.tol,
            max_iter=cfg.max_iter,
            amg_backend=cfg.amg_backend,
            verbose=cfg.verbose,
        )
        return lambda rhs, x0: lin_cpu.solve(rhs, x0=x0)

    # 2. CUDA execution branch (system matrix and iterates remain resident in GPU VRAM).
    # When default spsolve is requested on GPU without a preconditioner, run Jacobi-scaled
    # BiCGSTAB to avoid repeated host/device synchronization and direct-factor fill-in.
    cp, cp_csr_matrix, _, cp_LinearOperator, cp_bicgstab = import_cupy()
    if solver_name == "spsolve" and precond_val == "none":
        m = A.shape[0]
        A_gpu = cp_csr_matrix(A)
        diag_A = A.diagonal().astype(np.float64)
        inv_d_gpu = cp.asarray(np.where(np.abs(diag_A) > 1e-14, 1.0 / diag_A, 1.0))
        M_gpu = cp_LinearOperator((m, m), matvec=lambda v: inv_d_gpu * v, dtype=np.float64)
        max_it = 200 if cfg.max_iter is None else cfg.max_iter

        def _gpu_bicgstab_step(rhs: Any, x0: Any) -> Tuple[Any, bool, int]:
            sol, info = cp_bicgstab(
                A_gpu, rhs, x0=x0, M=M_gpu, rtol=cfg.tol, atol=cfg.tol, maxiter=max_it
            )
            return sol, (int(info) == 0), 0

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
    return lambda rhs, x0: lin_gpu.solve(rhs, x0=x0)


def classify_nodes(
    p: np.ndarray, bc_types: Optional[np.ndarray]
) -> Tuple[np.ndarray, np.ndarray, bool, np.ndarray, np.ndarray, np.ndarray]:
    """
    classify_nodes
    Classify point-cloud nodes into interior, Dirichlet, and Neumann boolean masks.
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


def apply_pure_neumann_gauge(
    K: csr_matrix,
    R: np.ndarray,
    has_neumann: bool,
    is_diri: np.ndarray,
    verbose: bool = False,
    log: Optional[logging.Logger] = None,
) -> Tuple[csr_matrix, np.ndarray]:
    """
    apply_pure_neumann_gauge
    Pin gauge u(p_0) = 0 on row 0 when a stationary problem has pure Neumann boundaries (no Dirichlet
    nodes) to eliminate the 1D constant nullspace.
    """
    # Pure-Neumann stationary PDEs are defined only up to an additive constant;
    # replacing row 0 with u(p_0) = 0 removes the 1D constant nullspace.
    if has_neumann and not np.any(is_diri):
        if verbose and log is not None:
            log.info(
                "\tPure Neumann problem detected: pinning gauge u(p_0) = 0.0 to fix nullspace."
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
    call_field_callable
    Invoke a user-supplied PDE field callable by trying supported argument signatures in order
    (normal-aware signatures first when nx/ny are supplied, then (x, y, t, coef), (x, y, t), (x, y)).
    """
    # Build an ordered list of candidate call signatures, prioritizing normal-aware
    # Neumann signatures first, then time-dependent signatures, and static (x, y) last.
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
    evaluate_stationary_dirichlet
    Evaluate stationary Dirichlet boundary condition phi onto u_ap[is_diri] in-place.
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
    evaluate_nodal_field
    Evaluate an initial state u(x, y, t_0) or initial velocity g(x, y, t_0) across all m nodes.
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
    evaluate_space_time_field
    Evaluate a Dirichlet, Neumann, or source specification over masked nodes and T[t_start_idx:]
    into a dense float64 array of shape (n_masked, len(T) - t_start_idx).
    """
    m = int(p.shape[0])
    t_full = int(T.shape[0])
    T_sub = T[t_start_idx:]
    n_t = int(T_sub.shape[0])
    sel = np.ones(m, dtype=bool) if mask is None else mask
    n_sel = int(np.sum(sel))
    out = np.zeros((n_sel, n_t), dtype=np.float64)
    if n_sel == 0 or n_t == 0 or spec is None:
        return out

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

    if callable(spec):
        xs = p[sel, 0]
        ys = p[sel, 1]
        nx = normals[sel, 0] if normals is not None else None
        ny = normals[sel, 1] if normals is not None else None

        # Fast path: 2D vectorized evaluation when no normals are needed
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

        # Per-step evaluation (supports scalar-t branches, normals, and static (x, y) callables)
        for k in range(n_t):
            out[:, k] = call_field_callable(
                spec, xs, ys, t=float(T_sub[k]), coef=coef, nx=nx, ny=ny
            )
    return out


def enforce_explicit_neumann(
    u_curr: np.ndarray, K_csr: csr_matrix, neu_idx: np.ndarray, g_N_col: np.ndarray
) -> None:
    """
    enforce_explicit_neumann
    Update Neumann boundary nodal values explicitly in-place by solving each scalar row equation
    diag_i * u_i + sum_{j != i} K_{ij} u_j = g_N[i].
    """
    # Solve each boundary row scalar equation explicitly for u[n_node] using updated interior values.
    for n_node in neu_idx:
        row_start, row_end = K_csr.indptr[n_node], K_csr.indptr[n_node + 1]
        cols = K_csr.indices[row_start:row_end]
        data = K_csr.data[row_start:row_end]
        diag_mask = cols == n_node
        diag_val = data[diag_mask][0] if np.any(diag_mask) else 1.0
        off_sum = float(np.sum(data[~diag_mask] * u_curr[cols[~diag_mask]]))
        u_curr[n_node] = (g_N_col[n_node] - off_sum) / diag_val
