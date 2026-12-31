"""
mGFD.oop.solver - High-Level PDE Solver Orchestrator

Overview:
    Provides the ``Solver`` class that binds a ``Domain`` and a ``PDE``, dispatches
    stationary and transient execution across unified CPU and CUDA backends, and drives
    goal-oriented meshless h-adaptivity via Dörfler bulk marking.

Public API:
    Solver                      High-level CPU/CUDA PDE solver and adaptive refinement engine.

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
    August, 2026.
Last Modification:
    December, 2026.
"""

import logging
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

from mGFD.oop.cloud import Cloud
from mGFD.oop.domain import Domain
from mGFD.oop.pde import PDE
from mGFD.solvers._backends._common import LinearSolverConfig
from mGFD.solvers._backends.stationary import solve_stationary
from mGFD.solvers._backends.time_derivative1 import (
    SUPPORTED_TIME_SCHEMES,
    solve_time_derivative1,
)
from mGFD.solvers._backends.time_derivative2 import solve_time_derivative2
from mGFD.solvers.linear_solvers import (
    _parse_amg_backend,
    _parse_linear_solver,
    _parse_preconditioner,
)
from mGFD.solvers.results import SolverResult
from mGFD.spatial.adaptivity import _parse_error_indicator, compute_error_indicator, refine_cloud
from mGFD.spatial.gammas import _parse_spatial_order
from mGFD.temporal.cfl import estimate_cfl_dt

logger = logging.getLogger(__name__)


class Solver:
    """
    High-level meshless PDE solver on CPU and CUDA GPU hardware.

    Parameters
    ----------
    domain : Domain
        Physical domain combining point cloud geometry and boundary conditions.
    pde : PDE
        Partial differential equation definition.
    device : {'cpu', 'cuda'}, default='cpu'
        Execution hardware backend.
    cfl : float, default=0.5
        Courant-Friedrichs-Lewy safety factor for automatic time stepping.
    implicit : bool, default=True
        Use implicit time stepping when ``True`` (explicit Euler/leapfrog when ``False``).
    lam : float, optional
        Implicit time integration parameter (defaults to ``0.5`` Crank-Nicolson
        theta for ``order=1`` and ``0.25`` trapezoidal Newmark beta for ``order=2``).
    nvec : int, optional
        Neighbors per stencil star. Defaults to ``15`` for ``spatial_order=2`` and
        ``25`` for ``spatial_order=4``. Explicitly supplied ``cloud.neighbors`` takes
        precedence when its shape and ``spatial_order=4`` minimum width are valid;
        automatically cached stars are keyed by cloud geometry and construction settings.
    upwind : bool, optional
        Enable operator-split upwind advection stencils.
    verbose : bool, default=True
        Log progress messages during execution.
    symmetric : bool, default=False
        Apply conservative interior Laplacian symmetrization for ``order=2`` waves
        (disables the resolvent velocity filter and uses algebraic Neumann rows for
        strictly energy-conserving second-order wave runs).
    spatial_order : {2, 4}, default=2
        Spatial Taylor reconstruction order.
    linear_solver : {'spsolve', 'cg', 'pcg', 'bicgstab', 'gmres', 'amg'}, default='spsolve'
        Linear algebra solver used to invert sparse systems. Stationary ``'spsolve'``
        computes both full and Dirichlet-reduced residuals and checks finiteness plus
        pinned residual ``<= max(1e3 * tol, 1e-6)``; transient CPU ``'spsolve'`` reuses
        one LU factorization per distinct system matrix and checks finiteness only
        (``reduced_residual=None``). On transient CUDA runs (``order in {1, 2}``),
        requesting ``'spsolve'`` with ``preconditioner='none'`` selects full-system
        Jacobi-preconditioned ``'bicgstab'`` outside ``LinearSystemSolver``
        (``reduced_residual=None``).
    preconditioner : {'none', 'jacobi', 'ilu', 'amg'}, optional
        Preconditioner paired with Krylov solvers (set automatically for ``'amg'``).
    tol : float, default=1e-10
        Relative residual tolerance for iterative and AMG solvers.
    max_iter : int, optional
        Maximum Krylov or AMG iterations per linear solve.
    amg_backend : {'auto', 'pyamg', 'native'}, default='auto'
        Multigrid engine selector (``'auto'`` uses PyAMG on CPU if installed,
        otherwise ``NativeAMG``).
    time_scheme : {'auto', 'theta', 'bdf2', 'bdf3', 'bdf4'}, default='auto'
        Implicit time-integration scheme for first-order transient PDEs
        (``order=1``). ``'auto'`` uses Crank-Nicolson (``'theta'``) at
        ``spatial_order=2`` and 4th-order ``'bdf4'`` at ``spatial_order=4``.
    wave_filter : bool, default=True
        Apply the third-order real resolvent velocity filter
        $F_3(v) = 3 R v - 3 R^2 v + R^3 v$ ($R = (I - (h_{\\text{avg}}^2 / c^2) K)^{-1}$)
        on implicit `order=2` wave solves when `symmetric=False`.
    """

    def __init__(
        self,
        domain: Domain,
        pde: PDE,
        device: str = "cpu",
        cfl: float = 0.5,
        implicit: bool = True,
        lam: Optional[float] = None,
        nvec: Optional[int] = None,
        upwind: Optional[bool] = None,
        verbose: bool = True,
        symmetric: bool = False,
        spatial_order: int = 2,
        linear_solver: str = "spsolve",
        preconditioner: Optional[str] = None,
        tol: float = 1e-10,
        max_iter: Optional[int] = None,
        amg_backend: str = "auto",
        time_scheme: str = "auto",
        wave_filter: bool = True,
    ) -> None:
        """
        Validate solver options and store the domain, PDE, and backend settings.
        """
        # 1. Parse and validate discretization and linear solver options
        order_val = _parse_spatial_order(spatial_order)
        lin_val = _parse_linear_solver(linear_solver)
        precond_val = _parse_preconditioner(preconditioner)
        amg_val = _parse_amg_backend(amg_backend)
        scheme_val = time_scheme.strip().lower()
        if scheme_val not in SUPPORTED_TIME_SCHEMES:
            raise ValueError(
                f"Unsupported time_scheme='{time_scheme}'. Supported: {SUPPORTED_TIME_SCHEMES}."
            )
        if lin_val == "amg":
            precond_val = "amg"

        # 2. Store domain, PDE, stepping, and solver configuration attributes
        self.domain = domain
        self.pde = pde
        self.device = device.lower()
        self.cfl = cfl
        self.implicit = implicit
        self.lam = float(lam) if lam is not None else (0.25 if pde.order == 2 else 0.5)
        self.nvec = int(nvec) if nvec is not None else (25 if order_val == 4 else 15)
        self.upwind = upwind
        self.verbose = verbose
        self.symmetric = symmetric
        self.spatial_order = order_val
        self.linear_solver = lin_val
        self.preconditioner = precond_val
        self.tol = float(tol)
        self.max_iter = max_iter
        self.amg_backend = amg_val
        self.time_scheme = scheme_val
        self.wave_filter = bool(wave_filter)

    def _build_solver_config(self) -> LinearSolverConfig:
        """
        Package hardware and linear-algebra settings for backend routines.

        Returns
        -------
        LinearSolverConfig
            Configuration object forwarded to stationary and transient backends.
        """
        return LinearSolverConfig(
            device=self.device,
            method=self.linear_solver,
            preconditioner=self.preconditioner,
            tol=self.tol,
            max_iter=self.max_iter,
            amg_backend=self.amg_backend,
            verbose=self.verbose,
        )

    def _resolve_boundaries(
        self,
        bc_callable: Any,
        t_span: Optional[Tuple[float, float]] = None,
        t_use: Optional[int] = None,
        coef_val: Optional[List[float]] = None,
    ) -> Tuple[Optional[np.ndarray], Optional[np.ndarray], Any, Any]:
        """
        Prepare boundary flags, outward normals, and Dirichlet/Neumann data.

        Parameters
        ----------
        bc_callable : BoundaryCondition
            Domain boundary condition object.
        t_span : tuple of (float, float), optional
            Physical time interval for transient boundary evaluation.
        t_use : int, optional
            Number of discrete time levels for transient solves.
        coef_val : list of float, optional
            Equation parameters forwarded to transient boundary callables.

        Returns
        -------
        bc_types : ndarray of int32, shape (m,), or None
            Per-node boundary flags, or ``None`` for pure Dirichlet domains.
        normals : ndarray of float, shape (m, 2), or None
            Outward unit normal vectors on boundary nodes when available.
        bc_data : BoundaryCondition or ndarray of float, shape (m,) or (m, t)
            Dirichlet boundary callable or evaluated nodal values.
        neumann_data : ndarray of float, shape (m,) or (m, t), or None
            Evaluated Neumann flux values, or ``None`` for pure Dirichlet domains.
        """
        if not self.domain.has_neumann:
            return None, self.domain.cloud.normals, bc_callable, None

        if self.domain.cloud.normals is None:
            self.domain.cloud.estimate_normals()
        normals = self.domain.cloud.normals

        if t_span is None or t_use is None:
            bc_types, g_D, g_N = self.domain.classify_boundary_nodes()
            return bc_types, normals, g_D, g_N

        T_eval = np.linspace(t_span[0], t_span[1], t_use)
        bc_types, g_D_mat, g_N_mat = self.domain.classify_transient_boundaries(
            T_eval, coef_val or []
        )
        return bc_types, normals, g_D_mat, g_N_mat

    def _resolve_time_stepping(
        self,
        p: np.ndarray,
        op: np.ndarray,
        vec: Optional[np.ndarray],
        t_span: Tuple[float, float],
        dt: Optional[float],
        order: int,
    ) -> Tuple[float, int, float, List[float]]:
        """
        Compute discrete step size, step count, actual CFL, and float coefficients.

        Parameters
        ----------
        p : ndarray of float, shape (m, 3)
            Point cloud coordinates and boundary flags.
        op : ndarray of float
            Differential operator coefficient vector.
        vec : ndarray of int, shape (m, nvec), optional
            Cached neighbor index matrix.
        t_span : tuple of (float, float)
            Physical time interval ``(t_start, t_end)``.
        dt : float, optional
            Explicit time step override, or ``None`` for CFL estimation. When supplied,
            both endpoints of ``t_span`` are preserved by rounding the interval count
            ``n_intervals = max(1, round((t_end - t_start) / dt))``, integrating with
            spacing ``(t_end - t_start) / n_intervals``, and scaling ``actual_cfl``
            linearly with the actual step size.
        order : {1, 2}
            Temporal derivative order of the PDE.

        Returns
        -------
        dt_use : float
            Actual uniform discrete time step used in integration.
        t_use : int
            Number of discrete time levels (``n_intervals + 1``).
        actual_cfl : float
            Effective CFL number associated with ``dt_use``.
        coef_val : list of float
            Float-converted PDE parameters forwarded to backend callables.

        Raises
        ------
        ValueError
            If an explicit ``dt`` is non-positive.
        """
        t_len = float(t_span[1] - t_span[0])
        dt_est, t_est, cfl_est = estimate_cfl_dt(
            p, op, cfl=self.cfl, order=order, vec=vec, t_end=t_len, implicit=self.implicit
        )
        self.domain.boundary.t_span = t_span
        if dt is not None:
            dt_req = float(dt)
            if dt_req <= 0.0:
                raise ValueError("Time step 'dt' must be positive.")
            n_intervals = max(1, int(round(t_len / dt_req)))
            t_use = n_intervals + 1
            dt_use = t_len / float(n_intervals)
            actual_cfl = float(cfl_est * (dt_use / dt_est)) if dt_est > 0.0 else float(cfl_est)
        else:
            dt_use = float(dt_est)
            t_use = int(t_est)
            actual_cfl = float(cfl_est)
        coef_val = (
            [float(x) for x in self.pde.coef] if isinstance(self.pde.coef, (list, tuple)) else []
        )
        return dt_use, t_use, actual_cfl, coef_val

    def solve(
        self,
        t_span: Tuple[float, float] = (0.0, 1.0),
        dt: Optional[float] = None,
    ) -> SolverResult:
        """
        Solve the configured PDE over ``t_span`` (ignored for stationary PDEs).

        Parameters
        ----------
        t_span : tuple of (float, float), default=(0.0, 1.0)
            Physical time interval ``(t_start, t_end)`` for transient problems.
        dt : float, optional
            Explicit time step override. Estimated automatically via CFL when ``None``.
            To preserve both endpoints of ``t_span``, the interval count is rounded to
            ``n_intervals = max(1, round((t_end - t_start) / dt))``; integration uses
            spacing ``(t_end - t_start) / n_intervals``, and ``SolverResult`` returns
            that actual ``dt`` and the linearly scaled ``cfl``.

        Returns
        -------
        SolverResult
            Solution field, neighbor matrix, convergence status, and telemetry.

        Raises
        ------
        ValueError
            If the PDE operator is undefined or ``pde.order`` is not in ``{0, 1, 2}``.
        """
        # 1. Validate operator, neighbor stars, and backend configuration
        start_time = time.perf_counter()
        p = self.domain.points
        bc_callable = self.domain.boundary
        op = self.pde.operator
        if op is None:
            raise ValueError(
                "PDE operator is undefined. Ensure the PDE was initialized with a valid operator."
            )

        upwind_flag = False if self.upwind is None else self.upwind
        op_arr = np.asarray(op, dtype=np.float64).flatten()
        cloud = self.domain.cloud
        req_key = (
            cloud._coords_fingerprint(),
            int(self.nvec),
            int(self.spatial_order),
            bool(upwind_flag),
            float(op_arr[0]) if upwind_flag and op_arr.size >= 1 else 0.0,
            float(op_arr[1]) if upwind_flag and op_arr.size >= 2 else 0.0,
        )

        # Reuse explicit user-supplied neighbors (if shape/width are valid) or
        # automatically cached stars whose construction key matches this solve.
        vec = cloud.neighbors
        keep_explicit = False
        if vec is not None:
            if vec.shape[0] != p.shape[0]:
                vec = None
            elif cloud._neighbors_explicit:
                keep_explicit = True
            elif cloud._neighbors_cache_key != req_key:
                vec = None

        # Recompute cached stars if they are too small for fourth-order stencils
        if self.spatial_order == 4 and vec is not None:
            inner_mask = p[:, 2] == 0
            too_small = vec.shape[1] < 15 or (
                np.any(inner_mask) and int(np.median(np.sum(vec[inner_mask] != -1, axis=1))) < 15
            )
            if too_small:
                vec = None
                keep_explicit = False

        solver_stats: Dict[str, Any] = {}
        cfg = self._build_solver_config()

        # 2. Stationary elliptic PDEs (order=0: L u = f)
        if self.pde.order == 0:
            f_src = self.pde.source if self.pde.source is not None else 0.0
            bc_types, normals, phi_val, neu_val = self._resolve_boundaries(bc_callable)
            u_ap, vec, converged = solve_stationary(
                p,
                phi_val,
                f_src,
                op,
                upwind_flag,
                vec,
                self.nvec,
                cfg,
                bc_types=bc_types,
                normals=normals,
                neumann_val=neu_val,
                spatial_order=self.spatial_order,
                stats=solver_stats,
            )
            if not keep_explicit:
                cloud._set_auto_neighbors(vec, req_key)
            return SolverResult(
                solution=u_ap,
                neighbors=vec,
                converged=converged,
                compute_time=time.perf_counter() - start_time,
                p=p,
                linear_solver=self.linear_solver,
                preconditioner=self.preconditioner,
                iterations=solver_stats.get("iterations"),
                effective_linear_solver=solver_stats.get("effective_linear_solver"),
                effective_preconditioner=solver_stats.get("effective_preconditioner"),
                residual=solver_stats.get("residual"),
                solver_stats=solver_stats,
                reduced_residual=solver_stats.get("reduced_residual"),
                compatible=solver_stats.get("compatible"),
            )

        # 3. First-order transient PDEs (order=1: u_t = L u + F)
        if self.pde.order == 1:
            dt_use, t_use, actual_cfl, coef_val = self._resolve_time_stepping(
                p, op, vec, t_span, dt, order=1
            )
            bc_types, normals, bc_in, neu_in = self._resolve_boundaries(
                bc_callable, t_span, t_use, coef_val
            )
            u_ap, vec, converged = solve_time_derivative1(
                p,
                t_use,
                coef_val,
                op,
                upwind_flag,
                vec,
                self.nvec,
                self.implicit,
                self.lam,
                cfg,
                ic=self.pde.ic,
                bc=bc_in,
                source=self.pde.source,
                t_span=t_span,
                bc_types=bc_types,
                normals=normals,
                neumann_val=neu_in,
                spatial_order=self.spatial_order,
                stats=solver_stats,
                time_scheme=self.time_scheme,
            )
            if not keep_explicit:
                cloud._set_auto_neighbors(vec, req_key)
            return SolverResult(
                solution=u_ap,
                neighbors=vec,
                converged=converged,
                compute_time=time.perf_counter() - start_time,
                dt=dt_use,
                cfl=actual_cfl,
                t_steps=t_use,
                p=p,
                linear_solver=self.linear_solver,
                preconditioner=self.preconditioner,
                iterations=solver_stats.get("iterations"),
                t_span=t_span,
                effective_linear_solver=solver_stats.get("effective_linear_solver"),
                effective_preconditioner=solver_stats.get("effective_preconditioner"),
                residual=solver_stats.get("residual"),
                solver_stats=solver_stats,
                reduced_residual=solver_stats.get("reduced_residual"),
                compatible=solver_stats.get("compatible"),
            )

        # 4. Second-order hyperbolic wave PDEs (order=2: u_tt + eta u_t = L u + F)
        if self.pde.order == 2:
            damping_val = getattr(self.pde, "damping", None)
            if damping_val is None:
                damping_val = (
                    self.pde.coef.get("damping", 0.0) if isinstance(self.pde.coef, dict) else 0.0
                )
            alpha_val = getattr(self.pde, "alpha", None)
            if alpha_val is None:
                alpha_val = (
                    self.pde.coef.get("alpha", 0.0) if isinstance(self.pde.coef, dict) else 0.0
                )
            g_val = getattr(self.pde, "g", 0.0)
            g_val = 0.0 if g_val is None else g_val
            symmetric_val = getattr(self.pde, "symmetric", getattr(self, "symmetric", False))
            wave_filter_val = getattr(self.pde, "wave_filter", getattr(self, "wave_filter", True))

            dt_use, t_use, actual_cfl, coef_val = self._resolve_time_stepping(
                p, op, vec, t_span, dt, order=2
            )
            bc_types, normals, bc_in, neu_in = self._resolve_boundaries(
                bc_callable, t_span, t_use, coef_val
            )
            u_ap, vec, converged = solve_time_derivative2(
                p,
                g_val,
                t_use,
                coef_val,
                op,
                upwind_flag,
                vec,
                self.nvec,
                self.implicit,
                self.lam,
                cfg,
                ic=self.pde.ic,
                bc=bc_in,
                source=self.pde.source,
                damping=damping_val,
                alpha=alpha_val,
                t_span=t_span,
                symmetric=symmetric_val,
                bc_types=bc_types,
                normals=normals,
                neumann_val=neu_in,
                spatial_order=self.spatial_order,
                stats=solver_stats,
                wave_filter=wave_filter_val,
            )
            if not keep_explicit:
                cloud._set_auto_neighbors(vec, req_key)
            return SolverResult(
                solution=u_ap,
                neighbors=vec,
                converged=converged,
                compute_time=time.perf_counter() - start_time,
                dt=dt_use,
                cfl=actual_cfl,
                t_steps=t_use,
                p=p,
                linear_solver=self.linear_solver,
                preconditioner=self.preconditioner,
                iterations=solver_stats.get("iterations"),
                t_span=t_span,
                effective_linear_solver=solver_stats.get("effective_linear_solver"),
                effective_preconditioner=solver_stats.get("effective_preconditioner"),
                residual=solver_stats.get("residual"),
                solver_stats=solver_stats,
                reduced_residual=solver_stats.get("reduced_residual"),
                compatible=solver_stats.get("compatible"),
            )

        raise ValueError(f"Unsupported PDE order: {self.pde.order}")

    def solve_adaptive(
        self,
        t_span: Tuple[float, float] = (0.0, 1.0),
        dt: Optional[float] = None,
        max_levels: int = 3,
        tol: float = 1e-3,
        refine_fraction: float = 0.15,
        dorfler_theta: Optional[float] = None,
        indicator: str = "combined",
        max_nodes: Optional[int] = None,
        min_spacing_factor: float = 0.50,
    ) -> SolverResult:
        """
        Run an iterative meshless h-adaptive loop (solve -> estimate -> mark -> refine).

        Parameters
        ----------
        t_span : tuple of (float, float), default=(0.0, 1.0)
            Physical time interval for transient PDEs.
        dt : float, optional
            Explicit time step override.
        max_levels : int, default=3
            Maximum number of adaptive refinement passes (``>= 0``).
        tol : float, default=1e-3
            Stopping threshold on the maximum interior error indicator.
        refine_fraction : float, default=0.15
            Top fraction of interior nodes marked when ``dorfler_theta`` is ``None``.
        dorfler_theta : float, optional
            Bulk marking threshold in ``(0, 1]`` overriding ``refine_fraction``.
        indicator : {'gradient', 'curvature', 'residual', 'combined'}, default='combined'
            Local a posteriori error indicator method.
        max_nodes : int, optional
            Optional cap on total cloud node count.
        min_spacing_factor : float, default=0.50
            Minimum spacing ratio relative to local ``h_i`` for inserted nodes.

        Returns
        -------
        SolverResult
            Final refined solution with ``adaptive_history`` populated.

        Raises
        ------
        ValueError
            If ``max_levels < 0``, ``tol < 0``, or ``indicator`` is unknown.
        """
        # 1. Validate adaptive parameters and initialize loop state
        if int(max_levels) < 0:
            raise ValueError(f"max_levels must be >= 0, received {max_levels}.")
        if float(tol) < 0.0:
            raise ValueError(f"tol must be >= 0.0, received {tol}.")
        indicator_norm = _parse_error_indicator(indicator)

        total_start = time.perf_counter()
        history: List[Dict[str, Any]] = []
        added_prev = 0
        result: Optional[SolverResult] = None

        # 2. Run iterative solve, estimate, mark, and refine loop without global remeshing
        for level in range(int(max_levels) + 1):
            result = self.solve(t_span=t_span, dt=dt)
            p_curr = self.domain.points
            inner_mask = p_curr[:, 2] == 0.0
            src_eval = self.pde.source if self.pde.order == 0 else None

            # Estimate local a posteriori error strictly on interior nodes
            eta = compute_error_indicator(
                p_curr,
                result.neighbors,
                result.solution,
                operator=self.pde.operator,
                source=src_eval,
                method=indicator_norm,
            )

            max_ind = float(np.max(eta)) if eta.size > 0 else 0.0
            rms_ind = float(np.sqrt(np.mean(eta[inner_mask] ** 2))) if np.any(inner_mask) else 0.0

            history.append(
                {
                    "level": level,
                    "num_nodes": int(p_curr.shape[0]),
                    "added_nodes": int(added_prev),
                    "max_indicator": max_ind,
                    "rms_indicator": rms_ind,
                    "compute_time": float(result.compute_time),
                    "converged": bool(result.converged),
                }
            )

            if self.verbose:
                logger.info(
                    "Adaptive level %d: nodes=%d (+%d), max_eta=%.3e, rms_eta=%.3e",
                    level,
                    p_curr.shape[0],
                    added_prev,
                    max_ind,
                    rms_ind,
                )

            # Stop on level cap, tolerance satisfaction, or global node budget
            if level >= int(max_levels) or max_ind <= float(tol):
                break
            if max_nodes is not None and p_curr.shape[0] >= int(max_nodes):
                break

            # Insert certified interior nodes and rebuild Domain preserving all boundary rules
            remaining = (int(max_nodes) - int(p_curr.shape[0])) if max_nodes is not None else None
            p_refined = refine_cloud(
                p_curr,
                eta,
                refine_fraction=refine_fraction,
                dorfler_theta=dorfler_theta,
                min_spacing_factor=min_spacing_factor,
                max_new_points=remaining,
                normals=self.domain.cloud.normals,
            )

            added_prev = int(p_refined.shape[0] - p_curr.shape[0])
            if added_prev <= 0:
                break

            old_comps = self.domain.cloud.boundary_components
            new_comps: Optional[np.ndarray] = None
            if old_comps is not None and old_comps.shape[0] == p_curr.shape[0]:
                new_comps = np.concatenate([old_comps, np.zeros(added_prev, dtype=np.int64)])
            self.domain = Domain(
                Cloud(p_refined, boundary_components=new_comps),
                self.domain.boundaries,
            )

        # 3. Attach adaptive refinement history and total elapsed time
        assert result is not None
        result.adaptive_history = history
        result.compute_time = time.perf_counter() - total_start
        return result

    def __repr__(self) -> str:
        """
        Return a string representation of the configured PDE solver.
        """
        return (
            f"Solver(domain={self.domain}, pde={self.pde}, device='{self.device}', "
            f"cfl={self.cfl}, spatial_order={self.spatial_order}, "
            f"linear_solver='{self.linear_solver}', preconditioner='{self.preconditioner}')"
        )
