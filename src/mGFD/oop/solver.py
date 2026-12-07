"""
mGFD.oop.solver - Solver Orchestrator for mGFD OOP Interface

Overview:
    This module provides the high-level Solver class that binds a Domain (Cloud + Boundary)
    and a PDE (Physics), dispatches execution to CPU or CUDA backends, and returns a SolverResult.

Public API:
    Solver      High-level PDE solver class with fluid .solve() interface.

Credits:
    All the codes presented below were developed by:
        Dr. Gerardo Tinoco-Guerrero
        Dr. Francisco Javier Domínguez-Mota
        Dr. José Alberto Guzmán-Torres
        Universidad Michoacana de San Nicolás de Hidalgo
        gerardo.tinoco@umich.mx

Date:
    September, 2026.
"""

## Library importation.
import logging                                                                                                                          # Standard logging module.
import time                                                                                                                             # Performance timing utilities.
import numpy as np                                                                                                                      # Core numerical operations.
from typing import Dict, Tuple, Optional, Any, Union, List                                                                              # Type hinting interfaces.

from mGFD.oop.cloud import Cloud                                                                                                        # Point cloud abstraction class.
from mGFD.oop.domain import Domain                                                                                                      # Domain abstraction class.
from mGFD.oop.pde import PDE                                                                                                            # PDE physics classes.
from mGFD.solvers.linear_solvers import _parse_amg_backend, _parse_linear_solver, _parse_preconditioner                                 # Linear solver parameter validators.
from mGFD.solvers.results import SolverResult                                                                                           # Standardized SolverResult object.
from mGFD.spatial.adaptivity import _parse_error_indicator, compute_error_indicator, refine_cloud                                       # Meshless h-adaptivity utilities.
from mGFD.spatial.gammas import _parse_spatial_order, _parse_weight_kernel                                                              # Spatial order and weight kernel validators.
from mGFD.temporal.cfl import estimate_cfl_dt                                                                                           # CFL estimation module.

logger = logging.getLogger(__name__)                                                                                                    # Module level logger.

class Solver:                                                                                                                           # Solver class definition.
    """
    mGFD High-Level PDE Solver.
    
    Orchestrates execution of physical PDE problems over meshless domains using CPU or CUDA backends.
    Binds the geometry (Cloud), boundary conditions (Dirichlet/Neumann), and physics (PDE) into a single 
    executable unit that routes to the appropriate transient or stationary solver backend.
    """
    def __init__(self, domain: Domain, pde: PDE, device: str = "cpu", cfl: float = 0.5,                                                 # Constructor part 1.
                 implicit: bool = True, lam: float = 0.5, nvec: Optional[int] = None, upwind: Optional[bool] = None,                    # Constructor part 2.
                 verbose: bool = True, symmetric: bool = True, weight_kernel: str = "unweighted",                                       # Constructor part 3.
                 spatial_order: int = 2, linear_solver: str = "spsolve",                                                                # Constructor part 4.
                 preconditioner: Optional[str] = None, tol: float = 1e-10,                                                              # Constructor part 5.
                 max_iter: Optional[int] = None, amg_backend: str = "auto") -> None:                                                    # Constructor part 6.
        """
        __init__
        Initialize Solver with Domain, PDE, hardware device, CFL parameter, stencil, and linear solver options.
        
        Input:
            domain          Domain                  Physical domain (Cloud + BoundaryCondition).
            pde             PDE                     PDE physics formulation definition.
            device          str                     Execution hardware backend ('cpu' or 'cuda'). Default is 'cpu'.
            cfl             float                   Courant-Friedrichs-Lewy safety factor. Default is 0.5.
            implicit        bool                    Use implicit time stepping scheme. Default is True.
            lam             float                   Time integration parameter (Theta/Beta). Default is 0.5 (Crank-Nicolson / avg acc).
            nvec            Optional[int]           Neighborhood stencil size (default: 15 for order 2, 25 for order 4).
            upwind          Optional[bool]          Use directional upwind-biased stencils. Default is None (auto-selected).
            verbose         bool                    Print solver execution progress to console. Default is True.
            symmetric       bool                    Enforce conservative Laplacian symmetrization. Default is True.
            weight_kernel   str                     Radial weight kernel for GFD stencils ('unweighted', 'inverse_distance',
                                                    'wendland_c2', 'wendland_c4', 'cubic_spline', 'quartic_spline').
            spatial_order   int                     Spatial Taylor reconstruction order (2 or 4). Default is 2.
            linear_solver   str                     Linear algebra solver ('spsolve', 'cg', 'bicgstab', 'gmres', 'amg').
            preconditioner  Optional[str]           Preconditioner ('none', 'jacobi', 'ilu', 'amg'). Default is None.
            tol             float                   Relative residual tolerance for iterative/AMG solvers (default: 1e-10).
            max_iter        Optional[int]           Maximum Krylov/AMG iterations per linear solve (default: auto).
            amg_backend     str                     AMG backend ('auto', 'pyamg', 'native'). Default is 'auto'.
        """
        # 0. Input validation
        _parse_weight_kernel(weight_kernel)                                                                                             # Validate radial weight kernel upfront.
        order_val   = _parse_spatial_order(spatial_order)                                                                               # Validate spatial order upfront.
        lin_val     = _parse_linear_solver(linear_solver)                                                                               # Validate linear solver upfront.
        precond_val = _parse_preconditioner(preconditioner)                                                                             # Validate preconditioner upfront.
        amg_val     = _parse_amg_backend(amg_backend)                                                                                   # Validate AMG backend upfront.
        if lin_val == "amg":                                                                                                            # Standalone AMG implies AMG preconditioner.
            precond_val = "amg"                                                                                                         # Normalize preconditioner metadata.
        nvec_val    = int(nvec) if nvec is not None else (25 if order_val == 4 else 15)                                                 # Auto-select stencil size by spatial order.

        # 1. Physics, geometry, and hardware settings
        self.domain   = domain                                                                                                          # Store physical domain object.
        self.pde      = pde                                                                                                             # Store PDE physics object.
        self.device   = device.lower()                                                                                                  # Store hardware device string.
        self.cfl      = cfl                                                                                                             # Store CFL safety factor.
        self.implicit = implicit                                                                                                        # Store implicit integration flag.

        # 2. Solver algorithmic parameters and flags
        self.lam            = lam                                                                                                       # Store implicit time scheme parameter (theta/beta).
        self.nvec           = nvec_val                                                                                                  # Store neighbor stencil size.
        self.upwind         = upwind                                                                                                    # Store upwind stencil selection.
        self.verbose        = verbose                                                                                                   # Store verbose logging flag.
        self.symmetric      = symmetric                                                                                                 # Store conservative symmetrization flag.
        self.weight_kernel  = weight_kernel                                                                                             # Store radial weight kernel name.
        self.spatial_order  = order_val                                                                                                 # Store spatial Taylor reconstruction order.
        self.linear_solver  = lin_val                                                                                                   # Store canonical linear solver name.
        self.preconditioner = precond_val                                                                                               # Store canonical preconditioner name.
        self.tol            = float(tol)                                                                                                # Store iterative convergence tolerance.
        self.max_iter       = max_iter                                                                                                  # Store optional iteration cap.
        self.amg_backend    = amg_val                                                                                                   # Store canonical AMG backend selector.

    def _common_solver_kwargs(self, solver_stats: Dict[str, Any]) -> Dict[str, Any]:                                                    # Build shared backend keyword arguments.
        """
        _common_solver_kwargs
        Collect spatial, linear-algebra, and telemetry options forwarded identically to all 6 backends.
        """
        return {                                                                                                                        # Shared backend options dictionary.
            "verbose": self.verbose,                                                                                                    # Structured logging flag.
            "weight_kernel": self.weight_kernel,                                                                                        # Radial weight kernel name.
            "spatial_order": self.spatial_order,                                                                                        # Taylor reconstruction order (2 or 4).
            "linear_solver": self.linear_solver,                                                                                        # Linear solver method.
            "preconditioner": self.preconditioner,                                                                                      # Preconditioner method.
            "tol": self.tol,                                                                                                            # Krylov/AMG relative tolerance.
            "max_iter": self.max_iter,                                                                                                  # Optional iteration cap.
            "amg_backend": self.amg_backend,                                                                                            # AMG engine selector.
            "stats": solver_stats,                                                                                                      # Output telemetry dictionary.
        }                                                                                                                               # End shared kwargs dict.

    def _load_backend(self, kind: str) -> Any:                                                                                          # Load CPU or CUDA solver entrypoint.
        """
        _load_backend
        Dynamically import the CPU or CUDA backend callable for 'stationary', 'time_derivative1', or 'time_derivative2'.
        """
        if self.device == "cpu":                                                                                                        # CPU backend branch.
            if kind == "stationary":                                                                                                    # Stationary CPU solver.
                from mGFD.solvers._backends.cpu.stationary import solve_cpu as solve_cpu_stat                                           # Import CPU stationary solver.
                return solve_cpu_stat                                                                                                   # Return callable.
            if kind == "time_derivative1":                                                                                              # 1st-order transient CPU solver.
                from mGFD.solvers._backends.cpu.time_derivative1 import solve_cpu as solve_cpu_td1                                      # Import CPU TD1 solver.
                return solve_cpu_td1                                                                                                    # Return callable.
            from mGFD.solvers._backends.cpu.time_derivative2 import solve_cpu as solve_cpu_td2                                          # Import CPU TD2 solver.
            return solve_cpu_td2                                                                                                        # Return callable.

        if kind == "stationary":                                                                                                        # Stationary CUDA solver.
            from mGFD.solvers._backends.cuda.stationary import solve_cuda as solve_cuda_stat                                            # Import CUDA stationary solver.
            return solve_cuda_stat                                                                                                      # Return callable.
        if kind == "time_derivative1":                                                                                                  # 1st-order transient CUDA solver.
            from mGFD.solvers._backends.cuda.time_derivative1 import solve_cuda as solve_cuda_td1                                       # Import CUDA TD1 solver.
            return solve_cuda_td1                                                                                                       # Return callable.
        from mGFD.solvers._backends.cuda.time_derivative2 import solve_cuda as solve_cuda_td2                                           # Import CUDA TD2 solver.
        return solve_cuda_td2                                                                                                           # Return callable.

    def _resolve_boundaries(self,                                                                                                       # Resolve stationary or transient BC arrays.
                            bc_callable: Any,                                                                                           # Domain boundary wrapper.
                            t_span: Optional[Tuple[float, float]] = None,                                                               # Optional transient time span.
                            t_use: Optional[int] = None,                                                                                # Optional discrete step count.
                            coef_val: Optional[List[float]] = None) -> Tuple[Optional[np.ndarray], Optional[np.ndarray], Any, Any]:     # Return (bc_types, normals, bc_in, neu_in).
        """
        _resolve_boundaries
        Prepare boundary classification, outward normals, Dirichlet data, and Neumann flux inputs.
        """
        if not self.domain.has_neumann:                                                                                                 # Pure Dirichlet fast path.
            return None, self.domain.cloud.normals, bc_callable, None                                                                   # No Neumann classification needed.

        if self.domain.cloud.normals is None:                                                                                           # Estimate outward normals on demand.
            self.domain.cloud.estimate_normals()                                                                                        # Compute unit outward normals.
        normals = self.domain.cloud.normals                                                                                             # Extract normals array.

        if t_span is None or t_use is None:                                                                                             # Stationary mixed/pure Neumann.
            bc_types, g_D, g_N = self.domain.classify_boundary_nodes()                                                                  # Classify stationary boundary nodes.
            return bc_types, normals, g_D, g_N                                                                                          # Return stationary boundary arrays.

        T_eval                     = np.linspace(t_span[0], t_span[1], t_use)                                                           # Discrete time grid.
        bc_types, g_D_mat, g_N_mat = self.domain.classify_transient_boundaries(T_eval, coef_val or [])                                  # Classify space-time boundaries.
        return bc_types, normals, g_D_mat, g_N_mat                                                                                      # Return transient boundary matrices.

    def _resolve_time_stepping(self, p: np.ndarray, op: np.ndarray, vec: Optional[np.ndarray],                                          # Resolve CFL dt, steps, and coef list.
                               t_span: Tuple[float, float], dt: Optional[float],                                                        # Physical span and optional explicit dt.
                               order: int) -> Tuple[float, int, float, List[float]]:                                                    # Return (dt_use, t_use, actual_cfl, coef_val).
        """
        _resolve_time_stepping
        Compute discrete time step size, step count, actual CFL number, and float coefficient list.
        """
        t_len                     = t_span[1] - t_span[0]                                                                               # Physical time length.
        dt_est, t_est, actual_cfl = estimate_cfl_dt(p, op, cfl=self.cfl, order=order, vec=vec, t_end=t_len)                             # Estimate CFL stability metrics.
        self.domain.boundary.t_span = t_span                                                                                            # Propagate time span to boundary wrapper.
        if dt is not None:                                                                                                              # Explicit dt override.
            dt_use = dt                                                                                                                 # Use caller-specified dt.
            t_use  = max(2, round(t_len / dt_use) + 1)                                                                                  # Corresponding step count.
        else:                                                                                                                           # Automatic CFL time stepping.
            dt_use = dt_est                                                                                                             # Use CFL dt.
            t_use  = t_est                                                                                                              # Use CFL step count.
        coef_val = [float(x) for x in self.pde.coef] if isinstance(self.pde.coef, (list, tuple)) else []                                # Type-safe coefficient list.
        return dt_use, t_use, actual_cfl, coef_val                                                                                      # Return temporal stepping tuple.

    def solve(self, t_span: Tuple[float, float] = (0.0, 1.0), dt: Optional[float] = None) -> SolverResult:                              # Main solve method.
        """
        solve
        Executes the numerical PDE solver over the specified physical time domain t_span.
        
        Input:
            t_span      Tuple[float, float]     Physical time range (t_start, t_end). Default is (0.0, 1.0).
            dt          Optional[float]         Explicit time step override (if None, estimated automatically via CFL).
            
        Output:
            result      SolverResult            Standardized mGFD solution object.
        """
        # 1. Initialization and validation
        start_time  = time.perf_counter()                                                                                               # Start execution timer.
        p           = self.domain.points                                                                                                # Extract points array from domain cloud.
        bc_callable = self.domain.boundary                                                                                              # Extract boundary condition evaluation wrapper.
        vec         = self.domain.cloud.neighbors                                                                                       # Extract cached neighbor list.
        if self.spatial_order == 4 and vec is not None:                                                                                 # Ensure cached stars support 4th-order basis.
            inner_mask = (p[:, 2] == 0)                                                                                                 # Interior node mask.
            if vec.shape[1] < 15 or (np.any(inner_mask) and int(np.median(np.sum(vec[inner_mask] != -1, axis=1))) < 15):                # Insufficient neighbor count in cache.
                vec = None                                                                                                              # Force fresh 4th-order neighbor computation.
        op = self.pde.operator                                                                                                          # Extract differential operator array.
        if op is None:                                                                                                                  # Validate operator is set for type checker.
            raise ValueError("PDE operator is undefined. Ensure the PDE was initialized with a valid operator.")                        # Raise ValueError exception.

        upwind_flag                  = False if self.upwind is None else self.upwind                                                    # Resolve upwind flag.
        solver_stats: Dict[str, Any] = {}                                                                                               # Linear solver telemetry holder.
        common_kw                    = self._common_solver_kwargs(solver_stats)                                                         # Shared backend keyword options.

        # 2. Stationary PDEs (Order 0: Poisson / Perturbation)
        if self.pde.order == 0:                                                                                                         # Stationary PDE dispatch.
            f_src                                = self.pde.source if self.pde.source is not None else 0.0                              # Forcing term or default zero.
            bc_types, normals, phi_val, neu_val  = self._resolve_boundaries(bc_callable)                                                # Resolve Dirichlet/Neumann inputs.
            backend_fn                           = self._load_backend("stationary")                                                     # Load CPU or CUDA stationary backend.
            u_ap, vec, converged                 = backend_fn(                                                                          # Invoke stationary solver backend.
                p, phi_val, f_src, op, upwind_flag, vec, self.nvec,                                                                     # Core positional arguments.
                bc_types=bc_types, normals=normals, neumann_val=neu_val, **common_kw,                                                   # Boundary metadata and shared options.
            )                                                                                                                           # Retrieve solution, neighbors, convergence.
            self.domain.cloud.neighbors = vec                                                                                           # Cache computed neighbors.
            return SolverResult(                                                                                                        # Return structured stationary result.
                solution=u_ap, neighbors=vec, converged=converged, compute_time=time.perf_counter() - start_time, p=p,                  # Core solution and timing.
                linear_solver=self.linear_solver, preconditioner=self.preconditioner,                                                   # Linear solver metadata.
                iterations=solver_stats.get("iterations"),                                                                              # Iteration count telemetry.
            )                                                                                                                           # End SolverResult.

        # 3. First-Order Transient PDEs (Order 1: Heat / Advection-Diffusion)
        if self.pde.order == 1:                                                                                                         # 1st-order transient dispatch.
            dt_use, t_use, actual_cfl, coef_val = self._resolve_time_stepping(p, op, vec, t_span, dt, order=1)                          # Compute time step and CFL metrics.
            bc_types, normals, bc_in, neu_in    = self._resolve_boundaries(bc_callable, t_span, t_use, coef_val)                        # Resolve space-time boundary inputs.
            backend_fn                          = self._load_backend("time_derivative1")                                                # Load CPU or CUDA TD1 backend.
            u_ap, vec, converged                = backend_fn(                                                                           # Invoke 1st-order transient backend.
                p, None, t_use, coef_val, op, upwind_flag, vec, self.nvec, self.implicit, self.lam,                                     # Core positional arguments.
                ic=self.pde.ic, bc=bc_in, source=self.pde.source, t_span=t_span,                                                        # Conditions and source term.
                bc_types=bc_types, normals=normals, neumann_val=neu_in, **common_kw,                                                    # Boundary metadata and shared options.
            )                                                                                                                           # Retrieve solution, neighbors, convergence.
            self.domain.cloud.neighbors = vec                                                                                           # Cache computed neighbors.
            return SolverResult(                                                                                                        # Return structured transient result.
                solution=u_ap, neighbors=vec, converged=converged, compute_time=time.perf_counter() - start_time,                       # Core solution and timing.
                dt=dt_use, cfl=actual_cfl, t_steps=t_use, p=p,                                                                          # Temporal metadata and cloud.
                linear_solver=self.linear_solver, preconditioner=self.preconditioner,                                                   # Linear solver metadata.
                iterations=solver_stats.get("iterations"),                                                                              # Cumulative iteration count.
            )                                                                                                                           # End SolverResult.

        # 4. Second-Order Transient PDEs (Order 2: Wave Equation)
        if self.pde.order == 2:                                                                                                         # 2nd-order transient dispatch.
            damping_val = getattr(self.pde, "damping", None)                                                                            # Extract structural damping.
            if damping_val is None:                                                                                                     # Fallback to coef dict or default 0.0.
                damping_val = self.pde.coef.get("damping", 0.0) if isinstance(self.pde.coef, dict) else 0.0                             # Resolve damping value.
            alpha_val = getattr(self.pde, "alpha", None)                                                                                # Extract HHT-alpha dissipation.
            if alpha_val is None:                                                                                                       # Fallback to coef dict or default -0.1.
                alpha_val = self.pde.coef.get("alpha", -0.1) if isinstance(self.pde.coef, dict) else -0.1                               # Resolve alpha value.
            g_val         = getattr(self.pde, "g", 0.0)                                                                                 # Initial velocity u_t(0).
            g_val         = 0.0 if g_val is None else g_val                                                                             # Default None to 0.0.
            symmetric_val = getattr(self.pde, "symmetric", getattr(self, "symmetric", True))                                            # Conservative symmetrization flag.

            dt_use, t_use, actual_cfl, coef_val = self._resolve_time_stepping(p, op, vec, t_span, dt, order=2)                          # Compute time step and CFL metrics.
            bc_types, normals, bc_in, neu_in    = self._resolve_boundaries(bc_callable, t_span, t_use, coef_val)                        # Resolve space-time boundary inputs.
            backend_fn                          = self._load_backend("time_derivative2")                                                # Load CPU or CUDA TD2 backend.
            u_ap, vec, converged                = backend_fn(                                                                           # Invoke 2nd-order transient backend.
                p, None, g_val, t_use, coef_val, op, upwind_flag, vec, self.nvec, self.implicit, self.lam,                              # Core positional arguments.
                ic=self.pde.ic, bc=bc_in, source=self.pde.source, damping=damping_val, alpha=alpha_val, t_span=t_span,                  # Wave parameters and conditions.
                symmetric=symmetric_val, bc_types=bc_types, normals=normals, neumann_val=neu_in, **common_kw,                           # Boundary metadata and shared options.
            )                                                                                                                           # Retrieve solution, neighbors, convergence.
            self.domain.cloud.neighbors = vec                                                                                           # Cache computed neighbors.
            return SolverResult(                                                                                                        # Return structured hyperbolic result.
                solution=u_ap, neighbors=vec, converged=converged, compute_time=time.perf_counter() - start_time,                       # Core solution and timing.
                dt=dt_use, cfl=actual_cfl, t_steps=t_use, p=p,                                                                          # Temporal metadata and cloud.
                linear_solver=self.linear_solver, preconditioner=self.preconditioner,                                                   # Linear solver metadata.
                iterations=solver_stats.get("iterations"),                                                                              # Cumulative iteration count.
            )                                                                                                                           # End SolverResult.

        raise ValueError(f"Unsupported PDE order: {self.pde.order}")                                                                    # Reject unsupported time-derivative order.

    def solve_adaptive(self,                                                                                                            # Adaptive meshless solve method.
                       t_span: Tuple[float, float] = (0.0, 1.0),                                                                        # Physical time interval for transient PDEs.
                       dt: Optional[float] = None,                                                                                      # Optional explicit time step override.
                       max_levels: int = 3,                                                                                             # Maximum adaptive refinement levels.
                       tol: float = 1e-3,                                                                                               # Stopping tolerance on max error indicator.
                       refine_fraction: float = 0.15,                                                                                   # Top interior fraction marked per level.
                       dorfler_theta: Optional[float] = None,                                                                           # Optional Dörfler bulk marking threshold.
                       indicator: str = "combined",                                                                                     # Error indicator method name.
                       max_nodes: Optional[int] = None,                                                                                 # Optional total node count budget.
                       min_spacing_factor: float = 0.50) -> SolverResult:                                                               # Minimum spacing ratio for inserted nodes.
        """
        solve_adaptive
        Execute an iterative meshless h-adaptive solve loop (solve -> estimate -> mark -> refine).

        Starting from the current Domain, solves the PDE, evaluates the requested a posteriori error
        indicator on interior nodes, inserts new interior nodes around high-error regions via
        refine_cloud(), rebuilds the Domain preserving all Dirichlet/Neumann boundary conditions,
        and repeats until max_levels, tol, max_nodes, or geometric saturation is reached.

        Input:
            t_span              Tuple[float, float]     Physical time range (t_start, t_end). Default is (0.0, 1.0).
            dt                  Optional[float]         Explicit time step override (None = automatic CFL).
            max_levels          int                     Maximum number of refinement passes (>= 0). Default is 3.
            tol                 float                   Target tolerance on max interior indicator. Default is 1e-3.
            refine_fraction     float                   Top fraction of interior nodes marked per pass. Default is 0.15.
            dorfler_theta       Optional[float]         If set in (0, 1], uses Dörfler marking instead of refine_fraction.
            indicator           str                     Indicator method: 'gradient', 'curvature', 'residual', 'combined'.
            max_nodes           Optional[int]           Optional cap on total point cloud node count.
            min_spacing_factor  float                   Minimum spacing factor relative to local h_i. Default is 0.50.

        Output:
            result              SolverResult            Final refined solution with .adaptive_history diagnostics.
        """
        # 1. Parameter validation
        if int(max_levels) < 0:                                                                                                         # Reject negative refinement levels.
            raise ValueError(f"max_levels must be >= 0, received {max_levels}.")                                                        # Raise descriptive error.
        if float(tol) < 0.0:                                                                                                            # Reject negative tolerance.
            raise ValueError(f"tol must be >= 0.0, received {tol}.")                                                                    # Raise descriptive error.
        indicator_norm = _parse_error_indicator(indicator)                                                                              # Validate error indicator method upfront.

        total_start = time.perf_counter()                                                                                               # Track cumulative adaptive runtime.
        history: List[Dict[str, Any]] = []                                                                                              # Per-level adaptive convergence history.
        added_prev  = 0                                                                                                                 # Nodes added prior to current level.
        result: Optional[SolverResult] = None                                                                                           # Final SolverResult holder.

        # 2. Iterative Solve -> Estimate -> Mark -> Refine loop
        for level in range(int(max_levels) + 1):                                                                                        # Loop over adaptive refinement levels.
            result     = self.solve(t_span=t_span, dt=dt)                                                                               # Solve PDE on current point cloud.
            p_curr     = self.domain.points                                                                                             # Current cloud coordinates.
            inner_mask = (p_curr[:, 2] == 0.0)                                                                                          # Interior node mask.
            src_eval   = self.pde.source if self.pde.order == 0 else None                                                               # Stationary forcing only for residual defect.

            eta = compute_error_indicator(                                                                                              # Compute local a posteriori error indicator.
                p_curr, result.neighbors, result.solution,                                                                              # Geometry, neighbor stars, and solution.
                operator=self.pde.operator, source=src_eval,                                                                            # PDE operator and optional stationary source.
                method=indicator_norm, weight_kernel=self.weight_kernel,                                                                # Indicator method and active weight kernel.
            )                                                                                                                           # Evaluated error indicator vector.

            max_ind = float(np.max(eta)) if eta.size > 0 else 0.0                                                                       # Peak interior error indicator.
            rms_ind = float(np.sqrt(np.mean(eta[inner_mask] ** 2))) if np.any(inner_mask) else 0.0                                      # RMS interior error indicator.

            history.append({                                                                                                            # Record level diagnostics.
                "level": level,                                                                                                         # Refinement level index.
                "num_nodes": int(p_curr.shape[0]),                                                                                      # Total node count at this level.
                "added_nodes": int(added_prev),                                                                                         # Nodes inserted before this level.
                "max_indicator": max_ind,                                                                                               # Maximum interior error indicator.
                "rms_indicator": rms_ind,                                                                                               # RMS interior error indicator.
                "compute_time": float(result.compute_time),                                                                             # Single-level solve wall time.
            })                                                                                                                          # End level diagnostics entry.

            if self.verbose:                                                                                                            # Log progress when verbose is enabled.
                logger.info(                                                                                                            # Structured adaptive progress log.
                    f"Adaptive level {level}: nodes={p_curr.shape[0]} (+{added_prev}), "                                                # Node counts.
                    f"max_eta={max_ind:.3e}, rms_eta={rms_ind:.3e}"                                                                     # Indicator magnitudes.
                )                                                                                                                       # End progress log.

            # 3. Check termination criteria
            if level >= int(max_levels):                                                                                                # Reached maximum refinement depth.
                break                                                                                                                   # Exit adaptive loop.
            if max_ind <= float(tol):                                                                                                   # Error indicator below target tolerance.
                break                                                                                                                   # Exit adaptive loop.
            if max_nodes is not None and p_curr.shape[0] >= int(max_nodes):                                                             # Node count budget exhausted.
                break                                                                                                                   # Exit adaptive loop.

            # 4. Refine interior cloud and rebuild Domain preserving all boundary conditions
            remaining = (int(max_nodes) - int(p_curr.shape[0])) if max_nodes is not None else None                                      # Remaining node budget.
            p_refined = refine_cloud(                                                                                                   # Generate refined point cloud.
                p_curr, eta,                                                                                                            # Current points and error indicator.
                refine_fraction=refine_fraction,                                                                                        # Top-fraction marking parameter.
                dorfler_theta=dorfler_theta,                                                                                            # Optional Dörfler bulk marking threshold.
                min_spacing_factor=min_spacing_factor,                                                                                  # Minimum local spacing factor.
                max_new_points=remaining,                                                                                               # Respect node budget if configured.
                normals=self.domain.cloud.normals,                                                                                      # Reuse cached outward normals if available.
            )                                                                                                                           # Certified interior-refined point cloud.

            added_prev = int(p_refined.shape[0] - p_curr.shape[0])                                                                      # Count newly inserted nodes.
            if added_prev <= 0:                                                                                                         # Geometric saturation reached.
                break                                                                                                                   # Exit adaptive loop.

            new_cloud   = Cloud(p_refined)                                                                                              # Wrap refined array into fresh Cloud.
            self.domain = Domain(new_cloud, self.domain.boundaries)                                                                     # Rebuild Domain preserving all BCs.

        assert result is not None                                                                                                       # Guaranteed by range(max_levels + 1).
        result.adaptive_history = history                                                                                               # Attach adaptive refinement history.
        result.compute_time     = time.perf_counter() - total_start                                                                     # Store cumulative wall-clock time.
        return result                                                                                                                   # Return final refined SolverResult.

    def __repr__(self) -> str:                                                                                                          # String representation.
        """
        __repr__
        Return string representation summarizing domain, PDE, device, and CFL settings of Solver.
        
        Input:
            None

        Output:
            repr_str    str             Formatted configuration summary string.
        """
        return (                                                                                                                        # Return formatted summary string.
            f"Solver(domain={self.domain}, pde={self.pde}, device='{self.device}', "                                                    # Core configuration fields.
            f"cfl={self.cfl}, weight_kernel='{self.weight_kernel}', spatial_order={self.spatial_order}, "                               # Discretization fields.
            f"linear_solver='{self.linear_solver}', preconditioner='{self.preconditioner}')"                                            # Linear algebra backend fields.
        )                                                                                                                               # End formatted summary string.
