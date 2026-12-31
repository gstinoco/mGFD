"""
mGFD.solvers.results - Standardized Solver Result Container

Overview:
    Provides the ``SolverResult`` dataclass returned by ``Solver.solve()`` and
    ``Solver.solve_adaptive()``, holding solution arrays, neighbor matrices, convergence
    telemetry, analytical error evaluation, multi-format export, and 3D plotting helpers.

Public API:
    SolverResult                Dataclass holding numerical solutions and export/plot helpers.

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
    September, 2026.
Last Modification:
    December, 2026.
"""

from dataclasses import dataclass
from typing import Any, Dict, Iterator, List, Optional, Tuple

import numpy as np


@dataclass
class SolverResult:
    """
    Container returned by ``Solver.solve()`` and ``Solver.solve_adaptive()``.

    Supports tuple unpacking (``u_ap, vec = result``) alongside structured
    telemetry, multi-format export, and 3D plotting.

    Attributes
    ----------
    solution : ndarray of float, shape (m,) or (m, t)
        Computed solution array (stationary ``(m,)`` or transient ``(m, t)``).
    neighbors : ndarray of int, shape (m, nvec)
        Spatial neighbor index matrix.
    converged : bool, default=True
        Solver-specific acceptance flag: iterative solvers check relative tolerance,
        stationary ``spsolve`` checks finiteness plus pinned residual
        ``<= max(1e3 * tol, 1e-6)``, transient CPU ``spsolve`` checks finiteness,
        and explicit schemes (``implicit=False``) check only that every computed
        sample is finite (without bounding temporal discretization error).
    compute_time : float, default=0.0
        Wall-clock execution time in seconds.
    dt : float, optional
        Actual uniform discrete time step ``(t_end - t_start) / (t_steps - 1)``
        used during integration.
    cfl : float, optional
        Effective Courant-Friedrichs-Lewy number corresponding to ``dt``.
    t_steps : int, optional
        Number of discrete time levels (``n_intervals + 1``).
    p : ndarray of float, shape (m, 3), optional
        Point cloud coordinates ``[x, y, flag]`` associated with ``solution``.
    adaptive_history : list of dict, optional
        Per-level refinement diagnostics populated by ``Solver.solve_adaptive()``.
    linear_solver : str, optional
        Linear solver used (``'spsolve'``, ``'cg'``, ``'bicgstab'``, ``'gmres'``, ``'amg'``).
    preconditioner : str, optional
        Preconditioner used (``'none'``, ``'jacobi'``, ``'ilu'``, ``'amg'``).
    iterations : int, optional
        Total Krylov/AMG iterations across all solves.
    t_span : tuple of (float, float), optional
        Physical time interval ``(t_start, t_end)`` for transient solves.
    effective_linear_solver : str, optional
        Linear solver that actually executed (after symmetry/SPD dispatch), or
        ``None`` when no linear solve ran (explicit schemes).
    effective_preconditioner : str, optional
        Preconditioner that actually executed (e.g., ``'amg(native)'``), or
        ``None`` when no linear solve ran (explicit schemes).
    residual : float, optional
        Relative residual recomputed on the original unpinned system (or final step).
    solver_stats : dict, optional
        Additional telemetry (gauge status, stencil degrees, filter iterations,
        CUDA Graph capture/replay counts, and coarsest AMG size).
    reduced_residual : float, optional
        Relative residual on the Dirichlet-reduced active system for paths routed
        through ``LinearSystemSolver`` (stationary ``spsolve``, iterative solves,
        and the last main solve of transient iterative runs). ``None`` for transient
        CPU ``spsolve`` and the full-system CUDA Jacobi-``bicgstab`` fallback.
    compatible : bool, optional
        Compatibility outcome for gauge-pinned pure-Neumann systems (``True``
        when the original unpinned residual satisfies the compatibility tolerance).
    """

    solution: np.ndarray
    neighbors: np.ndarray
    converged: bool = True
    compute_time: float = 0.0
    dt: Optional[float] = None
    cfl: Optional[float] = None
    t_steps: Optional[int] = None
    p: Optional[np.ndarray] = None
    adaptive_history: Optional[List[Dict[str, Any]]] = None
    linear_solver: Optional[str] = None
    preconditioner: Optional[str] = None
    iterations: Optional[int] = None
    t_span: Optional[Tuple[float, float]] = None
    effective_linear_solver: Optional[str] = None
    effective_preconditioner: Optional[str] = None
    residual: Optional[float] = None
    solver_stats: Optional[Dict[str, Any]] = None
    reduced_residual: Optional[float] = None
    compatible: Optional[bool] = None

    def __iter__(self) -> Iterator[np.ndarray]:
        """
        Yield ``(solution, neighbors)`` for tuple unpacking.

        Yields
        ------
        array : ndarray
            First ``self.solution`` (``ndarray of float, shape (m,) or (m, t)``),
            then ``self.neighbors`` (``ndarray of int, shape (m, nvec)``).
        """
        yield self.solution
        yield self.neighbors

    def error(
        self,
        u_exact: Any,
        p: Optional[np.ndarray] = None,
        t_span: Optional[Tuple[float, float]] = None,
        final_only: bool = True,
    ) -> Dict[str, float]:
        """
        Compute standard error metrics against an exact analytical solution.

        Parameters
        ----------
        u_exact : callable or ndarray of float, shape (m,) or (m, t)
            Exact solution specified as a nodal array matching ``solution``,
            a stationary callable ``u_exact(x, y)``, or a transient callable
            ``u_exact(x, y, t)``.
        p : ndarray of float, shape (m, 3), optional
            Point cloud coordinates override if not already attached to this result.
        t_span : tuple of (float, float), optional
            Time interval override for transient callables. Defaults to
            ``self.t_span`` (or ``(0.0, dt * (t_steps - 1))`` if recorded).
        final_only : bool, default=True
            For transient 2D solutions ``(m, t)``, evaluate errors on the final
            time slice ``solution[:, -1]`` when ``True``, or across the entire
            space-time history when ``False``.

        Returns
        -------
        metrics : dict of str to float
            Dictionary containing ``'rmse'``, ``'max_abs'``, and ``'rel_l2'``.
        """
        # 1. Evaluate or align the reference solution array against the computed solution.
        sol = np.squeeze(np.asarray(self.solution, dtype=np.float64))
        pts = p if p is not None else self.p
        num: np.ndarray
        ref: np.ndarray

        if callable(u_exact):
            if pts is None:
                raise ValueError(
                    "Point cloud array 'p' must be provided or attached to SolverResult "
                    "to evaluate a callable u_exact."
                )
            x = pts[:, 0]
            y = pts[:, 1]
            if sol.ndim == 1:
                num = sol
                ref = np.asarray(u_exact(x, y), dtype=np.float64).ravel()
            else:
                span = t_span if t_span is not None else self.t_span
                if span is None:
                    t_end = float(self.dt) * float(sol.shape[1] - 1) if self.dt is not None else 1.0
                    span = (0.0, t_end)
                T = np.linspace(span[0], span[1], sol.shape[1])
                if final_only:
                    num = sol[:, -1]
                    ref = np.asarray(u_exact(x, y, float(T[-1])), dtype=np.float64).ravel()
                else:
                    num = sol
                    ref = np.column_stack(
                        [np.asarray(u_exact(x, y, float(tk)), dtype=np.float64).ravel() for tk in T]
                    )
        else:
            ref_arr = np.squeeze(np.asarray(u_exact, dtype=np.float64))
            if sol.ndim == 2 and ref_arr.ndim == 1:
                num = sol[:, -1]
                ref = ref_arr
            elif sol.ndim == 2 and ref_arr.ndim == 2 and final_only:
                num = sol[:, -1]
                ref = ref_arr[:, -1]
            else:
                num = sol
                ref = ref_arr

        # 2. Compute RMSE, maximum absolute error, and relative L2 error norms.
        diff = num - ref
        rmse = float(np.sqrt(np.mean(diff**2)))
        max_abs = float(np.max(np.abs(diff)))
        ref_norm = float(np.linalg.norm(ref))
        rel_l2 = float(np.linalg.norm(diff) / ref_norm) if ref_norm > 0.0 else rmse
        return {"rmse": rmse, "max_abs": max_abs, "rel_l2": rel_l2}

    def export_vtk(self, filepath: str, p: Optional[np.ndarray] = None) -> bool:
        """
        Export the numerical solution to VTK format for ParaView.

        Parameters
        ----------
        filepath : str
            Target output path (for example ``'result.vtp'`` or ``'result.vtu'``).
        p : ndarray of float, shape (m, 3), optional
            Point cloud coordinates override if not already attached to this result.

        Returns
        -------
        ok : bool
            ``True`` when VTK export succeeds.
        """
        from mGFD.io.export_vtk import export_vtk as vtk_export

        pts = p if p is not None else self.p
        if pts is None:
            raise ValueError(
                "Point cloud array 'p' must be provided or attached to SolverResult for VTK export."
            )
        return vtk_export(pts, self.solution, filepath)

    def save(
        self,
        filepath: str,
        p: Optional[np.ndarray] = None,
        verbose: bool = False,
    ) -> str:
        """
        Save coordinates and solution to disk based on the file extension.

        Supports ``.npy``, ``.npz``, ``.csv``, ``.vtp``, ``.vtu``, ``.vtk``,
        ``.pvd``, ``.parquet``, and ``.nc``.

        Parameters
        ----------
        filepath : str
            Target output filename.
        p : ndarray of float, shape (m, 3), optional
            Point cloud coordinates override.
        verbose : bool, default=False
            Log the saved file path when ``True``.

        Returns
        -------
        saved_path : str
            Path written to disk.
        """
        from mGFD.io.io import save_solution

        pts = p if p is not None else self.p
        if pts is None:
            raise ValueError(
                "Point cloud array 'p' must be provided or attached to SolverResult to save."
            )
        return save_solution(pts, self.solution, filepath, verbose=verbose)

    def to_dataframe(self, p: Optional[np.ndarray] = None) -> Any:
        """
        Convert coordinates and solution fields into a ``pandas.DataFrame``.

        Parameters
        ----------
        p : ndarray of float, shape (m, 3), optional
            Point cloud coordinates override.

        Returns
        -------
        df : pandas.DataFrame
            Tabular view containing ``x``, ``y``, ``flag``, and solution columns.
        """
        from mGFD.utils.adapters import solution_to_dataframe

        pts = p if p is not None else self.p
        if pts is None:
            raise ValueError(
                "Point cloud array 'p' must be provided or attached to SolverResult "
                "for DataFrame export."
            )
        return solution_to_dataframe(pts, self.solution)

    def to_xarray(self, p: Optional[np.ndarray] = None) -> Any:
        """
        Convert coordinates and solution fields into an ``xarray.Dataset``.

        Parameters
        ----------
        p : ndarray of float, shape (m, 3), optional
            Point cloud coordinates override.

        Returns
        -------
        dataset : xarray.Dataset
            Labeled dataset over node (and optional time) coordinates.
        """
        from mGFD.utils.adapters import solution_to_xarray

        pts = p if p is not None else self.p
        if pts is None:
            raise ValueError(
                "Point cloud array 'p' must be provided or attached to SolverResult "
                "for xarray export."
            )
        return solution_to_xarray(pts, self.solution)

    def plot(
        self,
        p: Optional[np.ndarray] = None,
        save: bool = False,
        show: bool = True,
        filename: str = "solution_plot",
        title: str = "mGFD Solution",
        t_span: Optional[Tuple[float, float]] = None,
    ) -> None:
        """
        Render a 3D surface plot (stationary) or animation (transient).

        Parameters
        ----------
        p : ndarray of float, shape (m, 3), optional
            Point cloud coordinates override.
        save : bool, default=False
            Save PNG snapshots or MP4/GIF animations to disk.
        show : bool, default=True
            Display the interactive Matplotlib window.
        filename : str, default="solution_plot"
            Output filename stem when ``save=True``.
        title : str, default="mGFD Solution"
            Figure title.
        t_span : tuple of (float, float), optional
            Physical time interval displayed on transient animations. Defaults
            to ``self.t_span`` or ``(0.0, 1.0)``.
        """
        # Lazy import avoids a circular dependency between solvers and viz modules
        from mGFD.viz.graph import plot_stationary, plot_transient

        pts = p if p is not None else self.p
        if pts is None:
            raise ValueError(
                "Point cloud array 'p' must be provided or attached to SolverResult for plotting."
            )

        # Dispatch to static 3D surface (1D stationary) or animation (2D transient)
        sol = np.squeeze(self.solution)
        if sol.ndim == 1:
            plot_stationary(pts, sol, save=save, show=show, nom=filename, title=title)
        else:
            span = t_span if t_span is not None else (self.t_span or (0.0, 1.0))
            plot_transient(
                pts,
                self.solution,
                save=save,
                show=show,
                nom=filename,
                title=title,
                t_span=span,
            )
