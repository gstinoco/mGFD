"""Standardized return container for mGFD PDE solvers.

Public API
----------
SolverResult
    Dataclass holding the numerical solution, neighbor topology, convergence
    metrics, and export/plotting helpers.

Credits
-------
Developed by Dr. Gerardo Tinoco-Guerrero, Dr. Francisco Javier Domínguez-Mota,
and Dr. José Alberto Guzmán-Torres (Universidad Michoacana de San Nicolás de
Hidalgo), funded by SECIHTI, CIC-UMSNH, Aula CIMNE-Morelia, and SIIIA MATH.
"""

from dataclasses import dataclass
from typing import Any, Dict, Iterator, List, Optional, Tuple

import numpy as np


@dataclass
class SolverResult:
    """Container returned by ``Solver.solve()`` and ``Solver.solve_adaptive()``.

    Supports tuple unpacking (``u_ap, vec = result``) alongside structured
    telemetry, multi-format export, and 3D plotting.

    Attributes
    ----------
    solution : ndarray
        Computed solution array with shape ``(m,)`` (stationary) or ``(m, t)`` (transient).
    neighbors : ndarray of int
        Spatial neighbor index matrix with shape ``(m, nvec)``.
    converged : bool, default=True
        ``True`` if every linear solve converged within tolerance.
    compute_time : float, default=0.0
        Wall-clock execution time in seconds.
    dt : float, optional
        Effective discrete time step size.
    cfl : float, optional
        Effective Courant-Friedrichs-Lewy number.
    t_steps : int, optional
        Number of discrete time levels.
    p : ndarray, optional
        Point cloud coordinates ``(m, 3)`` associated with ``solution``.
    adaptive_history : list of dict, optional
        Per-level refinement diagnostics populated by ``Solver.solve_adaptive()``.
    linear_solver : str, optional
        Linear algebra solver used (``'spsolve'``, ``'cg'``, ``'bicgstab'``, ``'gmres'``, ``'amg'``).
    preconditioner : str, optional
        Preconditioner used (``'none'``, ``'jacobi'``, ``'ilu'``, ``'amg'``).
    iterations : int, optional
        Total Krylov/AMG iterations across all solves.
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

    def __iter__(self) -> Iterator[np.ndarray]:
        """Yield ``(solution, neighbors)`` for tuple unpacking."""
        yield self.solution
        yield self.neighbors

    def export_vtk(self, filepath: str, p: Optional[np.ndarray] = None) -> bool:
        """Export the numerical solution to VTK format for ParaView.

        Parameters
        ----------
        filepath : str
            Target output path (for example ``'result.vtp'`` or ``'result.vtu'``).
        p : ndarray, optional
            Point cloud coordinates override if not already attached to this result.

        Returns
        -------
        bool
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
        """Save coordinates and solution to disk based on the file extension.

        Supports ``.npy``, ``.npz``, ``.csv``, ``.vtp``, ``.vtu``, ``.vtk``,
        ``.pvd``, ``.parquet``, and ``.nc``.

        Parameters
        ----------
        filepath : str
            Target output filename.
        p : ndarray, optional
            Point cloud coordinates override.
        verbose : bool, default=False
            Log the saved file path when ``True``.

        Returns
        -------
        str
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
        """Convert coordinates and solution fields into a ``pandas.DataFrame``.

        Parameters
        ----------
        p : ndarray, optional
            Point cloud coordinates override.

        Returns
        -------
        pandas.DataFrame
            Tabular view containing ``x``, ``y``, ``flag``, and solution columns.
        """
        from mGFD.utils.adapters import solution_to_dataframe

        pts = p if p is not None else self.p
        if pts is None:
            raise ValueError(
                "Point cloud array 'p' must be provided or attached to SolverResult for DataFrame export."
            )
        return solution_to_dataframe(pts, self.solution)

    def to_xarray(self, p: Optional[np.ndarray] = None) -> Any:
        """Convert coordinates and solution fields into an ``xarray.Dataset``.

        Parameters
        ----------
        p : ndarray, optional
            Point cloud coordinates override.

        Returns
        -------
        xarray.Dataset
            Labeled dataset over node (and optional time) coordinates.
        """
        from mGFD.utils.adapters import solution_to_xarray

        pts = p if p is not None else self.p
        if pts is None:
            raise ValueError(
                "Point cloud array 'p' must be provided or attached to SolverResult for xarray export."
            )
        return solution_to_xarray(pts, self.solution)

    def plot(
        self,
        p: Optional[np.ndarray] = None,
        save: bool = False,
        show: bool = True,
        filename: str = "solution_plot",
        title: str = "mGFD Solution",
        t_span: Tuple[float, float] = (0.0, 1.0),
    ) -> None:
        """Render a 3D surface plot (stationary) or animation (transient).

        Parameters
        ----------
        p : ndarray, optional
            Point cloud coordinates override.
        save : bool, default=False
            Save PNG snapshots or MP4/GIF animations to disk.
        show : bool, default=True
            Display the interactive Matplotlib window.
        filename : str, default="solution_plot"
            Output filename stem when ``save=True``.
        title : str, default="mGFD Solution"
            Figure title.
        t_span : tuple of (float, float), default=(0.0, 1.0)
            Physical time interval displayed on transient animations.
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
            plot_transient(
                pts,
                self.solution,
                save=save,
                show=show,
                nom=filename,
                title=title,
                t_span=t_span,
            )
