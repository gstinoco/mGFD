"""
mGFD.oop.domain - Physical Domain and Boundary Composition

Overview:
    Combines a 2D ``Cloud`` with one or more ``Dirichlet`` or ``Neumann`` boundary
    specifications, classifies boundary nodes for mixed-wall problems, and evaluates
    composite boundary fields on stationary or transient domains.

Public API:
    CompositeBoundary           Wrapper combining multiple boundary rules with predicates.
    Domain                      Pairs a ``Cloud`` with boundary conditions and node masks.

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

import inspect
from typing import Any, List, Optional, Tuple

import numpy as np

from mGFD.oop.boundary import BoundaryCondition, Dirichlet


class CompositeBoundary(BoundaryCondition):
    """
    Internal wrapper combining multiple boundary rules with spatial predicates.

    Parameters
    ----------
    conditions : list of BoundaryCondition
        Ordered sequence of boundary conditions applied over matching subsets.
    """

    def __init__(self, conditions: List[BoundaryCondition]) -> None:
        """
        Initialize the composite wrapper from an ordered list of boundary rules.
        """
        self.conditions = conditions
        self.is_neumann = any(c.is_neumann for c in conditions)
        self.points: Optional[np.ndarray] = None
        self._t_span = (0.0, 1.0)

    @property
    def t_span(self) -> Tuple[float, float]:
        """
        Physical time interval ``(t_start, t_end)``.

        Returns
        -------
        tuple of (float, float)
            Start and end times ``(t_start, t_end)``.
        """
        return self._t_span

    @t_span.setter
    def t_span(self, span: Tuple[float, float]) -> None:
        """
        Propagate the physical time interval to all constituent boundary conditions.

        Parameters
        ----------
        span : tuple of (float, float)
            Start and end time ``(t_start, t_end)``.
        """
        self._t_span = span
        for cond in self.conditions:
            cond.t_span = span

    def __call__(
        self,
        x: np.ndarray,
        y: np.ndarray,
        t: Any = 0.0,
        coef: Optional[Any] = None,
        nx: Optional[np.ndarray] = None,
        ny: Optional[np.ndarray] = None,
    ) -> np.ndarray:
        """
        Evaluate all constituent boundary conditions on ``(x, y)``.

        Parameters
        ----------
        x, y : ndarray of float, shape (m,) or (m, t)
            Boundary coordinates.
        t : float or ndarray of float, default=0.0
            Physical evaluation time(s).
        coef : any, optional
            Optional equation parameters forwarded to callables.
        nx, ny : ndarray of float, shape (m,) or (m, t), optional
            Outward unit normal components (forwarded only for Neumann rules).

        Returns
        -------
        values : ndarray of float, shape (m,) or (m, t)
            Combined boundary values across all matching rules.
        """
        res = np.zeros_like(x, dtype=np.float64)
        x_arr = np.asarray(x, dtype=np.float64)
        y_arr = np.asarray(y, dtype=np.float64)

        for cond in self.conditions:
            if cond.where is not None:
                mask = np.asarray(cond.where(x_arr, y_arr), dtype=bool)
                if np.any(mask):
                    nx_m = nx[mask] if nx is not None else None
                    ny_m = ny[mask] if ny is not None else None
                    res[mask] = cond(x_arr[mask], y_arr[mask], t, coef, nx=nx_m, ny=ny_m)
            else:
                res[:] = cond(x_arr, y_arr, t, coef, nx=nx, ny=ny)

        return res


class Domain:
    """
    Physical domain combining point cloud geometry with boundary conditions.

    Parameters
    ----------
    cloud : Cloud
        Point cloud geometry object.
    boundary : BoundaryCondition, sequence of BoundaryCondition, or scalar/callable, optional
        Boundary specification(s). Defaults to homogeneous ``Dirichlet(0.0)``.
    """

    def __init__(self, cloud: Any, boundary: Any = None) -> None:
        """
        Initialize the domain by pairing a point cloud with boundary specifications.
        """
        # 1. Store cloud reference and initialize boundary attributes
        self.cloud = cloud
        self.boundary: BoundaryCondition
        self.boundaries: List[BoundaryCondition]

        # 2. Normalize boundary specification into BoundaryCondition instances
        if boundary is None:
            self.boundaries = [Dirichlet(0.0)]
            self.boundary = self.boundaries[0]
        elif (
            isinstance(boundary, (list, tuple))
            and len(boundary) > 0
            and all(isinstance(b, BoundaryCondition) for b in boundary)
        ):
            self.boundaries = list(boundary)
            self.boundary = (
                self.boundaries[0]
                if len(self.boundaries) == 1
                else CompositeBoundary(self.boundaries)
            )
        elif isinstance(boundary, BoundaryCondition):
            self.boundaries = [boundary]
            self.boundary = boundary
        else:
            self.boundaries = [Dirichlet(boundary)]
            self.boundary = self.boundaries[0]

        # 3. Bind point cloud coordinates to all boundary conditions
        if hasattr(self.cloud, "p") and self.cloud.p is not None:
            self.boundary.points = self.cloud.p
            for cond in self.boundaries:
                cond.points = self.cloud.p

    @property
    def has_neumann(self) -> bool:
        """
        Indicate whether the domain contains any Neumann boundary condition.

        Returns
        -------
        bool
            ``True`` if at least one Neumann boundary condition is assigned.
        """
        return any(c.is_neumann for c in self.boundaries)

    @property
    def points(self) -> Any:
        """
        Underlying point cloud coordinate and flag array.

        Returns
        -------
        ndarray of float, shape (m, 3)
            Point cloud array ``[x, y, flag]``.
        """
        return self.cloud.p

    def classify_boundary_nodes(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Classify nodes and evaluate stationary Dirichlet and Neumann values.

        Returns
        -------
        bc_types : ndarray of int32, shape (m,)
            Per-node flags: ``0`` interior, ``1`` Dirichlet, ``2`` Neumann.
        g_D : ndarray of float, shape (m,)
            Dirichlet values at Dirichlet nodes (``0.0`` elsewhere).
        g_N : ndarray of float, shape (m,)
            Neumann normal fluxes at Neumann nodes (``0.0`` elsewhere).
        """
        # 1. Identify boundary nodes and compute outward normals on demand for Neumann rules
        p = self.cloud.p
        m = p.shape[0]
        bc_types = np.zeros(m, dtype=np.int32)
        boun_idx = np.where((p[:, 2] == 1) | (p[:, 2] == 2))[0]
        g_D = np.zeros(m, dtype=np.float64)
        g_N = np.zeros(m, dtype=np.float64)

        if len(boun_idx) == 0:
            return bc_types, g_D, g_N

        if self.has_neumann and self.cloud.normals is None:
            self.cloud.estimate_normals()

        # Default every boundary node to Dirichlet (1); later rules override matching subsets.
        bc_types[boun_idx] = 1

        # 2. Evaluate each boundary rule on its matching spatial subset
        for bc in self.boundaries:
            if bc.where is not None:
                mask = np.asarray(bc.where(p[boun_idx, 0], p[boun_idx, 1]), dtype=bool)
                matched_idx = boun_idx[mask]
            else:
                matched_idx = boun_idx

            if len(matched_idx) == 0:
                continue

            if bc.is_neumann and self.cloud.normals is not None and callable(bc.value):
                try:
                    params = list(inspect.signature(bc.value).parameters.values())
                    has_normals_sig = len(params) == 4 or any(
                        p_item.kind == p_item.VAR_POSITIONAL for p_item in params
                    )
                    if has_normals_sig:
                        vals = bc.value(
                            p[matched_idx, 0],
                            p[matched_idx, 1],
                            self.cloud.normals[matched_idx, 0],
                            self.cloud.normals[matched_idx, 1],
                        )
                    else:
                        vals = bc(p[matched_idx, 0], p[matched_idx, 1])
                except (ValueError, TypeError):
                    vals = bc(p[matched_idx, 0], p[matched_idx, 1])
            else:
                vals = bc(p[matched_idx, 0], p[matched_idx, 1])

            if bc.is_neumann:
                bc_types[matched_idx] = 2
                g_N[matched_idx] = vals
            else:
                bc_types[matched_idx] = 1
                g_D[matched_idx] = vals

        return bc_types, g_D, g_N

    def classify_transient_boundaries(
        self,
        T: np.ndarray,
        coef: Optional[Any] = None,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Classify nodes and evaluate space-time boundary matrices over ``T``.

        Parameters
        ----------
        T : ndarray of float, shape (t,)
            Discrete physical time grid.
        coef : any, optional
            Optional equation parameters forwarded to callables.

        Returns
        -------
        bc_types : ndarray of int32, shape (m,)
            Per-node flags: ``0`` interior, ``1`` Dirichlet, ``2`` Neumann.
        g_D_mat : ndarray of float, shape (m, t)
            Space-time Dirichlet boundary values.
        g_N_mat : ndarray of float, shape (m, t)
            Space-time Neumann normal flux values.
        """
        # 1. Initialize per-node flags and space-time boundary matrices (m, n_steps)
        p = self.cloud.p
        m = p.shape[0]
        n_steps = len(T)
        bc_types = np.zeros(m, dtype=np.int32)
        boun_idx = np.where((p[:, 2] == 1) | (p[:, 2] == 2))[0]
        g_D_mat = np.zeros((m, n_steps), dtype=np.float64)
        g_N_mat = np.zeros((m, n_steps), dtype=np.float64)

        if len(boun_idx) == 0:
            return bc_types, g_D_mat, g_N_mat

        if self.has_neumann and self.cloud.normals is None:
            self.cloud.estimate_normals()

        bc_types[boun_idx] = 1

        # 2. Populate matching Dirichlet or Neumann rows across every discrete time level
        for bc in self.boundaries:
            if bc.where is not None:
                mask = np.asarray(bc.where(p[boun_idx, 0], p[boun_idx, 1]), dtype=bool)
                matched_idx = boun_idx[mask]
            else:
                matched_idx = boun_idx

            if len(matched_idx) == 0:
                continue

            bc_types[matched_idx] = 2 if bc.is_neumann else 1
            target_mat = g_N_mat if bc.is_neumann else g_D_mat

            nx_vals = (
                self.cloud.normals[matched_idx, 0]
                if (bc.is_neumann and self.cloud.normals is not None)
                else None
            )
            ny_vals = (
                self.cloud.normals[matched_idx, 1]
                if (bc.is_neumann and self.cloud.normals is not None)
                else None
            )

            if callable(bc.value):
                # Prefer vectorized (n_matched, n_steps) broadcast, fall back per time step
                try:
                    res = np.asarray(
                        bc(
                            p[matched_idx, 0, None],
                            p[matched_idx, 1, None],
                            T[None, :],
                            coef,
                            nx=nx_vals[:, None] if nx_vals is not None else None,
                            ny=ny_vals[:, None] if ny_vals is not None else None,
                        )
                    )
                    if res.shape == (len(matched_idx), n_steps):
                        target_mat[matched_idx, :] = res
                    elif res.shape == (len(matched_idx), 1):
                        target_mat[matched_idx, :] = np.broadcast_to(
                            res, (len(matched_idx), n_steps)
                        )
                    else:
                        raise ValueError("Shape mismatch in vectorized space-time evaluation.")
                except Exception:
                    for k_idx, t_val in enumerate(T):
                        target_mat[matched_idx, k_idx] = bc(
                            p[matched_idx, 0],
                            p[matched_idx, 1],
                            t_val,
                            coef,
                            nx=nx_vals,
                            ny=ny_vals,
                        )
            elif isinstance(bc.value, (int, float, np.number)):
                target_mat[matched_idx, :] = float(bc.value)
            elif isinstance(bc.value, np.ndarray):
                if bc.value.ndim == 2 and bc.value.shape == (m, n_steps):
                    target_mat[matched_idx, :] = bc.value[matched_idx, :]
                elif bc.value.ndim == 1 and bc.value.shape[0] == m:
                    target_mat[matched_idx, :] = bc.value[matched_idx, None]
                else:
                    target_mat[matched_idx, :] = np.asarray(
                        bc(p[matched_idx, 0], p[matched_idx, 1])
                    )[:, None]

        return bc_types, g_D_mat, g_N_mat

    def __repr__(self) -> str:
        """
        Return a string representation of the domain and its boundary rules.
        """
        return f"Domain(cloud={self.cloud}, boundary={self.boundary})"
