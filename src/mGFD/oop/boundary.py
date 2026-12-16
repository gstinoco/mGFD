"""
mGFD.oop.boundary - Boundary Condition Abstractions

Overview:
    Provides the object-oriented ``BoundaryCondition``, ``Dirichlet``, and ``Neumann`` classes
    for specifying scalar, array, or callable boundary data (including normal-aware and
    spatially segmented rules via ``where``).

Public API:
    BoundaryCondition           Base representation for scalar, array, or callable boundary data.
    Dirichlet                   Prescribed boundary values ``u = value``.
    Neumann                     Prescribed outward normal fluxes ``du/dn = value``.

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

from typing import Any, Callable, Optional, Union

import numpy as np
from scipy.spatial import cKDTree

from mGFD.exceptions import InputTypeError


class BoundaryCondition:
    """
    Base class for Dirichlet and Neumann boundary specifications.

    Supports scalar constants, 1D/2D NumPy arrays (or Pandas objects), and
    callables accepting ``(x, y)``, ``(x, y, t)``, ``(x, y, nx, ny)``, or
    ``(x, y, t, nx, ny)``.

    Parameters
    ----------
    value : float, callable, or array_like, default=0.0
        Boundary value or normal flux specification.
    where : callable, optional
        Spatial selector ``where(x, y) -> bool_mask`` restricting where this
        condition applies when mixing multiple boundary segments.

    Raises
    ------
    InputTypeError
        If ``value`` is not a numeric scalar, callable, or array-like object.
    """

    is_neumann: bool = False

    def __init__(
        self,
        value: Union[float, Callable, np.ndarray, Any] = 0.0,
        where: Optional[Callable] = None,
    ) -> None:
        """
        Validate and store the boundary value specification and spatial predicate.
        """
        valid_scalar = isinstance(value, (int, float, np.number))
        valid_callable = callable(value)
        valid_array = (
            hasattr(value, "to_numpy")
            or hasattr(value, "toarray")
            or isinstance(value, (np.ndarray, list, tuple))
        )
        if not (valid_scalar or valid_callable or valid_array):
            raise InputTypeError(
                "Boundary condition 'value' must be a callable, ndarray, or numeric constant."
            )

        self.value = value
        self.where = where
        self.points: Optional[np.ndarray] = None
        self.t_span = (0.0, 1.0)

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
        Evaluate the boundary condition at coordinates ``(x, y)`` and time ``t``.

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
            Evaluated boundary values matching the requested coordinates and times.
        """
        # 1. Callable specification: pass outward normals strictly for Neumann rules
        if callable(self.value):
            from mGFD.solvers._backends._common import call_field_callable

            nx_use = nx if self.is_neumann else None
            ny_use = ny if self.is_neumann else None
            return call_field_callable(self.value, x, y, t=t, coef=coef, nx=nx_use, ny=ny_use)

        # 2. Constant scalar value broadcast over all requested coordinates
        if isinstance(self.value, (int, float, np.number)):
            return np.full_like(x, float(self.value), dtype=np.float64)

        # 3. Array or Pandas table: map coordinates directly or via nearest cloud node
        val_arr = (
            self.value.to_numpy()
            if hasattr(self.value, "to_numpy")
            else np.asarray(self.value, dtype=np.float64)
        )
        x_arr = np.asarray(x).ravel()
        y_arr = np.asarray(y).ravel()

        if val_arr.shape[0] == len(x_arr):
            spatial_idx: Any = slice(None)
        elif self.points is not None:
            tree = cKDTree(self.points[:, :2])
            _, spatial_idx = tree.query(np.column_stack([x_arr, y_arr]))
        else:
            spatial_idx = slice(0, len(x_arr))

        if val_arr.ndim == 1:
            return val_arr[spatial_idx]

        # 4. 2D space-time array: map continuous physical time t onto discrete column indices
        if val_arr.ndim == 2:
            t0, t1 = self.t_span if self.t_span is not None else (0.0, 1.0)
            t_len = t1 - t0 if t1 > t0 else 1.0
            frac = np.clip((np.asarray(t, dtype=np.float64) - t0) / t_len, 0.0, 1.0)
            k_idx = np.minimum(
                np.round(frac * (val_arr.shape[1] - 1)).astype(int),
                val_arr.shape[1] - 1,
            )
            if k_idx.ndim == 0:
                return val_arr[spatial_idx, int(k_idx)]
            if k_idx.ndim == 1:
                return val_arr[spatial_idx, k_idx]
            k_flat = k_idx.ravel()
            if isinstance(spatial_idx, slice):
                return val_arr[:, k_flat]
            return val_arr[spatial_idx][:, k_flat]

        return val_arr.flatten()[: len(x_arr)]


class Dirichlet(BoundaryCondition):
    """
    Dirichlet boundary condition enforcing ``u = value`` on the boundary.

    Parameters
    ----------
    value : float, callable, or array_like, default=0.0
        Prescribed nodal value specification.
    where : callable, optional
        Spatial predicate ``where(x, y) -> bool_mask`` for mixed boundaries.
    """

    is_neumann: bool = False

    def __init__(
        self,
        value: Union[float, Callable, np.ndarray, Any] = 0.0,
        where: Optional[Callable] = None,
    ) -> None:
        """
        Initialize a Dirichlet boundary condition.
        """
        super().__init__(value=value, where=where)
        self.is_neumann = False

    def __repr__(self) -> str:
        """
        Return a string representation of the Dirichlet boundary condition.
        """
        if self.where is not None:
            return f"Dirichlet(value={self.value}, where={self.where})"
        return f"Dirichlet(value={self.value})"


class Neumann(BoundaryCondition):
    """
    Neumann boundary condition enforcing ``du/dn = value`` on the boundary.

    Parameters
    ----------
    value : float, callable, or array_like, default=0.0
        Prescribed outward normal derivative specification.
    where : callable, optional
        Spatial predicate ``where(x, y) -> bool_mask`` for mixed boundaries.
    """

    is_neumann: bool = True

    def __init__(
        self,
        value: Union[float, Callable, np.ndarray, Any] = 0.0,
        where: Optional[Callable] = None,
    ) -> None:
        """
        Initialize a Neumann boundary condition.
        """
        super().__init__(value=value, where=where)
        self.is_neumann = True

    def __repr__(self) -> str:
        """
        Return a string representation of the Neumann boundary condition.
        """
        if self.where is not None:
            return f"Neumann(value={self.value}, where={self.where})"
        return f"Neumann(value={self.value})"
