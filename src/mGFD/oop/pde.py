"""
mGFD.oop.pde - Generalized Linear PDE Definitions

Overview:
    Defines the ``PDE`` specification class supporting arbitrary 2nd-order and 4th-order
    linear differential operators alongside factory constructors for Poisson, Heat, Wave,
    and Advection-Diffusion equations.

Public API:
    PDE                         Unified linear PDE specification and convenience factories.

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

from typing import Any, Callable, List, Optional, Tuple, Union

import numpy as np

from mGFD.exceptions import OperatorFormatError

FieldSpec = Optional[Union[Callable, float, Any]]


class PDE:
    """
    Linear partial differential equation definition on a 2D domain.

    Represents stationary (`order=0`: $L u = F$), first-order transient
    (`order=1`: $u_t = L u + F$), or second-order transient
    (`order=2`: $u_{tt} + \\eta u_t = L u + F$) equations driven by a
    general differential operator:

    $$L u = A u_{xx} + B u_{xy} + C u_{yy} + D u_x + E u_y + F_{\\text{react}} u.$$

    Because the second-order Taylor terms carry a factor of $1/2$
    ($\\frac{1}{2} \\Delta x^2 u_{xx}$, $\\frac{1}{2} \\Delta y^2 u_{yy}$),
    the 6-element operator vector uses `[D, E, 2*A, B, 2*C, F_react]`.
    For standard equations, use the convenience constructors
    `poisson`, `heat`, `wave`, and `advection_diffusion`.

    Parameters
    ----------
    operator : array_like, optional
        6-element vector ``[D, E, 2*A, B, 2*C, F_react]`` (or 5-element without
        reaction), or a 14/15-element vector for explicit 4th-order operators
        with ``spatial_order=4``.
    source : callable, float, or ndarray of float, shape (m,) or (m, t), optional
        Forcing term ``F(x, y)`` or ``F(x, y, t)``.
    ic : callable, float, or ndarray of float, shape (m,), optional
        Initial state ``u(x, y, t_0)`` for transient problems.
    g : callable, float, or ndarray of float, shape (m,), optional
        Initial velocity ``u_t(x, y, t_0)`` for second-order wave problems.
    coef : any, optional
        Optional physical parameters forwarded to analytical callables.
    order : int, default=1
        Time derivative order: ``0`` stationary, ``1`` parabolic/advective,
        ``2`` hyperbolic wave.
    damping : float, optional
        Velocity damping coefficient $\\eta$ for `order=2` problems.
    alpha : float, optional
        Hilber-Hughes-Taylor parameter $\\alpha \\in [-0.333, 0.0]$ for
        `order=2` problems (`0.0` gives energy-conserving trapezoidal Newmark).

    Raises
    ------
    OperatorFormatError
        If ``operator`` has fewer than 5 coefficients.
    """

    def __init__(
        self,
        operator: Optional[Union[np.ndarray, List[float], Tuple[float, ...]]] = None,
        source: FieldSpec = None,
        ic: FieldSpec = None,
        g: FieldSpec = None,
        coef: Optional[Any] = None,
        order: int = 1,
        damping: Optional[float] = None,
        alpha: Optional[float] = None,
    ) -> None:
        """
        Validate the operator vector and store PDE configuration attributes.
        """
        # 1. Convert and validate the spatial differential operator vector (5, 6, 14, or 15 terms).
        self.operator: Optional[np.ndarray] = None
        if operator is not None:
            op_arr = np.asarray(operator)
            if op_arr.size < 5:
                raise OperatorFormatError(
                    "Operator must be a numpy array with at least 5 coefficients"
                )
            self.operator = op_arr

        # 2. Store forcing, initial conditions, time order, and optional wave parameters.
        self.source = source
        self.ic = ic
        self.g = g
        self.coef = coef
        self.order = order
        self.damping: Optional[float] = damping
        self.alpha: Optional[float] = alpha

    @classmethod
    def poisson(cls, source: FieldSpec = 0.0, coef: Optional[Any] = None) -> "PDE":
        """
        Build a stationary Poisson PDE $u_{xx} + u_{yy} = f(x, y)$.

        Parameters
        ----------
        source : callable, float, or ndarray of float, shape (m,), default=0.0
            Right-hand side forcing term ``f(x, y)``.
        coef : any, optional
            Optional physical parameters forwarded to callables.

        Returns
        -------
        PDE
            Configured stationary Poisson equation (``order=0``).
        """
        return cls(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=source, coef=coef, order=0)

    @classmethod
    def heat(
        cls,
        nu: float = 1.0,
        ic: FieldSpec = None,
        source: FieldSpec = None,
        coef: Optional[Any] = None,
    ) -> "PDE":
        """
        Build a transient heat equation $u_t = \\nu (u_{xx} + u_{yy}) + F$.

        Parameters
        ----------
        nu : float, default=1.0
            Thermal diffusivity coefficient $\\nu$.
        ic : callable, float, or ndarray of float, shape (m,), optional
            Initial temperature field ``u(x, y, t_0)``.
        source : callable, float, or ndarray of float, shape (m,) or (m, t), optional
            Optional heat source ``F(x, y, t)``.
        coef : any, optional
            Optional physical parameters forwarded to callables.

        Returns
        -------
        PDE
            Configured parabolic heat equation (``order=1``).
        """
        # Scale nu by 2 to match the (1/2) dx^2 and (1/2) dy^2 Taylor expansion terms.
        diff = 2.0 * float(nu)
        return cls(
            operator=[0.0, 0.0, diff, 0.0, diff, 0.0],
            source=source,
            ic=ic,
            coef=coef,
            order=1,
        )

    @classmethod
    def wave(
        cls,
        c: float = 1.0,
        ic: FieldSpec = None,
        g: FieldSpec = 0.0,
        source: FieldSpec = None,
        damping: Optional[float] = None,
        alpha: Optional[float] = None,
        coef: Optional[Any] = None,
    ) -> "PDE":
        """
        Build a wave equation $u_{tt} + \\eta u_t = c^2 (u_{xx} + u_{yy}) + F$.

        Parameters
        ----------
        c : float, default=1.0
            Wave propagation speed.
        ic : callable, float, or ndarray of float, shape (m,), optional
            Initial displacement ``u(x, y, t_0)``.
        g : callable, float, or ndarray of float, shape (m,), default=0.0
            Initial velocity ``u_t(x, y, t_0)``.
        source : callable, float, or ndarray of float, shape (m,) or (m, t), optional
            Optional external forcing ``F(x, y, t)``.
        damping : float, optional
            Velocity damping coefficient $\\eta$.
        alpha : float, optional
            HHT-alpha dissipation parameter in ``[-0.333, 0.0]``.
        coef : any, optional
            Optional physical parameters forwarded to callables.

        Returns
        -------
        PDE
            Configured second-order wave equation (``order=2``).
        """
        # Scale c^2 by 2 for the second-order Taylor terms u_xx and u_yy.
        c2_scaled = 2.0 * (float(c) ** 2)
        return cls(
            operator=[0.0, 0.0, c2_scaled, 0.0, c2_scaled, 0.0],
            source=source,
            ic=ic,
            g=g,
            coef=coef,
            order=2,
            damping=damping,
            alpha=alpha,
        )

    @classmethod
    def advection_diffusion(
        cls,
        vx: float = 0.0,
        vy: float = 0.0,
        nu: float = 1.0,
        reaction: float = 0.0,
        ic: FieldSpec = None,
        source: FieldSpec = None,
        order: int = 1,
        coef: Optional[Any] = None,
    ) -> "PDE":
        """
        Build an advection-diffusion-reaction PDE.

        Defines $u_t = \\nu \\nabla^2 u - v_x u_x - v_y u_y + \\sigma u + F$
        for `order=1`, or the stationary problem
        $\\nu \\nabla^2 u - v_x u_x - v_y u_y + \\sigma u = F$ for `order=0`.

        Parameters
        ----------
        vx, vy : float, default=0.0
            Advection velocity components.
        nu : float, default=1.0
            Isotropic diffusion coefficient.
        reaction : float, default=0.0
            Linear reaction coefficient $\\sigma$.
        ic : callable, float, or ndarray of float, shape (m,), optional
            Initial state (used when ``order=1``).
        source : callable, float, or ndarray of float, shape (m,) or (m, t), optional
            Forcing term ``F(x, y)`` or ``F(x, y, t)``.
        order : {0, 1}, default=1
            ``1`` for transient evolution, ``0`` for stationary balance.
        coef : any, optional
            Optional physical parameters forwarded to callables.

        Returns
        -------
        PDE
            Configured advection-diffusion-reaction equation.

        Raises
        ------
        ValueError
            If ``order`` is not ``0`` or ``1``.
        """
        if order not in (0, 1):
            raise ValueError(f"advection_diffusion requires order in (0, 1), got {order}.")
        # Scale nu by 2 to match the (1/2) dx^2 and (1/2) dy^2 Taylor expansion terms.
        diff = 2.0 * float(nu)
        return cls(
            operator=[-float(vx), -float(vy), diff, 0.0, diff, float(reaction)],
            source=source,
            ic=ic,
            coef=coef,
            order=order,
        )

    def __repr__(self) -> str:
        """
        Return a string representation of the PDE order and operator vector.
        """
        op_str = self.operator.tolist() if self.operator is not None else None
        return f"PDE(order={self.order}, operator={op_str})"
