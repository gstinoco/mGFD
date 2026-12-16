"""
mGFD.temporal.cfl - Courant-Friedrichs-Lewy Time-Step Estimation

Overview:
    Estimates stable discrete time steps ``dt``, total step counts ``t``, and effective CFL
    numbers for explicit and implicit parabolic, advective, and hyperbolic PDEs on 2D point
    clouds.

Public API:
    estimate_cfl_dt             Estimate stable time step, step count, and effective CFL.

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

from typing import Optional, Tuple

import numpy as np
from scipy.spatial import KDTree

from mGFD.spatial.neighbors import compute_node_spacing


def estimate_cfl_dt(
    p: np.ndarray,
    operator: np.ndarray,
    cfl: float = 0.5,
    order: int = 1,
    vec: Optional[np.ndarray] = None,
    t_end: float = 1.0,
    implicit: bool = True,
) -> Tuple[float, int, float]:
    """
    Estimate stable time step ``dt``, step count ``t``, and effective CFL number.

    For implicit parabolic PDEs (`order=1, implicit=True`), computes an
    $O(h)$ accuracy-calibrated step. For explicit parabolic PDEs
    (`order=1, implicit=False`), enforces the 2D von Neumann stability limit
    combining diffusion ($4\\nu / h^2$), advection, and decay reaction
    using the interior minimum spacing.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    operator : ndarray of float
        Differential operator coefficients ``[D, E, 2*A, B, 2*C(, F)]``.
    cfl : float, default=0.5
        Target Courant safety factor.
    order : {1, 2}, default=1
        Temporal PDE order (``1`` parabolic/advective, ``2`` wave).
    vec : ndarray of int, shape (m, nvec), optional
        Cached neighbor matrix.
    t_end : float, default=1.0
        Physical duration of the integration interval.
    implicit : bool, default=True
        ``True`` for implicit schemes, ``False`` for explicit stepping.

    Returns
    -------
    dt : float
        Recommended uniform time step size.
    t : int
        Recommended number of discrete time levels (``n_intervals + 1``).
    actual_cfl : float
        Resulting CFL number corresponding to ``dt``.
    """
    # 1. Characteristic interior node spacing computation
    h_min, h_avg = compute_node_spacing(p, vec)
    inner_mask = p[:, 2] == 0
    if np.any(inner_mask) and p.shape[0] >= 2:
        tree_all = KDTree(p[:, :2])
        d_in, _ = tree_all.query(p[inner_mask, :2], k=2, workers=-1)
        h_in_min = float(np.min(d_in[:, 1]))
    else:
        h_in_min = h_min
    h_base = h_in_min if h_in_min > 0.0 else h_min
    h_char = max(h_base, 0.25 * h_avg) if h_base > 0.0 else h_avg

    # 2. PDE operator coefficient extraction
    op_flat = np.asarray(operator, dtype=float).ravel()
    D = abs(float(op_flat[0]))
    E = abs(float(op_flat[1]))
    A = abs(float(op_flat[2]))
    C = abs(float(op_flat[4]))
    F = float(op_flat[5]) if (op_flat.size >= 6) else 0.0

    # 3. CFL time step limit based on temporal order and integration scheme
    if order == 1:
        V_adv = float(np.hypot(D, E))
        nu = max(A, C) / 2.0
        if not implicit:
            rate = (4.0 * nu) / (h_char * h_char) + (V_adv / h_char) + max(-F, 0.0)
            dt_max = (cfl / rate) if rate > 0.0 else cfl * h_avg
        else:
            speed = V_adv + np.sqrt(nu)
            if speed <= 0.0:
                speed = 1.0
            dt_max = cfl * (h_avg / speed)
    else:
        c_wave = np.sqrt(max(A, C) / 2.0) if max(A, C) > 0.0 else 1.0
        dt_max = cfl * (h_char / (c_wave * np.sqrt(2.0)))

    # 4. Discrete time levels (t = n_intervals + 1 for np.linspace(t_0, t_end, t))
    n_intervals = max(1, int(np.ceil(t_end / dt_max)))
    t = n_intervals + 1
    dt = t_end / n_intervals
    actual_cfl = cfl * (dt / dt_max) if dt_max > 0.0 else cfl

    return dt, t, actual_cfl
