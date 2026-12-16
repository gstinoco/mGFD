"""
tests.test_spatial_and_cfl - Unit Tests for Spatial Stencils, Neighbors, and CFL

Overview:
    Validates geometric neighbor search (quadrant-balanced and upwind), characteristic node
    spacing, explicit and implicit CFL time step estimation, adaptive CFL transient solves,
    scale invariance across 6 orders of magnitude at O(h^2) and O(h^4), quadratic consistency
    on non-elliptic operators, reaction-term diagonal assembly, and degree-3 O(h^2) convergence.

Public API:
    test_find_distances_and_node_spacing                        Validate search radius and (h_min, h_avg) spacing.
    test_compute_neighbors_balanced_and_upwind                  Validate balanced 9-node stars and upwind bias.
    test_estimate_cfl_dt_and_explicit_parabolic_scaling         Validate parabolic/hyperbolic CFL and explicit limit.
    test_adaptive_cfl_transient_solvers                         Validate automatic CFL step selection for orders 1/2.
    test_scale_invariance_order2_and_order4                     Validate scale invariance across 6 orders of magnitude.
    test_quadratic_consistency_and_reaction_diagonal            Validate quadratic reproduction and reaction diagonal.
    test_o2_degree3_quadratic_convergence_on_irregular_cloud    Validate O(h^2) slope on jittered unstructured clouds.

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

import numpy as np
import pytest
from conftest import generate_square_cloud

from mGFD import PDE, Cloud, Dirichlet, Solver
from mGFD.spatial import compute_K_matvec, compute_sparse_matrix
from mGFD.spatial.gammas import Cloud as DenseCloud
from mGFD.spatial.neighbors import (
    compute_neighbors,
    compute_node_spacing,
    compute_upwind_neighbors,
    find_distances,
)
from mGFD.temporal.cfl import estimate_cfl_dt


def test_find_distances_and_node_spacing() -> None:
    """
    Validate search radius (``1.5 * h_max``) and characteristic ``(h_min, h_avg)`` spacing.
    """
    p11 = generate_square_cloud(11)
    dist = find_distances(p11)
    assert np.isclose(dist, 0.15, atol=1e-3)

    p10 = generate_square_cloud(10)
    h_min, h_avg = compute_node_spacing(p10)
    assert h_min > 0.0 and h_avg >= h_min
    assert pytest.approx(h_min, abs=1e-3) == 1.0 / 9.0


def test_compute_neighbors_balanced_and_upwind() -> None:
    """
    Validate quadrant-balanced 9-node stars, upwind directional bias, and zero-speed fallback.
    """
    p = generate_square_cloud(11)
    vec = compute_neighbors(p, 20)
    assert vec.shape == (len(p), 20)

    nvec_active = np.sum(vec != -1, axis=1)
    interior_idx = int(np.argmin((p[:, 0] - 0.5) ** 2 + (p[:, 1] - 0.5) ** 2))
    boundary_idx = int(np.argmin((p[:, 0] - 1.0) ** 2 + (p[:, 1] - 0.5) ** 2))
    assert nvec_active[interior_idx] == 9
    assert nvec_active[boundary_idx] == 9

    vec_up = compute_upwind_neighbors(p, 1.0, 0.0, 12)
    assert vec_up.shape == (len(p), 12)
    valid = vec_up[interior_idx][vec_up[interior_idx] != -1]
    assert int(np.sum(p[valid, 0] <= 0.5 + 1e-10)) > len(valid) / 2

    vec_zero = compute_upwind_neighbors(p, 0.0, 0.0, 12)
    assert vec_zero.shape == (len(p), 12) and np.all(np.sum(vec_zero != -1, axis=1) >= 6)


def test_estimate_cfl_dt_and_explicit_parabolic_scaling() -> None:
    """
    Validate parabolic and hyperbolic CFL estimates, explicit scaling, and ``linspace`` alignment.
    """
    p_sq = generate_square_cloud(15)
    L_ht = np.array([0.0, 0.0, 0.4, 0.0, 0.4, 0.0], dtype=np.float64)

    dt_imp, t_imp, cfl_imp = estimate_cfl_dt(p_sq, L_ht, cfl=0.5, order=1, t_end=1.0, implicit=True)
    dt_exp, t_exp, cfl_exp = estimate_cfl_dt(
        p_sq, L_ht, cfl=0.5, order=1, t_end=1.0, implicit=False
    )
    dt_wv, t_wv, cfl_wv = estimate_cfl_dt(p_sq, L_ht, cfl=0.5, order=2, t_end=1.0, implicit=True)

    assert dt_imp > 0.0 and t_imp > 0 and cfl_imp > 0.0
    assert dt_wv > 0.0 and t_wv > 0 and cfl_wv > 0.0
    assert dt_exp > 0.0 and cfl_exp > 0.0 and dt_exp < 0.25 * dt_imp
    assert np.isclose(np.linspace(0.0, 1.0, t_exp)[1], dt_exp, rtol=1e-12)
    assert np.isclose(np.linspace(0.0, 1.0, t_imp)[1], dt_imp, rtol=1e-12)


@pytest.mark.parametrize("order", [1, 2])
def test_adaptive_cfl_transient_solvers(order: int) -> None:
    """
    Validate automatic ``dt`` and ``t_steps`` selection via ``cfl`` in ``Solver`` for orders 1
    and 2.
    """
    p = generate_square_cloud(10)
    if order == 1:
        v = 0.2
        f = (
            lambda x, y, t=0.0, coef=None: np.exp(-2.0 * v * np.pi**2 * t)
            * np.sin(np.pi * x)
            * np.sin(np.pi * y)
        )
        pde = PDE(operator=[0, 0, 2 * v, 0, 2 * v, 0], order=1)
    else:
        c = 0.5
        f = (
            lambda x, y, t=0.0, coef=None: np.cos(np.pi * c * np.sqrt(2.0) * t)
            * np.sin(np.pi * x)
            * np.sin(np.pi * y)
        )
        pde = PDE(operator=[0, 0, 2 * c**2, 0, 2 * c**2, 0], g=0.0, order=2)

    res = Solver(
        Cloud.from_array(p).set_boundary(Dirichlet(f)), pde, cfl=0.5, verbose=False
    ).solve()
    assert res.converged
    assert res.dt is not None and res.dt > 0.0
    assert res.cfl is not None and res.cfl > 0.0
    assert res.t_steps is not None and res.t_steps > 0
    u_ap, _ = res
    assert u_ap.shape == (p.shape[0], res.t_steps)


@pytest.mark.parametrize("scale", [1e-4, 1e-2, 1.0, 1e2])
def test_scale_invariance_order2_and_order4(scale: float) -> None:
    """
    Validate scale invariance of row-scaled SVD stencils at O(h^2) and O(h^4).
    """
    p_unit = generate_square_cloud(n=15, jitter=0.16, seed=17)
    p = p_unit.copy()
    p[:, 0] *= scale
    p[:, 1] *= scale
    inner = p[:, 2] == 0.0
    xs, ys = p[:, 0] / scale, p[:, 1] / scale

    vec2 = compute_neighbors(p, 15, min_neighbors=9)
    L_lap = np.array([0.0, 0.0, 2.0, 0.0, 2.0], dtype=np.float64)
    u_q = xs**2 - 0.5 * xs * ys + 1.5 * ys**2
    ex_q = 5.0 / (scale**2)

    K2_sp = compute_sparse_matrix(p, vec2, L_lap, spatial_order=2)
    K2_dn = DenseCloud(p, vec2, L_lap, spatial_order=2)
    mv2 = compute_K_matvec(p, vec2, L_lap, spatial_order=2)
    rel2_sp = float(np.max(np.abs((K2_sp @ u_q)[inner] - ex_q))) / abs(ex_q)
    rel2_dn = float(np.max(np.abs((K2_dn @ u_q)[inner] - ex_q))) / abs(ex_q)
    rel2_mv = float(np.max(np.abs(mv2(u_q)[inner] - ex_q))) / abs(ex_q)
    assert rel2_sp < 1e-10 and rel2_dn < 1e-10 and rel2_mv < 1e-10

    vec4 = compute_neighbors(p, 25, min_neighbors=20)
    u_4 = xs**4 + (xs**2) * (ys**2) + ys**4
    ux_4 = (4.0 * xs**3 + 2.0 * xs * ys**2) / scale
    uy_4 = (2.0 * xs**2 * ys + 4.0 * ys**3) / scale
    uxx_4 = (12.0 * xs**2 + 2.0 * ys**2) / (scale**2)
    uxy_4 = (4.0 * xs * ys) / (scale**2)
    uyy_4 = (2.0 * xs**2 + 12.0 * ys**2) / (scale**2)
    L_gen = np.array(
        [
            1.5 * scale,
            -0.7 * scale,
            2.0 * 1.2 * (scale**2),
            0.4 * (scale**2),
            2.0 * 0.8 * (scale**2),
            -0.5,
        ]
    )
    ex_gen = (
        1.5 * scale * ux_4
        - 0.7 * scale * uy_4
        + 1.2 * (scale**2) * uxx_4
        + 0.4 * (scale**2) * uxy_4
        + 0.8 * (scale**2) * uyy_4
        - 0.5 * u_4
    )
    K4_sp = compute_sparse_matrix(p, vec4, L_gen, spatial_order=4)
    K4_dn = DenseCloud(p, vec4, L_gen, spatial_order=4)
    norm_ex = float(np.max(np.abs(ex_gen[inner])))
    assert float(np.max(np.abs((K4_sp @ u_4)[inner] - ex_gen[inner]))) / norm_ex < 1e-9
    assert float(np.max(np.abs((K4_dn @ u_4)[inner] - ex_gen[inner]))) / norm_ex < 1e-9

    vec4_1 = compute_neighbors(p_unit, 25, min_neighbors=20)
    K4_lap1 = compute_sparse_matrix(p_unit, vec4_1, L_lap, spatial_order=4)
    K4_lapS = compute_sparse_matrix(p, vec4, L_lap, spatial_order=4)
    assert (
        float(np.max(np.abs((K4_lapS @ u_4)[inner] * (scale**2) - (K4_lap1 @ u_4)[inner]))) < 1e-10
    )


def test_quadratic_consistency_and_reaction_diagonal() -> None:
    """
    Validate exact quadratic reproduction on non-elliptic operators and reaction diagonal shifts.
    """
    p = generate_square_cloud(n=15, jitter=0.18, seed=29)
    vec = compute_neighbors(p, 15, min_neighbors=9)
    inner = p[:, 2] == 0.0
    x, y = p[:, 0], p[:, 1]

    u = 1.3 * x**2 - 0.8 * x * y + 2.1 * y**2 + 0.5 * x - 0.4 * y + 1.0
    u_x = 2.6 * x - 0.8 * y + 0.5
    u_y = -0.8 * x + 4.2 * y - 0.4
    u_xx = np.full_like(x, 2.6)
    u_xy = np.full_like(x, -0.8)
    u_yy = np.full_like(x, 4.2)

    operators = [
        ("pure_adv_x", np.array([1.0, 0.0, 0.0, 0.0, 0.0]), u_x),
        ("pure_adv_y", np.array([0.0, -1.5, 0.0, 0.0, 0.0]), -1.5 * u_y),
        ("cross_deriv", np.array([0.0, 0.0, 0.0, 1.0, 0.0]), u_xy),
        ("neg_lap", np.array([0.0, 0.0, -2.0, 0.0, -2.0]), -(u_xx + u_yy)),
        ("perturbation", np.array([1.0, 1.0, -2e-4, 0.0, -2e-4]), u_x + u_y - 1e-4 * (u_xx + u_yy)),
        ("high_peclet", np.array([-1.0, -1.0, 2e-3, 0.0, 2e-3]), -u_x - u_y + 1e-3 * (u_xx + u_yy)),
    ]

    for name, L, exact in operators:
        K = compute_sparse_matrix(p, vec, L, spatial_order=2)
        err = float(np.max(np.abs((K @ u)[inner] - exact[inner])))
        assert err < 1e-11, f"Operator '{name}' failed quadratic consistency: {err:.2e}"

    # Reaction coefficient F_react must add strictly to the interior diagonal entry.
    K5 = compute_sparse_matrix(p, vec, np.array([0.0, 0.0, 1.0, 0.0, 1.0]))
    K6 = compute_sparse_matrix(p, vec, np.array([0.0, 0.0, 1.0, 0.0, 1.0, 3.5]))
    assert np.allclose(K6.diagonal()[inner], K5.diagonal()[inner] + 3.5, atol=1e-12)


def test_o2_degree3_quadratic_convergence_on_irregular_cloud() -> None:
    """
    Validate O(h^2) convergence on jittered unstructured clouds via degree-3 Taylor cancellation.
    """
    u_ex = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)
    src = lambda x, y: -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.sin(np.pi * y)

    rmses = []
    hs = []
    for n in (13, 25):
        cloud = Cloud.unit_square(n=n, jitter=0.18, seed=11)
        res = Solver(
            cloud.set_boundary(Dirichlet(u_ex)),
            PDE.poisson(source=src),
            spatial_order=2,
            verbose=False,
        ).solve()
        assert res.converged
        rmses.append(res.error(u_ex)["rmse"])
        hs.append(1.0 / (n - 1))

    slope = float(np.log(rmses[0] / rmses[1]) / np.log(hs[0] / hs[1]))
    assert slope > 1.85, f"Expected true quadratic slope > 1.85, got {slope:.2f} ({rmses})"
