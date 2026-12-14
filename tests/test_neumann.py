"""
Test Neumann - Unit tests for normals, Neumann stencils, and mixed/pure Neumann BCs (CPU & CUDA)

Overview:
    Validates outward unit normal estimation on square and circular clouds, single-ray oblique
    Neumann stencil scaling, mixed Dirichlet-Neumann accuracy and CPU/CUDA parity across
    Stationary Poisson, Transient Heat, and Transient Wave PDEs, pure Neumann gauge fixing,
    insulated thermal conservation, rigid-wall acoustic reflection, and irregular Lake Ness
    mixed-BC wave stability.

Public API:
    test_normal_estimation_square_and_disk                  Validates outward unit normals on square and disk geometries.
    test_neumann_single_ray_oblique_fallback                Validates exact 1 / (d cos theta) single-ray fallback stencil.
    test_mixed_dirichlet_neumann_poisson_cpu_and_cuda       Validates mixed Poisson accuracy on CPU and CUDA parity.
    test_pure_neumann_gauge_fixing                          Validates pure Neumann Laplace problem with automatic gauge pin.
    test_mixed_dirichlet_neumann_heat_cpu_and_cuda          Validates mixed Heat accuracy and irregular CPU/CUDA parity.
    test_pure_neumann_heat_conservation                     Validates energy conservation in an insulated pure Neumann box.
    test_mixed_dirichlet_neumann_wave_cpu_and_cuda          Validates mixed Wave accuracy, CUDA parity, and Lake Ness stability.
    test_pure_neumann_wave_reflection                       Validates bounded wave reflection in a pure Neumann acoustic cavity.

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

from typing import Any

import numpy as np
from conftest import HAS_CUPY, NESS_CLOUD_PATH, generate_disk_cloud, generate_square_cloud

from mGFD import PDE, Cloud, Dirichlet, Domain, Neumann, Solver
from mGFD.spatial.assembly import assemble_operator_matrix
from mGFD.spatial.ghost import apply_ghost_neumann
from mGFD.spatial.normals import estimate_cloud_normals
from mGFD.spatial.stencils import _solve_neumann_stencil_jit


def test_normal_estimation_square_and_disk() -> None:
    """Validates outward unit normal estimation on both a unit square and a unit circular disk."""
    p_sq = generate_square_cloud(15)
    norm_sq = estimate_cloud_normals(p_sq, n_boundary_neighbors=4, n_interior_neighbors=6)
    assert norm_sq.shape == (len(p_sq), 2)
    assert np.all(norm_sq[p_sq[:, 2] == 0] == 0.0)
    assert np.allclose(np.linalg.norm(norm_sq[p_sq[:, 2] == 1], axis=1), 1.0, atol=1e-3)

    bottom = (p_sq[:, 1] == 0) & (p_sq[:, 0] > 0.1) & (p_sq[:, 0] < 0.9)
    top = (p_sq[:, 1] == 1) & (p_sq[:, 0] > 0.1) & (p_sq[:, 0] < 0.9)
    left = (p_sq[:, 0] == 0) & (p_sq[:, 1] > 0.1) & (p_sq[:, 1] < 0.9)
    right = (p_sq[:, 0] == 1) & (p_sq[:, 1] > 0.1) & (p_sq[:, 1] < 0.9)
    assert np.allclose(norm_sq[bottom], [0.0, -1.0], atol=0.15)
    assert np.allclose(norm_sq[top], [0.0, 1.0], atol=0.15)
    assert np.allclose(norm_sq[left], [-1.0, 0.0], atol=0.15)
    assert np.allclose(norm_sq[right], [1.0, 0.0], atol=0.15)

    p_dk = generate_disk_cloud(10, 32)
    norm_dk = estimate_cloud_normals(p_dk, n_boundary_neighbors=4, n_interior_neighbors=6)
    boun = p_dk[:, 2] == 1
    expected = p_dk[boun, :2] / np.linalg.norm(p_dk[boun, :2], axis=1, keepdims=True)
    assert np.all(np.sum(norm_dk[boun] * expected, axis=1) > 0.95)


def test_neumann_single_ray_oblique_fallback() -> None:
    """Validates exact 1 / (dist * cos_theta) normal derivative scaling in single-ray Neumann fallback."""
    dist = 0.2
    theta = np.pi / 6.0
    dx = np.array([-dist * np.cos(theta)], dtype=np.float64)
    dy = np.array([dist * np.sin(theta)], dtype=np.float64)
    w_diag, wb = _solve_neumann_stencil_jit(
        dx,
        dy,
        np.array([1], dtype=np.int64),
        np.array([1.0, 0.0]),
        np.array([2, 0], dtype=np.int32),
        True,
        1.0,
        0.0,
    )
    expected_w = 1.0 / (dist * np.cos(theta))
    assert np.isclose(w_diag, expected_w, rtol=1e-12) and np.isclose(wb[0], -expected_w, rtol=1e-12)
    assert np.isclose(w_diag * 0.0 + wb[0] * dx[0], 1.0, rtol=1e-12)


def test_mixed_dirichlet_neumann_poisson_cpu_and_cuda() -> None:
    """Validates mixed Dirichlet-Neumann stationary Poisson accuracy on CPU and CUDA parity."""
    p = generate_square_cloud(21)
    u_ex = lambda x, y: 2.0 * np.exp(2.0 * x + y)
    f_src = lambda x, y: 10.0 * np.exp(2.0 * x + y)
    g_neu = lambda x, y: -2.0 * np.exp(2.0 * x)
    is_bottom = lambda x, y: (y < 1e-6) & (x > 1e-6) & (x < 1.0 - 1e-6)
    domain = Domain(
        Cloud.from_array(p),
        [Neumann(g_neu, where=is_bottom), Dirichlet(u_ex, where=lambda x, y: ~is_bottom(x, y))],
    )
    pde = PDE(operator=[0, 0, 2, 0, 2, 0], source=f_src, order=0)

    assert domain.has_neumann is True
    res_cpu = Solver(domain, pde, device="cpu", verbose=False).solve()
    u_exact = u_ex(p[:, 0], p[:, 1])
    assert res_cpu.converged and float(np.sqrt(np.mean((res_cpu.solution - u_exact) ** 2))) < 0.08

    if HAS_CUPY:
        res_gpu = Solver(domain, pde, device="cuda", verbose=False).solve()
        assert res_gpu.converged and np.allclose(res_cpu.solution, res_gpu.solution, atol=1e-4)


def test_pure_neumann_gauge_fixing() -> None:
    """Validates pure Neumann stationary Laplace problem with automatic gauge fixing for u(x, y) = x."""
    p = generate_square_cloud(17)

    def neumann_flux(x: np.ndarray, y: np.ndarray) -> np.ndarray:
        flux = np.zeros_like(x)
        flux[x < 1e-6] = -1.0
        flux[x > 1.0 - 1e-6] = 1.0
        return flux

    domain = Domain(Cloud.from_array(p), Neumann(neumann_flux))
    res = Solver(
        domain, PDE(operator=[0, 0, 2, 0, 2, 0], source=0.0, order=0), device="cpu", verbose=False
    ).solve()
    assert res.converged and float(np.sqrt(np.mean((res.solution - p[:, 0]) ** 2))) < 5e-2


def test_mixed_dirichlet_neumann_heat_cpu_and_cuda() -> None:
    """Validates mixed Dirichlet-Neumann transient Heat accuracy and irregular CPU/CUDA parity."""
    p = generate_square_cloud(17)
    kappa = 0.25
    decay = 1.25 * (np.pi**2) * kappa
    u_ex = (
        lambda x, y, t=0.0, coef=None: np.exp(-decay * t)
        * np.sin(np.pi * x)
        * np.cos(0.5 * np.pi * y)
    )
    ic = lambda x, y: np.sin(np.pi * x) * np.cos(0.5 * np.pi * y)
    g_neu = lambda x, y, t=0.0, coef=None, nx=0.0, ny=0.0: 0.0
    is_bottom = lambda x, y: (y < 1e-6) & (x > 1e-6) & (x < 1.0 - 1e-6)
    domain = Domain(
        Cloud.from_array(p),
        [Neumann(g_neu, where=is_bottom), Dirichlet(u_ex, where=lambda x, y: ~is_bottom(x, y))],
    )
    pde = PDE(operator=[0, 0, 2 * kappa, 0, 2 * kappa, 0], ic=ic, order=1)

    res_cpu = Solver(domain, pde, device="cpu", verbose=False).solve(t_span=(0.0, 0.2), dt=0.005)
    u_end = u_ex(p[:, 0], p[:, 1], 0.2)
    rel_err = float(
        np.sqrt(np.mean((res_cpu.solution[:, -1] - u_end) ** 2)) / np.max(np.abs(u_end))
    )
    assert res_cpu.converged and rel_err < 0.05

    if HAS_CUPY:
        p_irr = generate_square_cloud(n=15, jitter=0.10, seed=41)
        nu = 0.1
        u_ht = lambda x, y, t: np.exp(-2.0 * nu * t) * np.sin(x) * np.cos(y)
        g_ht = lambda x, y, t, nx, ny: np.exp(-2.0 * nu * t) * (
            np.cos(x) * np.cos(y) * nx - np.sin(x) * np.sin(y) * ny
        )
        bcs = [
            Dirichlet(u_ht, where=lambda x, y: (x <= 1e-9) | (y <= 1e-9) | (y >= 1.0 - 1e-9)),
            Neumann(g_ht, where=lambda x, y: x >= 1.0 - 1e-9),
        ]
        pde_i = PDE(
            operator=[0.0, 0.0, 2.0 * nu, 0.0, 2.0 * nu, 0.0],
            ic=lambda x, y: u_ht(x, y, 0.0),
            order=1,
        )
        r_cpu = Solver(Domain(Cloud(p_irr.copy()), bcs), pde_i, device="cpu", verbose=False).solve(
            t_span=(0.0, 0.1), dt=0.01
        )
        r_gpu = Solver(Domain(Cloud(p_irr.copy()), bcs), pde_i, device="cuda", verbose=False).solve(
            t_span=(0.0, 0.1), dt=0.01
        )
        assert r_cpu.converged and r_gpu.converged
        assert float(np.max(np.abs(r_gpu.solution - r_cpu.solution))) < 1e-6


def test_pure_neumann_heat_conservation() -> None:
    """Validates global thermal mean conservation and diffusive relaxation in a pure Neumann domain."""
    p = generate_square_cloud(15)
    kappa = 0.2
    ic = lambda x, y: np.cos(np.pi * x) * np.cos(np.pi * y) + 2.0
    domain = Domain(Cloud.from_array(p), Neumann(0.0))
    res = Solver(
        domain, PDE(operator=[0, 0, 2 * kappa, 0, 2 * kappa, 0], ic=ic, order=1), verbose=False
    ).solve(t_span=(0.0, 0.8), dt=0.01)

    u_ap = res.solution
    means = np.mean(u_ap, axis=0)
    assert np.allclose(means, means[0], atol=5e-3)
    assert float(np.std(u_ap[:, -1])) < 0.1 * float(np.std(u_ap[:, 0]))


def test_mixed_dirichlet_neumann_wave_cpu_and_cuda() -> None:
    """Validates mixed Dirichlet-Neumann Wave accuracy, CUDA parity, and irregular Lake Ness stability."""
    p = generate_square_cloud(17)
    c = 1.0
    omega = c * np.pi * np.sqrt(2.0)
    u_ex = lambda x, y, t=0.0, coef=None: np.cos(omega * t) * np.sin(np.pi * x) * np.cos(np.pi * y)
    ic = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)
    is_h = lambda x, y: ((y < 1e-6) | (y > 1.0 - 1e-6)) & (x > 1e-6) & (x < 1.0 - 1e-6)
    domain = Domain(
        Cloud.from_array(p),
        [Neumann(0.0, where=is_h), Dirichlet(u_ex, where=lambda x, y: ~is_h(x, y))],
    )
    pde = PDE(operator=[0, 0, 2 * c**2, 0, 2 * c**2, 0], ic=ic, g=0.0, order=2)

    res_cpu = Solver(domain, pde, device="cpu", verbose=False).solve(t_span=(0.0, 0.2), dt=0.005)
    u_end = u_ex(p[:, 0], p[:, 1], 0.2)
    rel_err = float(
        np.sqrt(np.mean((res_cpu.solution[:, -1] - u_end) ** 2)) / np.max(np.abs(u_end))
    )
    assert res_cpu.converged and rel_err < 0.06

    if HAS_CUPY:
        p_irr = generate_square_cloud(n=15, jitter=0.10, seed=41)
        c_w = 0.5
        om = np.sqrt(2.0) * c_w
        u_wv = lambda x, y, t: np.cos(om * t) * np.sin(x) * np.cos(y)
        g_wv = lambda x, y, t, nx, ny: np.cos(om * t) * (
            np.cos(x) * np.cos(y) * nx - np.sin(x) * np.sin(y) * ny
        )
        bcs = [
            Dirichlet(u_wv, where=lambda x, y: (x <= 1e-9) | (y <= 1e-9) | (y >= 1.0 - 1e-9)),
            Neumann(g_wv, where=lambda x, y: x >= 1.0 - 1e-9),
        ]
        pde_w = PDE(
            operator=[0.0, 0.0, 2.0 * c_w**2, 0.0, 2.0 * c_w**2, 0.0],
            ic=lambda x, y: u_wv(x, y, 0.0),
            g=0.0,
            order=2,
        )
        rw_c = Solver(Domain(Cloud(p_irr.copy()), bcs), pde_w, device="cpu", verbose=False).solve(
            t_span=(0.0, 0.1), dt=0.01
        )
        rw_g = Solver(Domain(Cloud(p_irr.copy()), bcs), pde_w, device="cuda", verbose=False).solve(
            t_span=(0.0, 0.1), dt=0.01
        )
        assert rw_c.converged and rw_g.converged
        assert float(np.max(np.abs(rw_g.solution - rw_c.solution))) < 1e-6

    # Real-world Lake Ness irregular mixed Dirichlet-Neumann wave stability
    cloud_n = Cloud.from_csv(str(NESS_CLOUD_PATH))
    cloud_n.estimate_normals()
    p_n = cloud_n.p
    y_med = float(np.median(p_n[p_n[:, 2] != 0, 1]))
    phi_n = lambda x, y, t=0.0, coef=None: np.cos(omega * t) * np.sin(np.pi * x) * np.sin(np.pi * y)

    def flux_n(
        x: Any, y: Any, t: float = 0.0, coef: Any = None, nx: Any = None, ny: Any = None
    ) -> Any:
        osc = np.cos(omega * t)
        ux = np.pi * osc * np.cos(np.pi * x) * np.sin(np.pi * y)
        uy = np.pi * osc * np.sin(np.pi * x) * np.cos(np.pi * y)
        return (nx * ux + ny * uy) if (nx is not None and ny is not None) else (ux + uy)

    dom_n = Domain(
        cloud_n,
        [
            Neumann(flux_n, where=lambda x, y: y < y_med),
            Dirichlet(phi_n, where=lambda x, y: y >= y_med),
        ],
    )
    pde_n = PDE(
        operator=[0, 0, 2 * c**2, 0, 2 * c**2, 0],
        ic=lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y),
        g=0.0,
        order=2,
        coef=[c],
        alpha=-0.05,
    )
    res_n = Solver(dom_n, pde_n, device="cpu", cfl=0.5, nvec=16, verbose=False).solve(
        t_span=(0.0, 0.2)
    )
    assert (
        res_n.converged
        and np.all(np.isfinite(res_n.solution))
        and float(np.max(np.abs(res_n.solution))) < 2.0
    )


def test_pure_neumann_wave_reflection() -> None:
    """Validates bounded wave reflection in a closed acoustic cavity with rigid pure Neumann walls."""
    p = generate_square_cloud(19)
    ic = lambda x, y: np.exp(-40.0 * ((x - 0.5) ** 2 + (y - 0.5) ** 2))
    domain = Domain(Cloud.from_array(p), Neumann(0.0))
    res = Solver(
        domain, PDE(operator=[0, 0, 2.0, 0, 2.0, 0], ic=ic, g=0.0, order=2), verbose=False
    ).solve(t_span=(0.0, 0.3), dt=0.005)
    assert (
        res.converged
        and np.all(np.isfinite(res.solution))
        and float(np.max(np.abs(res.solution))) < 2.0
    )


def test_quadratic_normals_and_high_order_neumann_on_disk() -> None:
    """Validates O(h^2) quadratic boundary normals on an irregular ellipse and high-order Neumann accuracy on a disk."""
    # 1. Irregularly spaced ellipse: quadratic curve fit removes O(h) PCA tilt
    rng = np.random.default_rng(42)
    a, b = 2.0, 0.6
    n_b = 120
    th = np.linspace(0.0, 2.0 * np.pi, n_b, endpoint=False)
    th += rng.uniform(-0.35, 0.35, size=n_b) * (2.0 * np.pi / n_b)
    xb, yb = a * np.cos(th), b * np.sin(th)
    nx_ex, ny_ex = np.cos(th) / a, np.sin(th) / b
    nn = np.hypot(nx_ex, ny_ex)
    nx_ex, ny_ex = nx_ex / nn, ny_ex / nn

    r_in = np.sqrt(rng.uniform(0.0, 0.85, size=n_b * 3))
    t_in = rng.uniform(0.0, 2.0 * np.pi, size=n_b * 3)
    p_ell = np.vstack(
        [
            np.column_stack([xb, yb, np.ones(n_b)]),
            np.column_stack(
                [a * r_in * np.cos(t_in), b * r_in * np.sin(t_in), np.zeros(len(r_in))]
            ),
        ]
    )
    est = estimate_cloud_normals(p_ell)[:n_b]
    ang_err_deg = np.degrees(np.arccos(np.clip(est[:, 0] * nx_ex + est[:, 1] * ny_ex, -1.0, 1.0)))
    assert float(np.median(ang_err_deg)) < 0.20

    # 2. Mixed Dirichlet-Neumann Poisson on a curved disk with Taylor SVD Neumann stencils
    cloud = Cloud.disk(n_radial=14, radius=1.0, jitter=0.1, seed=7)
    u_ex = lambda x, y: np.exp(0.5 * x + 0.3 * y)
    src = lambda x, y: (0.25 + 0.09) * np.exp(0.5 * x + 0.3 * y)

    def flux(x: Any, y: Any, nx: Any, ny: Any) -> Any:
        return (0.5 * nx + 0.3 * ny) * np.exp(0.5 * x + 0.3 * y)

    dom = Domain(
        cloud,
        [
            Neumann(flux, where=lambda x, y: y < 0.0),
            Dirichlet(u_ex, where=lambda x, y: y >= 0.0),
        ],
    )
    pde = PDE.poisson(source=src)
    res_o2 = Solver(dom, pde, spatial_order=2, verbose=False).solve()
    res_o4 = Solver(dom, pde, spatial_order=4, verbose=False).solve()
    err_o2 = res_o2.error(u_ex)["rmse"]
    err_o4 = res_o4.error(u_ex)["rmse"]
    assert res_o2.converged and res_o4.converged
    assert err_o2 < 5e-4 and err_o4 < 1e-4


def test_ghost_neumann_corners_bdf4_explicit_and_amg() -> None:
    """Validates corner-bisector normals, ghost nullspace, O4 Heat BDF4, explicit Euler, and NativeAMG."""
    # 1. Exact 45-degree corner bisector normals on a unit square
    sq = Cloud.unit_square(15)
    nm_sq = estimate_cloud_normals(sq.p)
    for cx, cy, ex_nx, ex_ny in (
        (0.0, 0.0, -np.sqrt(0.5), -np.sqrt(0.5)),
        (1.0, 0.0, np.sqrt(0.5), -np.sqrt(0.5)),
        (0.0, 1.0, -np.sqrt(0.5), np.sqrt(0.5)),
        (1.0, 1.0, np.sqrt(0.5), np.sqrt(0.5)),
    ):
        idx_c = int(np.argmin((sq.p[:, 0] - cx) ** 2 + (sq.p[:, 1] - cy) ** 2))
        assert np.allclose(nm_sq[idx_c], [ex_nx, ex_ny], atol=1e-2)

    # 2. Constant nullspace preservation of apply_ghost_neumann
    dk = Cloud.disk(n_radial=10, radius=1.0)
    dk.estimate_normals()
    bc_all_neu = np.where(dk.p[:, 2] != 0, 2, 0).astype(np.int32)
    L_lap = np.array([0.0, 0.0, 2.0, 0.0, 2.0, 0.0])
    K_base, vec = assemble_operator_matrix(dk.p, L_lap, 25, spatial_order=4)
    K_gh, c_neu, is_gp = apply_ghost_neumann(
        K_base, dk.p, vec, L_lap, bc_all_neu, dk.normals, spatial_order=4
    )
    assert np.all(is_gp[bc_all_neu == 2]) and np.all(c_neu[is_gp] > 0.0)
    assert float(np.max(np.abs(K_gh @ np.ones(dk.p.shape[0])))) < 1e-10

    # 3. High-order O4 BDF4 Heat_Neumann and explicit Euler on a curved disk
    nu = 0.2
    u_h = (
        lambda x, y, t=0.0, coef=None: np.exp(-2.0 * np.pi**2 * nu * t)
        * np.sin(np.pi * x)
        * np.sin(np.pi * y)
    )

    def flux_h(
        x: Any, y: Any, t: float = 0.0, coef: Any = None, nx: Any = None, ny: Any = None
    ) -> Any:
        dec = np.exp(-2.0 * np.pi**2 * nu * t)
        ux = np.pi * dec * np.cos(np.pi * x) * np.sin(np.pi * y)
        uy = np.pi * dec * np.sin(np.pi * x) * np.cos(np.pi * y)
        return nx * ux + ny * uy

    dom_h = Domain(
        Cloud.disk(n_radial=14, radius=1.0),
        [Neumann(flux_h, where=lambda x, y: y < 0.0), Dirichlet(u_h, where=lambda x, y: y >= 0.0)],
    )
    pde_h = PDE.heat(nu=nu, ic=lambda x, y: u_h(x, y, 0.0))
    res_cn = Solver(dom_h, pde_h, spatial_order=2, time_scheme="theta", verbose=False).solve(
        t_span=(0.0, 0.2), dt=0.01
    )
    res_bdf4 = Solver(dom_h, pde_h, spatial_order=4, time_scheme="bdf4", verbose=False).solve(
        t_span=(0.0, 0.2), dt=0.01
    )
    err_cn = res_cn.error(u_h)["rmse"]
    err_bdf4 = res_bdf4.error(u_h)["rmse"]
    assert res_cn.converged and res_bdf4.converged
    assert err_bdf4 < 8e-4 and err_bdf4 < 0.25 * err_cn

    res_exp = Solver(dom_h, pde_h, spatial_order=2, implicit=False, verbose=False).solve(
        t_span=(0.0, 0.05), dt=5e-4
    )
    assert res_exp.converged and res_exp.error(u_h)["rmse"] < 5e-3

    # 4. Mixed Poisson_Neumann O4 on UnitSquare with NativeAMG (CPU & CUDA parity)
    sq_fine = Cloud.unit_square(31)
    u_p = lambda x, y: 2.0 * np.exp(2.0 * x + y)
    f_p = lambda x, y: 10.0 * np.exp(2.0 * x + y)
    g_p = lambda x, y, nx, ny: (4.0 * nx + 2.0 * ny) * np.exp(2.0 * x + y)
    dom_p = Domain(
        sq_fine,
        [Neumann(g_p, where=lambda x, y: y < 0.5), Dirichlet(u_p, where=lambda x, y: y >= 0.5)],
    )
    pde_p = PDE.poisson(source=f_p)
    res_dir = Solver(dom_p, pde_p, spatial_order=4, verbose=False).solve()
    res_amg = Solver(
        dom_p, pde_p, spatial_order=4, linear_solver="amg", amg_backend="native", verbose=False
    ).solve()
    assert res_dir.converged and res_amg.converged
    assert res_dir.error(u_p)["rmse"] < 2e-3
    assert float(np.max(np.abs(res_amg.solution - res_dir.solution))) < 1e-6

    if HAS_CUPY:
        res_gpu = Solver(
            dom_p,
            pde_p,
            device="cuda",
            spatial_order=4,
            linear_solver="amg",
            amg_backend="native",
            verbose=False,
        ).solve()
        assert res_gpu.converged
        assert float(np.max(np.abs(res_gpu.solution - res_dir.solution))) < 1e-6


def test_wave_resolvent_filter_o4_and_cuda() -> None:
    """Validates O(h^4) Wave and Wave_Neumann accuracy, stability, and CPU/CUDA parity with F3."""
    c = 1.0
    omega = c * np.pi * np.sqrt(2.0)
    u_w = lambda x, y, t=0.0, coef=None: np.cos(omega * t) * np.sin(np.pi * x) * np.sin(np.pi * y)

    def flux_w(
        x: Any, y: Any, t: float = 0.0, coef: Any = None, nx: Any = None, ny: Any = None
    ) -> Any:
        osc = np.cos(omega * t)
        ux = np.pi * osc * np.cos(np.pi * x) * np.sin(np.pi * y)
        uy = np.pi * osc * np.sin(np.pi * x) * np.cos(np.pi * y)
        return nx * ux + ny * uy

    # 1. Mixed Dirichlet-Neumann Wave on a curved jittered disk: O4 outperforms O2 cleanly
    dk = Cloud.disk(n_radial=14, radius=1.0, jitter=0.1, seed=11)
    dom_w = Domain(
        dk,
        [Neumann(flux_w, where=lambda x, y: y < 0.0), Dirichlet(u_w, where=lambda x, y: y >= 0.0)],
    )
    pde_w = PDE.wave(c=c, ic=lambda x, y: u_w(x, y, 0.0), g=0.0)
    r_o2 = Solver(dom_w, pde_w, spatial_order=2, verbose=False).solve(t_span=(0.0, 0.3))
    r_o4 = Solver(dom_w, pde_w, spatial_order=4, verbose=False).solve(t_span=(0.0, 0.3))
    e_o2 = r_o2.error(u_w)["rmse"]
    e_o4 = r_o4.error(u_w)["rmse"]
    assert r_o2.converged and r_o4.converged
    assert e_o2 < 1.2e-2 and e_o4 < 4e-3 and e_o4 < 0.4 * e_o2

    # 2. Pure Dirichlet O4 Wave on Lake Ness with CPU and CUDA NativeAMG parity
    cloud_n = Cloud.from_csv(str(NESS_CLOUD_PATH))
    dom_n = Domain(cloud_n, Dirichlet(u_w))
    r_lu = Solver(dom_n, pde_w, spatial_order=4, nvec=25, verbose=False).solve(t_span=(0.0, 0.4))
    r_amg = Solver(
        dom_n,
        pde_w,
        spatial_order=4,
        nvec=25,
        linear_solver="amg",
        amg_backend="native",
        tol=1e-9,
        verbose=False,
    ).solve(t_span=(0.0, 0.4))
    assert r_lu.converged and r_amg.converged
    assert r_lu.error(u_w)["rmse"] < 2e-5
    assert float(np.max(np.abs(r_amg.solution - r_lu.solution))) < 1e-6

    if HAS_CUPY:
        r_gpu = Solver(
            dom_n,
            pde_w,
            device="cuda",
            spatial_order=4,
            nvec=25,
            linear_solver="amg",
            amg_backend="native",
            tol=1e-9,
            verbose=False,
        ).solve(t_span=(0.0, 0.4))
        assert r_gpu.converged
        assert float(np.max(np.abs(r_gpu.solution - r_lu.solution))) < 1e-5
