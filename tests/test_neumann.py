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
        SIIIA-MATH: Soluciones de Ingeniería. México.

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
