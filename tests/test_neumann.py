"""
tests.test_neumann - Unit Tests for Normals and Neumann Boundary Conditions

Overview:
    Validates outward unit normal estimation on square, disk, and elliptical clouds, corner
    bisectors, ghost-node Neumann nullspace and accuracy on curved disks, mixed Dirichlet-Neumann
    Poisson, Heat (O2/O4 BDF4, explicit Euler, NativeAMG), and Wave (O2/O4 resolvent filter,
    Lake Ness) solves with CPU/CUDA parity, pure Neumann gauge fixing, thermal conservation,
    and acoustic reflection.

Public API:
    test_boundary_normals_and_curved_neumann            Validate square/disk/ellipse normals, corners, and O4 Neumann.
    test_mixed_dirichlet_neumann_poisson_cpu_and_cuda   Validate mixed O2/O4 Poisson accuracy, NativeAMG, and CUDA parity.
    test_pure_neumann_gauge_fixing                      Validate pure Neumann Laplace with automatic gauge pin.
    test_pure_neumann_helmholtz_no_gauge                Validate uniquely solvable pure Neumann Helmholtz PDE.
    test_mixed_neumann_heat_o2_o4_and_cuda              Validate mixed O2/O4 BDF4, explicit, AMG, and CUDA Heat parity.
    test_pure_neumann_heat_conservation                 Validate ghost nullspace and pure Neumann thermal conservation.
    test_wave_and_neumann_o2_o4_resolvent_and_cuda      Validate O2/O4 Wave/Wave_Neumann accuracy, Lake Ness, and CUDA.
    test_pure_neumann_wave_reflection                   Validate wave reflection in a pure Neumann acoustic cavity.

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


def test_boundary_normals_and_curved_neumann() -> None:
    """
    Validate square and disk outward normals, 45-degree corner bisectors, O(h^2) quadratic ellipse
    normals, and high-order ghost Neumann accuracy on a curved disk.
    """
    # 1. Unit square edge normals and 45-degree corner bisectors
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

    for cx, cy, ex_nx, ex_ny in (
        (0.0, 0.0, -np.sqrt(0.5), -np.sqrt(0.5)),
        (1.0, 0.0, np.sqrt(0.5), -np.sqrt(0.5)),
        (0.0, 1.0, -np.sqrt(0.5), np.sqrt(0.5)),
        (1.0, 1.0, np.sqrt(0.5), np.sqrt(0.5)),
    ):
        idx_c = int(np.argmin((p_sq[:, 0] - cx) ** 2 + (p_sq[:, 1] - cy) ** 2))
        assert np.allclose(norm_sq[idx_c], [ex_nx, ex_ny], atol=1e-2)

    # 2. Circular unit disk outward radial normals
    p_dk = generate_disk_cloud(10, 32)
    norm_dk = estimate_cloud_normals(p_dk, n_boundary_neighbors=4, n_interior_neighbors=6)
    boun = p_dk[:, 2] == 1
    expected = p_dk[boun, :2] / np.linalg.norm(p_dk[boun, :2], axis=1, keepdims=True)
    assert np.all(np.sum(norm_dk[boun] * expected, axis=1) > 0.95)

    # 3. Irregularly spaced ellipse: quadratic curve fit removes O(h) PCA tilt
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

    # 4. Mixed Dirichlet-Neumann Poisson on a curved jittered disk (O2 and O4)
    cloud = Cloud.disk(n_radial=14, radius=1.0, jitter=0.1, seed=7)
    u_ex = lambda x, y: np.exp(0.5 * x + 0.3 * y)
    src = lambda x, y: (0.25 + 0.09) * np.exp(0.5 * x + 0.3 * y)

    def flux(x: Any, y: Any, nx: Any, ny: Any) -> Any:
        """
        Evaluate the outward normal flux of ``exp(0.5 * x + 0.3 * y)`` on the disk.

        Parameters
        ----------
        x : ndarray of float, shape (m,)
            Boundary node x-coordinates.
        y : ndarray of float, shape (m,)
            Boundary node y-coordinates.
        nx : ndarray of float, shape (m,)
            Outward unit normal x-components.
        ny : ndarray of float, shape (m,)
            Outward unit normal y-components.

        Returns
        -------
        g : ndarray of float, shape (m,)
            Outward normal derivative values.
        """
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


def test_mixed_dirichlet_neumann_poisson_cpu_and_cuda() -> None:
    """
    Validate mixed Dirichlet-Neumann stationary Poisson accuracy at O(h^2) and O(h^4) with
    ``NativeAMG`` and CPU/CUDA parity.
    """
    # 1. Mixed O(h^2) Poisson on a unit square (CPU and CUDA parity)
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

    # 2. Mixed O(h^4) Poisson on a finer unit square with NativeAMG (CPU and CUDA parity)
    sq_fine = Cloud.unit_square(31)
    g_p = lambda x, y, nx, ny: (4.0 * nx + 2.0 * ny) * np.exp(2.0 * x + y)
    dom_p = Domain(
        sq_fine,
        [Neumann(g_p, where=lambda x, y: y < 0.5), Dirichlet(u_ex, where=lambda x, y: y >= 0.5)],
    )
    pde_p = PDE.poisson(source=f_src)
    res_dir = Solver(dom_p, pde_p, spatial_order=4, verbose=False).solve()
    res_amg = Solver(
        dom_p, pde_p, spatial_order=4, linear_solver="amg", amg_backend="native", verbose=False
    ).solve()
    assert res_dir.converged and res_amg.converged
    assert res_dir.error(u_ex)["rmse"] < 2e-3
    assert float(np.max(np.abs(res_amg.solution - res_dir.solution))) < 1e-6

    if HAS_CUPY:
        res_gpu_amg = Solver(
            dom_p,
            pde_p,
            device="cuda",
            spatial_order=4,
            linear_solver="amg",
            amg_backend="native",
            verbose=False,
        ).solve()
        assert res_gpu_amg.converged
        assert float(np.max(np.abs(res_gpu_amg.solution - res_dir.solution))) < 1e-6


def test_pure_neumann_gauge_fixing() -> None:
    """
    Validate a pure Neumann stationary Laplace problem with automatic gauge fixing for ``u = x``.
    """
    p = generate_square_cloud(17)

    def neumann_flux(x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """
        Evaluate the analytical outward normal derivative for ``u(x, y) = x``.

        Parameters
        ----------
        x : ndarray of float, shape (m,)
            Boundary node x-coordinates.
        y : ndarray of float, shape (m,)
            Boundary node y-coordinates.

        Returns
        -------
        flux : ndarray of float, shape (m,)
            Prescribed outward normal flux values.
        """
        flux = np.zeros_like(x)
        flux[x < 1e-6] = -1.0
        flux[x > 1.0 - 1e-6] = 1.0
        return flux

    domain = Domain(Cloud.from_array(p), Neumann(neumann_flux))
    res = Solver(
        domain, PDE(operator=[0, 0, 2, 0, 2, 0], source=0.0, order=0), device="cpu", verbose=False
    ).solve()
    assert res.converged and float(np.sqrt(np.mean((res.solution - p[:, 0]) ** 2))) < 5e-2


def test_mixed_neumann_heat_o2_o4_and_cuda() -> None:
    """
    Validate mixed Dirichlet-Neumann Heat accuracy across O(h^2) theta, O(h^4) BDF4, explicit
    Euler, ``NativeAMG``, and CPU/CUDA parity on a curved disk.
    """
    nu = 0.2
    u_h = (
        lambda x, y, t=0.0, coef=None: np.exp(-2.0 * np.pi**2 * nu * t)
        * np.sin(np.pi * x)
        * np.sin(np.pi * y)
    )

    def flux_h(
        x: Any, y: Any, t: float = 0.0, coef: Any = None, nx: Any = None, ny: Any = None
    ) -> Any:
        """
        Evaluate the time-varying outward normal flux for the disk heat benchmark.

        Parameters
        ----------
        x : ndarray of float, shape (m,)
            Boundary node x-coordinates.
        y : ndarray of float, shape (m,)
            Boundary node y-coordinates.
        t : float, optional
            Evaluation time. Default is ``0.0``.
        coef : Any, optional
            Unused PDE coefficient container. Default is ``None``.
        nx : ndarray of float, shape (m,), optional
            Outward unit normal x-components. Default is ``None``.
        ny : ndarray of float, shape (m,), optional
            Outward unit normal y-components. Default is ``None``.

        Returns
        -------
        g : ndarray of float, shape (m,)
            Outward normal derivative values at time ``t``.
        """
        dec = np.exp(-2.0 * np.pi**2 * nu * t)
        ux = np.pi * dec * np.cos(np.pi * x) * np.sin(np.pi * y)
        uy = np.pi * dec * np.sin(np.pi * x) * np.cos(np.pi * y)
        return nx * ux + ny * uy

    dom_h = Domain(
        Cloud.disk(n_radial=14, radius=1.0),
        [Neumann(flux_h, where=lambda x, y: y < 0.0), Dirichlet(u_h, where=lambda x, y: y >= 0.0)],
    )
    pde_h = PDE.heat(nu=nu, ic=lambda x, y: u_h(x, y, 0.0))

    # 1. O(h^2) Crank-Nicolson theta on CPU (with optional CUDA parity)
    res_cn = Solver(dom_h, pde_h, spatial_order=2, time_scheme="theta", verbose=False).solve(
        t_span=(0.0, 0.2), dt=0.01
    )
    assert res_cn.converged
    err_cn = res_cn.error(u_h)["rmse"]
    if HAS_CUPY:
        res_cn_gpu = Solver(
            dom_h, pde_h, device="cuda", spatial_order=2, time_scheme="theta", verbose=False
        ).solve(t_span=(0.0, 0.2), dt=0.01)
        assert res_cn_gpu.converged
        assert float(np.max(np.abs(res_cn_gpu.solution - res_cn.solution))) < 1e-6

    # 2. O(h^4) BDF4 direct vs NativeAMG (CPU and CUDA parity)
    res_bdf4 = Solver(dom_h, pde_h, spatial_order=4, time_scheme="bdf4", verbose=False).solve(
        t_span=(0.0, 0.2), dt=0.01
    )
    res_amg = Solver(
        dom_h,
        pde_h,
        spatial_order=4,
        time_scheme="bdf4",
        linear_solver="amg",
        amg_backend="native",
        tol=1e-9,
        verbose=False,
    ).solve(t_span=(0.0, 0.2), dt=0.01)
    assert res_bdf4.converged and res_amg.converged
    err_bdf4 = res_bdf4.error(u_h)["rmse"]
    assert err_cn < 0.05 and err_bdf4 < 8e-4 and err_bdf4 < 0.25 * err_cn
    assert float(np.max(np.abs(res_amg.solution - res_bdf4.solution))) < 1e-6

    if HAS_CUPY:
        res_gpu = Solver(
            dom_h,
            pde_h,
            device="cuda",
            spatial_order=4,
            time_scheme="bdf4",
            linear_solver="amg",
            amg_backend="native",
            tol=1e-9,
            verbose=False,
        ).solve(t_span=(0.0, 0.2), dt=0.01)
        assert res_gpu.converged
        assert float(np.max(np.abs(res_gpu.solution - res_bdf4.solution))) < 1e-5

    # 3. O(h^2) explicit Euler on the mixed curved disk
    res_exp = Solver(dom_h, pde_h, spatial_order=2, implicit=False, verbose=False).solve(
        t_span=(0.0, 0.05), dt=5e-4
    )
    assert res_exp.converged and res_exp.error(u_h)["rmse"] < 5e-3


def test_pure_neumann_heat_conservation() -> None:
    """
    Validate constant nullspace preservation of ghost Neumann elimination and global thermal mean
    conservation in a pure Neumann domain.
    """
    # 1. Constant nullspace preservation of apply_ghost_neumann on a pure Neumann disk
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

    # 2. Global thermal mean conservation and diffusive relaxation on a pure Neumann square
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


def test_wave_and_neumann_o2_o4_resolvent_and_cuda() -> None:
    """
    Validate O(h^2) and O(h^4) Wave and ``Wave_Neumann`` accuracy, stability on irregular clouds,
    and CPU/CUDA parity.
    """
    c = 1.0
    omega = c * np.pi * np.sqrt(2.0)
    u_w = lambda x, y, t=0.0, coef=None: np.cos(omega * t) * np.sin(np.pi * x) * np.sin(np.pi * y)

    def flux_w(
        x: Any, y: Any, t: float = 0.0, coef: Any = None, nx: Any = None, ny: Any = None
    ) -> Any:
        """
        Evaluate the time-varying outward normal flux for the disk and Lake Ness wave benchmarks.

        Parameters
        ----------
        x : ndarray of float, shape (m,)
            Boundary node x-coordinates.
        y : ndarray of float, shape (m,)
            Boundary node y-coordinates.
        t : float, optional
            Evaluation time. Default is ``0.0``.
        coef : Any, optional
            Unused PDE coefficient container. Default is ``None``.
        nx : ndarray of float, shape (m,), optional
            Outward unit normal x-components. Default is ``None``.
        ny : ndarray of float, shape (m,), optional
            Outward unit normal y-components. Default is ``None``.

        Returns
        -------
        g : ndarray of float, shape (m,)
            Outward normal derivative values at time ``t``.
        """
        osc = np.cos(omega * t)
        ux = np.pi * osc * np.cos(np.pi * x) * np.sin(np.pi * y)
        uy = np.pi * osc * np.sin(np.pi * x) * np.cos(np.pi * y)
        return (nx * ux + ny * uy) if (nx is not None and ny is not None) else (ux + uy)

    # 1. Mixed Dirichlet-Neumann Wave on a curved jittered disk (O2, O4, and CUDA parity)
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

    if HAS_CUPY:
        r_o4_gpu = Solver(dom_w, pde_w, device="cuda", spatial_order=4, verbose=False).solve(
            t_span=(0.0, 0.3)
        )
        assert r_o4_gpu.converged
        assert float(np.max(np.abs(r_o4_gpu.solution - r_o4.solution))) < 1e-5

    # 2. Pure Dirichlet O(h^4) Wave on Lake Ness with CPU and CUDA NativeAMG parity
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

    # 3. Irregular Lake Ness mixed Dirichlet-Neumann Wave stability with HHT-alpha
    cloud_mix = Cloud(cloud_n.p.copy())
    cloud_mix.estimate_normals()
    y_med = float(np.median(cloud_mix.p[cloud_mix.p[:, 2] != 0, 1]))
    dom_mix = Domain(
        cloud_mix,
        [
            Neumann(flux_w, where=lambda x, y: y < y_med),
            Dirichlet(u_w, where=lambda x, y: y >= y_med),
        ],
    )
    pde_mix = PDE(
        operator=[0, 0, 2 * c**2, 0, 2 * c**2, 0],
        ic=lambda x, y: u_w(x, y, 0.0),
        g=0.0,
        order=2,
        coef=[c],
        alpha=-0.05,
    )
    res_mix = Solver(dom_mix, pde_mix, device="cpu", cfl=0.5, nvec=16, verbose=False).solve(
        t_span=(0.0, 0.2)
    )
    assert (
        res_mix.converged
        and np.all(np.isfinite(res_mix.solution))
        and float(np.max(np.abs(res_mix.solution))) < 2.0
    )


def test_pure_neumann_wave_reflection() -> None:
    """
    Validate bounded wave reflection in a closed acoustic cavity with rigid pure Neumann walls.
    """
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


def test_pure_neumann_helmholtz_no_gauge() -> None:
    """
    Validate that pure Neumann Helmholtz (``Delta u - u = -1``, ``du/dn = 0``)
    skips gauge pinning and recovers the unique constant solution ``u = 1``.
    """
    sq = Cloud.unit_square(n=11)
    dom = Domain(sq, Neumann(0.0))
    pde = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, -1.0], source=-1.0, order=0)
    for order in (2, 4):
        res = Solver(dom, pde, spatial_order=order, verbose=False).solve()
        assert res.converged
        assert res.solver_stats is not None
        assert res.solver_stats["gauge_pinned"] is False
        assert float(np.sqrt(np.mean((res.solution - 1.0) ** 2))) < 1e-13
        assert res.residual is not None and res.residual < 1e-12


def test_pure_neumann_compatibility_separation() -> None:
    """
    Validate that incompatible pure-Neumann Poisson (``Delta u = 1``, ``du/dn = 0``)
    keeps the pinned solve status while flagging ``compatible=False`` and warning
    even when ``verbose=False``; compatible zero-source Poisson reports ``True``.
    """
    import warnings

    import pytest

    sq = Cloud.unit_square(n=11)
    dom = Domain(sq, Neumann(0.0))

    # Incompatible forcing (volume integral 1 != boundary flux integral 0)
    pde_bad = PDE.poisson(source=1.0)
    for order in (2, 4):
        with pytest.warns(RuntimeWarning, match="incompatible"):
            res_bad = Solver(dom, pde_bad, spatial_order=order, verbose=False).solve()
        assert res_bad.converged is True
        assert res_bad.compatible is False
        assert res_bad.residual is not None and res_bad.residual > 1.0
        assert res_bad.solver_stats is not None
        assert res_bad.solver_stats["gauge_pinned"] is True
        assert res_bad.solver_stats["gauge_row0_residual"] > 1.0

    # Compatible homogeneous pure-Neumann problem
    pde_ok = PDE.poisson(source=0.0)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", RuntimeWarning)
        res_ok = Solver(dom, pde_ok, spatial_order=4, verbose=False).solve()
    assert res_ok.converged is True
    assert res_ok.compatible is True
    assert not caught
