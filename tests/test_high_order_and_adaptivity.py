"""
tests.test_high_order_and_adaptivity - Unit Tests for High-Order Stencils and Adaptivity

Overview:
    Validates 4th-order (14-term) spatial Taylor reconstruction stencils (row-scaled SVD),
    explicit 4th-order operators (Biharmonic), convergence rates, low-neighbor fallback,
    CPU/CUDA backend parity, meshless gradient and error indicators, interior containment on
    non-convex domains with holes, and end-to-end ``Solver.solve_adaptive()``.

Public API:
    test_spatial_order_validation                   Validate spatial_order bounds, auto-nvec defaults, and fallback.
    test_quartic_polynomial_exactness               Validate quartic exactness across dense, sparse, and matvec.
    test_biharmonic_fourth_order_operator           Validate explicit 14- and 15-term 4th-order PDEs.
    test_biharmonic_rank_deficient_and_expansion    Validate circle failure and 7x7 star expansion.
    test_fourth_order_convergence_rate              Validate O(h^4) empirical convergence rate.
    test_fourth_order_end_to_end_pdes               Validate O(h^4) on mixed Neumann, Heat, AdvDif, and Wave.
    test_fourth_order_cuda_parity                   Validate CPU/CUDA numerical parity at O(h^4).
    test_compute_gradient_accuracy                  Validate GFD gradient recovery on 1D and 2D fields.
    test_compute_error_indicator_all_methods        Validate gradient, curvature, residual, and combined modes.
    test_refine_cloud_nonconvex_and_controls        Validate zero exterior leakage on an annulus with hole.
    test_solve_adaptive_gaussian_peak_and_mixed_bc  Validate end-to-end Solver.solve_adaptive() workflows.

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
from conftest import HAS_CUPY
from conftest import generate_square_cloud as generate_perturbed_square_cloud

from mGFD import PDE, Cloud, Dirichlet, Domain, Neumann, Solver
from mGFD.spatial import (
    SUPPORTED_ERROR_INDICATORS,
    SUPPORTED_SPATIAL_ORDERS,
    compute_error_indicator,
    compute_gradient,
    refine_cloud,
)
from mGFD.spatial.gammas import Cloud as DenseCloud
from mGFD.spatial.gammas import CloudStencil, compute_K_matvec, compute_sparse_matrix
from mGFD.spatial.neighbors import compute_neighbors


def test_spatial_order_validation() -> None:
    """
    Verify supported spatial orders, ``ValueError`` guards on invalid inputs, auto-nvec defaults,
    and graceful 2nd-order fallback when fewer than 15 neighbors are available.
    """
    # 1. Validate supported order tuple and ValueError guards across operator builders
    assert SUPPORTED_SPATIAL_ORDERS == (2, 4)
    p = generate_perturbed_square_cloud(n=9, jitter=0.1, seed=1)
    vec = compute_neighbors(p, 25, min_neighbors=20)
    L = np.array([0.0, 0.0, 2.0, 0.0, 2.0])

    for bad_order in [1, 3, 6, "4", True, False]:
        with pytest.raises(ValueError, match="spatial_order"):
            DenseCloud(p, vec, L, spatial_order=bad_order)  # type: ignore[arg-type]
        with pytest.raises(ValueError, match="spatial_order"):
            CloudStencil(p, vec, L, spatial_order=bad_order)  # type: ignore[arg-type]
        with pytest.raises(ValueError, match="spatial_order"):
            compute_sparse_matrix(p, vec, L, spatial_order=bad_order)  # type: ignore[arg-type]
        with pytest.raises(ValueError, match="spatial_order"):
            compute_K_matvec(p, vec, L, spatial_order=bad_order)  # type: ignore[arg-type]

    # 2. Verify Solver auto-nvec defaults and invalid spatial_order guard
    domain = Cloud(p).set_boundary(Dirichlet(0.0))
    pde = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=0.0, order=0)

    s2 = Solver(domain, pde, spatial_order=2, verbose=False)
    s4 = Solver(domain, pde, spatial_order=4, verbose=False)
    sc = Solver(domain, pde, spatial_order=4, nvec=30, verbose=False)

    assert s2.nvec == 15
    assert s4.nvec == 25
    assert sc.nvec == 30
    assert "spatial_order=4" in repr(s4)

    with pytest.raises(ValueError, match="Unsupported spatial_order"):
        Solver(domain, pde, spatial_order=3, verbose=False)

    # 3. Verify graceful fallback to 2nd-order stencils when nvec < 15
    p_fb = generate_perturbed_square_cloud(n=13, jitter=0.15, seed=19)
    vec_fb = compute_neighbors(p_fb, 10, min_neighbors=9)
    inner_fb = p_fb[:, 2] == 0.0
    K_sp = compute_sparse_matrix(p_fb, vec_fb, L, spatial_order=4)
    K_dn = DenseCloud(p_fb, vec_fb, L, spatial_order=4)
    u_q = p_fb[:, 0] ** 2 + 2.0 * p_fb[:, 1] ** 2 - 0.5 * p_fb[:, 0] * p_fb[:, 1]
    assert np.all(np.isfinite(K_sp.data)) and np.all(np.isfinite(K_dn))
    assert float(np.max(np.abs((K_sp @ u_q)[inner_fb] - 6.0))) < 1e-5
    assert float(np.max(np.abs((K_dn @ u_q)[inner_fb] - 6.0))) < 1e-10


def test_quartic_polynomial_exactness() -> None:
    """
    Verify exact reproduction of a 2D quartic polynomial across dense, sparse, and matvec
    4th-order operators.
    """
    p = generate_perturbed_square_cloud(n=15, jitter=0.18, seed=7)
    vec = compute_neighbors(p, 25, min_neighbors=20)
    inner = p[:, 2] == 0.0
    x, y = p[:, 0], p[:, 1]

    u = x**4 - 2.0 * (x**3) * y + 3.0 * (x**2) * (y**2) - x * (y**3) + 0.5 * (y**4)
    u_x = 4.0 * x**3 - 6.0 * (x**2) * y + 6.0 * x * (y**2) - y**3
    u_y = -2.0 * x**3 + 6.0 * (x**2) * y - 3.0 * x * (y**2) + 2.0 * y**3
    u_xx = 12.0 * x**2 - 12.0 * x * y + 6.0 * y**2
    u_xy = -6.0 * x**2 + 12.0 * x * y - 3.0 * y**2
    u_yy = 6.0 * x**2 - 6.0 * x * y + 6.0 * y**2

    # General 2nd-order operator with advection, anisotropy, cross-derivative, and reaction
    L = np.array([1.5, -0.7, 2.0 * 1.2, 0.4, 2.0 * 0.8, -0.5], dtype=np.float64)
    Lu_true = 1.5 * u_x - 0.7 * u_y + 1.2 * u_xx + 0.4 * u_xy + 0.8 * u_yy - 0.5 * u

    K_sp = compute_sparse_matrix(p, vec, L, spatial_order=4)
    K_dn = DenseCloud(p, vec, L, spatial_order=4)
    matvec = compute_K_matvec(p, vec, L, spatial_order=4)

    err_sp = float(np.max(np.abs((K_sp @ u)[inner] - Lu_true[inner])))
    err_dn = float(np.max(np.abs((K_dn @ u)[inner] - Lu_true[inner])))
    err_mv = float(np.max(np.abs(matvec(u)[inner] - Lu_true[inner])))

    assert err_sp < 1e-10, f"Sparse O(h^4) quartic error too large: {err_sp}"
    assert err_dn < 1e-10, f"Dense O(h^4) quartic error too large: {err_dn}"
    assert err_mv < 1e-10, f"Matvec O(h^4) quartic error too large: {err_mv}"


def test_biharmonic_fourth_order_operator() -> None:
    """
    Validate direct 14-term and 15-term (with reaction) Biharmonic operator assembly.
    """
    p = generate_perturbed_square_cloud(n=15, jitter=0.15, seed=11)
    vec = compute_neighbors(p, 25, min_neighbors=20)
    inner = p[:, 2] == 0.0
    x, y = p[:, 0], p[:, 1]

    u = x**4 + 1.5 * (x**2) * (y**2) + 2.0 * y**4

    # 14-term pure Biharmonic operator: u_xxxx + 2 u_xxyy + u_yyyy
    L14 = np.zeros(14, dtype=np.float64)
    L14[9] = 24.0
    L14[11] = 8.0
    L14[13] = 24.0
    K14 = compute_sparse_matrix(p, vec, L14, spatial_order=4)
    err14 = float(np.max(np.abs((K14 @ u)[inner] - 84.0)))
    assert err14 < 1e-7, f"Biharmonic 14-term error too high: {err14}"

    # 15-term Biharmonic + reaction: nabla^4 u + 3.0 * u
    L15 = np.zeros(15, dtype=np.float64)
    L15[:14] = L14
    L15[14] = 3.0
    K15 = compute_sparse_matrix(p, vec, L15, spatial_order=4)
    err15 = float(np.max(np.abs((K15 @ u)[inner] - (84.0 + 3.0 * u[inner]))))
    assert err15 < 1e-7, f"Biharmonic 15-term reaction error too high: {err15}"


def test_fourth_order_convergence_rate() -> None:
    """
    Verify empirical convergence order above 3.5 on perturbed clouds for Poisson and lower error
    than 2nd-order stencils.
    """
    u_ex = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)
    f_src = lambda x, y: -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.cos(np.pi * y)
    pde = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)

    ns = [11, 17, 25]
    hs, e2s, e4s = [], [], []

    for n in ns:
        p = generate_perturbed_square_cloud(n=n, jitter=0.15, seed=100 + n)
        domain = Cloud(p).set_boundary(Dirichlet(u_ex))
        r2 = Solver(domain, pde, spatial_order=2, verbose=False).solve()
        r4 = Solver(domain, pde, spatial_order=4, verbose=False).solve()
        exact = u_ex(p[:, 0], p[:, 1])
        hs.append(1.0 / (n - 1))
        e2s.append(float(np.sqrt(np.mean((r2.solution - exact) ** 2))))
        e4s.append(float(np.sqrt(np.mean((r4.solution - exact) ** 2))))

    rate_o4 = float(np.polyfit(np.log(hs), np.log(e4s), 1)[0])
    assert rate_o4 > 3.5, f"Expected empirical convergence order > 3.5, got {rate_o4:.2f}"
    assert (
        e4s[-1] < 0.05 * e2s[-1]
    ), f"Expected >20x gain at finest cloud: O2={e2s[-1]:.2e}, O4={e4s[-1]:.2e}"


def test_fourth_order_end_to_end_pdes() -> None:
    """
    Validate ``spatial_order=4`` through ``Solver`` on mixed Dirichlet-Neumann Poisson, Heat,
    Advection-Diffusion, and Wave PDEs.
    """
    p = generate_perturbed_square_cloud(n=15, jitter=0.12, seed=23)

    # 1. Mixed Dirichlet-Neumann Poisson: u = sin(x)*cos(y) -> Lap(u) = -2 u
    u_mn = lambda x, y: np.sin(x) * np.cos(y)
    f_mn = lambda x, y: -2.0 * np.sin(x) * np.cos(y)
    g_neu = lambda x, y, nx, ny: np.cos(x) * np.cos(y) * nx - np.sin(x) * np.sin(y) * ny
    bcs = [
        Dirichlet(u_mn, where=lambda x, y: (x <= 1e-9) | (y <= 1e-9) | (y >= 1.0 - 1e-9)),
        Neumann(g_neu, where=lambda x, y: x >= 1.0 - 1e-9),
    ]
    dom_mn = Domain(Cloud(p.copy()), bcs)
    pde_mn = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_mn, order=0)
    res_mn = Solver(dom_mn, pde_mn, spatial_order=4, verbose=False).solve()
    err_mn = float(np.sqrt(np.mean((res_mn.solution - u_mn(p[:, 0], p[:, 1])) ** 2)))
    assert res_mn.converged and err_mn < 1.5e-2, f"Mixed Neumann O(h^4) RMSE too large: {err_mn}"

    # 2. Parabolic Heat Equation: u = exp(-2 * nu * pi^2 * t) * sin(pi x) * sin(pi y)
    nu = 0.1
    u_ht = (
        lambda x, y, t, c: np.exp(-2.0 * nu * (np.pi**2) * t)
        * np.sin(np.pi * x)
        * np.sin(np.pi * y)
    )
    dom_h = Cloud(p.copy()).set_boundary(Dirichlet(0.0))
    pde_h = PDE(operator=[0.0, 0.0, 2.0 * nu, 0.0, 2.0 * nu, 0.0], ic=u_ht, order=1)
    res_h = Solver(dom_h, pde_h, spatial_order=4, verbose=False).solve(t_span=(0.0, 0.1), dt=0.005)
    ex_h = u_ht(p[:, 0], p[:, 1], 0.1, None)
    err_h = float(np.sqrt(np.mean((res_h.solution[:, -1] - ex_h) ** 2)))
    assert res_h.converged and err_h < 5e-4, f"Heat O(h^4) RMSE too large: {err_h}"

    # Verify strict spectral stability of the 4th-order diffusive operator (all Re(eig) < 0)
    inner_h = p[:, 2] == 0.0
    K_h_in = compute_sparse_matrix(p, res_h.neighbors, pde_h.operator, spatial_order=4).toarray()
    max_re = float(np.max(np.linalg.eigvals(K_h_in[np.ix_(inner_h, inner_h)]).real))
    assert (
        max_re < 0.0
    ), f"Unstable positive real eigenvalue in O(h^4) Heat operator: maxRe={max_re:.3f}"

    # 3. Parabolic Advection-Diffusion (isotropic O(h^4) without upwind clipping)
    vx, vy = 0.2, 0.1
    u_ad = lambda x, y, t, c: np.exp(-2.0 * nu * t) * np.sin(x - vx * t) * np.sin(y - vy * t)
    dom_ad = Cloud(p.copy()).set_boundary(Dirichlet(u_ad))
    pde_ad = PDE(operator=[-vx, -vy, 2.0 * nu, 0.0, 2.0 * nu, 0.0], ic=u_ad, order=1)
    res_ad = Solver(dom_ad, pde_ad, spatial_order=4, upwind=False, verbose=False).solve(
        t_span=(0.0, 0.1), dt=0.005
    )
    err_ad = float(
        np.sqrt(np.mean((res_ad.solution[:, -1] - u_ad(p[:, 0], p[:, 1], 0.1, None)) ** 2))
    )
    assert res_ad.converged and err_ad < 1e-4, f"AdvDif O(h^4) RMSE too large: {err_ad}"

    # 4. Hyperbolic Wave Equation: u = cos(sqrt(2)*pi*c*t) * sin(pi x) * sin(pi y)
    c_w = 0.5
    omega = np.sqrt(2.0) * np.pi * c_w
    u_wv = lambda x, y, t, c: np.cos(omega * t) * np.sin(np.pi * x) * np.sin(np.pi * y)
    pde_w = PDE(
        operator=[0.0, 0.0, 2.0 * (c_w**2), 0.0, 2.0 * (c_w**2), 0.0], ic=u_wv, g=0.0, order=2
    )

    for sym_flag in [True, False]:
        dom_w = Cloud(p.copy()).set_boundary(Dirichlet(0.0))
        res_w = Solver(dom_w, pde_w, spatial_order=4, symmetric=sym_flag, verbose=False).solve(
            t_span=(0.0, 0.2), dt=0.005
        )
        err_w = float(
            np.sqrt(np.mean((res_w.solution[:, -1] - u_wv(p[:, 0], p[:, 1], 0.2, None)) ** 2))
        )
        assert res_w.converged and np.all(np.isfinite(res_w.solution))
        assert err_w < 5e-3, f"Wave O(h^4) (symmetric={sym_flag}) RMSE too large: {err_w}"


@pytest.mark.skipif(not HAS_CUPY, reason="CuPy / CUDA environment not available.")
def test_fourth_order_cuda_parity() -> None:
    """
    Validate numerical parity between CPU and CUDA backends for ``spatial_order=4`` on Poisson,
    Heat, and Wave PDEs.
    """
    p = generate_perturbed_square_cloud(n=13, jitter=0.12, seed=31)
    u_ex = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)
    f_src = lambda x, y: -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.cos(np.pi * y)

    # 1. Stationary Poisson CPU vs CUDA
    pde_s = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)
    r_cpu = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)),
        pde_s,
        device="cpu",
        spatial_order=4,
        verbose=False,
    ).solve()
    r_gpu = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)),
        pde_s,
        device="cuda",
        spatial_order=4,
        verbose=False,
    ).solve()
    assert float(np.max(np.abs(r_cpu.solution - r_gpu.solution))) < 1e-10

    # 2. Parabolic Heat CPU vs CUDA
    pde_h = PDE(
        operator=[0.0, 0.0, 0.2, 0.0, 0.2, 0.0],
        ic=lambda x, y, t, c: np.sin(np.pi * x) * np.sin(np.pi * y),
        order=1,
    )
    rh_cpu = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(0.0)),
        pde_h,
        device="cpu",
        spatial_order=4,
        verbose=False,
    ).solve(t_span=(0.0, 0.05), dt=0.005)
    rh_gpu = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(0.0)),
        pde_h,
        device="cuda",
        spatial_order=4,
        verbose=False,
    ).solve(t_span=(0.0, 0.05), dt=0.005)
    assert float(np.max(np.abs(rh_cpu.solution - rh_gpu.solution))) < 1e-7

    # 3. Hyperbolic Wave CPU vs CUDA
    pde_w = PDE(
        operator=[0.0, 0.0, 0.5, 0.0, 0.5, 0.0],
        ic=lambda x, y, t, c: np.sin(np.pi * x) * np.sin(np.pi * y),
        g=0.0,
        order=2,
    )
    rw_cpu = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(0.0)),
        pde_w,
        device="cpu",
        spatial_order=4,
        verbose=False,
    ).solve(t_span=(0.0, 0.05), dt=0.005)
    rw_gpu = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(0.0)),
        pde_w,
        device="cuda",
        spatial_order=4,
        verbose=False,
    ).solve(t_span=(0.0, 0.05), dt=0.005)
    assert float(np.max(np.abs(rw_cpu.solution - rw_gpu.solution))) < 1e-7


def test_compute_gradient_accuracy() -> None:
    """
    Verify discrete gradient recovery on 1D stationary and 2D transient polynomial fields for
    2nd-order and 4th-order stencils.
    """
    p = generate_perturbed_square_cloud(n=15, jitter=0.15, seed=41)
    inner = p[:, 2] == 0.0
    x, y = p[:, 0], p[:, 1]

    # Quadratic field (exact at spatial_order=2)
    u_q = 2.0 * x**2 - 3.0 * x * y + 1.5 * y**2 + 0.4 * x - 0.8 * y + 1.0
    ux_q_ex = 4.0 * x - 3.0 * y + 0.4
    uy_q_ex = -3.0 * x + 3.0 * y - 0.8
    ux2, uy2 = compute_gradient(p, None, u_q, spatial_order=2)
    assert float(np.max(np.abs(ux2[inner] - ux_q_ex[inner]))) < 1e-6
    assert float(np.max(np.abs(uy2[inner] - uy_q_ex[inner]))) < 1e-6
    assert float(np.max(np.abs(ux2 - ux_q_ex))) < 1e-4

    # Quartic field (exact at spatial_order=4)
    u_4 = x**4 - x**2 * y**2 + 0.5 * y**4
    ux_4_ex = 4.0 * x**3 - 2.0 * x * y**2
    uy_4_ex = -2.0 * x**2 * y + 2.0 * y**3
    ux4, uy4 = compute_gradient(p, None, u_4, spatial_order=4)
    assert float(np.max(np.abs(ux4[inner] - ux_4_ex[inner]))) < 1e-10
    assert float(np.max(np.abs(uy4[inner] - uy_4_ex[inner]))) < 1e-10

    # Transient 2D field (m, t)
    scales = np.array([1.0, 2.0, 0.5], dtype=np.float64)
    u_2d = u_q[:, None] * scales[None, :]
    ux_t, uy_t = compute_gradient(p, None, u_2d, spatial_order=2)
    assert ux_t.shape == u_2d.shape and uy_t.shape == u_2d.shape
    assert float(np.max(np.abs(ux_t[inner] - ux_q_ex[inner, None] * scales[None, :]))) < 1e-6


def test_compute_error_indicator_all_methods() -> None:
    """
    Validate gradient, curvature, residual, and combined error indicators on stationary and
    transient solutions along with invalid input guards.
    """
    assert SUPPORTED_ERROR_INDICATORS == ("gradient", "curvature", "residual", "combined")
    p = generate_perturbed_square_cloud(n=15, jitter=0.10, seed=53)
    boun = p[:, 2] != 0.0
    cx, cy = 0.35, 0.65
    beta = 60.0
    u_ex = lambda x, y: np.exp(-beta * ((x - cx) ** 2 + (y - cy) ** 2))
    f_src = lambda x, y: (4.0 * beta**2 * ((x - cx) ** 2 + (y - cy) ** 2) - 4.0 * beta) * u_ex(x, y)
    pde = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)

    res2 = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde, spatial_order=2, verbose=False
    ).solve()
    res4 = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde, spatial_order=4, verbose=False
    ).solve()

    for method in SUPPORTED_ERROR_INDICATORS:
        eta2 = compute_error_indicator(
            p, res2.neighbors, res2.solution, operator=pde.operator, source=f_src, method=method
        )
        assert eta2.shape == (p.shape[0],)
        assert np.all(np.isfinite(eta2)) and np.all(eta2 >= 0.0)
        assert float(np.max(np.abs(eta2[boun]))) == 0.0
        assert float(np.max(eta2)) > 0.0
        peak_idx = int(np.argmax(eta2))
        dist_pk = float(np.hypot(p[peak_idx, 0] - cx, p[peak_idx, 1] - cy))
        assert (
            dist_pk < 0.18
        ), f"Indicator '{method}' peak too far from ({cx}, {cy}): dist={dist_pk:.3f}"

    # Verify residual indicator on O(h^4) solution falls back cleanly to hierarchical (K_4 - K_2)u
    eta4_res = compute_error_indicator(
        p, res4.neighbors, res4.solution, operator=pde.operator, source=f_src, method="residual"
    )
    assert float(np.max(eta4_res)) > 1e-6

    # Verify transient 2D input works cleanly
    u_trans = np.column_stack([res2.solution, 0.5 * res2.solution, 1.2 * res2.solution])
    eta_trans = compute_error_indicator(
        p, res2.neighbors, u_trans, operator=pde.operator, method="combined"
    )
    assert eta_trans.shape == (p.shape[0],) and float(np.max(eta_trans)) > 0.0

    # Input validation checks
    with pytest.raises(ValueError, match="Unsupported error indicator"):
        compute_error_indicator(p, res2.neighbors, res2.solution, method="bogus")
    with pytest.raises(ValueError, match="requires 'operator'"):
        compute_error_indicator(p, res2.neighbors, res2.solution, operator=None, method="residual")


def test_refine_cloud_nonconvex_and_controls() -> None:
    """
    Verify zero exterior leakage on an annulus with an inner hole, preservation of existing nodes,
    minimum spacing enforcement, Dörfler marking, and node budget caps.
    """
    r_in, r_out = 0.35, 1.0
    ang_out = np.linspace(0.0, 2.0 * np.pi, 60, endpoint=False)
    ang_in = np.linspace(0.0, 2.0 * np.pi, 24, endpoint=False)
    b_out = np.column_stack(
        [r_out * np.cos(ang_out), r_out * np.sin(ang_out), np.ones(len(ang_out))]
    )
    b_in = np.column_stack([r_in * np.cos(ang_in), r_in * np.sin(ang_in), np.ones(len(ang_in))])
    gx, gy = np.meshgrid(np.linspace(-0.92, 0.92, 21), np.linspace(-0.92, 0.92, 21))
    rr = np.hypot(gx.ravel(), gy.ravel())
    keep = (rr > r_in + 0.07) & (rr < r_out - 0.07)
    inner_pts = np.column_stack([gx.ravel()[keep], gy.ravel()[keep], np.zeros(int(np.sum(keep)))])
    p_ann = np.vstack([b_out, b_in, inner_pts])
    m0 = p_ann.shape[0]

    # Concentrate error indicator right along BOTH inner hole and outer boundary!
    r_all = np.hypot(p_ann[:, 0], p_ann[:, 1])
    eta_ann = np.where(
        p_ann[:, 2] == 0.0,
        np.exp(-20.0 * (r_all - 0.45) ** 2) + np.exp(-20.0 * (r_all - 0.88) ** 2),
        0.0,
    )

    p_ref = refine_cloud(p_ann, eta_ann, dorfler_theta=0.7, min_spacing_factor=0.50)
    assert p_ref.shape[0] > m0
    assert np.array_equal(p_ref[:m0], p_ann)

    new_pts = p_ref[m0:]
    assert np.all(new_pts[:, 2] == 0.0)
    r_new = np.hypot(new_pts[:, 0], new_pts[:, 1])
    assert np.all(
        (r_new > r_in) & (r_new < r_out)
    ), f"Exterior leakage detected: min_r={r_new.min():.4f}, max_r={r_new.max():.4f}"

    # Verify max_new_points budget cap
    p_capped = refine_cloud(p_ann, eta_ann, refine_fraction=0.5, max_new_points=12)
    assert p_capped.shape[0] <= m0 + 12 and p_capped.shape[0] > m0

    # Verify validation guards
    with pytest.raises(ValueError, match="dorfler_theta"):
        refine_cloud(p_ann, eta_ann, dorfler_theta=1.5)
    with pytest.raises(ValueError, match="refine_fraction"):
        refine_cloud(p_ann, eta_ann, refine_fraction=0.0)
    with pytest.raises(ValueError, match="min_spacing_factor"):
        refine_cloud(p_ann, eta_ann, min_spacing_factor=1.0)


def test_solve_adaptive_gaussian_peak_and_mixed_bc() -> None:
    """
    Validate ``Solver.solve_adaptive()`` on a localized Gaussian peak Poisson problem, mixed
    Dirichlet-Neumann Poisson, and transient Heat with a node budget cap.
    """
    p0 = generate_perturbed_square_cloud(n=15, jitter=0.15, seed=0)
    cx, cy = 0.35, 0.65
    beta = 60.0
    u_ex = lambda x, y: np.exp(-beta * ((x - cx) ** 2 + (y - cy) ** 2))
    f_src = lambda x, y: (4.0 * beta**2 * ((x - cx) ** 2 + (y - cy) ** 2) - 4.0 * beta) * u_ex(x, y)
    pde = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)

    for order in [2, 4]:
        r_coarse = Solver(
            Cloud(p0.copy()).set_boundary(Dirichlet(u_ex)), pde, spatial_order=order, verbose=False
        ).solve()
        e0_inf = float(np.max(np.abs(r_coarse.solution - u_ex(p0[:, 0], p0[:, 1]))))
        e0_orig = float(np.sqrt(np.mean((r_coarse.solution - u_ex(p0[:, 0], p0[:, 1])) ** 2)))

        s_adapt = Solver(
            Cloud(p0.copy()).set_boundary(Dirichlet(u_ex)), pde, spatial_order=order, verbose=False
        )
        r_adapt = s_adapt.solve_adaptive(
            max_levels=3, tol=1e-5, dorfler_theta=0.6, indicator="combined"
        )

        assert r_adapt.adaptive_history is not None and len(r_adapt.adaptive_history) >= 2
        assert r_adapt.p is not None and r_adapt.p.shape[0] > p0.shape[0]
        pa = r_adapt.p
        ea_inf = float(np.max(np.abs(r_adapt.solution - u_ex(pa[:, 0], pa[:, 1]))))
        ea_orig = float(
            np.sqrt(np.mean((r_adapt.solution[: len(p0)] - u_ex(p0[:, 0], p0[:, 1])) ** 2))
        )
        assert (
            ea_inf < 0.5 * e0_inf
        ), f"Order {order}: L_inf did not drop enough ({e0_inf:.2e} -> {ea_inf:.2e})"
        assert (
            ea_orig < 0.85 * e0_orig
        ), f"Order {order}: L2_orig did not drop enough ({e0_orig:.2e} -> {ea_orig:.2e})"
        assert (
            r_adapt.adaptive_history[-1]["max_indicator"]
            < r_adapt.adaptive_history[0]["max_indicator"]
        )

        new_pts = pa[len(p0) :]
        mean_dist = float(np.mean(np.hypot(new_pts[:, 0] - cx, new_pts[:, 1] - cy)))
        assert (
            mean_dist < 0.30
        ), f"Inserted nodes did not localize around peak: mean_dist={mean_dist:.3f}"

    # 2. Mixed Dirichlet-Neumann adaptive solve
    u_mn = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)
    f_mn = lambda x, y: -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.cos(np.pi * y)
    g_neu = (
        lambda x, y, nx, ny: np.pi * np.cos(np.pi * x) * np.cos(np.pi * y) * nx
        - np.pi * np.sin(np.pi * x) * np.sin(np.pi * y) * ny
    )
    bcs = [
        Dirichlet(u_mn, where=lambda x, y: (x <= 1e-9) | (y <= 1e-9) | (y >= 1.0 - 1e-9)),
        Neumann(g_neu, where=lambda x, y: x >= 1.0 - 1e-9),
    ]
    dom_mn = Domain(Cloud(p0.copy()), bcs)
    pde_mn = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_mn, order=0)
    s_mn = Solver(dom_mn, pde_mn, spatial_order=2, verbose=False)
    r_mn = s_mn.solve_adaptive(max_levels=2, tol=1e-5, refine_fraction=0.15, indicator="combined")
    assert s_mn.domain.has_neumann
    assert r_mn.p is not None and r_mn.p.shape[0] > p0.shape[0]
    assert float(np.sqrt(np.mean((r_mn.solution - u_mn(r_mn.p[:, 0], r_mn.p[:, 1])) ** 2))) < 2e-2

    # 3. Transient Heat adaptive solve with max_nodes budget
    pde_h = PDE(
        operator=[0.0, 0.0, 0.2, 0.0, 0.2, 0.0],
        ic=lambda x, y, t, c: np.exp(-30.0 * ((x - 0.5) ** 2 + (y - 0.5) ** 2)),
        order=1,
    )
    s_h = Solver(Cloud(p0.copy()).set_boundary(Dirichlet(0.0)), pde_h, verbose=False)
    r_h = s_h.solve_adaptive(
        t_span=(0.0, 0.08), dt=0.01, max_levels=2, max_nodes=280, dorfler_theta=0.5
    )
    assert r_h.p is not None and r_h.p.shape[0] <= 280 and r_h.p.shape[0] > p0.shape[0]
    assert r_h.solution.ndim == 2 and r_h.solution.shape[0] == r_h.p.shape[0]
    assert np.all(np.isfinite(r_h.solution))


def test_biharmonic_rank_deficient_and_expansion() -> None:
    """
    Validate that direct 4th-order operators never silently drop to degree 2:
    a rank-deficient circular star raises ``ValueError`` naming node 0, while
    a 7x7 unit square expands deficient interior stars to attain degree 4.
    """
    L14 = np.zeros(14, dtype=np.float64)
    L14[9], L14[11], L14[13] = 24.0, 8.0, 24.0

    # 1. Equally spaced circle around origin has rank 9 < 14 and must raise ValueError
    th = np.linspace(0.0, 2.0 * np.pi, 20, endpoint=False)
    p_circ = np.vstack(
        [[0.0, 0.0, 0.0], np.column_stack([np.cos(th), np.sin(th), np.ones(20)])]
    )
    vec_circ = compute_neighbors(p_circ, 20, min_neighbors=15)
    with pytest.raises(ValueError, match=r"node\(s\) \[0\]"):
        compute_sparse_matrix(p_circ, vec_circ, L14, spatial_order=4)

    # 2. 7x7 square with Listing 3 settings expands deficient stars with zero null rows
    p_sq = Cloud.unit_square(n=7).p
    vec_sq = compute_neighbors(p_sq, 25, min_neighbors=20)
    diag: dict = {}
    K14 = compute_sparse_matrix(p_sq, vec_sq, L14, spatial_order=4, diagnostics=diag)
    inner = p_sq[:, 2] == 0.0
    assert int(np.min(np.diff(K14.indptr)[inner])) > 0
    assert diag["degree_counts"] == {4: int(np.sum(inner))}
    assert diag["expanded_nodes"] >= 1
    u = p_sq[:, 0] ** 4 + 2.0
    assert float(np.max(np.abs((K14 @ u)[inner] - 24.0))) < 1e-6

    # 3. 15-term operator (Delta^2 u + 3u) preserves reaction and 4th derivatives
    L15 = np.zeros(15, dtype=np.float64)
    L15[:14] = L14
    L15[14] = 3.0
    K15 = compute_sparse_matrix(p_sq, vec_sq, L15, spatial_order=4)
    assert float(np.max(np.abs((K15 @ u)[inner] - (24.0 + 3.0 * u[inner])))) < 1e-6


def test_collinear_interior_moment_check_and_weight_diagnostics() -> None:
    """
    Validate scaled moment checks at degree 2 (three-row collinear-interior cloud),
    failure handling on strictly 1D collinear clouds, and Biharmonic scaled
    weight-norm diagnostics with selective enlargement.
    """
    from mGFD.spatial.assembly import CloudStencil, compute_K_matvec

    # 1. Three-row cloud: 33 points at x = j/20, y in {-1, 0, 1}.
    # Nearest 15 neighbors of (0, 0) lie on y = 0, so degree-2 y^2 moment is unattainable.
    xs = np.arange(-16, 17, dtype=np.float64) / 20.0
    pts = []
    for y in (-1.0, 0.0, 1.0):
        for x in xs:
            is_bnd = (abs(y) == 1.0) or (abs(x) >= 16.0 / 20.0 - 1e-12)
            pts.append([x, y, 1.0 if is_bnd else 0.0])
    p_3row = np.asarray(pts, dtype=np.float64)
    L_lap = np.array([0.0, 0.0, 2.0, 0.0, 2.0, 0.0], dtype=np.float64)
    u_y2 = p_3row[:, 1] ** 2

    # Fixed-width CloudStencil must raise ValueError instead of returning wrong projection
    vec15 = compute_neighbors(p_3row, 15, min_neighbors=10)
    with pytest.raises(ValueError, match="Cannot attain required polynomial degree"):
        CloudStencil(p_3row, vec15, L_lap, spatial_order=2)

    # Sparse solver and compact matvec must enlarge stars and recover exact u = y^2
    for order, nvec in ((2, 15), (4, 25)):
        dom = Domain(Cloud.from_array(p_3row.copy()), Dirichlet(lambda x, y: y**2))
        pde = PDE.poisson(source=2.0)
        res = Solver(dom, pde, spatial_order=order, nvec=nvec, verbose=False).solve()
        assert res.converged
        assert float(np.max(np.abs(res.solution - u_y2))) < 1e-10
        assert res.solver_stats is not None
        assert res.solver_stats["stencil_expanded_nodes"] >= 1

        vec_o = compute_neighbors(p_3row, nvec, min_neighbors=min(nvec, 14))
        diag_mv: dict = {}
        mv = compute_K_matvec(p_3row, vec_o, L_lap, spatial_order=order, diagnostics=diag_mv)
        inner = p_3row[:, 2] == 0.0
        assert float(np.max(np.abs(mv(u_y2)[inner] - 2.0))) < 1e-10
        assert diag_mv["expanded_nodes"] >= 1

    # 2. Strictly collinear cloud cannot attain 2D Laplacian at any star width
    p_1d = np.column_stack([xs, np.zeros_like(xs), np.where(np.abs(xs) > 0.79, 1.0, 0.0)])
    vec_1d = compute_neighbors(p_1d, 10, min_neighbors=6)
    with pytest.raises(ValueError, match="Cannot attain required polynomial degree 2"):
        compute_sparse_matrix(p_1d, vec_1d, L_lap, spatial_order=2)

    # 3. Biharmonic weight-growth diagnostics populated on valid 7x7 square
    L14 = np.zeros(14, dtype=np.float64)
    L14[9], L14[11], L14[13] = 24.0, 8.0, 24.0
    p_sq = Cloud.unit_square(n=7).p
    vec_sq = compute_neighbors(p_sq, 25, min_neighbors=20)
    diag_w: dict = {}
    compute_sparse_matrix(p_sq, vec_sq, L14, spatial_order=4, diagnostics=diag_w)
    assert "max_scaled_weight_norm" in diag_w
    assert "max_normalized_weight_norm" in diag_w
    assert "max_scaled_weight_node" in diag_w
    assert "weight_expanded_nodes" in diag_w
    assert diag_w["max_scaled_weight_norm"] > 0.0


def test_matvec_csr_weight_guard_parity() -> None:
    """
    Verify ``compute_K_matvec`` and ``compute_sparse_matrix`` share identical
    weight-growth enlargement rows, diagnostics, and operator action.
    """
    L14 = np.zeros(14, dtype=np.float64)
    L14[9], L14[11], L14[13] = 24.0, 8.0, 24.0
    p = generate_perturbed_square_cloud(n=11, jitter=0.18, seed=17)
    vec = compute_neighbors(p, 25, min_neighbors=20)
    u = np.sin(np.pi * p[:, 0]) * np.sin(np.pi * p[:, 1])
    inner = p[:, 2] == 0.0

    # Low trigger guarantees selective star enlargement runs on both paths.
    trigger = 100.0
    d_csr: dict = {}
    d_mv: dict = {}
    K = compute_sparse_matrix(p, vec, L14, spatial_order=4, diagnostics=d_csr, max_scaled_weight=trigger)
    mv = compute_K_matvec(p, vec, L14, spatial_order=4, diagnostics=d_mv, max_scaled_weight=trigger)

    assert d_csr["weight_expanded_nodes"] > 0
    assert d_csr["max_scaled_weight"] == trigger
    assert d_mv["max_scaled_weight"] == trigger
    assert d_csr["weight_expanded_nodes"] == d_mv["weight_expanded_nodes"]
    assert d_csr["weight_expanded_rows"] == d_mv["weight_expanded_rows"]
    assert d_csr["max_scaled_weight_node"] == d_mv["max_scaled_weight_node"]
    assert np.isclose(d_csr["max_normalized_weight_norm"], d_mv["max_normalized_weight_norm"], rtol=1e-12)

    y_csr = (K @ u)[inner]
    y_mv = mv(u)[inner]
    rel_diff = float(np.linalg.norm(y_csr - y_mv) / max(float(np.linalg.norm(y_csr)), 1e-30))
    assert rel_diff < 1e-12
    assert float(np.max(np.abs(y_csr - y_mv))) < 1e-10


def test_cloud_neighbor_cache_and_explicit_precedence() -> None:
    """
    Verify ``Solver`` invalidates automatically cached neighbor stars when
    ``nvec`` changes on a reused ``Cloud`` while preserving explicit user arrays.
    """
    u_sin = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)
    f_sin = lambda x, y: -2.0 * (np.pi**2) * u_sin(x, y)
    sq = Cloud.unit_square(n=15)
    dom = Domain(sq, Dirichlet(0.0))
    pde = PDE.poisson(source=f_sin)

    widths = []
    for order, nv in ((2, 15), (2, 16), (4, 25), (4, 40)):
        res = Solver(dom, pde, spatial_order=order, nvec=nv, verbose=False).solve()
        assert res.converged
        widths.append(res.neighbors.shape[1])
    assert widths == [15, 16, 25, 40]

    # Explicit user-supplied neighbor array must take precedence over Solver(nvec=...)
    sq_exp = Cloud.unit_square(n=15)
    explicit_vec = compute_neighbors(sq_exp.p, nvec=20, min_neighbors=15)
    sq_exp.neighbors = explicit_vec
    res_exp = Solver(
        Domain(sq_exp, Dirichlet(0.0)), pde, spatial_order=2, nvec=12, verbose=False
    ).solve()
    assert res_exp.converged
    assert res_exp.neighbors.shape[1] == 20
    assert sq_exp.neighbors is explicit_vec


def test_solve_adaptive_preserves_boundary_components_and_converged() -> None:
    """
    Verify ``solve_adaptive`` keeps ``boundary_components`` intact on unchanged
    nodes (padding new interior nodes with ``0``) and records ``converged`` per level.
    """
    p = Cloud.unit_square(n=15).p
    comps = np.where(p[:, 2] == 1.0, 1, 0).astype(np.int64)
    # Mark one side with a distinct component ID to verify preservation verbatim.
    comps[(p[:, 2] == 1.0) & (p[:, 0] > 0.99)] = 2
    cloud = Cloud(p, boundary_components=comps)
    u_ex = lambda x, y: np.exp(-60.0 * ((x - 0.5) ** 2 + (y - 0.5) ** 2))
    f_src = lambda x, y: 240.0 * (60.0 * ((x - 0.5) ** 2 + (y - 0.5) ** 2) - 1.0) * u_ex(x, y)

    solver = Solver(
        Domain(cloud, Dirichlet(u_ex)),
        PDE.poisson(source=f_src),
        spatial_order=4,
        linear_solver="amg",
        amg_backend="native",
        verbose=False,
    )
    res = solver.solve_adaptive(max_levels=2, tol=0.0, indicator="combined", dorfler_theta=0.45)
    assert res.adaptive_history is not None and len(res.adaptive_history) == 3
    assert all("converged" in entry and entry["converged"] is True for entry in res.adaptive_history)

    new_comps = solver.domain.cloud.boundary_components
    assert new_comps is not None
    assert new_comps.shape[0] == solver.domain.points.shape[0]
    assert np.array_equal(new_comps[: p.shape[0]], comps)
    if new_comps.shape[0] > p.shape[0]:
        assert np.all(new_comps[p.shape[0] :] == 0)
