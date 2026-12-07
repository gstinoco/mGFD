"""
Test High Order and Adaptivity - Unit tests for O(h^4) Taylor stencils and meshless h-adaptivity

Overview:
    Validates 4th-order (14-term) spatial Taylor reconstruction stencils across all radial weight
    kernels, explicit 4th-order operators (Biharmonic), convergence rates, graceful low-neighbor
    fallback, CPU/CUDA backend parity, meshless gradient/error indicators, strict interior
    containment on non-convex domains with holes, and end-to-end `Solver.solve_adaptive()`.

Public API:
    generate_perturbed_square_cloud                 Generates a perturbed irregular unit square cloud.
    test_spatial_order_validation                   Validates spatial_order bounds and Solver auto-nvec.
    test_quartic_polynomial_exactness_all_kernels   Validates quartic exactness across all 6 kernels.
    test_biharmonic_fourth_order_operator           Validates explicit 14- and 15-term 4th-order PDEs.
    test_fourth_order_convergence_rate              Validates O(h^4) empirical convergence rate.
    test_fourth_order_graceful_fallback_small_nvec  Validates automatic fallback when nvec < 15.
    test_fourth_order_end_to_end_pdes               Validates O(h^4) on mixed Neumann, Heat, AdvDif, Wave.
    test_fourth_order_cuda_parity                   Validates CPU/CUDA numerical parity at O(h^4).
    test_compute_gradient_accuracy                  Validates GFD gradient recovery (1D and 2D fields).
    test_compute_error_indicator_all_methods        Validates gradient, curvature, residual, combined modes.
    test_refine_cloud_nonconvex_and_controls        Validates zero exterior leakage on an annulus with hole.
    test_solve_adaptive_gaussian_peak_and_mixed_bc  Validates end-to-end Solver.solve_adaptive() workflows.

Credits:
    All the codes presented below were developed by:
        Dr. Gerardo Tinoco-Guerrero
        Dr. Francisco Javier Domínguez-Mota
        Dr. José Alberto Guzmán-Torres
        Universidad Michoacana de San Nicolás de Hidalgo
        gerardo.tinoco@umich.mx
    With the funding of:
        Secretary of Science, Humanities, Technology and Innovation, SECIHTI (Secretaria de Ciencia, Humanidades, Tecnología e Innovación). México.
        Coordination of Scientific Research, CIC-UMSNH (Coordinación de la Investigación Científica de la Universidad Michoacana de San Nicolás de Hidalgo, CIC-UMSNH). México.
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

## Library importation.
import pytest                                                                                                                           # Unit testing framework.
import numpy as np                                                                                                                      # Core numerical operations.

from mGFD import Cloud, Dirichlet, Domain, Neumann, PDE, Solver                                                                         # OOP Architecture classes.
from mGFD.spatial import (                                                                                                              # Spatial discretization and adaptivity API.
    SUPPORTED_ERROR_INDICATORS,                                                                                                         # Valid error indicator names.
    SUPPORTED_SPATIAL_ORDERS,                                                                                                           # Valid Taylor reconstruction orders.
    SUPPORTED_WEIGHT_KERNELS,                                                                                                           # Valid radial weight kernel names.
    compute_error_indicator,                                                                                                            # Local a posteriori error indicator.
    compute_gradient,                                                                                                                   # Discrete spatial gradient recovery.
    refine_cloud,                                                                                                                       # Dynamic interior node insertion.
)                                                                                                                                       # End spatial imports.
from mGFD.spatial.gammas import Cloud as DenseCloud, CloudStencil, compute_K_matvec, compute_sparse_matrix                              # Stencil assembly routines.
from mGFD.spatial.neighbors import compute_neighbors                                                                                    # Neighbor search helper.

try:                                                                                                                                    # Detect optional CuPy installation.
    import cupy as cp                                                                                                                   # CuPy library for GPU.
    HAS_CUPY = True                                                                                                                     # CuPy availability flag.
except ImportError:                                                                                                                     # Fallback when CuPy is absent.
    HAS_CUPY = False                                                                                                                    # CuPy unavailable flag.

def generate_perturbed_square_cloud(n: int = 15, jitter: float = 0.20, seed: int = 42) -> np.ndarray:                                   # Irregular test cloud generator.
    """
    generate_perturbed_square_cloud
    Generate a unit square point cloud with controlled random perturbation of interior nodes.

    Input:
        n               int             Number of nodes per side of the square.
        jitter          float           Maximum relative perturbation amplitude in units of spacing h.
        seed            int             Deterministic random seed.

    Output:
        p       m x 3   ndarray         Point cloud array [x, y, flag].
    """
    x    = np.linspace(0.0, 1.0, n)                                                                                                     # X-axis coordinates.
    y    = np.linspace(0.0, 1.0, n)                                                                                                     # Y-axis coordinates.
    h    = 1.0 / (n - 1)                                                                                                                # Nominal grid spacing.
    X, Y = np.meshgrid(x, y)                                                                                                            # 2D coordinate grid.
    X    = X.flatten()                                                                                                                  # Flatten X coordinates.
    Y    = Y.flatten()                                                                                                                  # Flatten Y coordinates.
    boun = (X == 0.0) | (X == 1.0) | (Y == 0.0) | (Y == 1.0)                                                                            # Boundary node mask.
    flag = boun.astype(np.float64)                                                                                                      # Boundary flags (0=inner, 1=boundary).

    if jitter > 0.0:                                                                                                                    # Perturb interior nodes only.
        rng       = np.random.default_rng(seed)                                                                                         # Deterministic RNG instance.
        inner     = ~boun                                                                                                               # Interior node mask.
        X[inner] += rng.uniform(-jitter * h, jitter * h, size=int(np.sum(inner)))                                                       # Perturb interior X.
        Y[inner] += rng.uniform(-jitter * h, jitter * h, size=int(np.sum(inner)))                                                       # Perturb interior Y.

    return np.column_stack([X, Y, flag])                                                                                                # Assemble point cloud.

def test_spatial_order_validation() -> None:                                                                                            # Validate spatial_order API checks.
    """
    test_spatial_order_validation
    Verify supported spatial orders, fail-fast ValueError on invalid inputs, and auto-nvec defaults.
    """
    assert SUPPORTED_SPATIAL_ORDERS == (2, 4)                                                                                           # Supported spatial orders tuple.
    p   = generate_perturbed_square_cloud(n=9, jitter=0.1, seed=1)                                                                      # Small test cloud.
    vec = compute_neighbors(p, 25, min_neighbors=20)                                                                                    # 4th-order neighbor matrix.
    L   = np.array([0.0, 0.0, 2.0, 0.0, 2.0])                                                                                           # Laplacian operator.

    for bad_order in [1, 3, 6, "4", True, False]:                                                                                       # Invalid order inputs.
        with pytest.raises(ValueError, match="spatial_order"):                                                                          # Check DenseCloud validation.
            DenseCloud(p, vec, L, spatial_order=bad_order)                                                                              # type: ignore[arg-type]
        with pytest.raises(ValueError, match="spatial_order"):                                                                          # Check CloudStencil validation.
            CloudStencil(p, vec, L, spatial_order=bad_order)                                                                            # type: ignore[arg-type]
        with pytest.raises(ValueError, match="spatial_order"):                                                                          # Check compute_sparse_matrix validation.
            compute_sparse_matrix(p, vec, L, spatial_order=bad_order)                                                                   # type: ignore[arg-type]
        with pytest.raises(ValueError, match="spatial_order"):                                                                          # Check compute_K_matvec validation.
            compute_K_matvec(p, vec, L, spatial_order=bad_order)                                                                        # type: ignore[arg-type]

    domain = Cloud(p).set_boundary(Dirichlet(0.0))                                                                                      # Build Domain.
    pde    = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=0.0, order=0)                                                          # Build Poisson PDE.

    s2 = Solver(domain, pde, spatial_order=2, verbose=False)                                                                            # Default order-2 Solver.
    s4 = Solver(domain, pde, spatial_order=4, verbose=False)                                                                            # Default order-4 Solver.
    sc = Solver(domain, pde, spatial_order=4, nvec=30, verbose=False)                                                                   # Custom nvec override.

    assert s2.nvec == 15                                                                                                                # Default nvec for order 2.
    assert s4.nvec == 25                                                                                                                # Auto-expanded nvec for order 4.
    assert sc.nvec == 30                                                                                                                # Explicit nvec override respected.
    assert "spatial_order=4" in repr(s4)                                                                                                # Representation includes spatial_order.

    with pytest.raises(ValueError, match="Unsupported spatial_order"):                                                                  # Solver eager validation.
        Solver(domain, pde, spatial_order=3, verbose=False)                                                                             # Invalid order raises immediately.

@pytest.mark.parametrize("kernel", list(SUPPORTED_WEIGHT_KERNELS))                                                                      # Test every radial weight kernel.
def test_quartic_polynomial_exactness_all_kernels(kernel: str) -> None:                                                                 # Quartic exactness check.
    """
    test_quartic_polynomial_exactness_all_kernels
    Verify exact reproduction of an arbitrary 2D quartic polynomial across dense, sparse, and matvec
    4th-order operators for all supported radial weight kernels.
    """
    p     = generate_perturbed_square_cloud(n=15, jitter=0.18, seed=7)                                                                  # Irregular 225-node square cloud.
    vec   = compute_neighbors(p, 25, min_neighbors=20)                                                                                  # Quadrant-balanced 4th-order stars.
    inner = (p[:, 2] == 0.0)                                                                                                            # Interior node mask.
    x, y  = p[:, 0], p[:, 1]                                                                                                            # Coordinates.

    u = x**4 - 2.0 * (x**3) * y + 3.0 * (x**2) * (y**2) - x * (y**3) + 0.5 * (y**4)                                                     # Arbitrary degree-4 polynomial.
    u_x  = 4.0 * x**3 - 6.0 * (x**2) * y + 6.0 * x * (y**2) - y**3                                                                      # Analytical du/dx.
    u_y  = -2.0 * x**3 + 6.0 * (x**2) * y - 3.0 * x * (y**2) + 2.0 * y**3                                                               # Analytical du/dy.
    u_xx = 12.0 * x**2 - 12.0 * x * y + 6.0 * y**2                                                                                      # Analytical d^2u/dx^2.
    u_xy = -6.0 * x**2 + 12.0 * x * y - 3.0 * y**2                                                                                      # Analytical d^2u/dxdy.
    u_yy = 6.0 * x**2 - 6.0 * x * y + 6.0 * y**2                                                                                        # Analytical d^2u/dy^2.

    # General 2nd-order operator with advection, anisotropy, cross-derivative, and reaction
    L       = np.array([1.5, -0.7, 2.0 * 1.2, 0.4, 2.0 * 0.8, -0.5], dtype=np.float64)                                                  # Full 6-term differential operator.
    Lu_true = 1.5 * u_x - 0.7 * u_y + 1.2 * u_xx + 0.4 * u_xy + 0.8 * u_yy - 0.5 * u                                                    # Exact operator evaluation.

    K_sp   = compute_sparse_matrix(p, vec, L, weight_kernel=kernel, spatial_order=4)                                                    # Sparse 4th-order CSR matrix.
    K_dn   = DenseCloud(p, vec, L, weight_kernel=kernel, spatial_order=4)                                                               # Dense 4th-order matrix.
    matvec = compute_K_matvec(p, vec, L, weight_kernel=kernel, spatial_order=4)                                                         # Matrix-free 4th-order closure.

    err_sp = float(np.max(np.abs((K_sp @ u)[inner] - Lu_true[inner])))                                                                  # Sparse max error.
    err_dn = float(np.max(np.abs((K_dn @ u)[inner] - Lu_true[inner])))                                                                  # Dense max error.
    err_mv = float(np.max(np.abs(matvec(u)[inner] - Lu_true[inner])))                                                                   # Matvec max error.

    assert err_sp < 1e-10, f"Sparse O(h^4) quartic error too large for {kernel}: {err_sp}"                                              # Verify sparse machine precision.
    assert err_dn < 1e-10, f"Dense O(h^4) quartic error too large for {kernel}: {err_dn}"                                               # Verify dense machine precision.
    assert err_mv < 1e-10, f"Matvec O(h^4) quartic error too large for {kernel}: {err_mv}"                                              # Verify matvec machine precision.

def test_biharmonic_fourth_order_operator() -> None:                                                                                    # Explicit 14/15-term Biharmonic test.
    """
    test_biharmonic_fourth_order_operator
    Validate direct 14-term and 15-term (with reaction) Biharmonic operator assembly (nabla^4 u + c u).
    """
    p     = generate_perturbed_square_cloud(n=15, jitter=0.15, seed=11)                                                                 # Irregular test cloud.
    vec   = compute_neighbors(p, 25, min_neighbors=20)                                                                                  # 4th-order neighbor matrix.
    inner = (p[:, 2] == 0.0)                                                                                                            # Interior mask.
    x, y  = p[:, 0], p[:, 1]                                                                                                            # Coordinates.

    u = x**4 + 1.5 * (x**2) * (y**2) + 2.0 * y**4                                                                                       # Quartic field (nabla^4 u = 24 + 12 + 48 = 84).

    # 14-term pure Biharmonic operator: u_xxxx + 2 u_xxyy + u_yyyy
    L14     = np.zeros(14, dtype=np.float64)                                                                                            # 14-term operator buffer.
    L14[9]  = 24.0                                                                                                                      # 4! for x^4 -> u_xxxx.
    L14[11] = 8.0                                                                                                                       # 2 * (2! 2!) for x^2 y^2 -> 2 u_xxyy.
    L14[13] = 24.0                                                                                                                      # 4! for y^4 -> u_yyyy.
    K14     = compute_sparse_matrix(p, vec, L14, weight_kernel="wendland_c4", spatial_order=4)                                          # Sparse Biharmonic matrix.
    err14   = float(np.max(np.abs((K14 @ u)[inner] - 84.0)))                                                                            # Max interior error.
    assert err14 < 1e-7, f"Biharmonic 14-term error too high: {err14}"                                                                  # Confirm high-order accuracy.

    # 15-term Biharmonic + reaction: nabla^4 u + 3.0 * u
    L15      = np.zeros(15, dtype=np.float64)                                                                                           # 15-term operator buffer.
    L15[:14] = L14                                                                                                                      # Copy 4th-order terms.
    L15[14]  = 3.0                                                                                                                      # Reaction coefficient F = 3.0.
    K15      = compute_sparse_matrix(p, vec, L15, weight_kernel="wendland_c4", spatial_order=4)                                         # Sparse Biharmonic+reaction matrix.
    err15    = float(np.max(np.abs((K15 @ u)[inner] - (84.0 + 3.0 * u[inner]))))                                                        # Max interior error.
    assert err15 < 1e-7, f"Biharmonic 15-term reaction error too high: {err15}"                                                         # Confirm reaction slot 14 accuracy.

def test_fourth_order_convergence_rate() -> None:                                                                                       # Empirical O(h^4) convergence test.
    """
    test_fourth_order_convergence_rate
    Verify empirical convergence order exceeds 3.5 on perturbed irregular clouds for Poisson equation
    and achieves dramatic accuracy improvements over 2nd-order stencils.
    """
    u_ex  = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)                                                                          # Smooth trigonometric exact solution.
    f_src = lambda x, y: -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.cos(np.pi * y)                                                      # Analytical Laplacian forcing.
    pde   = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)                                                         # Poisson PDE definition.

    ns = [11, 17, 25]                                                                                                                   # Refinement sequence.
    hs, e2s, e4s = [], [], []                                                                                                           # Spacing and RMSE logs.

    for n in ns:                                                                                                                        # Loop over grid resolutions.
        p      = generate_perturbed_square_cloud(n=n, jitter=0.15, seed=100 + n)                                                        # Perturbed irregular square cloud.
        domain = Cloud(p).set_boundary(Dirichlet(u_ex))                                                                                 # Attach Dirichlet boundary.
        r2     = Solver(domain, pde, weight_kernel="wendland_c4", spatial_order=2, verbose=False).solve()                               # Solve at O(h^2).
        r4     = Solver(domain, pde, weight_kernel="wendland_c4", spatial_order=4, verbose=False).solve()                               # Solve at O(h^4) (auto-rebuilds vec!).
        exact  = u_ex(p[:, 0], p[:, 1])                                                                                                 # Exact field values.
        hs.append(1.0 / (n - 1))                                                                                                        # Nominal grid spacing h.
        e2s.append(float(np.sqrt(np.mean((r2.solution - exact) ** 2))))                                                                 # O(h^2) RMSE.
        e4s.append(float(np.sqrt(np.mean((r4.solution - exact) ** 2))))                                                                 # O(h^4) RMSE.

    rate_o4 = float(np.polyfit(np.log(hs), np.log(e4s), 1)[0])                                                                          # Log-log convergence slope.
    assert rate_o4 > 3.5, f"Expected empirical convergence order > 3.5, got {rate_o4:.2f}"                                              # Confirm high-order convergence.
    assert e4s[-1] < 0.05 * e2s[-1], f"Expected >20x gain at finest cloud: O2={e2s[-1]:.2e}, O4={e4s[-1]:.2e}"                          # Confirm >20x accuracy gain.

def test_fourth_order_graceful_fallback_small_nvec() -> None:                                                                           # Graceful fallback when nvec < 15.
    """
    test_fourth_order_graceful_fallback_small_nvec
    Verify that requesting spatial_order=4 with insufficient neighbors (nvec < 15) gracefully falls
    back to 2nd-order stencils without numerical instability and still reproduces quadratic fields.
    """
    p     = generate_perturbed_square_cloud(n=13, jitter=0.15, seed=19)                                                                 # Test cloud.
    vec   = compute_neighbors(p, 10, min_neighbors=9)                                                                                   # Star size 10 (< 15 required for O(h^4)).
    inner = (p[:, 2] == 0.0)                                                                                                            # Interior mask.
    L     = np.array([0.0, 0.0, 2.0, 0.0, 2.0], dtype=np.float64)                                                                       # Laplacian operator.

    K_sp  = compute_sparse_matrix(p, vec, L, weight_kernel="wendland_c2", spatial_order=4)                                              # Triggers graceful O(h^2) fallback.
    K_dn  = DenseCloud(p, vec, L, weight_kernel="wendland_c2", spatial_order=4)                                                         # Dense graceful O(h^2) fallback.

    u_q   = p[:, 0]**2 + 2.0 * p[:, 1]**2 - 0.5 * p[:, 0] * p[:, 1]                                                                     # Quadratic field (Laplacian = 6.0).
    assert np.all(np.isfinite(K_sp.data))                                                                                               # No NaN/Inf in sparse weights.
    assert np.all(np.isfinite(K_dn))                                                                                                    # No NaN/Inf in dense weights.
    assert float(np.max(np.abs((K_sp @ u_q)[inner] - 6.0))) < 1e-5                                                                      # Accurate quadratic reproduction (sparse).
    assert float(np.max(np.abs((K_dn @ u_q)[inner] - 6.0))) < 1e-10                                                                     # Exact quadratic reproduction (dense).

def test_fourth_order_end_to_end_pdes() -> None:                                                                                        # End-to-end O(h^4) PDE verification.
    """
    test_fourth_order_end_to_end_pdes
    Validate spatial_order=4 end-to-end through Solver across Mixed Dirichlet-Neumann Poisson,
    parabolic Heat, Advection-Diffusion, and hyperbolic Wave (symmetric and asymmetric).
    """
    p = generate_perturbed_square_cloud(n=15, jitter=0.12, seed=23)                                                                     # Irregular square cloud.

    # 1. Mixed Dirichlet-Neumann Poisson: u = sin(x)*cos(y) -> Lap(u) = -2 u
    u_mn  = lambda x, y: np.sin(x) * np.cos(y)                                                                                          # Exact solution.
    f_mn  = lambda x, y: -2.0 * np.sin(x) * np.cos(y)                                                                                   # Exact Laplacian.
    g_neu = lambda x, y, nx, ny: np.cos(x) * np.cos(y) * nx - np.sin(x) * np.sin(y) * ny                                                # Exact outward normal flux.
    bcs   = [                                                                                                                           # Mixed boundary conditions.
        Dirichlet(u_mn, where=lambda x, y: (x <= 1e-9) | (y <= 1e-9) | (y >= 1.0 - 1e-9)),                                              # Dirichlet on 3 sides.
        Neumann(g_neu, where=lambda x, y: x >= 1.0 - 1e-9),                                                                             # Neumann on right boundary x = 1.
    ]                                                                                                                                   # End boundary list.
    dom_mn = Domain(Cloud(p.copy()), bcs)                                                                                               # Mixed BC domain.
    pde_mn = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_mn, order=0)                                                         # Poisson PDE.
    res_mn = Solver(dom_mn, pde_mn, weight_kernel="wendland_c4", spatial_order=4, verbose=False).solve()                                # Solve O(h^4) mixed Poisson.
    err_mn = float(np.sqrt(np.mean((res_mn.solution - u_mn(p[:, 0], p[:, 1])) ** 2)))                                                   # Global RMSE.
    assert res_mn.converged and err_mn < 1.5e-2, f"Mixed Neumann O(h^4) RMSE too large: {err_mn}"                                       # Verify convergence and accuracy.

    # 2. Parabolic Heat Equation: u = exp(-2 * nu * pi^2 * t) * sin(pi x) * sin(pi y)
    nu    = 0.1                                                                                                                         # Thermal diffusivity.
    u_ht  = lambda x, y, t, c: np.exp(-2.0 * nu * (np.pi**2) * t) * np.sin(np.pi * x) * np.sin(np.pi * y)                               # Exact Heat solution.
    dom_h = Cloud(p.copy()).set_boundary(Dirichlet(0.0))                                                                                # Homogeneous Dirichlet domain.
    pde_h = PDE(operator=[0.0, 0.0, 2.0 * nu, 0.0, 2.0 * nu, 0.0], ic=u_ht, order=1)                                                    # Parabolic Heat PDE.
    res_h = Solver(dom_h, pde_h, weight_kernel="wendland_c4", spatial_order=4, verbose=False).solve(t_span=(0.0, 0.1), dt=0.005)        # Solve Heat at O(h^4).
    ex_h  = u_ht(p[:, 0], p[:, 1], 0.1, None)                                                                                           # Exact final state.
    err_h = float(np.sqrt(np.mean((res_h.solution[:, -1] - ex_h) ** 2)))                                                                # Final snapshot RMSE.
    assert res_h.converged and err_h < 5e-4, f"Heat O(h^4) RMSE too large: {err_h}"                                                     # Verify Heat accuracy.

    # Verify strict spectral stability of the 4th-order diffusive operator (all Re(eig) < 0)
    inner_h = (p[:, 2] == 0.0)                                                                                                          # Interior node mask.
    K_h_in  = compute_sparse_matrix(p, res_h.neighbors, pde_h.operator, weight_kernel="wendland_c4", spatial_order=4).toarray()         # Assemble dense interior block.
    max_re  = float(np.max(np.linalg.eigvals(K_h_in[np.ix_(inner_h, inner_h)]).real))                                                   # Rightmost real eigenvalue part.
    assert max_re < 0.0, f"Unstable positive real eigenvalue in O(h^4) Heat operator: maxRe={max_re:.3f}"                               # Confirm strict spectral stability.

    # 3. Parabolic Advection-Diffusion (isotropic O(h^4) without upwind clipping)
    vx, vy = 0.2, 0.1                                                                                                                   # Advection velocity.
    u_ad   = lambda x, y, t, c: np.exp(-2.0 * nu * t) * np.sin(x - vx * t) * np.sin(y - vy * t)                                         # Exact traveling-decaying wave.
    dom_ad = Cloud(p.copy()).set_boundary(Dirichlet(u_ad))                                                                              # Time-dependent Dirichlet boundary.
    pde_ad = PDE(operator=[-vx, -vy, 2.0 * nu, 0.0, 2.0 * nu, 0.0], ic=u_ad, order=1)                                                   # Advection-Diffusion PDE.
    res_ad = Solver(dom_ad, pde_ad, weight_kernel="wendland_c4", spatial_order=4, upwind=False, verbose=False).solve(                   # Solve AdvDif at O(h^4).
        t_span=(0.0, 0.1), dt=0.005                                                                                                     # Time interval and step.
    )                                                                                                                                   # Retrieve result.
    err_ad = float(np.sqrt(np.mean((res_ad.solution[:, -1] - u_ad(p[:, 0], p[:, 1], 0.1, None)) ** 2)))                                 # Final snapshot RMSE.
    assert res_ad.converged and err_ad < 1e-4, f"AdvDif O(h^4) RMSE too large: {err_ad}"                                                # Verify AdvDif accuracy.

    # 4. Hyperbolic Wave Equation: u = cos(sqrt(2)*pi*c*t) * sin(pi x) * sin(pi y)
    c_w   = 0.5                                                                                                                         # Wave speed.
    omega = np.sqrt(2.0) * np.pi * c_w                                                                                                  # Natural angular frequency.
    u_wv  = lambda x, y, t, c: np.cos(omega * t) * np.sin(np.pi * x) * np.sin(np.pi * y)                                                # Exact standing wave.
    pde_w = PDE(operator=[0.0, 0.0, 2.0 * (c_w**2), 0.0, 2.0 * (c_w**2), 0.0], ic=u_wv, g=0.0, order=2)                                 # Hyperbolic Wave PDE.

    for sym_flag in [True, False]:                                                                                                      # Test both symmetric and asymmetric modes.
        dom_w = Cloud(p.copy()).set_boundary(Dirichlet(0.0))                                                                            # Homogeneous Dirichlet domain.
        res_w = Solver(                                                                                                                 # Instantiate O(h^4) Wave solver.
            dom_w, pde_w, weight_kernel="wendland_c4", spatial_order=4, symmetric=sym_flag, verbose=False                               # Pass symmetry flag.
        ).solve(t_span=(0.0, 0.2), dt=0.005)                                                                                            # Integrate wave over t in [0, 0.2].
        err_w = float(np.sqrt(np.mean((res_w.solution[:, -1] - u_wv(p[:, 0], p[:, 1], 0.2, None)) ** 2)))                               # Final snapshot RMSE.
        assert res_w.converged and np.all(np.isfinite(res_w.solution))                                                                  # Verify stability.
        assert err_w < 5e-3, f"Wave O(h^4) (symmetric={sym_flag}) RMSE too large: {err_w}"                                              # Verify Wave accuracy.

@pytest.mark.skipif(not HAS_CUPY, reason="CuPy / CUDA environment not available.")                                                      # Optional GPU parity test.
def test_fourth_order_cuda_parity() -> None:                                                                                            # CPU vs CUDA parity at O(h^4).
    """
    test_fourth_order_cuda_parity
    Validate exact numerical parity between CPU and CUDA backends for spatial_order=4 on Poisson,
    Heat, and Wave PDEs.
    """
    p     = generate_perturbed_square_cloud(n=13, jitter=0.12, seed=31)                                                                 # Irregular square cloud.
    u_ex  = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)                                                                          # Analytical Poisson solution.
    f_src = lambda x, y: -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.cos(np.pi * y)                                                      # Poisson source term.

    # 1. Stationary Poisson CPU vs CUDA
    pde_s = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)                                                         # Poisson PDE.
    r_cpu = Solver(                                                                                                                     # CPU stationary solve.
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde_s, device="cpu",                                                             # CPU domain and PDE.
        weight_kernel="wendland_c4", spatial_order=4, verbose=False,                                                                    # Wendland C4 O(h^4) config.
    ).solve()                                                                                                                           # Execute CPU solve.
    r_gpu = Solver(                                                                                                                     # CUDA stationary solve.
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde_s, device="cuda",                                                            # CUDA domain and PDE.
        weight_kernel="wendland_c4", spatial_order=4, verbose=False,                                                                    # Wendland C4 O(h^4) config.
    ).solve()                                                                                                                           # Execute CUDA solve.
    assert float(np.max(np.abs(r_cpu.solution - r_gpu.solution))) < 1e-10                                                               # Verify stationary parity.

    # 2. Parabolic Heat CPU vs CUDA
    pde_h  = PDE(operator=[0.0, 0.0, 0.2, 0.0, 0.2, 0.0], ic=lambda x, y, t, c: np.sin(np.pi * x) * np.sin(np.pi * y), order=1)         # Heat PDE.
    rh_cpu = Solver(                                                                                                                    # CPU Heat solve.
        Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_h, device="cpu",                                                              # CPU domain and PDE.
        weight_kernel="wendland_c4", spatial_order=4, verbose=False,                                                                    # Wendland C4 O(h^4) config.
    ).solve(t_span=(0.0, 0.05), dt=0.005)                                                                                               # Execute CPU Heat solve.
    rh_gpu = Solver(                                                                                                                    # CUDA Heat solve.
        Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_h, device="cuda",                                                             # CUDA domain and PDE.
        weight_kernel="wendland_c4", spatial_order=4, verbose=False,                                                                    # Wendland C4 O(h^4) config.
    ).solve(t_span=(0.0, 0.05), dt=0.005)                                                                                               # Execute CUDA Heat solve.
    assert float(np.max(np.abs(rh_cpu.solution - rh_gpu.solution))) < 1e-7                                                              # Verify transient order-1 parity.

    # 3. Hyperbolic Wave CPU vs CUDA
    pde_w  = PDE(operator=[0.0, 0.0, 0.5, 0.0, 0.5, 0.0], ic=lambda x, y, t, c: np.sin(np.pi * x) * np.sin(np.pi * y), g=0.0, order=2)  # Wave PDE.
    rw_cpu = Solver(                                                                                                                    # CPU Wave solve.
        Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_w, device="cpu",                                                              # CPU domain and PDE.
        weight_kernel="wendland_c4", spatial_order=4, verbose=False,                                                                    # Wendland C4 O(h^4) config.
    ).solve(t_span=(0.0, 0.05), dt=0.005)                                                                                               # Execute CPU Wave solve.
    rw_gpu = Solver(                                                                                                                    # CUDA Wave solve.
        Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_w, device="cuda",                                                             # CUDA domain and PDE.
        weight_kernel="wendland_c4", spatial_order=4, verbose=False,                                                                    # Wendland C4 O(h^4) config.
    ).solve(t_span=(0.0, 0.05), dt=0.005)                                                                                               # Execute CUDA Wave solve.
    assert float(np.max(np.abs(rw_cpu.solution - rw_gpu.solution))) < 1e-7                                                              # Verify transient order-2 parity.

def test_compute_gradient_accuracy() -> None:                                                                                           # GFD spatial gradient tests.
    """
    test_compute_gradient_accuracy
    Verify discrete gradient recovery (u_x, u_y) on 1D stationary and 2D transient polynomial fields
    for both 2nd-order and 4th-order stencils.
    """
    p     = generate_perturbed_square_cloud(n=15, jitter=0.15, seed=41)                                                                 # Irregular test cloud.
    inner = (p[:, 2] == 0.0)                                                                                                            # Interior mask.
    x, y  = p[:, 0], p[:, 1]                                                                                                            # Coordinates.

    # Quadratic field (exact at spatial_order=2)
    u_q     = 2.0 * x**2 - 3.0 * x * y + 1.5 * y**2 + 0.4 * x - 0.8 * y + 1.0                                                           # Quadratic polynomial.
    ux_q_ex = 4.0 * x - 3.0 * y + 0.4                                                                                                   # Exact du/dx.
    uy_q_ex = -3.0 * x + 3.0 * y - 0.8                                                                                                  # Exact du/dy.
    ux2, uy2 = compute_gradient(p, None, u_q, weight_kernel="wendland_c2", spatial_order=2)                                             # Order-2 gradient recovery.
    assert float(np.max(np.abs(ux2[inner] - ux_q_ex[inner]))) < 1e-6                                                                    # Accurate interior du/dx.
    assert float(np.max(np.abs(uy2[inner] - uy_q_ex[inner]))) < 1e-6                                                                    # Accurate interior du/dy.
    assert float(np.max(np.abs(ux2 - ux_q_ex))) < 1e-4                                                                                  # Accurate boundary du/dx too.

    # Quartic field (exact at spatial_order=4)
    u_4     = x**4 - x**2 * y**2 + 0.5 * y**4                                                                                           # Quartic polynomial.
    ux_4_ex = 4.0 * x**3 - 2.0 * x * y**2                                                                                               # Exact du/dx.
    uy_4_ex = -2.0 * x**2 * y + 2.0 * y**3                                                                                              # Exact du/dy.
    ux4, uy4 = compute_gradient(p, None, u_4, weight_kernel="wendland_c4", spatial_order=4)                                             # Order-4 gradient recovery.
    assert float(np.max(np.abs(ux4[inner] - ux_4_ex[inner]))) < 1e-10                                                                   # Machine-precision interior du/dx.
    assert float(np.max(np.abs(uy4[inner] - uy_4_ex[inner]))) < 1e-10                                                                   # Machine-precision interior du/dy.

    # Transient 2D field (m, t)
    scales   = np.array([1.0, 2.0, 0.5], dtype=np.float64)                                                                              # Temporal amplitude multipliers.
    u_2d     = u_q[:, None] * scales[None, :]                                                                                           # Space-time field (m, 3).
    ux_t, uy_t = compute_gradient(p, None, u_2d, weight_kernel="wendland_c2", spatial_order=2)                                          # Space-time gradient recovery.
    assert ux_t.shape == u_2d.shape and uy_t.shape == u_2d.shape                                                                        # Shape preserved.
    assert float(np.max(np.abs(ux_t[inner] - ux_q_ex[inner, None] * scales[None, :]))) < 1e-6                                           # Exact space-time du/dx.

def test_compute_error_indicator_all_methods() -> None:                                                                                 # Error indicator verification.
    """
    test_compute_error_indicator_all_methods
    Validate all four error indicator methods ('gradient', 'curvature', 'residual', 'combined') on
    stationary (O(h^2) and O(h^4)) and transient solutions, plus invalid input guards.
    """
    assert SUPPORTED_ERROR_INDICATORS == ("gradient", "curvature", "residual", "combined")                                              # Supported methods tuple.
    p      = generate_perturbed_square_cloud(n=15, jitter=0.10, seed=53)                                                                # Test cloud.
    boun   = (p[:, 2] != 0.0)                                                                                                           # Boundary mask.
    cx, cy = 0.35, 0.65                                                                                                                 # Localized peak center.
    beta   = 60.0                                                                                                                       # Peak sharpness.
    u_ex   = lambda x, y: np.exp(-beta * ((x - cx)**2 + (y - cy)**2))                                                                   # Gaussian peak solution.
    f_src  = lambda x, y: (4.0 * beta**2 * ((x - cx)**2 + (y - cy)**2) - 4.0 * beta) * u_ex(x, y)                                       # Analytical Poisson source.
    pde    = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)                                                        # Poisson PDE.

    res2   = Solver(Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde, weight_kernel="wendland_c2", spatial_order=2, verbose=False).solve()  # O(h^2) solution.
    res4   = Solver(Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde, weight_kernel="wendland_c4", spatial_order=4, verbose=False).solve()  # O(h^4) solution.

    for method in SUPPORTED_ERROR_INDICATORS:                                                                                           # Verify every indicator mode.
        eta2 = compute_error_indicator(p, res2.neighbors, res2.solution, operator=pde.operator, source=f_src, method=method)            # Evaluate on O(h^2) solution.
        assert eta2.shape == (p.shape[0],)                                                                                              # Correct 1D shape.
        assert np.all(np.isfinite(eta2)) and np.all(eta2 >= 0.0)                                                                        # Non-negative finite values.
        assert float(np.max(np.abs(eta2[boun]))) == 0.0                                                                                 # Boundary nodes strictly zero.
        assert float(np.max(eta2)) > 0.0                                                                                                # Non-trivial interior signal.
        peak_idx = int(np.argmax(eta2))                                                                                                 # Peak indicator location.
        dist_pk  = float(np.hypot(p[peak_idx, 0] - cx, p[peak_idx, 1] - cy))                                                            # Distance to true Gaussian peak.
        assert dist_pk < 0.18, f"Indicator '{method}' peak too far from ({cx}, {cy}): dist={dist_pk:.3f}"                               # Peak localized near feature.

    # Verify residual indicator on O(h^4) solution falls back cleanly to hierarchical (K_4 - K_2)u
    eta4_res = compute_error_indicator(p, res4.neighbors, res4.solution, operator=pde.operator, source=f_src, method="residual")        # Evaluate on O(h^4) solution.
    assert float(np.max(eta4_res)) > 1e-6                                                                                               # Non-zero hierarchical signal.

    # Verify transient 2D input works cleanly
    u_trans   = np.column_stack([res2.solution, 0.5 * res2.solution, 1.2 * res2.solution])                                              # Synthetic 3-step transient array.
    eta_trans = compute_error_indicator(p, res2.neighbors, u_trans, operator=pde.operator, method="combined")                           # Evaluate on 2D array.
    assert eta_trans.shape == (p.shape[0],) and float(np.max(eta_trans)) > 0.0                                                          # Valid transient envelope.

    # Input validation checks
    with pytest.raises(ValueError, match="Unsupported error indicator"):                                                                # Unknown method.
        compute_error_indicator(p, res2.neighbors, res2.solution, method="bogus")                                                       # Reject invalid method.
    with pytest.raises(ValueError, match="requires 'operator'"):                                                                        # Residual without operator.
        compute_error_indicator(p, res2.neighbors, res2.solution, operator=None, method="residual")                                     # Reject missing operator.

def test_refine_cloud_nonconvex_and_controls() -> None:                                                                                 # Non-convex hole and controls test.
    """
    test_refine_cloud_nonconvex_and_controls
    Verify zero exterior node leakage on a non-convex annulus with an inner circular hole, exact
    preservation of original nodes/boundaries, minimum spacing enforcement, Dörfler marking, and
    budget caps.
    """
    r_in, r_out = 0.35, 1.0                                                                                                             # Inner and outer annulus radii.
    ang_out     = np.linspace(0.0, 2.0 * np.pi, 60, endpoint=False)                                                                     # Outer circle angles.
    ang_in      = np.linspace(0.0, 2.0 * np.pi, 24, endpoint=False)                                                                     # Inner hole angles.
    b_out       = np.column_stack([r_out * np.cos(ang_out), r_out * np.sin(ang_out), np.ones(len(ang_out))])                            # Outer boundary nodes.
    b_in        = np.column_stack([r_in * np.cos(ang_in), r_in * np.sin(ang_in), np.ones(len(ang_in))])                                 # Inner hole boundary nodes.
    gx, gy      = np.meshgrid(np.linspace(-0.92, 0.92, 21), np.linspace(-0.92, 0.92, 21))                                               # Candidate interior grid.
    rr          = np.hypot(gx.ravel(), gy.ravel())                                                                                      # Radial coordinates.
    keep        = (rr > r_in + 0.07) & (rr < r_out - 0.07)                                                                              # Interior annulus points.
    inner_pts   = np.column_stack([gx.ravel()[keep], gy.ravel()[keep], np.zeros(int(np.sum(keep)))])                                    # Interior node array.
    p_ann       = np.vstack([b_out, b_in, inner_pts])                                                                                   # Complete non-convex annulus cloud.
    m0          = p_ann.shape[0]                                                                                                        # Original node count.

    # Concentrate error indicator right along BOTH inner hole and outer boundary!
    r_all   = np.hypot(p_ann[:, 0], p_ann[:, 1])                                                                                        # Radii of all nodes.
    eta_ann = np.where(p_ann[:, 2] == 0.0, np.exp(-20.0 * (r_all - 0.45)**2) + np.exp(-20.0 * (r_all - 0.88)**2), 0.0)                  # Dual-ring high error indicator.

    p_ref = refine_cloud(p_ann, eta_ann, dorfler_theta=0.7, min_spacing_factor=0.50)                                                    # Refine non-convex annulus.
    assert p_ref.shape[0] > m0                                                                                                          # New interior nodes were added.
    assert np.array_equal(p_ref[:m0], p_ann)                                                                                            # Original nodes and boundaries untouched.

    new_pts = p_ref[m0:]                                                                                                                # Slice newly inserted nodes.
    assert np.all(new_pts[:, 2] == 0.0)                                                                                                 # All inserted nodes flagged interior.
    r_new   = np.hypot(new_pts[:, 0], new_pts[:, 1])                                                                                    # Radii of newly inserted nodes.
    assert np.all((r_new > r_in) & (r_new < r_out)), (                                                                                  # Zero exterior/hole leakage.
        f"Exterior leakage detected: min_r={r_new.min():.4f}, max_r={r_new.max():.4f}"                                                  # Diagnostic failure message.
    )                                                                                                                                   # End containment assertion.

    # Verify max_new_points budget cap
    p_capped = refine_cloud(p_ann, eta_ann, refine_fraction=0.5, max_new_points=12)                                                     # Hard cap at 12 new points.
    assert p_capped.shape[0] <= m0 + 12 and p_capped.shape[0] > m0                                                                      # Budget cap respected.

    # Verify validation guards
    with pytest.raises(ValueError, match="dorfler_theta"):                                                                              # Out-of-range Dörfler theta.
        refine_cloud(p_ann, eta_ann, dorfler_theta=1.5)                                                                                 # Reject theta > 1.
    with pytest.raises(ValueError, match="refine_fraction"):                                                                            # Out-of-range refine_fraction.
        refine_cloud(p_ann, eta_ann, refine_fraction=0.0)                                                                               # Reject fraction <= 0.
    with pytest.raises(ValueError, match="min_spacing_factor"):                                                                         # Out-of-range spacing factor.
        refine_cloud(p_ann, eta_ann, min_spacing_factor=1.0)                                                                            # Reject factor >= 1.

def test_solve_adaptive_gaussian_peak_and_mixed_bc() -> None:                                                                           # End-to-end solve_adaptive tests.
    """
    test_solve_adaptive_gaussian_peak_and_mixed_bc
    Validate end-to-end `Solver.solve_adaptive()` on:
      1. Localized steep Gaussian peak Poisson (both spatial_order=2 and spatial_order=4).
      2. Mixed Dirichlet-Neumann Poisson verifying boundary preservation across adaptive levels.
      3. Transient Heat equation with node budget enforcement.
    """
    p0     = generate_perturbed_square_cloud(n=15, jitter=0.15, seed=0)                                                                 # Coarse 15x15 unstructured square (avoids exact Cartesian KDTree ties).
    cx, cy = 0.35, 0.65                                                                                                                 # Steep Gaussian peak center.
    beta   = 60.0                                                                                                                       # Peak sharpness.
    u_ex   = lambda x, y: np.exp(-beta * ((x - cx)**2 + (y - cy)**2))                                                                   # Analytical solution.
    f_src  = lambda x, y: (4.0 * beta**2 * ((x - cx)**2 + (y - cy)**2) - 4.0 * beta) * u_ex(x, y)                                       # Analytical Poisson forcing.
    pde    = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)                                                        # Poisson PDE.

    for order in [2, 4]:                                                                                                                # Test both 2nd- and 4th-order adaptive solves.
        r_coarse = Solver(Cloud(p0.copy()).set_boundary(Dirichlet(u_ex)), pde, weight_kernel="wendland_c4", spatial_order=order, verbose=False).solve()  # Coarse solve.
        e0_inf   = float(np.max(np.abs(r_coarse.solution - u_ex(p0[:, 0], p0[:, 1]))))                                                  # Coarse L_inf error.
        e0_orig  = float(np.sqrt(np.mean((r_coarse.solution - u_ex(p0[:, 0], p0[:, 1])) ** 2)))                                         # Coarse L2 error.

        s_adapt = Solver(Cloud(p0.copy()).set_boundary(Dirichlet(u_ex)), pde, weight_kernel="wendland_c4", spatial_order=order, verbose=False)  # Adaptive solver.
        r_adapt = s_adapt.solve_adaptive(max_levels=3, tol=1e-5, dorfler_theta=0.6, indicator="combined")                               # Run 3 adaptive refinement levels.

        assert r_adapt.adaptive_history is not None and len(r_adapt.adaptive_history) >= 2                                              # History recorded cleanly.
        assert r_adapt.p is not None and r_adapt.p.shape[0] > p0.shape[0]                                                               # Cloud was adaptively refined.
        pa       = r_adapt.p                                                                                                            # Final refined point cloud.
        ea_inf   = float(np.max(np.abs(r_adapt.solution - u_ex(pa[:, 0], pa[:, 1]))))                                                   # Final L_inf error.
        ea_orig  = float(np.sqrt(np.mean((r_adapt.solution[:len(p0)] - u_ex(p0[:, 0], p0[:, 1])) ** 2)))                                # Final L2 error on coarse reference nodes.
        assert ea_inf < 0.5 * e0_inf, f"Order {order}: L_inf did not drop enough ({e0_inf:.2e} -> {ea_inf:.2e})"                        # Substantial peak error reduction.
        assert ea_orig < 0.85 * e0_orig, f"Order {order}: L2_orig did not drop enough ({e0_orig:.2e} -> {ea_orig:.2e})"                 # Global error reduction on reference nodes.
        assert r_adapt.adaptive_history[-1]["max_indicator"] < r_adapt.adaptive_history[0]["max_indicator"]                             # Error indicator decreased monotonically.

        new_pts   = pa[len(p0):]                                                                                                        # Inserted interior nodes.
        mean_dist = float(np.mean(np.hypot(new_pts[:, 0] - cx, new_pts[:, 1] - cy)))                                                    # Mean distance to Gaussian peak.
        assert mean_dist < 0.30, f"Inserted nodes did not localize around peak: mean_dist={mean_dist:.3f}"                              # Nodes concentrated around peak.

    # 2. Mixed Dirichlet-Neumann adaptive solve
    u_mn  = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)                                                                          # Smooth analytical solution.
    f_mn  = lambda x, y: -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.cos(np.pi * y)                                                      # Exact Laplacian.
    g_neu = lambda x, y, nx, ny: np.pi * np.cos(np.pi * x) * np.cos(np.pi * y) * nx - np.pi * np.sin(np.pi * x) * np.sin(np.pi * y) * ny  # Exact normal flux.
    bcs   = [                                                                                                                           # Mixed boundary specification.
        Dirichlet(u_mn, where=lambda x, y: (x <= 1e-9) | (y <= 1e-9) | (y >= 1.0 - 1e-9)),                                              # Dirichlet on 3 sides.
        Neumann(g_neu, where=lambda x, y: x >= 1.0 - 1e-9),                                                                             # Neumann on x = 1.
    ]                                                                                                                                   # End boundary list.
    dom_mn = Domain(Cloud(p0.copy()), bcs)                                                                                              # Mixed BC domain.
    pde_mn = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_mn, order=0)                                                         # Poisson PDE.
    s_mn   = Solver(dom_mn, pde_mn, weight_kernel="wendland_c2", spatial_order=2, verbose=False)                                        # Solver on mixed domain.
    r_mn   = s_mn.solve_adaptive(max_levels=2, tol=1e-5, refine_fraction=0.15, indicator="combined")                                    # Adaptive solve preserving Neumann BCs.
    assert s_mn.domain.has_neumann                                                                                                      # Neumann BC preserved after Domain rebuild.
    assert r_mn.p is not None and r_mn.p.shape[0] > p0.shape[0]                                                                         # Cloud refined cleanly.
    assert float(np.sqrt(np.mean((r_mn.solution - u_mn(r_mn.p[:, 0], r_mn.p[:, 1])) ** 2))) < 2e-2                                      # Accurate mixed BC solution.

    # 3. Transient Heat adaptive solve with max_nodes budget
    pde_h = PDE(                                                                                                                        # Parabolic Heat PDE.
        operator=[0.0, 0.0, 0.2, 0.0, 0.2, 0.0],                                                                                        # Diffusion operator.
        ic=lambda x, y, t, c: np.exp(-30.0 * ((x - 0.5)**2 + (y - 0.5)**2)),                                                            # Localized Gaussian IC.
        order=1,                                                                                                                        # 1st-order transient.
    )                                                                                                                                   # End PDE definition.
    s_h = Solver(Cloud(p0.copy()).set_boundary(Dirichlet(0.0)), pde_h, weight_kernel="wendland_c2", verbose=False)                      # Heat solver.
    r_h = s_h.solve_adaptive(t_span=(0.0, 0.08), dt=0.01, max_levels=2, max_nodes=280, dorfler_theta=0.5)                               # Run with max_nodes=280 cap.
    assert r_h.p is not None and r_h.p.shape[0] <= 280 and r_h.p.shape[0] > p0.shape[0]                                                 # Budget cap respected.
    assert r_h.solution.ndim == 2 and r_h.solution.shape[0] == r_h.p.shape[0]                                                           # Valid space-time solution shape.
    assert np.all(np.isfinite(r_h.solution))                                                                                            # Finite solution everywhere.
