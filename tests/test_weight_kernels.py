"""
Test Weight Kernels - Unit tests for smooth radial weight kernels (Wendland C2/C4 and Splines)

Overview:
    Validates analytical properties, exact polynomial reproduction, scale invariance, Neumann boundary
    compatibility, and end-to-end OOP solver convergence (stationary, parabolic, hyperbolic; CPU and CUDA)
    for all radial weight kernels implemented in `mGFD.spatial.gammas`.

Public API:
    generate_perturbed_square_cloud             Generates a perturbed irregular unit square point cloud.
    test_weight_kernel_analytical_properties    Validates compact support, peak value, monotonicity, and smoothness.
    test_weight_kernel_aliases_and_validation   Validates alias resolution and invalid input rejection.
    test_quadratic_polynomial_exactness         Validates exact reproduction of 2nd-order operators for all kernels.
    test_weight_kernel_scale_invariance         Validates scale invariance across 6 orders of magnitude in domain size.
    test_stationary_poisson_irregular_kernels   Validates accuracy improvements of Wendland kernels on irregular clouds.
    test_mixed_neumann_poisson_kernels          Validates mixed Dirichlet-Neumann Poisson solves with smooth kernels.
    test_transient_heat_and_wave_kernels        Validates 1st- and 2nd-order transient solvers with smooth kernels.
    test_upwind_advection_and_perturbation      Validates M-matrix stability on upwind AdvDif, AdvReactionDiff, and Perturbation.
    test_backward_compatibility_unweighted      Validates bit-for-bit identity of default unweighted mode.
    test_gpu_weight_kernel_parity               Validates CPU/CUDA numerical parity with Wendland C2 kernel.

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
from mGFD.spatial import SUPPORTED_WEIGHT_KERNELS, evaluate_weight_kernel                                                               # Radial weight kernel API.
from mGFD.spatial.gammas import Cloud as DenseCloud, compute_K_matvec, compute_sparse_matrix                                            # Stencil assembly routines.
from mGFD.spatial.neighbors import compute_neighbors                                                                                    # Neighbor search helper.

try:                                                                                                                                    # Detect optional CuPy installation.
    import cupy as cp                                                                                                                   # CuPy library for GPU.
    HAS_CUPY = True                                                                                                                     # CuPy availability flag.
except ImportError:                                                                                                                     # Fallback when CuPy is absent.
    HAS_CUPY = False                                                                                                                    # CuPy unavailable flag.

def generate_perturbed_square_cloud(n: int = 19, jitter: float = 0.25, seed: int = 42) -> np.ndarray:                                   # Irregular test cloud generator.
    """
    generate_perturbed_square_cloud
    Generate a unit square point cloud with controlled random perturbation of interior nodes.

    Input:
        n               int             Number of nodes per side of the square.
        jitter          float           Maximum relative perturbation amplitude in units of grid spacing h.
        seed            int             Deterministic random seed for reproducibility.

    Output:
        p       m x 3   ndarray         Point cloud array [x, y, flag].
    """
    # 1. Base grid construction
    x    = np.linspace(0.0, 1.0, n)                                                                                                     # X-axis coordinates.
    y    = np.linspace(0.0, 1.0, n)                                                                                                     # Y-axis coordinates.
    h    = 1.0 / (n - 1)                                                                                                                # Nominal grid spacing.
    X, Y = np.meshgrid(x, y)                                                                                                            # 2D coordinate grid.
    X    = X.flatten()                                                                                                                  # Flatten X array.
    Y    = Y.flatten()                                                                                                                  # Flatten Y array.
    boun = (X == 0.0) | (X == 1.0) | (Y == 0.0) | (Y == 1.0)                                                                            # Boundary node mask.
    flag = boun.astype(np.float64)                                                                                                      # Boundary flags (0=inner, 1=boundary).

    # 2. Controlled interior node perturbation
    if jitter > 0.0:                                                                                                                    # Apply jitter only to interior nodes.
        rng         = np.random.default_rng(seed)                                                                                       # Deterministic RNG instance.
        inner       = ~boun                                                                                                             # Interior node mask.
        X[inner]   += rng.uniform(-jitter * h, jitter * h, size=int(np.sum(inner)))                                                     # Perturb interior X coordinates.
        Y[inner]   += rng.uniform(-jitter * h, jitter * h, size=int(np.sum(inner)))                                                     # Perturb interior Y coordinates.

    return np.column_stack([X, Y, flag])                                                                                                # Return assembled irregular cloud.

@pytest.mark.parametrize("kernel", ["wendland_c2", "wendland_c4", "cubic_spline", "quartic_spline"])                                    # Smooth compact kernels.
def test_weight_kernel_analytical_properties(kernel: str) -> None:                                                                      # Analytical kernel verification.
    """
    test_weight_kernel_analytical_properties
    Validate compact support, unit normalization w(0)=1, monotonicity, and vanishing boundary derivatives.
    """
    # 1. Support, peak, and monotonicity checks
    R   = 2.5                                                                                                                           # Arbitrary positive support radius.
    r   = np.linspace(0.0, 1.5 * R, 301)                                                                                                # Sample radial distances.
    w   = evaluate_weight_kernel(r, R, weight_kernel=kernel)                                                                            # Evaluate kernel analytically.

    assert np.isclose(w[0], 1.0, atol=1e-14)                                                                                            # Peak value w(0) == 1.
    assert np.all(w[r >= R] == 0.0)                                                                                                     # Strictly zero outside support [0, R).
    inside = r < R                                                                                                                      # Strictly interior radii.
    assert np.all(w[inside] > 0.0)                                                                                                      # Strictly positive inside support.
    assert np.all(np.diff(w[inside]) < 0.0)                                                                                             # Strictly monotonically decreasing.

    # 2. Smoothness checks at r = 0 and r -> R^-
    eps       = 1e-4 * R                                                                                                                # Small finite-difference probe step.
    w_origin  = evaluate_weight_kernel(np.array([0.0, eps]), R, weight_kernel=kernel)                                                   # Values near origin.
    dw_origin = (w_origin[1] - w_origin[0]) / eps                                                                                       # Forward derivative at r = 0.
    assert abs(dw_origin) < 1e-2                                                                                                        # Vanishing radial slope w'(0) = 0.

    r_edge = np.array([R - 2.0 * eps, R - eps, R])                                                                                      # Stencil approaching support edge R.
    w_edge = evaluate_weight_kernel(r_edge, R, weight_kernel=kernel)                                                                    # Values near support boundary.
    dw_R   = (w_edge[2] - w_edge[1]) / eps                                                                                              # 1st derivative at r -> R^-.
    d2w_R  = (w_edge[2] - 2.0 * w_edge[1] + w_edge[0]) / (eps ** 2)                                                                     # 2nd derivative at r -> R^-.
    assert abs(dw_R) < 1e-6                                                                                                             # Vanishing 1st derivative at boundary.
    assert abs(d2w_R) < 1e-2                                                                                                            # Vanishing 2nd derivative at boundary.

    if kernel == "wendland_c4":                                                                                                         # Additional C4 smoothness check.
        assert w_edge[1] < 1e-20                                                                                                        # (1 - q)^6 decays as O(eps^6) at R^-.

def test_weight_kernel_aliases_and_validation() -> None:                                                                                # Alias & validation test.
    """
    test_weight_kernel_aliases_and_validation
    Verify alias resolution and fail-fast ValueError on invalid kernel names or non-positive radii.
    """
    # 1. Alias equivalence checks
    r = np.array([0.0, 0.25, 0.5, 0.75, 1.0])                                                                                           # Sample normalized distances.
    assert np.allclose(evaluate_weight_kernel(r, 1.0, "c2"), evaluate_weight_kernel(r, 1.0, "wendland_c2"))                             # C2 alias equivalence.
    assert np.allclose(evaluate_weight_kernel(r, 1.0, "c4"), evaluate_weight_kernel(r, 1.0, "wendland_c4"))                             # C4 alias equivalence.
    assert np.allclose(evaluate_weight_kernel(r, 1.0, "spline"), evaluate_weight_kernel(r, 1.0, "cubic_spline"))                        # Cubic spline alias equivalence.
    assert np.allclose(evaluate_weight_kernel(r, 1.0, "quartic"), evaluate_weight_kernel(r, 1.0, "quartic_spline"))                     # Quartic spline alias equivalence.
    assert np.allclose(evaluate_weight_kernel(r, 1.0, "1/r^2"), evaluate_weight_kernel(r, 1.0, "inverse_distance"))                     # Inverse distance alias equivalence.
    assert np.allclose(evaluate_weight_kernel(r, 1.0, "uniform"), evaluate_weight_kernel(r, 1.0, "unweighted"))                         # Unweighted alias equivalence.

    # 2. Invalid input rejection
    with pytest.raises(ValueError, match="Unknown weight_kernel"):                                                                      # Unknown kernel name.
        evaluate_weight_kernel(r, 1.0, "gaussian_invalid")                                                                              # Expect ValueError.

    with pytest.raises(ValueError, match="support_radius"):                                                                             # Non-positive support radius.
        evaluate_weight_kernel(r, 0.0, "wendland_c2")                                                                                   # Expect ValueError.

    p      = generate_perturbed_square_cloud(n=9, jitter=0.0)                                                                           # Minimal square cloud.
    domain = Cloud.from_array(p).set_boundary(Dirichlet(0.0))                                                                           # Minimal domain.
    pde    = PDE(operator=[0, 0, 2, 0, 2, 0], source=0.0, order=0)                                                                      # Minimal PDE.
    with pytest.raises(ValueError, match="Unknown weight_kernel"):                                                                      # Eager validation in Solver.__init__.
        Solver(domain, pde, weight_kernel="not_a_kernel", verbose=False)                                                                # Expect ValueError.

@pytest.mark.parametrize("kernel", SUPPORTED_WEIGHT_KERNELS)                                                                            # Parametrize over all 6 kernels.
def test_quadratic_polynomial_exactness(kernel: str) -> None:                                                                           # Exactness on quadratic polynomials.
    """
    test_quadratic_polynomial_exactness
    Verify that all radial weight kernels reproduce arbitrary 2nd-order differential operators on quadratic polynomials.
    """
    # 1. Irregular cloud and quadratic test field
    p     = generate_perturbed_square_cloud(n=13, jitter=0.2, seed=7)                                                                   # Perturbed irregular cloud.
    vec   = compute_neighbors(p, 15)                                                                                                    # Quadrant-balanced neighbor list.
    x, y  = p[:, 0], p[:, 1]                                                                                                            # Node coordinates.
    inner = p[:, 2] == 0.0                                                                                                              # Interior node mask.

    u = 1.5 * x**2 - 2.0 * x * y + 0.75 * y**2 + 3.0 * x - 1.2 * y + 0.5                                                                # Exact quadratic polynomial.
    L = np.array([-0.5, 0.8, 2.0, 1.2, 2.0, -0.3])                                                                                      # General operator [D, E, A, B, C, F].
    # Note: M rows are [dx, dy, dx^2, dx*dy, dy^2], so operator evaluates D*u_x + E*u_y + (A/2)*u_xx + B*u_xy + (C/2)*u_yy + F*u.
    u_x   = 3.0 * x - 2.0 * y + 3.0                                                                                                     # Exact du/dx.
    u_y   = -2.0 * x + 1.5 * y - 1.2                                                                                                    # Exact du/dy.
    u_xx  = 3.0                                                                                                                         # Exact d^2u/dx^2.
    u_xy  = -2.0                                                                                                                        # Exact d^2u/dxdy.
    u_yy  = 1.5                                                                                                                         # Exact d^2u/dy^2.
    Lu_ex = L[0] * u_x + L[1] * u_y + 0.5 * L[2] * u_xx + L[3] * u_xy + 0.5 * L[4] * u_yy + L[5] * u                                    # Analytical operator action.

    # 2. Pure elliptic + reaction operator exactness across all 6 kernels
    L_lap    = np.array([0.0, 0.0, 2.0, 0.0, 2.0, -0.3])                                                                                # Laplacian + reaction operator.
    Lu_lap   = 0.5 * L_lap[2] * u_xx + 0.5 * L_lap[4] * u_yy + L_lap[5] * u                                                             # Analytical Laplacian + reaction action.
    K_sp_l   = compute_sparse_matrix(p, vec, L_lap, weight_kernel=kernel)                                                               # Sparse CSR matrix.
    K_den_l  = DenseCloud(p, vec, L_lap, weight_kernel=kernel)                                                                          # Dense matrix.
    mv_l     = compute_K_matvec(p, vec, L_lap, weight_kernel=kernel)                                                                    # Matrix-free operator closure.

    assert np.allclose(K_sp_l @ u, mv_l(u), atol=1e-11)                                                                                 # Sparse and matvec must match exactly.
    assert np.max(np.abs((K_den_l @ u)[inner] - Lu_lap[inner])) < 1e-10                                                                 # Dense WLS exact to near machine precision.
    assert np.max(np.abs((K_sp_l @ u)[inner] - Lu_lap[inner])) < 1e-3                                                                   # Regularized sparse stencil highly accurate.

    # 3. Full advection + mixed-derivative operator exactness for weighted kernels
    K_sp  = compute_sparse_matrix(p, vec, L, weight_kernel=kernel)                                                                      # Sparse CSR matrix.
    K_den = DenseCloud(p, vec, L, weight_kernel=kernel)                                                                                 # Dense matrix.
    mv    = compute_K_matvec(p, vec, L, weight_kernel=kernel)                                                                           # Matrix-free operator closure.

    Lu_sp  = K_sp @ u                                                                                                                   # Sparse operator action.
    Lu_den = K_den @ u                                                                                                                  # Dense operator action.
    Lu_mv  = mv(u)                                                                                                                      # Matrix-free operator action.

    assert np.allclose(Lu_sp, Lu_mv, atol=1e-11)                                                                                        # Sparse and matvec must match exactly.
    assert np.max(np.abs(Lu_den[inner] - Lu_ex[inner])) < 1e-10                                                                         # Dense WLS exact to near machine precision.
    if kernel != "unweighted":                                                                                                          # Weighted kernels enforce strict NNLS residual guard.
        assert np.max(np.abs(Lu_sp[inner] - Lu_ex[inner])) < 5e-4                                                                       # Full general operator accurate under reg_factor=1e-8.

@pytest.mark.parametrize("kernel", ["inverse_distance", "wendland_c2", "wendland_c4", "cubic_spline", "quartic_spline"])                # Weighted kernels.
def test_weight_kernel_scale_invariance(kernel: str) -> None:                                                                           # Scale invariance check.
    """
    test_weight_kernel_scale_invariance
    Verify that dimensionless weighted stencils scale cleanly as s^-2 for the Laplacian across domain scales 1e-3 to 1e3.
    """
    # 1. Reference unit square cloud and scaled copies
    p_ref = generate_perturbed_square_cloud(n=11, jitter=0.15, seed=11)                                                                 # Unit reference cloud.
    vec   = compute_neighbors(p_ref, 15)                                                                                                # Neighbor list (invariant to uniform scaling).
    L     = np.array([0.0, 0.0, 2.0, 0.0, 2.0])                                                                                         # Pure Laplacian operator.
    K_ref = compute_sparse_matrix(p_ref, vec, L, weight_kernel=kernel).toarray()                                                        # Reference Laplacian matrix.
    inner = p_ref[:, 2] == 0.0                                                                                                          # Interior mask.

    # 2. Validate exact s^-2 scaling across 6 orders of magnitude
    for scale in (1e-3, 1e3):                                                                                                           # Extreme micro and macro scales.
        p_scaled       = p_ref.copy()                                                                                                   # Copy cloud.
        p_scaled[:, 0] *= scale                                                                                                         # Scale X coordinates.
        p_scaled[:, 1] *= scale                                                                                                         # Scale Y coordinates.
        K_scaled       = compute_sparse_matrix(p_scaled, vec, L, weight_kernel=kernel).toarray()                                        # Scaled Laplacian matrix.
        rel_diff       = np.linalg.norm(K_scaled[inner] * (scale ** 2) - K_ref[inner]) / np.linalg.norm(K_ref[inner])                   # Relative invariance error.
        assert rel_diff < 1e-6                                                                                                          # Verify scale-invariant weights.

def test_stationary_poisson_irregular_kernels() -> None:                                                                                # Irregular Poisson benchmark.
    """
    test_stationary_poisson_irregular_kernels
    Verify OOP Stationary Poisson accuracy across all kernels and confirm smooth Wendland kernels outperform unweighted mGFD.
    """
    # 1. Irregular cloud and smooth trigonometric exact solution
    p      = generate_perturbed_square_cloud(n=21, jitter=0.28, seed=123)                                                               # Strongly perturbed irregular cloud.
    u_ex_f = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)                                                                         # Exact solution u(x, y).
    f_src  = lambda x, y: -2.0 * (np.pi ** 2) * np.sin(np.pi * x) * np.cos(np.pi * y)                                                   # Exact Laplacian forcing.
    u_ex   = u_ex_f(p[:, 0], p[:, 1])                                                                                                   # Exact values at all nodes.

    cloud  = Cloud.from_array(p)                                                                                                        # Build Cloud object.
    domain = cloud.set_boundary(Dirichlet(u_ex_f))                                                                                      # Apply Dirichlet boundary condition.
    pde    = PDE(operator=[0, 0, 2, 0, 2, 0], source=f_src, order=0)                                                                    # Stationary Poisson PDE.

    # 2. Solve with every supported kernel and collect RMSE
    errors = {}                                                                                                                         # Dictionary mapping kernel -> RMSE.
    for kernel in SUPPORTED_WEIGHT_KERNELS:                                                                                             # Iterate over all supported kernels.
        res            = Solver(domain, pde, weight_kernel=kernel, verbose=False).solve()                                               # Execute OOP solver.
        assert res.converged                                                                                                            # Verify convergence flag.
        errors[kernel] = float(np.sqrt(np.mean((res.solution - u_ex) ** 2)))                                                            # Compute RMSE.
        assert errors[kernel] < 2e-2                                                                                                    # Verify strict accuracy bound.

    # 3. Verify smooth Wendland kernels improve accuracy over unweighted baseline on irregular cloud
    assert errors["wendland_c2"] < errors["unweighted"]                                                                                 # Wendland C2 improves accuracy.
    assert errors["wendland_c4"] < errors["unweighted"]                                                                                 # Wendland C4 improves accuracy.

@pytest.mark.parametrize("kernel", ["wendland_c2", "wendland_c4", "cubic_spline", "quartic_spline"])                                    # Smooth compact kernels.
def test_mixed_neumann_poisson_kernels(kernel: str) -> None:                                                                            # Mixed Dirichlet-Neumann test.
    """
    test_mixed_neumann_poisson_kernels
    Validate mixed Dirichlet-Neumann stationary Poisson problem using smooth radial kernels on interior and Neumann rows.
    """
    # 1. Domain with Dirichlet (x < 1) and Neumann (x == 1) boundaries
    p      = generate_perturbed_square_cloud(n=17, jitter=0.15, seed=99)                                                                # Perturbed unit square cloud.
    u_ex_f = lambda x, y: np.sin(np.pi * x / 2.0) * np.cos(np.pi * y)                                                                   # Exact harmonic-like solution.
    f_src  = lambda x, y: -1.25 * (np.pi ** 2) * np.sin(np.pi * x / 2.0) * np.cos(np.pi * y)                                            # Exact forcing nabla^2 u.
    g_neu  = lambda x, y, nx, ny: (                                                                                                     # Exact normal flux du/dn.
        0.5 * np.pi * np.cos(np.pi * x / 2.0) * np.cos(np.pi * y) * nx                                                                  # du/dx * nx.
        - np.pi * np.sin(np.pi * x / 2.0) * np.sin(np.pi * y) * ny                                                                      # du/dy * ny.
    )                                                                                                                                   # End flux lambda.

    cloud    = Cloud.from_array(p)                                                                                                      # Instantiate Cloud.
    is_right = lambda x, y: (x >= 1.0 - 1e-6) & (y > 1e-6) & (y < 1.0 - 1e-6)                                                           # Right wall interior (corners stay Dirichlet).
    bc_d     = Dirichlet(u_ex_f, where=lambda x, y: ~is_right(x, y))                                                                    # Dirichlet on left/bottom/top and corners.
    bc_n     = Neumann(g_neu, where=is_right)                                                                                           # Neumann on right wall x == 1.
    domain   = Domain(cloud, [bc_d, bc_n])                                                                                              # Composite mixed boundary domain.
    pde      = PDE(operator=[0, 0, 2, 0, 2, 0], source=f_src, order=0)                                                                  # Stationary Poisson PDE.

    # 2. Solve and verify accuracy
    res  = Solver(domain, pde, weight_kernel=kernel, verbose=False).solve()                                                             # Run OOP solver.
    u_ex = u_ex_f(p[:, 0], p[:, 1])                                                                                                     # Exact nodal values.
    rmse = float(np.sqrt(np.mean((res.solution - u_ex) ** 2)))                                                                          # Root mean square error.
    assert res.converged                                                                                                                # Verify convergence.
    assert rmse < 3e-2                                                                                                                  # Verify mixed BC accuracy.

@pytest.mark.parametrize("kernel", ["wendland_c2", "wendland_c4"])                                                                      # Primary Wendland kernels.
def test_transient_heat_and_wave_kernels(kernel: str) -> None:                                                                          # Transient order 1 & 2 tests.
    """
    test_transient_heat_and_wave_kernels
    Validate 1st-order parabolic (Heat) and 2nd-order hyperbolic (Wave) OOP solvers with smooth Wendland kernels.
    """
    # 1. Parabolic Heat equation (order=1)
    p        = generate_perturbed_square_cloud(n=15, jitter=0.15, seed=21)                                                              # Irregular square cloud.
    nu       = 0.05                                                                                                                     # Diffusion coefficient.
    u_heat_f = lambda x, y, t, coef: np.exp(-2.0 * (np.pi ** 2) * nu * t) * np.sin(np.pi * x) * np.sin(np.pi * y)                       # Exact decaying mode.
    ic_heat  = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)                                                                       # Initial condition u(x, y, 0).

    cloud_h  = Cloud.from_array(p)                                                                                                      # Cloud for heat problem.
    dom_h    = cloud_h.set_boundary(Dirichlet(0.0))                                                                                     # Homogeneous Dirichlet BC.
    pde_h    = PDE(operator=[0, 0, 2 * nu, 0, 2 * nu, 0], ic=ic_heat, coef=[nu], order=1)                                               # 1st-order Heat PDE.
    res_h    = Solver(dom_h, pde_h, weight_kernel=kernel, verbose=False).solve(t_span=(0.0, 0.2), dt=0.01)                              # Solve heat equation.
    u_ex_h   = u_heat_f(p[:, 0], p[:, 1], 0.2, [nu])                                                                                    # Exact solution at t = 0.2.
    rmse_h   = float(np.sqrt(np.mean((res_h.solution[:, -1] - u_ex_h) ** 2)))                                                           # Final-time RMSE.
    assert res_h.converged                                                                                                              # Verify convergence.
    assert rmse_h < 2e-2                                                                                                                # Verify parabolic accuracy.

    # 2. Hyperbolic Wave equation (order=2)
    c_wave   = 1.0                                                                                                                      # Wave speed.
    omega    = np.sqrt(2.0) * np.pi * c_wave                                                                                            # Fundamental angular frequency.
    ic_wave  = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)                                                                       # Initial displacement.
    u_ex_w   = np.cos(omega * 0.2) * np.sin(np.pi * p[:, 0]) * np.sin(np.pi * p[:, 1])                                                  # Exact standing wave at t = 0.2.

    cloud_w  = Cloud.from_array(p)                                                                                                      # Cloud for wave problem.
    dom_w    = cloud_w.set_boundary(Dirichlet(0.0))                                                                                     # Homogeneous Dirichlet BC.
    pde_w    = PDE(                                                                                                                     # 2nd-order Wave PDE (undamped Newmark).
        operator=[0, 0, 2 * c_wave**2, 0, 2 * c_wave**2, 0],                                                                            # Wave spatial Laplacian operator.
        ic=ic_wave, g=0.0, coef=[c_wave], order=2, alpha=0.0                                                                            # Zero HHT dissipation for exact standing mode.
    )                                                                                                                                   # End Wave PDE instantiation.
    res_w    = Solver(dom_w, pde_w, weight_kernel=kernel, symmetric=False, verbose=False).solve(t_span=(0.0, 0.2), dt=0.005)            # Solve wave equation (unsymmetrized).
    rmse_w   = float(np.sqrt(np.mean((res_w.solution[:, -1] - u_ex_w) ** 2)))                                                           # Final-time RMSE.
    assert res_w.converged                                                                                                              # Verify convergence.
    assert np.all(np.isfinite(res_w.solution))                                                                                          # Verify strict numerical stability.
    assert rmse_w < 1e-2                                                                                                                # Verify sharp hyperbolic accuracy.

    res_ws   = Solver(dom_w, pde_w, weight_kernel=kernel, symmetric=True, verbose=False).solve(t_span=(0.0, 0.2), dt=0.005)             # Solve wave equation (conservative sym).
    assert res_ws.converged                                                                                                             # Verify convergence with symmetrization.
    assert np.all(np.isfinite(res_ws.solution))                                                                                         # Verify strict numerical stability.
    assert float(np.sqrt(np.mean((res_ws.solution[:, -1] - u_ex_w) ** 2))) < 1e-1                                                       # Verify bounded symmetrized error.

@pytest.mark.parametrize("kernel", ["inverse_distance", "wendland_c2", "wendland_c4", "cubic_spline", "quartic_spline"])                # All weighted kernels.
def test_upwind_advection_and_perturbation(kernel: str) -> None:                                                                        # Upwind stability regression test.
    """
    test_upwind_advection_and_perturbation
    Verify M-matrix stability on upwind transient Advection-Reaction-Diffusion and accuracy on stationary Perturbation.
    """
    # 1. Transient Advection-Reaction-Diffusion with upwind=True (must stay strictly M-matrix stable)
    p       = generate_perturbed_square_cloud(n=15, jitter=0.15, seed=55)                                                               # Irregular test cloud.
    a, b    = 0.2, 0.15                                                                                                                 # Advection velocities.
    nu      = 0.1                                                                                                                       # Diffusion coefficient.
    f_react = 0.25                                                                                                                      # Reaction coefficient.
    lam_v   = 0.5                                                                                                                       # Decay rate.
    u_ex_f  = lambda x, y, t, coef: np.cos(np.pi * x) * np.cos(np.pi * y) * np.exp(-lam_v * t)                                          # Exact manufactured solution.
    ic_f    = lambda x, y, t, coef: u_ex_f(x, y, 0.0, coef)                                                                             # Initial condition.
    src_f   = lambda x, y, t, coef: (                                                                                                   # Balanced source term.
        (2.0 * nu * (np.pi ** 2) - lam_v - f_react) * u_ex_f(x, y, t, coef)                                                             # Diffusion/decay/reaction balance.
        - np.pi * np.exp(-lam_v * t) * (                                                                                                # Advective derivative terms.
            a * np.sin(np.pi * x) * np.cos(np.pi * y) + b * np.cos(np.pi * x) * np.sin(np.pi * y)                                       # a*u_x + b*u_y contribution.
        )                                                                                                                               # End advective terms.
    )                                                                                                                                   # End source lambda.

    dom_ad  = Cloud.from_array(p).set_boundary(Dirichlet(u_ex_f))                                                                       # Domain setup.
    L_ad    = np.array([-a, -b, 2.0 * nu, 0.0, 2.0 * nu, f_react])                                                                      # Advection-reaction-diffusion operator.
    pde_ad  = PDE(operator=L_ad, ic=ic_f, source=src_f, order=1, coef=[nu, a, b])                                                       # 1st-order PDE.
    res_ad  = Solver(dom_ad, pde_ad, nvec=15, upwind=True, weight_kernel=kernel, verbose=False).solve(t_span=(0.0, 0.3), dt=0.01)       # Upwind transient solve.
    u_final = u_ex_f(p[:, 0], p[:, 1], 0.3, [nu, a, b])                                                                                 # Exact state at t = 0.3.
    assert res_ad.converged                                                                                                             # Verify convergence.
    assert np.all(np.isfinite(res_ad.solution))                                                                                         # Must never blow up to NaN/Inf.
    assert float(np.sqrt(np.mean((res_ad.solution[:, -1] - u_final) ** 2))) < 1e-2                                                      # Verify sharp operator-split upwind accuracy.

    # 2. Stationary singularly perturbed problem (D = 1e-5, negative Laplacian -> direct WLS)
    D_val   = 1e-5                                                                                                                      # Tiny diffusion coefficient.
    phi_p   = lambda x, y: (x**2 - np.exp(-(1.0 - x) / D_val)) * y * (1.0 - y)                                                          # Analytical boundary-layer solution.
    f_p     = lambda x, y: (                                                                                                            # Analytical forcing term.
        -D_val * (2.0 * np.exp((x - 1.0) / D_val) - 2.0 * x**2 + y * (np.exp((x - 1.0) / D_val) / (D_val**2) - 2.0) * (y - 1.0))        # Diffusive forcing.
        - y * (2.0 * x - np.exp((x - 1.0) / D_val) / D_val) * (y - 1.0)                                                                 # Advective forcing.
    )                                                                                                                                   # End forcing lambda.
    dom_p   = Cloud.from_array(p).set_boundary(Dirichlet(phi_p))                                                                        # Domain setup.
    pde_p   = PDE(operator=[1.0, 0.0, -D_val, 0.0, -D_val, 0.0], source=f_p, order=0)                                                   # Stationary Perturbation PDE.
    res_p   = Solver(dom_p, pde_p, nvec=12, upwind=True, weight_kernel=kernel, verbose=False).solve()                                   # Upwind stationary solve.
    u_ex_p  = phi_p(p[:, 0], p[:, 1])                                                                                                   # Exact perturbation values.
    assert res_p.converged                                                                                                              # Verify convergence.
    assert np.all(np.isfinite(res_p.solution))                                                                                          # Verify finite solution.
    assert float(np.sqrt(np.mean((res_p.solution - u_ex_p) ** 2))) < 5e-3                                                               # Verify sharp perturbation accuracy.

def test_backward_compatibility_unweighted() -> None:                                                                                   # Legacy identity check.
    """
    test_backward_compatibility_unweighted
    Verify that the default unweighted Solver configuration matches explicit 'unweighted' and 'none' bit-for-bit.
    """
    p      = generate_perturbed_square_cloud(n=13, jitter=0.15, seed=5)                                                                 # Test point cloud.
    phi    = lambda x, y: x**2 + y**2                                                                                                   # Boundary condition.
    domain = Cloud.from_array(p).set_boundary(Dirichlet(phi))                                                                           # Domain setup.
    pde    = PDE(operator=[0, 0, 2, 0, 2, 0], source=4.0, order=0)                                                                      # Poisson PDE.

    res_default = Solver(domain, pde, verbose=False).solve()                                                                            # Default unweighted solver.
    res_explicit = Solver(domain, pde, weight_kernel="unweighted", verbose=False).solve()                                               # Explicit unweighted solver.
    res_alias    = Solver(domain, pde, weight_kernel="none", verbose=False).solve()                                                     # Alias 'none' solver.

    assert np.array_equal(res_default.solution, res_explicit.solution)                                                                  # Exact bit-for-bit match.
    assert np.array_equal(res_default.solution, res_alias.solution)                                                                     # Exact bit-for-bit match for alias.

@pytest.mark.skipif(not HAS_CUPY, reason="CuPy not installed")                                                                          # Skip if GPU unavailable.
def test_gpu_weight_kernel_parity() -> None:                                                                                            # CPU/CUDA parity verification.
    """
    test_gpu_weight_kernel_parity
    Validate that CUDA backends produce identical results to CPU backends when using weight_kernel='wendland_c2'.
    """
    # 1. Stationary Poisson CPU vs CUDA parity
    p      = generate_perturbed_square_cloud(n=13, jitter=0.15, seed=33)                                                                # Perturbed test cloud.
    phi    = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)                                                                         # Exact solution.
    f_src  = lambda x, y: -2.0 * (np.pi ** 2) * np.sin(np.pi * x) * np.cos(np.pi * y)                                                   # Forcing term.
    domain = Cloud.from_array(p).set_boundary(Dirichlet(phi))                                                                           # Domain setup.
    pde    = PDE(operator=[0, 0, 2, 0, 2, 0], source=f_src, order=0)                                                                    # Stationary Poisson PDE.

    res_cpu = Solver(domain, pde, device="cpu", weight_kernel="wendland_c2", verbose=False).solve()                                     # CPU solve.
    res_gpu = Solver(domain, pde, device="cuda", weight_kernel="wendland_c2", verbose=False).solve()                                    # CUDA solve.
    assert np.allclose(res_cpu.solution, res_gpu.solution, atol=1e-10)                                                                  # Strict CPU/GPU parity.

    # 2. Transient Heat (order=1) CPU vs CUDA parity
    ic_f    = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)                                                                        # Initial condition.
    dom_t   = Cloud.from_array(p).set_boundary(Dirichlet(0.0))                                                                          # Homogeneous Dirichlet domain.
    pde_td1 = PDE(operator=[0, 0, 0.1, 0, 0.1, 0], ic=ic_f, coef=[0.05], order=1)                                                       # Heat PDE.
    r1_cpu  = Solver(dom_t, pde_td1, device="cpu", weight_kernel="wendland_c2", verbose=False).solve(t_span=(0.0, 0.1), dt=0.02)        # CPU heat solve.
    r1_gpu  = Solver(dom_t, pde_td1, device="cuda", weight_kernel="wendland_c2", verbose=False).solve(t_span=(0.0, 0.1), dt=0.02)       # CUDA heat solve.
    assert np.allclose(r1_cpu.solution, r1_gpu.solution, atol=1e-10)                                                                    # Strict CPU/GPU parity.

    # 3. Transient Wave (order=2) CPU vs CUDA parity
    pde_td2 = PDE(operator=[0, 0, 2.0, 0, 2.0, 0], ic=ic_f, g=0.0, coef=[1.0], order=2)                                                 # Wave PDE.
    r2_cpu  = Solver(dom_t, pde_td2, device="cpu", weight_kernel="wendland_c2", verbose=False).solve(t_span=(0.0, 0.1), dt=0.02)        # CPU wave solve.
    r2_gpu  = Solver(dom_t, pde_td2, device="cuda", weight_kernel="wendland_c2", verbose=False).solve(t_span=(0.0, 0.1), dt=0.02)       # CUDA wave solve.
    assert np.allclose(r2_cpu.solution, r2_gpu.solution, atol=1e-8)                                                                     # Strict CPU/GPU parity.
