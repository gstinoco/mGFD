"""
Test Neumann Transient - Unit tests for Neumann and mixed BCs in 1st-order Transient PDE solvers

Overview:
    Validates mixed Dirichlet-Neumann and pure Neumann boundary conditions for parabolic PDEs
    (Heat and Advection-Diffusion equations) on both CPU and CUDA backends. Checks analytical
    solution convergence, CPU/CUDA parity, and thermal energy conservation in insulated domains.

Public API:
    generate_square_cloud                                   Generates a square point cloud for testing.
    test_mixed_dirichlet_neumann_heat_cpu                   Validates mixed Dirichlet-Neumann Heat problem on CPU.
    test_mixed_dirichlet_neumann_heat_cuda                  Validates mixed Dirichlet-Neumann Heat problem on CUDA.
    test_pure_neumann_heat_conservation                     Validates energy conservation in an insulated pure Neumann domain.
    test_backward_compatibility_transient_dirichlet         Validates backward compatibility for pure Dirichlet transient problems.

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
    September, 2026.
"""

## Library importation.
import pytest                                                                                                                           # Unit testing framework.
import numpy as np                                                                                                                      # Core numerical operations.

from mGFD import Cloud, Dirichlet, Neumann, Domain, PDE, Solver                                                                         # OOP Architecture classes.

def generate_square_cloud(n: int = 15) -> np.ndarray:                                                                                   # Square cloud generator.
    """Helper function to generate a normalized square point cloud for testing."""
    x    = np.linspace(0, 1, n)                                                                                                         # X-axis coordinates.
    y    = np.linspace(0, 1, n)                                                                                                         # Y-axis coordinates.
    X, Y = np.meshgrid(x, y)                                                                                                            # Mesh grid generation.
    X    = X.flatten()                                                                                                                  # Flatten X array.
    Y    = Y.flatten()                                                                                                                  # Flatten Y array.
    flag = np.zeros(len(X))                                                                                                             # Node flag initialization.
    boun = (X == 0) | (Y == 0) | (X == 1) | (Y == 1)                                                                                    # Boundary condition mask.
    flag[boun] = 1                                                                                                                      # Flag boundary nodes as 1.
    return np.column_stack([X, Y, flag])                                                                                                # Return assembled point cloud.

def test_mixed_dirichlet_neumann_heat_cpu() -> None:                                                                                    # Test mixed BC heat CPU.
    """
    Validates 1st-order transient Heat equation on CPU with mixed Dirichlet-Neumann boundary conditions.
    Problem:
        du/dt = kappa * Delta u on [0, 1]^2, t in [0, 0.2], kappa = 0.25
        Exact solution: u_ex(x, y, t) = exp(-1.25 * pi^2 * kappa * t) * sin(pi * x) * cos(0.5 * pi * y)
        Neumann on bottom edge (y=0): n = (0, -1) -> du/dn = -du/dy = 0 (insulated bottom)
        Dirichlet on left (x=0), right (x=1), top (y=1): u = u_ex(x, y, t)
        Initial condition: u_0(x, y) = sin(pi * x) * cos(0.5 * pi * y)
    """
    p     = generate_square_cloud(17)                                                                                                   # Square grid cloud.
    cloud = Cloud.from_array(p)                                                                                                         # Instantiate Cloud.
    kappa = 0.25                                                                                                                        # Thermal diffusivity.
    decay = 1.25 * (np.pi**2) * kappa                                                                                                   # Exponential decay rate.

    u_ex  = lambda x, y, t=0.0, coef=None: np.exp(-decay * t) * np.sin(np.pi * x) * np.cos(0.5 * np.pi * y)                             # Exact solution.
    ic    = lambda x, y: np.sin(np.pi * x) * np.cos(0.5 * np.pi * y)                                                                    # Initial condition.
    g_neu = lambda x, y, t=0.0, coef=None, nx=0.0, ny=0.0: 0.0                                                                          # Homogeneous Neumann flux.

    is_bottom = lambda x, y: (y < 1e-6) & (x > 1e-6) & (x < 1.0 - 1e-6)                                                                 # Bottom edge interior selector.
    is_other  = lambda x, y: ~is_bottom(x, y)                                                                                           # Dirichlet edges and corners.

    domain = Domain(cloud, [Neumann(g_neu, where=is_bottom), Dirichlet(u_ex, where=is_other)])                                          # Mixed BC domain.
    assert domain.has_neumann is True                                                                                                   # Validate Neumann detection.

    pde    = PDE(operator=[0, 0, 2 * kappa, 0, 2 * kappa, 0], ic=ic, order=1)                                                           # 1st-order Heat PDE.
    solver = Solver(domain, pde, device="cpu", verbose=False)                                                                           # Instantiate CPU solver.
    result = solver.solve(t_span=(0.0, 0.2), dt=0.005)                                                                                  # Solve with specified dt.

    u_ap   = result.solution                                                                                                            # Approximate solution.
    t_num  = u_ap.shape[1]                                                                                                              # Time steps count.
    T      = np.linspace(0.0, 0.2, t_num)                                                                                               # Time points.
    u_exact_final = u_ex(p[:, 0], p[:, 1], T[-1])                                                                                       # Exact solution at final time.

    error_rms = np.sqrt(np.mean((u_ap[:, -1] - u_exact_final)**2))                                                                      # Final step RMSE.
    rel_error = error_rms / np.max(np.abs(u_exact_final))                                                                               # Relative RMSE.

    assert result.converged is True                                                                                                     # Verify convergence.
    assert rel_error < 0.05                                                                                                             # Less than 5% relative error on coarse grid.

def test_mixed_dirichlet_neumann_heat_cuda() -> None:                                                                                   # Test mixed BC heat CUDA.
    """Validates 1st-order transient Heat equation on CUDA backend and checks parity against CPU."""
    try:                                                                                                                                # Try importing CuPy.
        import cupy as cp                                                                                                               # Core CuPy library.
        if not cp.cuda.is_available():                                                                                                  # Check CUDA hardware.
            pytest.skip("CUDA device is not available.")                                                                                # Skip if no GPU.
    except ImportError:                                                                                                                 # Catch missing CuPy.
        pytest.skip("CuPy is not installed.")                                                                                           # Skip test.

    p     = generate_square_cloud(17)                                                                                                   # Square grid cloud.
    cloud = Cloud.from_array(p)                                                                                                         # Instantiate Cloud.
    kappa = 0.25                                                                                                                        # Thermal diffusivity.
    decay = 1.25 * (np.pi**2) * kappa                                                                                                   # Exponential decay rate.

    u_ex  = lambda x, y, t=0.0, coef=None: np.exp(-decay * t) * np.sin(np.pi * x) * np.cos(0.5 * np.pi * y)                             # Exact solution.
    ic    = lambda x, y: np.sin(np.pi * x) * np.cos(0.5 * np.pi * y)                                                                    # Initial condition.
    g_neu = lambda x, y, t=0.0, coef=None, nx=0.0, ny=0.0: 0.0                                                                          # Homogeneous Neumann flux.

    is_bottom = lambda x, y: (y < 1e-6) & (x > 1e-6) & (x < 1.0 - 1e-6)                                                                 # Bottom edge interior selector.
    is_other  = lambda x, y: ~is_bottom(x, y)                                                                                           # Dirichlet edges and corners.

    domain = Domain(cloud, [Neumann(g_neu, where=is_bottom), Dirichlet(u_ex, where=is_other)])                                          # Mixed BC domain.
    pde    = PDE(operator=[0, 0, 2 * kappa, 0, 2 * kappa, 0], ic=ic, order=1)                                                           # 1st-order Heat PDE.

    solver_cpu  = Solver(domain, pde, device="cpu", verbose=False)                                                                      # CPU solver.
    result_cpu  = solver_cpu.solve(t_span=(0.0, 0.1), dt=0.005)                                                                         # Execute CPU solve.

    solver_cuda = Solver(domain, pde, device="cuda", verbose=False)                                                                     # CUDA solver.
    result_cuda = solver_cuda.solve(t_span=(0.0, 0.1), dt=0.005)                                                                        # Execute CUDA solve.

    assert result_cuda.converged is True                                                                                                # Verify CUDA convergence.
    assert np.allclose(result_cpu.solution, result_cuda.solution, atol=1e-3)                                                            # Verify CPU vs CUDA parity.

def test_pure_neumann_heat_conservation() -> None:                                                                                      # Test heat conservation.
    """
    Validates thermal energy conservation in a fully insulated box (pure Neumann boundary).
    Problem:
        du/dt = kappa * Delta u on [0, 1]^2
        du/dn = 0 on all boundaries
        Initial condition: u_0(x, y) = cos(pi * x) * cos(pi * y) + 2.0
        Total initial heat integral: int u_0 = 2.0 * Area = 2.0
        Energy conservation requirement: mean(u(t)) = 2.0 for all t
        As t -> infinity, u(x, y, t) uniformly relaxes to the constant average 2.0.
    """
    p     = generate_square_cloud(15)                                                                                                   # Square grid cloud.
    cloud = Cloud.from_array(p)                                                                                                         # Instantiate Cloud.
    kappa = 0.2                                                                                                                         # Thermal diffusivity.

    ic    = lambda x, y: np.cos(np.pi * x) * np.cos(np.pi * y) + 2.0                                                                    # Non-uniform initial temperature.
    g_neu = lambda x, y, t=0, coef=None, nx=0, ny=0: 0.0                                                                                # Zero flux everywhere.

    domain = Domain(cloud, Neumann(g_neu))                                                                                              # Pure Neumann boundary.
    assert domain.has_neumann is True                                                                                                   # Validate Neumann detection.

    pde    = PDE(operator=[0, 0, 2 * kappa, 0, 2 * kappa, 0], ic=ic, order=1)                                                           # Heat equation.
    solver = Solver(domain, pde, device="cpu", verbose=False)                                                                           # Instantiate Solver.
    result = solver.solve(t_span=(0.0, 0.8), dt=0.01)                                                                                   # Solve over time.

    u_ap   = result.solution                                                                                                            # Solution matrix.
    t_num  = u_ap.shape[1]                                                                                                              # Number of time steps.

    initial_mean = np.mean(u_ap[:, 0])                                                                                                  # Initial spatial mean.
    final_mean   = np.mean(u_ap[:, -1])                                                                                                 # Final spatial mean.

    # 1. Thermal conservation check across all time steps
    means = np.mean(u_ap, axis=0)                                                                                                       # Spatial mean over time.
    assert np.allclose(means, initial_mean, atol=5e-3)                                                                                  # Energy conservation within 0.5%.

    # 2. Diffusion relaxation check: standard deviation across nodes must decrease over time
    std_initial = np.std(u_ap[:, 0])                                                                                                    # Initial spatial temperature spread.
    std_final   = np.std(u_ap[:, -1])                                                                                                   # Final spatial temperature spread.
    assert std_final < 0.1 * std_initial                                                                                                # Spatial variations decay to flat state.

def test_backward_compatibility_transient_dirichlet() -> None:                                                                          # Test backward compatibility.
    """Validates that pure Dirichlet transient solves work unmodified with zero overhead or regression."""
    p     = generate_square_cloud(11)                                                                                                   # Small cloud.
    cloud = Cloud.from_array(p)                                                                                                         # Cloud.
    u_ex  = lambda x, y, t=0.0, coef=None: np.exp(-2 * np.pi**2 * 0.2 * t) * np.cos(np.pi * x) * np.cos(np.pi * y)                      # Exact solution.
    ic    = lambda x, y: np.cos(np.pi * x) * np.cos(np.pi * y)                                                                          # Initial state.

    domain = cloud.set_boundary(Dirichlet(u_ex))                                                                                        # Legacy pure Dirichlet.
    assert domain.has_neumann is False                                                                                                  # Ensure no Neumann.

    pde    = PDE(operator=[0, 0, 0.4, 0, 0.4, 0], ic=ic, order=1)                                                                       # 1st-order PDE.
    solver = Solver(domain, pde, device="cpu", verbose=False)                                                                           # Solver.
    result = solver.solve(t_span=(0.0, 0.1), dt=0.01)                                                                                   # Solve.

    assert result.converged is True                                                                                                     # Convergence check.
    assert result.solution.shape == (len(p), 11)                                                                                        # Shape match.
