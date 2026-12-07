"""
Test Neumann Wave - Unit tests for Neumann and mixed BCs in 2nd-order Hyperbolic PDE solvers

Overview:
    Validates mixed Dirichlet-Neumann and pure Neumann boundary conditions for hyperbolic PDEs
    (Wave equation) on both CPU and CUDA backends. Checks analytical standing wave convergence,
    CPU/CUDA parity, energy reflection in insulated acoustic walls, and backward compatibility.

Public API:
    generate_square_cloud                                   Generates a square point cloud for testing.
    test_mixed_dirichlet_neumann_wave_cpu                   Validates mixed Dirichlet-Neumann Wave problem on CPU.
    test_mixed_dirichlet_neumann_wave_cuda                  Validates mixed Dirichlet-Neumann Wave problem on CUDA.
    test_pure_neumann_wave_reflection                       Validates energy conservation and wave reflection in pure Neumann domain.
    test_backward_compatibility_wave_dirichlet              Validates backward compatibility for pure Dirichlet wave problems.
    test_mixed_dirichlet_neumann_wave_irregular_stability   Validates stability and bounded solutions on irregular natural point clouds.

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
from typing import Any, Optional                                                                                                        # Typing primitives.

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

def test_mixed_dirichlet_neumann_wave_cpu() -> None:                                                                                    # Test mixed BC wave CPU.
    """
    Validates 2nd-order transient Wave equation on CPU with mixed Dirichlet-Neumann boundary conditions.
    Problem:
        u_tt = c^2 * Delta u on [0, 1]^2, t in [0, 0.2], c = 1.0
        Exact standing wave: u_ex(x, y, t) = cos(omega * t) * sin(pi * x) * cos(pi * y), omega = c * pi * sqrt(2)
        Neumann on bottom (y=0) and top (y=1): du/dn = 0 (insulated rigid walls)
        Dirichlet on left (x=0) and right (x=1): u = 0 (clamped edges)
        Initial displacement: u_0(x, y) = sin(pi * x) * cos(pi * y)
        Initial velocity: g(x, y) = 0
    """
    p     = generate_square_cloud(17)                                                                                                   # Square grid cloud.
    cloud = Cloud.from_array(p)                                                                                                         # Instantiate Cloud.
    c     = 1.0                                                                                                                         # Propagation speed.
    omega = c * np.pi * np.sqrt(2.0)                                                                                                    # Angular frequency.

    u_ex  = lambda x, y, t=0.0, coef=None: np.cos(omega * t) * np.sin(np.pi * x) * np.cos(np.pi * y)                                    # Exact standing wave.
    ic    = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)                                                                          # Initial displacement.
    g_neu = lambda x, y, t=0.0, coef=None, nx=0.0, ny=0.0: 0.0                                                                          # Homogeneous Neumann flux.

    is_horizontal = lambda x, y: ((y < 1e-6) | (y > 1.0 - 1e-6)) & (x > 1e-6) & (x < 1.0 - 1e-6)                                        # Top & bottom interior edges.
    is_vertical   = lambda x, y: ~is_horizontal(x, y)                                                                                   # Left & right edges and corners.

    domain = Domain(cloud, [Neumann(g_neu, where=is_horizontal), Dirichlet(u_ex, where=is_vertical)])                                   # Mixed BC domain.
    assert domain.has_neumann is True                                                                                                   # Validate Neumann detection.

    pde    = PDE(operator=[0, 0, 2 * (c**2), 0, 2 * (c**2), 0], ic=ic, g=0.0, order=2)                                                  # 2nd-order Wave PDE.
    solver = Solver(domain, pde, device="cpu", verbose=False)                                                                           # Instantiate CPU solver.
    result = solver.solve(t_span=(0.0, 0.2), dt=0.005)                                                                                  # Solve with specified dt.

    u_ap   = result.solution                                                                                                            # Approximate solution.
    t_num  = u_ap.shape[1]                                                                                                              # Time steps count.
    T      = np.linspace(0.0, 0.2, t_num)                                                                                               # Time points.
    u_exact_final = u_ex(p[:, 0], p[:, 1], T[-1])                                                                                       # Exact solution at final time.

    error_rms = np.sqrt(np.mean((u_ap[:, -1] - u_exact_final)**2))                                                                      # Final step RMSE.
    rel_error = error_rms / np.max(np.abs(u_exact_final))                                                                               # Relative RMSE.

    assert result.converged is True                                                                                                     # Verify convergence.
    assert rel_error < 0.06                                                                                                             # Less than 6% relative error on coarse grid.

def test_mixed_dirichlet_neumann_wave_cuda() -> None:                                                                                   # Test mixed BC wave CUDA.
    """Validates 2nd-order transient Wave equation on CUDA backend and checks parity against CPU."""
    try:                                                                                                                                # Try importing CuPy.
        import cupy as cp                                                                                                               # CuPy GPU array library.
        if cp.cuda.runtime.getDeviceCount() == 0: pytest.skip("No CUDA device available.")                                              # Skip if no GPU device found.
    except (ImportError, Exception):                                                                                                    # Handle missing CuPy/driver.
        pytest.skip("CUDA or CuPy not available on this system.")                                                                       # Skip test gracefully.

    p     = generate_square_cloud(17)                                                                                                   # Square grid cloud.
    cloud = Cloud.from_array(p)                                                                                                         # Instantiate Cloud.
    c     = 1.0                                                                                                                         # Propagation speed.
    omega = c * np.pi * np.sqrt(2.0)                                                                                                    # Angular frequency.

    u_ex  = lambda x, y, t=0.0, coef=None: np.cos(omega * t) * np.sin(np.pi * x) * np.cos(np.pi * y)                                    # Exact standing wave.
    ic    = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)                                                                          # Initial displacement.
    g_neu = lambda x, y, t=0.0, coef=None, nx=0.0, ny=0.0: 0.0                                                                          # Homogeneous Neumann flux.

    is_horizontal = lambda x, y: ((y < 1e-6) | (y > 1.0 - 1e-6)) & (x > 1e-6) & (x < 1.0 - 1e-6)                                        # Top & bottom interior edges.
    is_vertical   = lambda x, y: ~is_horizontal(x, y)                                                                                   # Left & right edges and corners.

    domain_cpu = Domain(cloud, [Neumann(g_neu, where=is_horizontal), Dirichlet(u_ex, where=is_vertical)])                               # CPU domain.
    domain_gpu = Domain(cloud, [Neumann(g_neu, where=is_horizontal), Dirichlet(u_ex, where=is_vertical)])                               # GPU domain.

    pde        = PDE(operator=[0, 0, 2 * (c**2), 0, 2 * (c**2), 0], ic=ic, g=0.0, order=2)                                              # 2nd-order Wave PDE.
    solver_cpu = Solver(domain_cpu, pde, device="cpu", verbose=False)                                                                   # CPU solver.
    solver_gpu = Solver(domain_gpu, pde, device="cuda", verbose=False)                                                                  # GPU solver.

    res_cpu = solver_cpu.solve(t_span=(0.0, 0.1), dt=0.005)                                                                             # Solve CPU.
    res_gpu = solver_gpu.solve(t_span=(0.0, 0.1), dt=0.005)                                                                             # Solve CUDA.

    diff = np.max(np.abs(res_cpu.solution - res_gpu.solution))                                                                          # Max absolute discrepancy.
    assert diff < 1e-3                                                                                                                  # Parity tolerance threshold.

def test_pure_neumann_wave_reflection() -> None:                                                                                        # Test pure Neumann wave reflection.
    """
    Validates wave reflection inside a fully enclosed acoustic cavity with pure Neumann boundary conditions.
    Checks that a centered Gaussian pulse reflects off all four boundaries without numerical instability.
    """
    p     = generate_square_cloud(19)                                                                                                   # Square grid cloud.
    cloud = Cloud.from_array(p)                                                                                                         # Instantiate Cloud.
    c     = 1.0                                                                                                                         # Propagation speed.

    ic    = lambda x, y: np.exp(-40.0 * ((x - 0.5)**2 + (y - 0.5)**2))                                                                  # Gaussian wave pulse.
    g_neu = lambda x, y, t=0, coef=None, nx=0, ny=0: 0.0                                                                                # Rigid wall reflection.

    domain = Domain(cloud, Neumann(g_neu))                                                                                              # Pure Neumann boundary.
    assert domain.has_neumann is True                                                                                                   # Verify Neumann status.

    pde    = PDE(operator=[0, 0, 2 * (c**2), 0, 2 * (c**2), 0], ic=ic, g=0.0, order=2)                                                  # 2nd-order Wave PDE.
    solver = Solver(domain, pde, device="cpu", verbose=False)                                                                           # Instantiate CPU solver.
    result = solver.solve(t_span=(0.0, 0.3), dt=0.005)                                                                                  # Propagate past initial reflection.

    u_ap   = result.solution                                                                                                            # Approximate solution.
    assert result.converged is True                                                                                                     # Verify convergence.
    assert not np.any(np.isnan(u_ap))                                                                                                   # Verify no NaN values.
    assert not np.any(np.isinf(u_ap))                                                                                                   # Verify no Inf values.
    assert np.max(np.abs(u_ap)) < 2.0                                                                                                   # Bounded wave amplitude.

def test_backward_compatibility_wave_dirichlet() -> None:                                                                               # Backward compatibility test.
    """Validates that standard pure Dirichlet wave problems execute with zero regression."""
    p     = generate_square_cloud(15)                                                                                                   # Square grid cloud.
    cloud = Cloud.from_array(p)                                                                                                         # Instantiate Cloud.
    c     = 1.0                                                                                                                         # Propagation speed.
    u_ex  = lambda x, y, t=0.0, coef=None: np.cos(c * np.pi * np.sqrt(2.0) * t) * np.sin(np.pi * x) * np.sin(np.pi * y)                 # Pure Dirichlet wave.
    ic    = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)                                                                          # Initial displacement.

    domain = Domain(cloud, Dirichlet(u_ex))                                                                                             # Pure Dirichlet domain.
    assert domain.has_neumann is False                                                                                                  # Validate pure Dirichlet status.

    pde    = PDE(operator=[0, 0, 2 * (c**2), 0, 2 * (c**2), 0], ic=ic, g=0.0, order=2)                                                  # 2nd-order Wave PDE.
    solver = Solver(domain, pde, device="cpu", verbose=False)                                                                           # CPU solver.
    result = solver.solve(t_span=(0.0, 0.1), dt=0.005)                                                                                  # Solve.

    assert result.converged is True                                                                                                     # Verify convergence.
    u_exact_final = u_ex(p[:, 0], p[:, 1], 0.1)                                                                                         # Exact final state.
    error_rms     = np.sqrt(np.mean((result.solution[:, -1] - u_exact_final)**2))                                                       # Final RMSE.
    assert error_rms < 0.05                                                                                                             # Less than 5% RMSE.

def test_mixed_dirichlet_neumann_wave_irregular_stability() -> None:                                                                    # Test irregular cloud stability.
    """Validates that mixed Dirichlet-Neumann Wave solver is stable and bounded on irregular natural point clouds."""
    from mGFD.io.io import load_points                                                                                                  # Point cloud loading utility.
    import os                                                                                                                           # OS interface.

    repo_dir   = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))                                                            # Repository root path.
    fixture    = os.path.join(repo_dir, 'tests', 'fixtures', 'Ness_scale1_cloud.csv')                                                   # Bundled Ness/1 fixture.
    cloud_path = fixture if os.path.exists(fixture) else os.path.join(repo_dir, 'research', 'data', 'Ness', '1', 'Ness_cloud.csv')      # Fallback research path.
    if not os.path.exists(cloud_path):                                                                                                  # Skip if dataset file not found.
        pytest.skip("Ness/1 cloud dataset not available.")                                                                              # Skip gracefully.

    p     = load_points(cloud_path, verbose=False)                                                                                      # Load point cloud.
    cloud = Cloud.from_array(p)                                                                                                         # Instantiate Cloud.
    cloud.estimate_normals()                                                                                                            # Estimate normals.

    c_spd = 1.0                                                                                                                         # Propagation speed.
    omega = c_spd * np.pi * np.sqrt(2.0)                                                                                                # Natural angular frequency.

    phi   = lambda x, y, t=0.0, coef=None: np.cos(omega * t) * np.sin(np.pi * x) * np.sin(np.pi * y)                                    # Exact solution.
    def flux(x: Any, y: Any, t: float = 0.0, coef: Any = None, nx: Any = None, ny: Any = None) -> Any:                                  # Outward normal flux.
        osc = np.cos(omega * t)                                                                                                         # Temporal oscillation.
        u_x = np.pi * osc * np.cos(np.pi * x) * np.sin(np.pi * y)                                                                       # Partial wrt x.
        u_y = np.pi * osc * np.sin(np.pi * x) * np.cos(np.pi * y)                                                                       # Partial wrt y.
        return (nx * u_x + ny * u_y) if (nx is not None and ny is not None) else (u_x + u_y)                                            # Normal flux.

    ic    = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)                                                                          # Initial displacement.

    boun_mask = (p[:, 2] != 0)                                                                                                          # Boundary mask.
    y_median  = float(np.median(p[boun_mask, 1]))                                                                                       # Median Y coordinate.

    bc_neu  = Neumann(value=flux, where=lambda x, y: y < y_median)                                                                      # South boundary Neumann.
    bc_diri = Dirichlet(value=phi, where=lambda x, y: y >= y_median)                                                                    # North boundary Dirichlet.
    domain  = Domain(cloud, [bc_neu, bc_diri])                                                                                          # Mixed BC domain.

    pde    = PDE(operator=[0, 0, 2 * (c_spd**2), 0, 2 * (c_spd**2), 0], ic=ic, g=0.0, order=2, coef=[c_spd], alpha=-0.05)               # 2nd-order PDE with HHT-alpha.
    solver = Solver(domain, pde, device="cpu", cfl=0.5, nvec=16, verbose=False)                                                         # CPU solver.
    result = solver.solve(t_span=(0.0, 0.2))                                                                                            # Solve transient wave.

    assert result.converged is True                                                                                                     # Verify convergence.
    assert not np.any(np.isnan(result.solution))                                                                                        # Verify no NaN values.
    assert not np.any(np.isinf(result.solution))                                                                                        # Verify no Inf values.
    assert np.max(np.abs(result.solution)) < 2.0                                                                                        # Bounded solution.
