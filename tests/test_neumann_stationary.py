"""
Test Neumann Stationary - Unit tests for Neumann and mixed BCs in Stationary PDE solvers

Overview:
    Validates normal vector estimation, directional derivative stencils for Neumann boundaries,
    mixed Dirichlet-Neumann and pure Neumann problems in stationary PDE solvers (CPU and CUDA).

Public API:
    generate_square_cloud                           Generates a square point cloud for testing.
    generate_disk_cloud                             Generates a disk point cloud for testing normal estimation.
    test_normal_estimation_square                  Validates normal estimation on a square domain.
    test_normal_estimation_disk                    Validates normal estimation on a circular domain.
    test_mixed_dirichlet_neumann_poisson_cpu        Validates mixed Dirichlet-Neumann Poisson problem on CPU.
    test_mixed_dirichlet_neumann_poisson_cuda       Validates mixed Dirichlet-Neumann Poisson problem on CUDA.
    test_pure_neumann_gauge_fixing                  Validates pure Neumann Poisson problem with gauge fixing.
    test_backward_compatibility_pure_dirichlet      Validates backward compatibility for pure Dirichlet.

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
from mGFD.spatial.normals import estimate_cloud_normals                                                                                 # Normal estimation routine.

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

def generate_disk_cloud(n_rad: int = 8, n_ang: int = 24) -> np.ndarray:                                                                 # Disk cloud generator.
    """Helper function to generate a circular disk point cloud with boundary at r=1."""
    points = [[0.0, 0.0, 0]]                                                                                                            # Center node.
    r_vals = np.linspace(0.15, 1.0, n_rad)                                                                                              # Radial layers.
    for i, r in enumerate(r_vals):                                                                                                      # Iterate radial steps.
        is_b = (i == len(r_vals) - 1)                                                                                                   # Check outer boundary layer.
        n_pts = int(np.round(n_ang * (r / 1.0)))                                                                                        # Nodes proportional to radius.
        n_pts = max(6, n_pts)                                                                                                           # Minimum 6 nodes per circle.
        angles = np.linspace(0, 2 * np.pi, n_pts, endpoint=False)                                                                       # Angular spacing.
        for theta in angles:                                                                                                            # Iterate angles.
            points.append([r * np.cos(theta), r * np.sin(theta), 1 if is_b else 0])                                                     # Append node with flag.
    return np.array(points, dtype=float)                                                                                                # Return disk cloud array.

def test_normal_estimation_square() -> None:                                                                                            # Test square normals.
    """Validates outward unit normal estimation on a square domain [0, 1]^2."""
    p = generate_square_cloud(15)                                                                                                       # Square point cloud.
    normals = estimate_cloud_normals(p, n_boundary_neighbors=4, n_interior_neighbors=6)                                                 # Estimate normals.

    assert normals.shape == (len(p), 2)                                                                                                 # Verify array shape.

    # Interior nodes must have zero normal
    inner = (p[:, 2] == 0)                                                                                                              # Interior mask.
    assert np.all(normals[inner] == 0.0)                                                                                                # Inner normals zero.

    # Boundary nodes must have unit length
    boun = (p[:, 2] == 1)                                                                                                               # Boundary mask.
    b_norms = np.linalg.norm(normals[boun], axis=1)                                                                                     # Compute magnitudes.
    assert np.allclose(b_norms, 1.0, atol=1e-3)                                                                                         # All unit length.

    # Check flat edge orientations (excluding corners)
    bottom = (p[:, 1] == 0) & (p[:, 0] > 0.1) & (p[:, 0] < 0.9)                                                                         # Bottom edge (y=0).
    top    = (p[:, 1] == 1) & (p[:, 0] > 0.1) & (p[:, 0] < 0.9)                                                                         # Top edge (y=1).
    left   = (p[:, 0] == 0) & (p[:, 1] > 0.1) & (p[:, 1] < 0.9)                                                                         # Left edge (x=0).
    right  = (p[:, 0] == 1) & (p[:, 1] > 0.1) & (p[:, 1] < 0.9)                                                                         # Right edge (x=1).

    assert np.allclose(normals[bottom], [0.0, -1.0], atol=0.15)                                                                         # Bottom outward normal.
    assert np.allclose(normals[top],    [0.0,  1.0], atol=0.15)                                                                         # Top outward normal.
    assert np.allclose(normals[left],   [-1.0, 0.0], atol=0.15)                                                                         # Left outward normal.
    assert np.allclose(normals[right],  [ 1.0, 0.0], atol=0.15)                                                                         # Right outward normal.

def test_normal_estimation_disk() -> None:                                                                                              # Test disk normals.
    """Validates outward unit normal estimation on a circular disk domain."""
    p = generate_disk_cloud(10, 32)                                                                                                     # Disk point cloud.
    normals = estimate_cloud_normals(p, n_boundary_neighbors=4, n_interior_neighbors=6)                                                 # Estimate normals.

    boun = (p[:, 2] == 1)                                                                                                               # Boundary mask.
    b_pts = p[boun, :2]                                                                                                                 # Boundary coordinates.
    expected_normals = b_pts / np.linalg.norm(b_pts, axis=1, keepdims=True)                                                             # Exact outward radial normal.

    dot_prods = np.sum(normals[boun] * expected_normals, axis=1)                                                                        # Directional cosine similarity.
    assert np.all(dot_prods > 0.95)                                                                                                     # Aligned outward normals.

def test_mixed_dirichlet_neumann_poisson_cpu() -> None:                                                                                 # Test mixed BC on CPU.
    """
    Validates stationary Poisson solver on CPU with mixed Dirichlet-Neumann boundary conditions.
    Problem:
        Delta u = 10 * exp(2x + y) on [0, 1]^2
        Exact solution: u_ex(x, y) = 2 * exp(2x + y)
        Neumann on bottom edge (y=0): n = (0, -1) -> du/dn = -u_y = -2 * exp(2x)
        Dirichlet on other edges (x=0, x=1, y=1): u = 2 * exp(2x + y)
    """
    p = generate_square_cloud(21)                                                                                                       # Square grid cloud.
    cloud = Cloud.from_array(p)                                                                                                         # Instantiate Cloud.

    u_ex   = lambda x, y: 2.0 * np.exp(2.0 * x + y)                                                                                     # Exact analytical solution.
    f_src  = lambda x, y: 10.0 * np.exp(2.0 * x + y)                                                                                    # Analytical Laplacian RHS.
    g_neu  = lambda x, y: -2.0 * np.exp(2.0 * x)                                                                                        # Bottom normal flux du/dn.

    # Selectors for mixed boundaries: corners where Dirichlet and Neumann meet belong to Dirichlet
    is_bottom = lambda x, y: (y < 1e-6) & (x > 1e-6) & (x < 1.0 - 1e-6)                                                                 # Bottom edge interior selector.
    is_other  = lambda x, y: ~is_bottom(x, y)                                                                                           # All remaining boundaries (including corners).

    bc_neumann   = Neumann(value=g_neu, where=is_bottom)                                                                                # Bottom Neumann condition.
    bc_dirichlet = Dirichlet(value=u_ex, where=is_other)                                                                                # Dirichlet condition for rest.

    domain = Domain(cloud, [bc_neumann, bc_dirichlet])                                                                                  # Mixed boundary domain.
    assert domain.has_neumann is True                                                                                                   # Validate Neumann detection.

    pde    = PDE(operator=[0, 0, 2, 0, 2, 0], source=f_src, order=0)                                                                    # Poisson PDE operator.
    solver = Solver(domain, pde, device="cpu", verbose=False)                                                                           # Instantiate CPU solver.
    result = solver.solve()                                                                                                             # Execute solver.

    u_ap      = result.solution                                                                                                         # Extracted solution.
    u_exact   = u_ex(p[:, 0], p[:, 1])                                                                                                  # Exact values at all nodes.
    error_rms = np.sqrt(np.mean((u_ap - u_exact)**2))                                                                                   # Root mean square error.

    assert result.converged is True                                                                                                     # Check convergence flag.
    assert error_rms < 0.08                                                                                                             # Assert accurate convergence (rel error < 0.2%).

def test_mixed_dirichlet_neumann_poisson_cuda() -> None:                                                                                # Test mixed BC on CUDA.
    """Validates stationary Poisson solver on CUDA backend with mixed Dirichlet-Neumann boundary conditions."""
    try:                                                                                                                                # Try importing CuPy.
        import cupy as cp                                                                                                               # Core CuPy library.
        if not cp.cuda.is_available():                                                                                                  # Check CUDA hardware.
            pytest.skip("CUDA device is not available.")                                                                                # Skip if no GPU.
    except ImportError:                                                                                                                 # Catch missing CuPy.
        pytest.skip("CuPy is not installed.")                                                                                           # Skip test.

    p = generate_square_cloud(21)                                                                                                       # Square grid cloud.
    cloud = Cloud.from_array(p)                                                                                                         # Instantiate Cloud.

    u_ex   = lambda x, y: 2.0 * np.exp(2.0 * x + y)                                                                                     # Exact solution.
    f_src  = lambda x, y: 10.0 * np.exp(2.0 * x + y)                                                                                    # Analytical Laplacian RHS.
    g_neu  = lambda x, y: -2.0 * np.exp(2.0 * x)                                                                                        # Bottom normal flux du/dn.

    is_bottom = lambda x, y: (y < 1e-6) & (x > 1e-6) & (x < 1.0 - 1e-6)                                                                 # Bottom boundary selector.
    is_other  = lambda x, y: ~is_bottom(x, y)                                                                                           # Remaining boundary selector.

    domain = Domain(cloud, [Neumann(g_neu, where=is_bottom), Dirichlet(u_ex, where=is_other)])                                          # Domain with mixed BCs.
    pde    = PDE(operator=[0, 0, 2, 0, 2, 0], source=f_src, order=0)                                                                    # Poisson PDE operator.

    solver_cpu  = Solver(domain, pde, device="cpu", verbose=False)                                                                      # CPU solver.
    result_cpu  = solver_cpu.solve()                                                                                                    # CPU result.

    solver_cuda = Solver(domain, pde, device="cuda", verbose=False)                                                                     # CUDA solver.
    result_cuda = solver_cuda.solve()                                                                                                   # CUDA result.

    assert result_cuda.converged is True                                                                                                # Check convergence.
    assert np.allclose(result_cpu.solution, result_cuda.solution, atol=1e-4)                                                            # CPU vs CUDA parity.
    u_exact   = u_ex(p[:, 0], p[:, 1])                                                                                                  # Exact values at all nodes.
    error_rms = np.sqrt(np.mean((result_cuda.solution - u_exact)**2))                                                                   # Root mean square error.
    assert error_rms < 0.08                                                                                                             # Assert accurate convergence.

def test_pure_neumann_gauge_fixing() -> None:                                                                                           # Test pure Neumann problem.
    """
    Validates pure Neumann stationary problem with automatic gauge fixing:
        Laplace u = 0 on [0, 1]^2
        Exact solution: u_ex(x, y) = x
        Normal fluxes:
            Left  (x=0): du/dn = -u_x = -1
            Right (x=1): du/dn =  u_x =  1
            Bottom (y=0), Top (y=1): du/dn = 0
        Pinned gauge: u(0, 0) = 0.0 -> exact constant C = 0.
    """
    p = generate_square_cloud(17)                                                                                                       # Square grid cloud.
    cloud = Cloud.from_array(p)                                                                                                         # Instantiate Cloud.

    def neumann_flux(x: np.ndarray, y: np.ndarray) -> np.ndarray:                                                                       # Flux function.
        flux = np.zeros_like(x)                                                                                                         # Initialize zero flux.
        left  = (x < 1e-6)                                                                                                              # Left boundary.
        right = (x > 1.0 - 1e-6)                                                                                                        # Right boundary.
        flux[left]  = -1.0                                                                                                              # Left du/dn = -1.
        flux[right] =  1.0                                                                                                              # Right du/dn = 1.
        return flux                                                                                                                     # Return flux array.

    bc_all_neumann = Neumann(value=neumann_flux)                                                                                        # Pure Neumann BC.
    domain = Domain(cloud, bc_all_neumann)                                                                                              # Pure Neumann domain.
    pde    = PDE(operator=[0, 0, 2, 0, 2, 0], source=0.0, order=0)                                                                      # Laplace PDE.

    solver = Solver(domain, pde, device="cpu", verbose=False)                                                                           # Instantiate solver.
    result = solver.solve()                                                                                                             # Solve pure Neumann problem.

    u_ap    = result.solution                                                                                                           # Computed solution.
    u_exact = p[:, 0]                                                                                                                   # Exact u(x, y) = x.

    # Gauge fixing pins u(p_0) = 0; verify error against u_ex = x
    error_rms = np.sqrt(np.mean((u_ap - u_exact)**2))                                                                                   # Compute RMS error.
    assert result.converged is True                                                                                                     # Convergence check.
    assert error_rms < 5e-2                                                                                                             # Accurate within tolerance.

def test_backward_compatibility_pure_dirichlet() -> None:                                                                               # Test backward compatibility.
    """Validates that existing pure Dirichlet code path remains 100% backward compatible."""
    p    = generate_square_cloud(15)                                                                                                    # Square grid cloud.
    phi  = lambda x, y: x + y                                                                                                           # Linear Dirichlet boundary.
    f    = 0.0                                                                                                                          # Zero Laplace source.

    cloud  = Cloud.from_array(p)                                                                                                        # Cloud object.
    domain = cloud.set_boundary(Dirichlet(phi))                                                                                         # Pure Dirichlet domain.
    assert domain.has_neumann is False                                                                                                  # Must be False.

    pde    = PDE(operator=[0, 0, 2, 0, 2, 0], source=f, order=0)                                                                        # Laplace equation.
    solver = Solver(domain, pde, device="cpu", verbose=False)                                                                           # CPU solver.
    result = solver.solve()                                                                                                             # Solve.

    u_ap    = result.solution                                                                                                           # Approximate solution.
    u_exact = p[:, 0] + p[:, 1]                                                                                                         # Exact solution.
    assert np.allclose(u_ap, u_exact, atol=1e-4)                                                                                        # Exact match for linear Laplace.
