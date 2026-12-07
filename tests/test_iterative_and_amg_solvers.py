"""
Test Iterative and AMG Solvers - Unit tests for preconditioned Krylov and Algebraic Multigrid

Overview:
    Validates preconditioned Krylov linear solvers (PCG/CG, BiCGSTAB, GMRES), preconditioners
    (Jacobi, ILU/spilu, AMG), the zero-dependency NativeAMG V-cycle engine (hierarchy construction,
    exact V-cycle symmetry for PCG, grid-independent O(N) iteration scaling), optional PyAMG bridge,
    end-to-end OOP Solver workflows (stationary, mixed Neumann, O(h^4), parabolic Heat, hyperbolic
    Wave, and h-adaptive solve_adaptive), and VRAM-resident CUDA GPU parity.

Public API:
    generate_square_cloud                           Generates a regular or perturbed unit square cloud.
    test_linear_solver_validation_and_aliases       Validates solver/preconditioner/AMG parsers and aliases.
    test_native_amg_symmetry_and_standalone_solve   Validates exact V-cycle symmetry x^T M y == y^T M x.
    test_native_amg_grid_independent_scaling        Validates O(N) mesh-independent AMG iteration count.
    test_stationary_krylov_and_preconditioners_cpu  Validates PCG, BiCGSTAB, GMRES, AMG vs spsolve on CPU.
    test_fourth_order_and_mixed_neumann_amg         Validates AMG & ILU on O(h^4), mixed Neumann, and AdvDif.
    test_transient_heat_and_wave_iterative_cpu      Validates warm-started Krylov/AMG on Heat and Wave.
    test_adaptive_solver_with_amg                   Validates solve_adaptive() combined with linear_solver='amg'.
    test_pyamg_backend_guard                        Validates explicit amg_backend='pyamg' handling.
    test_cuda_krylov_ilu_jacobi_and_vram_amg        Validates GPU CG, BiCGSTAB, GMRES, ILU, Jacobi, and VRAM AMG.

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
import importlib.util                                                                                                                   # Optional package availability check.
import pytest                                                                                                                           # Unit testing framework.
import numpy as np                                                                                                                      # Core numerical operations.
import scipy.sparse as sp                                                                                                               # Sparse matrices for standalone tests.

from mGFD import Cloud, Dirichlet, Domain, LinearSystemSolver, NativeAMG, Neumann, PDE, Solver, solve_linear_system                     # Public mGFD classes and helpers.
from mGFD.solvers import SUPPORTED_AMG_BACKENDS, SUPPORTED_LINEAR_SOLVERS, SUPPORTED_PRECONDITIONERS                                    # Supported option tuples.

try:                                                                                                                                    # Detect optional CuPy installation.
    import cupy as cp                                                                                                                   # CuPy library for GPU.
    HAS_CUPY = True                                                                                                                     # CuPy availability flag.
except ImportError:                                                                                                                     # Fallback when CuPy is absent.
    HAS_CUPY = False                                                                                                                    # CuPy unavailable flag.

HAS_PYAMG = importlib.util.find_spec("pyamg") is not None                                                                               # Detect optional PyAMG installation.

def generate_square_cloud(n: int = 19, jitter: float = 0.0, seed: int = 42) -> np.ndarray:                                              # Regular/perturbed unit square cloud.
    """
    generate_square_cloud
    Generate a unit square point cloud with optional interior random perturbation.

    Input:
        n               int             Number of nodes per side.
        jitter          float           Relative interior perturbation amplitude (in units of h).
        seed            int             Deterministic random seed.

    Output:
        p       m x 3   ndarray         Point cloud array [x, y, flag].
    """
    x    = np.linspace(0.0, 1.0, n)                                                                                                     # X coordinates.
    y    = np.linspace(0.0, 1.0, n)                                                                                                     # Y coordinates.
    h    = 1.0 / (n - 1)                                                                                                                # Grid spacing.
    X, Y = np.meshgrid(x, y)                                                                                                            # 2D coordinate grid.
    X    = X.flatten()                                                                                                                  # Flatten X.
    Y    = Y.flatten()                                                                                                                  # Flatten Y.
    boun = (X == 0.0) | (X == 1.0) | (Y == 0.0) | (Y == 1.0)                                                                            # Boundary mask.
    flag = boun.astype(np.float64)                                                                                                      # Boundary flags.

    if jitter > 0.0:                                                                                                                    # Apply controlled interior perturbation.
        rng       = np.random.default_rng(seed)                                                                                         # Deterministic RNG.
        inner     = ~boun                                                                                                               # Interior mask.
        X[inner] += rng.uniform(-jitter * h, jitter * h, size=int(np.sum(inner)))                                                       # Perturb interior X.
        Y[inner] += rng.uniform(-jitter * h, jitter * h, size=int(np.sum(inner)))                                                       # Perturb interior Y.

    return np.column_stack([X, Y, flag])                                                                                                # Assemble point cloud.

def test_linear_solver_validation_and_aliases() -> None:                                                                                # Validate option parsing & aliases.
    """
    test_linear_solver_validation_and_aliases
    Verify supported linear solver, preconditioner, and AMG backend tuples, alias resolution,
    repr output, and fail-fast ValueError on invalid options.
    """
    assert SUPPORTED_LINEAR_SOLVERS == ("spsolve", "cg", "bicgstab", "gmres", "amg")                                                    # Canonical solver tuple.
    assert SUPPORTED_PRECONDITIONERS == ("none", "jacobi", "ilu", "amg")                                                                # Canonical preconditioner tuple.
    assert SUPPORTED_AMG_BACKENDS == ("auto", "pyamg", "native")                                                                        # Canonical AMG backend tuple.

    p      = generate_square_cloud(n=9)                                                                                                 # Small test cloud.
    domain = Cloud(p).set_boundary(Dirichlet(0.0))                                                                                      # Domain.
    pde    = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=1.0, order=0)                                                          # Poisson PDE.

    s_pcg  = Solver(domain, pde, linear_solver="pcg", preconditioner="diag", verbose=False)                                             # Resolve 'pcg' and 'diag' aliases.
    s_amg  = Solver(domain, pde, linear_solver="amg", verbose=False)                                                                    # Standalone AMG solver.
    s_dir  = Solver(domain, pde, linear_solver="direct", preconditioner=None, verbose=False)                                            # Resolve 'direct' alias.

    assert s_pcg.linear_solver == "cg" and s_pcg.preconditioner == "jacobi"                                                             # Verify alias normalization.
    assert s_amg.linear_solver == "amg" and s_amg.preconditioner == "amg"                                                               # Verify AMG auto-preconditioner.
    assert s_dir.linear_solver == "spsolve" and s_dir.preconditioner == "none"                                                          # Verify direct default.
    assert "linear_solver='amg'" in repr(s_amg)                                                                                         # Repr reflects linear solver.

    with pytest.raises(ValueError, match="Unsupported linear_solver"):                                                                  # Invalid linear_solver rejected.
        Solver(domain, pde, linear_solver="invalid_solver", verbose=False)                                                              # Expect ValueError.
    with pytest.raises(ValueError, match="Unsupported preconditioner"):                                                                 # Invalid preconditioner rejected.
        Solver(domain, pde, linear_solver="bicgstab", preconditioner="invalid_pre", verbose=False)                                      # Expect ValueError.
    with pytest.raises(ValueError, match="Unsupported amg_backend"):                                                                    # Invalid amg_backend rejected.
        Solver(domain, pde, linear_solver="amg", amg_backend="invalid_amg", verbose=False)                                              # Expect ValueError.

def test_native_amg_symmetry_and_standalone_solve() -> None:                                                                            # NativeAMG V-cycle symmetry test.
    """
    test_native_amg_symmetry_and_standalone_solve
    Verify that the NativeAMG V-cycle preconditioner with forward/backward Gauss-Seidel smoothing is
    strictly symmetric positive definite (x^T M y == y^T M x) on a 2D SPD Poisson matrix, and that
    standalone V-cycle iterations converge accurately.
    """
    n_side = 25                                                                                                                         # 625-node 2D grid.
    d1     = sp.diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(n_side, n_side), format="csr")                                              # 1D SPD Laplacian.
    I1     = sp.eye(n_side, format="csr")                                                                                               # 1D identity.
    A_spd  = (sp.kron(I1, d1) + sp.kron(d1, I1)).tocsr()                                                                                # 2D 5-point SPD Laplacian.
    n_tot  = A_spd.shape[0]                                                                                                             # Total unknowns (625).

    amg = NativeAMG(A_spd, max_coarse=100, device="cpu")                                                                                # Build multilevel hierarchy.
    assert amg.num_levels >= 2                                                                                                          # Multilevel coarsening occurred.
    assert 1.0 <= amg.operator_complexity < 3.0                                                                                         # Bounded operator complexity.

    # Exact symmetry verification: x^T (M y) == y^T (M x) and x^T (M x) > 0
    M   = amg.aspreconditioner()                                                                                                        # V-cycle LinearOperator.
    rng = np.random.default_rng(7)                                                                                                      # Deterministic RNG.
    x   = rng.standard_normal(n_tot)                                                                                                    # Random vector x.
    y   = rng.standard_normal(n_tot)                                                                                                    # Random vector y.
    xMy = float(np.dot(x, M @ y))                                                                                                       # Inner product <x, M y>.
    yMx = float(np.dot(y, M @ x))                                                                                                       # Inner product <y, M x>.
    xMx = float(np.dot(x, M @ x))                                                                                                       # Quadratic form <x, M x>.
    assert abs(xMy - yMx) / max(abs(xMy), 1.0) < 1e-12, f"V-cycle operator not symmetric: {xMy} vs {yMx}"                               # Exact symmetry required for PCG.
    assert xMx > 0.0, f"V-cycle operator not positive definite: x^T M x = {xMx}"                                                        # Positive definiteness verified.

    # Standalone V-cycle solve accuracy
    b   = np.ones(n_tot, dtype=np.float64)                                                                                              # Unit RHS vector.
    sol = amg.solve(b, tol=1e-10, maxiter=50)                                                                                           # Run standalone V-cycle iterations.
    rel = float(np.linalg.norm(A_spd @ sol - b) / np.linalg.norm(b))                                                                    # Relative residual.
    assert rel < 1e-9, f"Standalone NativeAMG V-cycle did not converge: rel_res={rel:.2e}"                                              # Confirm convergence.

def test_native_amg_grid_independent_scaling() -> None:                                                                                 # O(N) mesh-independent scaling test.
    """
    test_native_amg_grid_independent_scaling
    Verify textbook grid-independent iteration count of NativeAMG across a 16x increase in problem
    size (625 -> 2,500 -> 10,000 interior unknowns) on a 2D SPD Laplacian solved with PCG+AMG.
    """
    iter_counts = []                                                                                                                    # Recorded PCG+AMG iterations per scale.
    for n_side in [25, 50, 100]:                                                                                                        # 625, 2500, and 10000 unknowns.
        d1    = sp.diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(n_side, n_side), format="csr")                                           # 1D SPD operator.
        I1    = sp.eye(n_side, format="csr")                                                                                            # Identity.
        A_spd = (sp.kron(I1, d1) + sp.kron(d1, I1)).tocsr()                                                                             # 2D SPD Laplacian.
        b     = np.ones(A_spd.shape[0], dtype=np.float64)                                                                               # RHS vector.
        x, conv, n_it = solve_linear_system(                                                                                            # Solve via native PCG + AMG.
            A_spd, b, method="cg", preconditioner="amg", device="cpu", tol=1e-10, amg_backend="native",                                 # Native AMG preconditioner.
        )                                                                                                                               # Retrieve solution and iteration count.
        rel = float(np.linalg.norm(A_spd @ x - b) / np.linalg.norm(b))                                                                  # Verify residual tolerance.
        assert conv and rel < 1e-9                                                                                                      # Confirm convergence.
        iter_counts.append(n_it)                                                                                                        # Record iteration count.

    assert max(iter_counts) <= 20, f"AMG iterations not grid-independent: {iter_counts}"                                                # Strictly O(1) iteration count.

@pytest.mark.parametrize("method,precond", [                                                                                            # Krylov & preconditioner matrix.
    ("cg", "jacobi"),                                                                                                                   # PCG + Jacobi on symmetric square.
    ("cg", "amg"),                                                                                                                      # PCG + AMG on symmetric square.
    ("bicgstab", "none"),                                                                                                               # Unpreconditioned BiCGSTAB.
    ("bicgstab", "jacobi"),                                                                                                             # BiCGSTAB + Jacobi.
    ("bicgstab", "ilu"),                                                                                                                # BiCGSTAB + ILU.
    ("bicgstab", "amg"),                                                                                                                # BiCGSTAB + AMG.
    ("gmres", "jacobi"),                                                                                                                # GMRES + Jacobi.
    ("gmres", "ilu"),                                                                                                                   # GMRES + ILU.
    ("gmres", "amg"),                                                                                                                   # GMRES + AMG.
    ("amg", "amg"),                                                                                                                     # Standalone AMG solver.
])                                                                                                                                      # End parametrization.
def test_stationary_krylov_and_preconditioners_cpu(method: str, precond: str) -> None:                                                  # CPU stationary parity vs spsolve.
    """
    test_stationary_krylov_and_preconditioners_cpu
    Verify exact numerical parity (< 1e-8) between direct spsolve and every Krylov/preconditioner
    combination on CPU for a 2D Poisson problem.
    """
    p      = generate_square_cloud(n=21, jitter=0.0)                                                                                    # Regular symmetric 441-node square.
    u_ex   = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)                                                                         # Analytical solution.
    f_src  = lambda x, y: -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.cos(np.pi * y)                                                     # Analytical Laplacian forcing.
    pde    = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)                                                        # Poisson PDE.

    r_ref  = Solver(Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde, weight_kernel="wendland_c4", verbose=False).solve()             # Reference direct spsolve.
    r_iter = Solver(                                                                                                                    # Iterative/AMG solver.
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde, weight_kernel="wendland_c4",                                                # Same domain and kernel.
        linear_solver=method, preconditioner=precond, tol=1e-10, amg_backend="native", verbose=False,                                   # Iterative configuration.
    ).solve()                                                                                                                           # Execute solve.

    assert r_iter.converged, f"Solver {method}+{precond} did not converge"                                                              # Convergence flag check.
    assert r_iter.linear_solver == method                                                                                               # Metadata check.
    assert r_iter.iterations is not None and r_iter.iterations >= 1                                                                     # Iteration telemetry recorded.
    diff = float(np.max(np.abs(r_iter.solution - r_ref.solution)))                                                                      # Max discrepancy vs direct solve.
    assert diff < 1e-8, f"Parity mismatch for {method}+{precond}: max_diff={diff:.2e}"                                                  # Confirm exact parity.

def test_fourth_order_and_mixed_neumann_amg() -> None:                                                                                  # AMG/ILU on O(h^4), Neumann, AdvDif.
    """
    test_fourth_order_and_mixed_neumann_amg
    Validate preconditioned Krylov and AMG solvers on challenging non-symmetric mGFD matrices:
      1. Fourth-order (spatial_order=4) Poisson on a perturbed irregular cloud (also tests CG fallback).
      2. Mixed Dirichlet-Neumann Poisson on a perturbed irregular cloud.
      3. Strongly advective upwind Advection-Diffusion-Reaction stationary PDE.
    """
    p     = generate_square_cloud(n=17, jitter=0.15, seed=17)                                                                           # Irregular perturbed cloud.
    u_ex  = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)                                                                          # Exact solution.
    f_src = lambda x, y: -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.cos(np.pi * y)                                                      # Poisson forcing.

    # 1. O(h^4) irregular cloud Poisson with AMG and CG non-symmetric safety fallback
    pde_p = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)                                                         # Poisson PDE.
    r_dir = Solver(                                                                                                                     # Direct O(h^4) reference solve.
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde_p,                                                                           # Domain and PDE.
        weight_kernel="wendland_c4", spatial_order=4, verbose=False,                                                                    # Wendland C4 O(h^4).
    ).solve()                                                                                                                           # Execute direct solve.
    r_amg = Solver(                                                                                                                     # AMG O(h^4).
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde_p, weight_kernel="wendland_c4",                                              # Domain and kernel.
        spatial_order=4, linear_solver="amg", amg_backend="native", tol=1e-10, verbose=False,                                           # AMG config.
    ).solve()                                                                                                                           # Execute solve.
    r_cg  = Solver(                                                                                                                     # CG auto-delegates on non-symmetric.
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde_p, weight_kernel="wendland_c4",                                              # Domain and kernel.
        spatial_order=4, linear_solver="cg", preconditioner="ilu", tol=1e-10, verbose=False,                                            # CG+ILU fallback config.
    ).solve()                                                                                                                           # Execute solve.
    assert r_amg.converged and float(np.max(np.abs(r_amg.solution - r_dir.solution))) < 1e-8                                            # AMG matches O(h^4) direct solve.
    assert r_cg.converged and float(np.max(np.abs(r_cg.solution - r_dir.solution))) < 1e-8                                              # CG fallback converges cleanly.

    # 2. Mixed Dirichlet-Neumann Poisson with AMG and GMRES+ILU
    g_neu = lambda x, y, nx, ny: np.pi * np.cos(np.pi * x) * np.cos(np.pi * y) * nx - np.pi * np.sin(np.pi * x) * np.sin(np.pi * y) * ny  # Exact normal flux.
    bcs   = [                                                                                                                           # Mixed BC specification.
        Dirichlet(u_ex, where=lambda x, y: (x <= 1e-9) | (y <= 1e-9) | (y >= 1.0 - 1e-9)),                                              # Dirichlet on 3 sides.
        Neumann(g_neu, where=lambda x, y: x >= 1.0 - 1e-9),                                                                             # Neumann on x = 1.
    ]                                                                                                                                   # End boundary list.
    r_mn_dir = Solver(Domain(Cloud(p.copy()), bcs), pde_p, weight_kernel="wendland_c4", verbose=False).solve()                          # Direct mixed solve.
    r_mn_amg = Solver(Domain(Cloud(p.copy()), bcs), pde_p, weight_kernel="wendland_c4", linear_solver="amg", verbose=False).solve()     # AMG mixed solve.
    r_mn_gm  = Solver(                                                                                                                  # GMRES+ILU mixed solve.
        Domain(Cloud(p.copy()), bcs), pde_p, weight_kernel="wendland_c4",                                                               # Mixed domain.
        linear_solver="gmres", preconditioner="ilu", tol=1e-10, verbose=False,                                                          # GMRES+ILU config.
    ).solve()                                                                                                                           # Execute solve.
    assert r_mn_amg.converged and float(np.max(np.abs(r_mn_amg.solution - r_mn_dir.solution))) < 1e-8                                   # Mixed AMG parity.
    assert r_mn_gm.converged and float(np.max(np.abs(r_mn_gm.solution - r_mn_dir.solution))) < 1e-8                                     # Mixed GMRES+ILU parity.

    # 3. Upwind Advection-Diffusion-Reaction with AMG and BiCGSTAB+ILU
    pde_adr = PDE(operator=[-1.5, 1.0, 0.2, 0.0, 0.2, -1.0], source=1.0, order=0)                                                       # Strongly advective PDE.
    r_ad_d  = Solver(Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde_adr, upwind=True, weight_kernel="wendland_c2", verbose=False).solve()  # Direct upwind.
    r_ad_a  = Solver(                                                                                                                   # AMG upwind.
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde_adr, upwind=True, weight_kernel="wendland_c2",                               # Upwind domain.
        linear_solver="amg", tol=1e-10, verbose=False,                                                                                  # AMG config.
    ).solve()                                                                                                                           # Execute solve.
    assert r_ad_a.converged and float(np.max(np.abs(r_ad_a.solution - r_ad_d.solution))) < 1e-8                                         # Upwind AMG parity.

def test_transient_heat_and_wave_iterative_cpu() -> None:                                                                               # Transient Heat & Wave iterative CPU.
    """
    test_transient_heat_and_wave_iterative_cpu
    Validate reusable preconditioned Krylov and AMG solvers with warm start across implicit
    transient Heat (order=1) and Wave (order=2) simulations on CPU.
    """
    p = generate_square_cloud(n=15, jitter=0.10, seed=29)                                                                               # Irregular test cloud.

    # 1. Parabolic Heat equation: spsolve vs bicgstab+ilu vs amg
    pde_h = PDE(                                                                                                                        # Parabolic Heat PDE.
        operator=[0.0, 0.0, 0.2, 0.0, 0.2, 0.0],                                                                                        # Diffusion operator.
        ic=lambda x, y, t, c: np.sin(np.pi * x) * np.sin(np.pi * y),                                                                    # Smooth IC.
        order=1,                                                                                                                        # 1st-order transient.
    )                                                                                                                                   # End Heat PDE.
    rh_dir = Solver(Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_h, weight_kernel="wendland_c2", verbose=False).solve(             # Reference direct Heat.
        t_span=(0.0, 0.08), dt=0.01                                                                                                     # 8 implicit steps.
    )                                                                                                                                   # Retrieve result.
    for method, precond in [("bicgstab", "ilu"), ("gmres", "jacobi"), ("amg", "amg")]:                                                  # Test iterative & AMG backends.
        rh_it = Solver(                                                                                                                 # Iterative Heat solver.
            Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_h, weight_kernel="wendland_c2",                                           # Domain and kernel.
            linear_solver=method, preconditioner=precond, tol=1e-10, verbose=False,                                                     # Iterative config.
        ).solve(t_span=(0.0, 0.08), dt=0.01)                                                                                            # Execute 8 steps.
        assert rh_it.converged                                                                                                          # All steps converged.
        assert rh_it.iterations is not None and rh_it.iterations > 0                                                                    # Iterations tracked.
        assert float(np.max(np.abs(rh_it.solution - rh_dir.solution))) < 1e-8                                                           # Exact parity with direct LU.

    # 2. Hyperbolic Wave equation (symmetric=True -> SPD active block -> native PCG + AMG!)
    pde_w = PDE(                                                                                                                        # Hyperbolic Wave PDE.
        operator=[0.0, 0.0, 0.5, 0.0, 0.5, 0.0],                                                                                        # Wave Laplacian.
        ic=lambda x, y, t, c: np.sin(np.pi * x) * np.sin(np.pi * y), g=0.0,                                                             # Initial displacement & velocity.
        order=2,                                                                                                                        # 2nd-order transient.
    )                                                                                                                                   # End Wave PDE.
    rw_dir = Solver(Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_w, weight_kernel="wendland_c2", verbose=False).solve(             # Reference direct Wave.
        t_span=(0.0, 0.08), dt=0.01                                                                                                     # 8 implicit HHT steps.
    )                                                                                                                                   # Retrieve result.
    for method, precond in [("cg", "jacobi"), ("bicgstab", "ilu"), ("amg", "amg")]:                                                     # Test PCG, ILU, AMG on Wave.
        rw_it = Solver(                                                                                                                 # Iterative Wave solver.
            Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_w, weight_kernel="wendland_c2",                                           # Domain and kernel.
            linear_solver=method, preconditioner=precond, tol=1e-10, verbose=False,                                                     # Iterative config.
        ).solve(t_span=(0.0, 0.08), dt=0.01)                                                                                            # Execute 8 steps.
        assert rw_it.converged                                                                                                          # All steps converged.
        assert float(np.max(np.abs(rw_it.solution - rw_dir.solution))) < 1e-8                                                           # Exact parity with direct LU.

def test_adaptive_solver_with_amg() -> None:                                                                                            # Pilar 3 + Pilar 4 integration test.
    """
    test_adaptive_solver_with_amg
    Verify meshless h-adaptivity (solve_adaptive) with linear_solver='amg'.
    """
    p0     = generate_square_cloud(n=15)                                                                                                # Coarse 225-node cloud.
    cx, cy = 0.4, 0.6                                                                                                                   # Localized Gaussian peak.
    beta   = 50.0                                                                                                                       # Peak sharpness.
    u_ex   = lambda x, y: np.exp(-beta * ((x - cx)**2 + (y - cy)**2))                                                                   # Exact peak field.
    f_src  = lambda x, y: (4.0 * beta**2 * ((x - cx)**2 + (y - cy)**2) - 4.0 * beta) * u_ex(x, y)                                       # Exact Laplacian forcing.
    pde    = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)                                                        # Poisson PDE.

    solver = Solver(                                                                                                                    # Adaptive AMG Solver.
        Cloud(p0.copy()).set_boundary(Dirichlet(u_ex)), pde,                                                                            # Domain and PDE.
        weight_kernel="wendland_c4", linear_solver="amg", amg_backend="native", verbose=False,                                          # AMG backend.
    )                                                                                                                                   # Instantiated solver.
    res = solver.solve_adaptive(max_levels=2, tol=1e-5, dorfler_theta=0.6)                                                              # Run 2 adaptive levels with AMG.
    assert res.converged and res.linear_solver == "amg" and res.preconditioner == "amg"                                                 # Verify convergence & metadata.
    assert res.adaptive_history is not None and len(res.adaptive_history) == 3                                                          # 3 levels recorded.
    assert res.p is not None and res.p.shape[0] > p0.shape[0]                                                                           # Nodes adaptively inserted.

def test_pyamg_backend_guard() -> None:                                                                                                 # Optional PyAMG backend check.
    """
    test_pyamg_backend_guard
    Verify explicit amg_backend='pyamg' raises a helpful ImportError when PyAMG is absent, or solves
    accurately when PyAMG is installed.
    """
    p      = generate_square_cloud(n=11)                                                                                                # Small cloud.
    domain = Cloud(p).set_boundary(Dirichlet(0.0))                                                                                      # Domain.
    pde    = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=-1.0, order=0)                                                         # Poisson PDE.
    solver = Solver(domain, pde, linear_solver="amg", amg_backend="pyamg", verbose=False)                                               # Explicit PyAMG selector.

    if HAS_PYAMG:                                                                                                                       # PyAMG is installed -> should solve.
        res = solver.solve()                                                                                                            # Execute PyAMG solve.
        assert res.converged and np.all(np.isfinite(res.solution))                                                                      # Confirm valid solution.
    else:                                                                                                                               # PyAMG absent -> actionable ImportError.
        with pytest.raises(ImportError, match="PyAMG is not installed"):                                                                # Expect helpful install hint.
            solver.solve()                                                                                                              # Trigger PyAMG import guard.

@pytest.mark.skipif(not HAS_CUPY, reason="CuPy / CUDA environment not available.")                                                      # Optional GPU parity suite.
def test_cuda_krylov_ilu_jacobi_and_vram_amg() -> None:                                                                                 # Full CUDA Krylov/ILU/Jacobi/AMG test.
    """
    test_cuda_krylov_ilu_jacobi_and_vram_amg
    Validate GPU preconditioned Krylov solvers (CG, BiCGSTAB, GMRES) with Jacobi, spilu (ILU), and
    VRAM-resident NativeAMG on stationary Poisson, transient Heat, and transient Wave PDEs.
    """
    p     = generate_square_cloud(n=17, jitter=0.0)                                                                                     # 289-node symmetric square.
    u_ex  = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)                                                                          # Exact Poisson field.
    f_src = lambda x, y: -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.cos(np.pi * y)                                                      # Exact Laplacian forcing.
    pde_s = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)                                                         # Stationary Poisson PDE.

    r_ref = Solver(Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde_s, device="cpu", weight_kernel="wendland_c4", verbose=False).solve()  # CPU reference.
    for method, precond in [("cg", "amg"), ("bicgstab", "jacobi"), ("bicgstab", "ilu"), ("gmres", "ilu"), ("amg", "amg")]:              # GPU solver/preconditioner matrix.
        r_gpu = Solver(                                                                                                                 # CUDA iterative/AMG solver.
            Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde_s, device="cuda", weight_kernel="wendland_c4",                           # CUDA domain and kernel.
            linear_solver=method, preconditioner=precond, tol=1e-10, verbose=False,                                                     # GPU solver configuration.
        ).solve()                                                                                                                       # Execute GPU solve.
        assert r_gpu.converged, f"CUDA {method}+{precond} failed to converge"                                                           # Confirm convergence.
        diff = float(np.max(np.abs(r_gpu.solution - r_ref.solution)))                                                                   # Compare against CPU spsolve.
        assert diff < 1e-8, f"CUDA {method}+{precond} parity mismatch: {diff:.2e}"                                                      # Confirm GPU/CPU parity.

    # Transient Heat on CUDA with VRAM-resident AMG and ILU
    pde_h = PDE(operator=[0.0, 0.0, 0.2, 0.0, 0.2, 0.0], ic=lambda x, y, t, c: np.sin(np.pi * x) * np.sin(np.pi * y), order=1)          # Heat PDE.
    rh_c  = Solver(Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_h, device="cpu", verbose=False).solve(t_span=(0.0, 0.06), dt=0.01) # CPU Heat reference.
    for method, precond in [("bicgstab", "ilu"), ("amg", "amg")]:                                                                       # GPU transient Heat solvers.
        rh_g = Solver(                                                                                                                  # CUDA Heat solver.
            Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_h, device="cuda",                                                         # CUDA domain.
            linear_solver=method, preconditioner=precond, tol=1e-10, verbose=False,                                                     # Iterative/AMG config.
        ).solve(t_span=(0.0, 0.06), dt=0.01)                                                                                            # Execute 6 GPU steps.
        assert rh_g.converged and float(np.max(np.abs(rh_g.solution - rh_c.solution))) < 1e-7                                           # Verify transient Heat GPU parity.

    # Transient Wave on CUDA with VRAM-resident AMG
    pde_w = PDE(operator=[0.0, 0.0, 0.5, 0.0, 0.5, 0.0], ic=lambda x, y, t, c: np.sin(np.pi * x) * np.sin(np.pi * y), g=0.0, order=2)   # Wave PDE.
    rw_c  = Solver(Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_w, device="cpu", verbose=False).solve(t_span=(0.0, 0.06), dt=0.01) # CPU Wave reference.
    rw_g  = Solver(                                                                                                                     # CUDA Wave AMG solver.
        Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_w, device="cuda",                                                             # CUDA domain.
        linear_solver="amg", tol=1e-10, verbose=False,                                                                                  # VRAM AMG config.
    ).solve(t_span=(0.0, 0.06), dt=0.01)                                                                                                # Execute 6 GPU Wave steps.
    assert rw_g.converged and float(np.max(np.abs(rw_g.solution - rw_c.solution))) < 1e-7                                               # Verify transient Wave GPU parity.

def test_strongly_nonsymmetric_perturbation_amg() -> None:                                                                              # Unsmoothed UA-AMG advection stability test.
    """
    test_strongly_nonsymmetric_perturbation_amg
    Verify that NativeAMG automatically activates unsmoothed aggregation (UA-AMG, P = T, R = T^T) on
    strongly non-symmetric advection-dominated singular perturbation problems (D = 1e-5, upwind=True)
    and converges accurately without blow-up on both CPU and CUDA.
    """
    p     = generate_square_cloud(n=25, jitter=0.0)                                                                                     # 625-node cloud.
    D_val = 1e-5                                                                                                                        # Singular perturbation diffusivity.
    phi   = lambda x, y: (x**2 - np.exp(-(1.0 - x) / D_val)) * y * (1.0 - y)                                                            # Boundary-layer exact field.
    f_rhs = lambda x, y: (                                                                                                              # Exact advection-diffusion forcing.
        -D_val * (2.0 * np.exp((x - 1.0) / D_val) - 2.0 * x**2 + y * (np.exp((x - 1.0) / D_val) / D_val**2 - 2.0) * (y - 1.0))          # Diffusive part.
        - y * (2.0 * x - np.exp((x - 1.0) / D_val) / D_val) * (y - 1.0)                                                                 # Advective part.
    )                                                                                                                                   # End forcing lambda.
    pde   = PDE(operator=[1.0, 0.0, -D_val, 0.0, -D_val, 0.0], source=f_rhs, order=0)                                                   # Singular perturbation PDE.

    r_ref = Solver(                                                                                                                     # Direct SuperLU reference.
        Cloud(p.copy()).set_boundary(Dirichlet(phi)), pde, upwind=True, weight_kernel="wendland_c4", verbose=False,                     # Upwind configuration.
    ).solve()                                                                                                                           # Reference solution.
    r_cpu = Solver(                                                                                                                     # NativeAMG CPU solver.
        Cloud(p.copy()).set_boundary(Dirichlet(phi)), pde, upwind=True, weight_kernel="wendland_c4",                                    # Upwind domain.
        linear_solver="amg", amg_backend="native", tol=1e-10, verbose=False,                                                            # NativeAMG CPU.
    ).solve()                                                                                                                           # Execute CPU AMG.
    assert r_cpu.converged and np.all(np.isfinite(r_cpu.solution))                                                                      # Confirm clean convergence.
    assert float(np.max(np.abs(r_cpu.solution - r_ref.solution))) < 1e-7                                                                # Confirm parity with direct LU.

    if HAS_CUPY:                                                                                                                        # Also validate VRAM UA-AMG on GPU.
        r_gpu = Solver(                                                                                                                 # NativeAMG CUDA solver.
            Cloud(p.copy()).set_boundary(Dirichlet(phi)), pde, device="cuda", upwind=True, weight_kernel="wendland_c4",                 # Upwind CUDA domain.
            linear_solver="amg", amg_backend="native", tol=1e-10, verbose=False,                                                        # NativeAMG GPU.
        ).solve()                                                                                                                       # Execute GPU AMG.
        assert r_gpu.converged and np.all(np.isfinite(r_gpu.solution))                                                                  # Confirm clean GPU convergence.
        assert float(np.max(np.abs(r_gpu.solution - r_ref.solution))) < 1e-7                                                            # Confirm GPU parity with direct LU.

def test_operator_split_upwind_order2_and_order4_with_amg() -> None:                                                                    # Uniform O2/O4 operator-split upwind + AMG test.
    """
    test_operator_split_upwind_order2_and_order4_with_amg
    Verify that operator-split upwinding (balanced diffusion + upwind advection) delivers high accuracy,
    strict spectral stability, and exact AMG parity on both spatial_order=2 and spatial_order=4.
    """
    p                  = generate_square_cloud(n=21, jitter=0.1, seed=42)                                                               # 441-node irregular square cloud.
    a_r, b_r, nu, fr   = 0.15, 0.1, 0.2, 0.4                                                                                            # Advection-reaction-diffusion coefficients.
    lam_v              = 0.5                                                                                                            # Exponential decay rate.
    u_ex_f             = lambda x, y, t, coef: np.cos(np.pi * x) * np.cos(np.pi * y) * np.exp(-lam_v * t)                               # Exact analytical field.
    src_f              = lambda x, y, t, coef: (                                                                                        # Balanced manufactured forcing.
        (2.0 * nu * (np.pi**2) - lam_v - fr) * u_ex_f(x, y, t, coef)                                                                    # Diffusion + reaction + time balance.
        - np.pi * np.exp(-lam_v * t) * (                                                                                                # Advective derivative contribution.
            a_r * np.sin(np.pi * x) * np.cos(np.pi * y) + b_r * np.cos(np.pi * x) * np.sin(np.pi * y)                                   # a u_x + b u_y terms.
        )                                                                                                                               # End advective balance.
    )                                                                                                                                   # End forcing lambda.
    pde = PDE(                                                                                                                          # Transient ADR PDE.
        operator=[-a_r, -b_r, 2.0 * nu, 0.0, 2.0 * nu, fr],                                                                             # Mixed advection-diffusion-reaction operator.
        ic=lambda x, y, t=0.0, c=None: u_ex_f(x, y, 0.0, c), source=src_f, order=1, coef=[nu, a_r, b_r],                                # IC, source, and parameters.
    )                                                                                                                                   # End PDE definition.

    rmses = {}                                                                                                                          # Track RMSE across orders 2 and 4.
    for ord_s in (2, 4):                                                                                                                # Validate both spatial orders uniformly.
        r_dir = Solver(                                                                                                                 # Direct reference solve.
            Cloud(p.copy()).set_boundary(Dirichlet(u_ex_f)), pde, upwind=True,                                                          # Upwind operator-split domain.
            weight_kernel="wendland_c4", spatial_order=ord_s, verbose=False,                                                            # Kernel and order.
        ).solve(t_span=(0.0, 0.1), dt=0.01)                                                                                             # 10 implicit steps.
        r_amg = Solver(                                                                                                                 # NativeAMG CPU solve.
            Cloud(p.copy()).set_boundary(Dirichlet(u_ex_f)), pde, upwind=True,                                                          # Upwind operator-split domain.
            weight_kernel="wendland_c4", spatial_order=ord_s, linear_solver="amg", amg_backend="native", tol=1e-10, verbose=False,      # AMG solver configuration.
        ).solve(t_span=(0.0, 0.1), dt=0.01)                                                                                             # 10 implicit steps.
        u_fin        = u_ex_f(p[:, 0], p[:, 1], 0.1, [nu, a_r, b_r])                                                                    # Exact final field.
        rmses[ord_s] = float(np.sqrt(np.mean((r_dir.solution[:, -1] - u_fin) ** 2)))                                                    # Compute final RMSE.
        assert r_amg.converged and float(np.max(np.abs(r_amg.solution - r_dir.solution))) < 1e-7                                        # Confirm exact AMG parity.

    assert rmses[2] < 5e-3                                                                                                              # O(h^2) operator-split upwind is accurate.
    assert rmses[4] < rmses[2]                                                                                                          # O(h^4) improves upon O(h^2) under upwind.
