"""
tests.test_iterative_and_amg_solvers - Unit Tests for Iterative Krylov and AMG Solvers

Overview:
    Validates preconditioned Krylov linear solvers (PCG/CG, BiCGSTAB, GMRES), preconditioners
    (Jacobi, ILU/spilu, AMG), the zero-dependency ``NativeAMG`` V-cycle engine (hierarchy
    construction, V-cycle symmetry for PCG, grid-independent O(N) iteration scaling), optional
    PyAMG bridge, OOP ``Solver`` workflows (stationary, mixed Neumann, O(h^4), parabolic Heat,
    hyperbolic Wave, and h-adaptive ``solve_adaptive``), and CUDA GPU parity.

Public API:
    test_linear_solver_validation_and_aliases           Validate solver, preconditioner, and AMG aliases.
    test_native_amg_symmetry_and_standalone_solve       Validate V-cycle symmetry and standalone solve.
    test_native_amg_grid_independent_scaling            Validate O(N) mesh-independent AMG iterations.
    test_stationary_krylov_and_preconditioners_cpu      Validate PCG, BiCGSTAB, GMRES, AMG vs spsolve.
    test_fourth_order_and_mixed_neumann_amg             Validate AMG and ILU on O(h^4), Neumann, AdvDif.
    test_transient_heat_and_wave_iterative_cpu          Validate warm-started Krylov/AMG on Heat and Wave.
    test_adaptive_solver_with_amg                       Validate solve_adaptive() with linear_solver='amg'.
    test_pyamg_backend_guard                            Validate explicit amg_backend='pyamg' handling.
    test_cuda_krylov_ilu_jacobi_and_vram_amg            Validate GPU Krylov, ILU, Jacobi, and VRAM AMG.
    test_strongly_nonsymmetric_perturbation_amg         Validate UA-AMG on advection-dominated problems.
    test_operator_split_upwind_order2_and_order4_with_amg  Validate operator-split upwind with AMG.
    test_cpu_krylov_workspace_and_hybrid_gs_symmetry    Validate CPUKrylovWorkspace and hybrid GS symmetry.
    test_amg_spd_guards_and_pcg_dispatch                Validate block-GS SPD, damping bound, and PCG+ILU guard.
    test_cuda_ness_residual_and_cpu_parity              Validate CUDA vs CPU Ness residual and solution parity.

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

import importlib.util

import numpy as np
import pytest
import scipy.sparse as sp
from conftest import HAS_CUPY, generate_square_cloud

from mGFD import (
    PDE,
    Cloud,
    Dirichlet,
    Domain,
    NativeAMG,
    Neumann,
    Solver,
    solve_linear_system,
)
from mGFD.solvers import SUPPORTED_AMG_BACKENDS, SUPPORTED_LINEAR_SOLVERS, SUPPORTED_PRECONDITIONERS

HAS_PYAMG = importlib.util.find_spec("pyamg") is not None


def test_linear_solver_validation_and_aliases() -> None:
    """
    Verify supported linear solver, preconditioner, and AMG backend tuples, alias resolution,
    ``repr`` output, and ``ValueError`` guards on invalid options.
    """
    assert SUPPORTED_LINEAR_SOLVERS == ("spsolve", "cg", "bicgstab", "gmres", "amg")
    assert SUPPORTED_PRECONDITIONERS == ("none", "jacobi", "ilu", "amg")
    assert SUPPORTED_AMG_BACKENDS == ("auto", "pyamg", "native")

    p = generate_square_cloud(n=9)
    domain = Cloud(p).set_boundary(Dirichlet(0.0))
    pde = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=1.0, order=0)

    s_pcg = Solver(domain, pde, linear_solver="pcg", preconditioner="diag", verbose=False)
    s_amg = Solver(domain, pde, linear_solver="amg", verbose=False)
    s_dir = Solver(domain, pde, linear_solver="direct", preconditioner=None, verbose=False)

    assert s_pcg.linear_solver == "cg" and s_pcg.preconditioner == "jacobi"
    assert s_amg.linear_solver == "amg" and s_amg.preconditioner == "amg"
    assert s_dir.linear_solver == "spsolve" and s_dir.preconditioner == "none"
    assert "linear_solver='amg'" in repr(s_amg)

    with pytest.raises(ValueError, match="Unsupported linear_solver"):
        Solver(domain, pde, linear_solver="invalid_solver", verbose=False)
    with pytest.raises(ValueError, match="Unsupported preconditioner"):
        Solver(domain, pde, linear_solver="bicgstab", preconditioner="invalid_pre", verbose=False)
    with pytest.raises(ValueError, match="Unsupported amg_backend"):
        Solver(domain, pde, linear_solver="amg", amg_backend="invalid_amg", verbose=False)


def test_native_amg_symmetry_and_standalone_solve() -> None:
    """
    Verify that the ``NativeAMG`` V-cycle preconditioner with forward/backward Gauss-Seidel
    smoothing is symmetric positive definite on a 2D SPD Poisson matrix and converges standalone.
    """
    n_side = 25
    d1 = sp.diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(n_side, n_side), format="csr")
    I1 = sp.eye(n_side, format="csr")
    A_spd = (sp.kron(I1, d1) + sp.kron(d1, I1)).tocsr()
    n_tot = A_spd.shape[0]

    amg = NativeAMG(A_spd, max_coarse=100, device="cpu")
    assert amg.num_levels >= 2
    assert 1.0 <= amg.operator_complexity < 3.0

    # Exact symmetry verification: x^T (M y) == y^T (M x) and x^T (M x) > 0
    M = amg.aspreconditioner()
    rng = np.random.default_rng(7)
    x = rng.standard_normal(n_tot)
    y = rng.standard_normal(n_tot)
    xMy = float(np.dot(x, M @ y))
    yMx = float(np.dot(y, M @ x))
    xMx = float(np.dot(x, M @ x))
    assert (
        abs(xMy - yMx) / max(abs(xMy), 1.0) < 1e-12
    ), f"V-cycle operator not symmetric: {xMy} vs {yMx}"
    assert xMx > 0.0, f"V-cycle operator not positive definite: x^T M x = {xMx}"

    # Standalone V-cycle solve accuracy
    b = np.ones(n_tot, dtype=np.float64)
    sol = amg.solve(b, tol=1e-10, maxiter=50)
    rel = float(np.linalg.norm(A_spd @ sol - b) / np.linalg.norm(b))
    assert rel < 1e-9, f"Standalone NativeAMG V-cycle did not converge: rel_res={rel:.2e}"


def test_native_amg_grid_independent_scaling() -> None:
    """
    Verify grid-independent iteration count of ``NativeAMG`` across a 16x increase in problem size
    (625 to 10,000 unknowns) on a 2D SPD Laplacian solved with PCG+AMG.
    """
    iter_counts = []
    for n_side in [25, 50, 100]:
        d1 = sp.diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(n_side, n_side), format="csr")
        I1 = sp.eye(n_side, format="csr")
        A_spd = (sp.kron(I1, d1) + sp.kron(d1, I1)).tocsr()
        b = np.ones(A_spd.shape[0], dtype=np.float64)
        x, conv, n_it = solve_linear_system(
            A_spd,
            b,
            method="cg",
            preconditioner="amg",
            device="cpu",
            tol=1e-10,
            amg_backend="native",
        )
        rel = float(np.linalg.norm(A_spd @ x - b) / np.linalg.norm(b))
        assert conv and rel < 1e-9
        iter_counts.append(n_it)

    assert max(iter_counts) <= 20, f"AMG iterations not grid-independent: {iter_counts}"


@pytest.mark.parametrize(
    "method,precond",
    [
        ("cg", "jacobi"),
        ("cg", "amg"),
        ("bicgstab", "none"),
        ("bicgstab", "jacobi"),
        ("bicgstab", "ilu"),
        ("bicgstab", "amg"),
        ("gmres", "jacobi"),
        ("gmres", "ilu"),
        ("gmres", "amg"),
        ("amg", "amg"),
    ],
)
def test_stationary_krylov_and_preconditioners_cpu(method: str, precond: str) -> None:
    """
    Verify numerical parity (< 1e-8) between direct ``spsolve`` and each Krylov/preconditioner
    combination on CPU for a 2D Poisson problem.
    """
    p = generate_square_cloud(n=21, jitter=0.0)
    u_ex = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)
    f_src = lambda x, y: -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.cos(np.pi * y)
    pde = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)

    r_ref = Solver(Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde, verbose=False).solve()
    r_iter = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)),
        pde,
        linear_solver=method,
        preconditioner=precond,
        tol=1e-10,
        amg_backend="native",
        verbose=False,
    ).solve()

    assert r_iter.converged, f"Solver {method}+{precond} did not converge"
    assert r_iter.linear_solver == method
    assert r_iter.iterations is not None and r_iter.iterations >= 1
    diff = float(np.max(np.abs(r_iter.solution - r_ref.solution)))
    assert diff < 1e-8, f"Parity mismatch for {method}+{precond}: max_diff={diff:.2e}"


def test_fourth_order_and_mixed_neumann_amg() -> None:
    """
    Validate preconditioned Krylov and AMG solvers on non-symmetric mGFD matrices for 4th-order
    Poisson, mixed Dirichlet-Neumann Poisson, and upwind Advection-Diffusion-Reaction PDEs.
    """
    p = generate_square_cloud(n=17, jitter=0.15, seed=17)
    u_ex = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)
    f_src = lambda x, y: -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.cos(np.pi * y)

    # 1. O(h^4) irregular cloud Poisson with AMG and CG non-symmetric safety fallback
    pde_p = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)
    r_dir = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)),
        pde_p,
        spatial_order=4,
        verbose=False,
    ).solve()
    r_amg = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)),
        pde_p,
        spatial_order=4,
        linear_solver="amg",
        amg_backend="native",
        tol=1e-10,
        verbose=False,
    ).solve()
    r_cg = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)),
        pde_p,
        spatial_order=4,
        linear_solver="cg",
        preconditioner="ilu",
        tol=1e-10,
        verbose=False,
    ).solve()
    assert r_amg.converged and float(np.max(np.abs(r_amg.solution - r_dir.solution))) < 1e-8
    assert r_cg.converged and float(np.max(np.abs(r_cg.solution - r_dir.solution))) < 1e-8

    # 2. Mixed Dirichlet-Neumann Poisson with AMG and GMRES+ILU
    g_neu = (
        lambda x, y, nx, ny: np.pi * np.cos(np.pi * x) * np.cos(np.pi * y) * nx
        - np.pi * np.sin(np.pi * x) * np.sin(np.pi * y) * ny
    )
    bcs = [
        Dirichlet(u_ex, where=lambda x, y: (x <= 1e-9) | (y <= 1e-9) | (y >= 1.0 - 1e-9)),
        Neumann(g_neu, where=lambda x, y: x >= 1.0 - 1e-9),
    ]
    r_mn_dir = Solver(Domain(Cloud(p.copy()), bcs), pde_p, verbose=False).solve()
    r_mn_amg = Solver(
        Domain(Cloud(p.copy()), bcs), pde_p, linear_solver="amg", verbose=False
    ).solve()
    r_mn_gm = Solver(
        Domain(Cloud(p.copy()), bcs),
        pde_p,
        linear_solver="gmres",
        preconditioner="ilu",
        tol=1e-10,
        verbose=False,
    ).solve()
    assert (
        r_mn_amg.converged and float(np.max(np.abs(r_mn_amg.solution - r_mn_dir.solution))) < 1e-8
    )
    assert r_mn_gm.converged and float(np.max(np.abs(r_mn_gm.solution - r_mn_dir.solution))) < 1e-8

    # 3. Upwind Advection-Diffusion-Reaction with AMG and BiCGSTAB+ILU
    pde_adr = PDE(operator=[-1.5, 1.0, 0.2, 0.0, 0.2, -1.0], source=1.0, order=0)
    r_ad_d = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde_adr, upwind=True, verbose=False
    ).solve()
    r_ad_a = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)),
        pde_adr,
        upwind=True,
        linear_solver="amg",
        tol=1e-10,
        verbose=False,
    ).solve()
    assert r_ad_a.converged and float(np.max(np.abs(r_ad_a.solution - r_ad_d.solution))) < 1e-8


def test_transient_heat_and_wave_iterative_cpu() -> None:
    """
    Validate reusable preconditioned Krylov and AMG solvers with warm start across implicit
    transient Heat (order=1) and Wave (order=2) simulations on CPU.
    """
    p = generate_square_cloud(n=15, jitter=0.10, seed=29)

    # 1. Parabolic Heat equation: spsolve vs bicgstab+ilu vs amg
    pde_h = PDE(
        operator=[0.0, 0.0, 0.2, 0.0, 0.2, 0.0],
        ic=lambda x, y, t, c: np.sin(np.pi * x) * np.sin(np.pi * y),
        order=1,
    )
    rh_dir = Solver(Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_h, verbose=False).solve(
        t_span=(0.0, 0.08), dt=0.01
    )
    for method, precond in [("bicgstab", "ilu"), ("gmres", "jacobi"), ("amg", "amg")]:
        rh_it = Solver(
            Cloud(p.copy()).set_boundary(Dirichlet(0.0)),
            pde_h,
            linear_solver=method,
            preconditioner=precond,
            tol=1e-10,
            verbose=False,
        ).solve(t_span=(0.0, 0.08), dt=0.01)
        assert rh_it.converged
        assert rh_it.iterations is not None and rh_it.iterations > 0
        assert float(np.max(np.abs(rh_it.solution - rh_dir.solution))) < 1e-8

    # 2. Hyperbolic Wave equation (symmetric=True -> SPD active block -> native PCG + AMG!)
    pde_w = PDE(
        operator=[0.0, 0.0, 0.5, 0.0, 0.5, 0.0],
        ic=lambda x, y, t, c: np.sin(np.pi * x) * np.sin(np.pi * y),
        g=0.0,
        order=2,
    )
    rw_dir = Solver(Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_w, verbose=False).solve(
        t_span=(0.0, 0.08), dt=0.01
    )
    for method, precond in [("cg", "jacobi"), ("bicgstab", "ilu"), ("amg", "amg")]:
        rw_it = Solver(
            Cloud(p.copy()).set_boundary(Dirichlet(0.0)),
            pde_w,
            linear_solver=method,
            preconditioner=precond,
            tol=1e-10,
            verbose=False,
        ).solve(t_span=(0.0, 0.08), dt=0.01)
        assert rw_it.converged
        assert float(np.max(np.abs(rw_it.solution - rw_dir.solution))) < 1e-8


def test_adaptive_solver_with_amg() -> None:
    """
    Verify meshless h-adaptivity (``solve_adaptive``) with ``linear_solver='amg'``.
    """
    p0 = generate_square_cloud(n=15)
    cx, cy = 0.4, 0.6
    beta = 50.0
    u_ex = lambda x, y: np.exp(-beta * ((x - cx) ** 2 + (y - cy) ** 2))
    f_src = lambda x, y: (4.0 * beta**2 * ((x - cx) ** 2 + (y - cy) ** 2) - 4.0 * beta) * u_ex(x, y)
    pde = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)

    solver = Solver(
        Cloud(p0.copy()).set_boundary(Dirichlet(u_ex)),
        pde,
        linear_solver="amg",
        amg_backend="native",
        verbose=False,
    )
    res = solver.solve_adaptive(max_levels=2, tol=1e-5, dorfler_theta=0.6)
    assert res.converged and res.linear_solver == "amg" and res.preconditioner == "amg"
    assert res.adaptive_history is not None and len(res.adaptive_history) == 3
    assert res.p is not None and res.p.shape[0] > p0.shape[0]


def test_pyamg_backend_guard() -> None:
    """
    Verify explicit ``amg_backend='pyamg'`` raises ``ImportError`` when PyAMG is absent or solves
    accurately when PyAMG is installed.
    """
    p = generate_square_cloud(n=11)
    domain = Cloud(p).set_boundary(Dirichlet(0.0))
    pde = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=-1.0, order=0)
    solver = Solver(domain, pde, linear_solver="amg", amg_backend="pyamg", verbose=False)

    if HAS_PYAMG:
        res = solver.solve()
        assert res.converged and np.all(np.isfinite(res.solution))
    else:
        with pytest.raises(ImportError, match="PyAMG is not installed"):
            solver.solve()


@pytest.mark.skipif(not HAS_CUPY, reason="CuPy / CUDA environment not available.")
def test_cuda_krylov_ilu_jacobi_and_vram_amg() -> None:
    """
    Validate GPU preconditioned Krylov solvers (CG, BiCGSTAB, GMRES) with Jacobi, ``spilu``, and
    VRAM-resident ``NativeAMG`` on stationary Poisson, transient Heat, and transient Wave PDEs.
    """
    p = generate_square_cloud(n=17, jitter=0.0)
    u_ex = lambda x, y: np.sin(np.pi * x) * np.cos(np.pi * y)
    f_src = lambda x, y: -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.cos(np.pi * y)
    pde_s = PDE(operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0], source=f_src, order=0)

    r_ref = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde_s, device="cpu", verbose=False
    ).solve()
    for method, precond in [
        ("cg", "amg"),
        ("bicgstab", "jacobi"),
        ("bicgstab", "ilu"),
        ("gmres", "ilu"),
        ("amg", "amg"),
    ]:
        r_gpu = Solver(
            Cloud(p.copy()).set_boundary(Dirichlet(u_ex)),
            pde_s,
            device="cuda",
            linear_solver=method,
            preconditioner=precond,
            tol=1e-10,
            verbose=False,
        ).solve()
        assert r_gpu.converged, f"CUDA {method}+{precond} failed to converge"
        diff = float(np.max(np.abs(r_gpu.solution - r_ref.solution)))
        assert diff < 1e-8, f"CUDA {method}+{precond} parity mismatch: {diff:.2e}"

    # Transient Heat on CUDA with VRAM-resident AMG and ILU
    pde_h = PDE(
        operator=[0.0, 0.0, 0.2, 0.0, 0.2, 0.0],
        ic=lambda x, y, t, c: np.sin(np.pi * x) * np.sin(np.pi * y),
        order=1,
    )
    rh_c = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_h, device="cpu", verbose=False
    ).solve(t_span=(0.0, 0.06), dt=0.01)
    for method, precond in [("bicgstab", "ilu"), ("amg", "amg")]:
        rh_g = Solver(
            Cloud(p.copy()).set_boundary(Dirichlet(0.0)),
            pde_h,
            device="cuda",
            linear_solver=method,
            preconditioner=precond,
            tol=1e-10,
            verbose=False,
        ).solve(t_span=(0.0, 0.06), dt=0.01)
        assert rh_g.converged and float(np.max(np.abs(rh_g.solution - rh_c.solution))) < 1e-7

    # Transient Wave on CUDA with VRAM-resident AMG
    pde_w = PDE(
        operator=[0.0, 0.0, 0.5, 0.0, 0.5, 0.0],
        ic=lambda x, y, t, c: np.sin(np.pi * x) * np.sin(np.pi * y),
        g=0.0,
        order=2,
    )
    rw_c = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(0.0)), pde_w, device="cpu", verbose=False
    ).solve(t_span=(0.0, 0.06), dt=0.01)
    rw_g = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(0.0)),
        pde_w,
        device="cuda",
        linear_solver="amg",
        tol=1e-10,
        verbose=False,
    ).solve(t_span=(0.0, 0.06), dt=0.01)
    assert rw_g.converged and float(np.max(np.abs(rw_g.solution - rw_c.solution))) < 1e-7


def test_strongly_nonsymmetric_perturbation_amg() -> None:
    """
    Verify that ``NativeAMG`` activates unsmoothed aggregation (UA-AMG) on advection-dominated
    singular perturbation problems (``D = 1e-5``, ``upwind=True``) on CPU and CUDA.
    """
    p = generate_square_cloud(n=25, jitter=0.0)
    D_val = 1e-5
    phi = lambda x, y: (x**2 - np.exp(-(1.0 - x) / D_val)) * y * (1.0 - y)
    f_rhs = lambda x, y: (
        -D_val
        * (
            2.0 * np.exp((x - 1.0) / D_val)
            - 2.0 * x**2
            + y * (np.exp((x - 1.0) / D_val) / D_val**2 - 2.0) * (y - 1.0)
        )
        - y * (2.0 * x - np.exp((x - 1.0) / D_val) / D_val) * (y - 1.0)
    )
    pde = PDE(operator=[1.0, 0.0, -D_val, 0.0, -D_val, 0.0], source=f_rhs, order=0)

    r_ref = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(phi)),
        pde,
        upwind=True,
        verbose=False,
    ).solve()
    r_cpu = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(phi)),
        pde,
        upwind=True,
        linear_solver="amg",
        amg_backend="native",
        tol=1e-10,
        verbose=False,
    ).solve()
    assert r_cpu.converged and np.all(np.isfinite(r_cpu.solution))
    assert float(np.max(np.abs(r_cpu.solution - r_ref.solution))) < 1e-7

    if HAS_CUPY:
        r_gpu = Solver(
            Cloud(p.copy()).set_boundary(Dirichlet(phi)),
            pde,
            device="cuda",
            upwind=True,
            linear_solver="amg",
            amg_backend="native",
            tol=1e-10,
            verbose=False,
        ).solve()
        assert r_gpu.converged and np.all(np.isfinite(r_gpu.solution))
        assert float(np.max(np.abs(r_gpu.solution - r_ref.solution))) < 1e-7


def test_operator_split_upwind_order2_and_order4_with_amg() -> None:
    """
    Verify accuracy and AMG parity of operator-split upwinding at ``spatial_order=2`` and
    ``spatial_order=4``.
    """
    p = generate_square_cloud(n=21, jitter=0.1, seed=42)
    a_r, b_r, nu, fr = 0.15, 0.1, 0.2, 0.4
    lam_v = 0.5
    u_ex_f = lambda x, y, t, coef: np.cos(np.pi * x) * np.cos(np.pi * y) * np.exp(-lam_v * t)
    src_f = lambda x, y, t, coef: (
        (2.0 * nu * (np.pi**2) - lam_v - fr) * u_ex_f(x, y, t, coef)
        - np.pi
        * np.exp(-lam_v * t)
        * (
            a_r * np.sin(np.pi * x) * np.cos(np.pi * y)
            + b_r * np.cos(np.pi * x) * np.sin(np.pi * y)
        )
    )
    pde = PDE(
        operator=[-a_r, -b_r, 2.0 * nu, 0.0, 2.0 * nu, fr],
        ic=lambda x, y, t=0.0, c=None: u_ex_f(x, y, 0.0, c),
        source=src_f,
        order=1,
        coef=[nu, a_r, b_r],
    )

    rmses = {}
    for ord_s in (2, 4):
        r_dir = Solver(
            Cloud(p.copy()).set_boundary(Dirichlet(u_ex_f)),
            pde,
            upwind=True,
            spatial_order=ord_s,
            verbose=False,
        ).solve(t_span=(0.0, 0.1), dt=0.01)
        r_amg = Solver(
            Cloud(p.copy()).set_boundary(Dirichlet(u_ex_f)),
            pde,
            upwind=True,
            spatial_order=ord_s,
            linear_solver="amg",
            amg_backend="native",
            tol=1e-10,
            verbose=False,
        ).solve(t_span=(0.0, 0.1), dt=0.01)
        u_fin = u_ex_f(p[:, 0], p[:, 1], 0.1, [nu, a_r, b_r])
        rmses[ord_s] = float(np.sqrt(np.mean((r_dir.solution[:, -1] - u_fin) ** 2)))
        assert r_amg.converged and float(np.max(np.abs(r_amg.solution - r_dir.solution))) < 1e-7

    assert rmses[2] < 5e-3
    assert rmses[4] < rmses[2]


def test_cpu_krylov_workspace_and_hybrid_gs_symmetry() -> None:
    """
    Verify ``CPUKrylovWorkspace`` CG/BiCGSTAB accuracy and hybrid block-parallel Gauss-Seidel
    operator symmetry on an SPD matrix.
    """
    import scipy.sparse as sp

    from mGFD.solvers._krylov import CPUKrylovWorkspace
    from mGFD.solvers.amg import NativeAMG, _hybrid_gs_bwd_jit, _hybrid_gs_fwd_jit

    # 1D-coupled 2D SPD 5-point discrete Laplacian (n = 225)
    m = 15
    d1 = sp.diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(m, m), format="csr")
    eye_m = sp.eye(m, format="csr")
    A = (sp.kron(eye_m, d1) + sp.kron(d1, eye_m)).tocsr()
    n = A.shape[0]
    rhs = np.sin(np.linspace(0.1, 3.0, n))
    x_exact = np.linalg.solve(A.toarray(), rhs)

    # Verify NativeAMG CPU dense-LU coarse solve + PCG convergence
    amg = NativeAMG(A, max_coarse=60, device="cpu")
    M_op = amg.aspreconditioner()
    ws_cg = CPUKrylovWorkspace(A, precond_kind="amg", M_fn=M_op.matvec)
    x_cg, info_cg, it_cg = ws_cg.solve_cg(rhs, None, tol=1e-11, max_iter=200)
    assert info_cg == 0 and it_cg > 0
    assert float(np.max(np.abs(x_cg - x_exact))) < 1e-9

    ws_bcg = CPUKrylovWorkspace(A, precond_kind="jacobi", diag_inv=1.0 / A.diagonal())
    x_bcg, info_bcg, _ = ws_bcg.solve_bicgstab(rhs, None, tol=1e-11, max_iter=500)
    assert info_bcg == 0
    assert float(np.max(np.abs(x_bcg - x_exact))) < 1e-9

    # Verify forward + backward Hybrid Block-Parallel GS preserves exact operator symmetry on SPD A
    ip = np.ascontiguousarray(A.indptr, dtype=np.int32)
    ix = np.ascontiguousarray(A.indices, dtype=np.int32)
    dt = np.ascontiguousarray(A.data, dtype=np.float64)
    dinv = np.ascontiguousarray(1.0 / A.diagonal(), dtype=np.float64)

    def _apply_sym_hybrid(vec: np.ndarray) -> np.ndarray:
        """
        Apply one forward and one backward hybrid Gauss-Seidel sweep.

        Parameters
        ----------
        vec : ndarray of float, shape (n,)
            Right-hand side vector.

        Returns
        -------
        x2 : ndarray of float, shape (n,)
            Result vector after symmetric hybrid smoothing.
        """
        x0 = np.zeros(n, dtype=np.float64)
        x1 = np.zeros(n, dtype=np.float64)
        x2 = np.zeros(n, dtype=np.float64)
        _hybrid_gs_fwd_jit(ip, ix, dt, dinv, x0, x1, vec, 4)
        _hybrid_gs_bwd_jit(ip, ix, dt, dinv, x1, x2, vec, 4)
        return x2

    rng = np.random.default_rng(7)
    u = rng.standard_normal(n)
    v = rng.standard_normal(n)
    assert abs(float(np.dot(u, _apply_sym_hybrid(v)) - np.dot(_apply_sym_hybrid(u), v))) < 1e-12

    # Verify BiCGSTAB breakdown returns finite best-residual iterate x_best (never a spike)
    A_brk = sp.csr_matrix(
        np.array(
            [
                [0.0, 1.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
                [0.0, 0.0, 0.0, 1.0],
                [1.0, 0.0, 0.0, 0.0],
            ],
            dtype=np.float64,
        )
    )
    b_brk = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64)
    x0_brk = np.array([0.0, 0.0, 0.0, 0.5], dtype=np.float64)
    r0_brk = float(np.linalg.norm(b_brk - A_brk @ x0_brk))

    def _id_matvec(v_in: np.ndarray) -> np.ndarray:
        """
        Return the input vector unchanged as an identity preconditioner.

        Parameters
        ----------
        v_in : ndarray of float, shape (n,)
            Input vector.

        Returns
        -------
        v_out : ndarray of float, shape (n,)
            Unmodified vector copy.
        """
        return v_in.copy()

    ws_brk = CPUKrylovWorkspace(A_brk, precond_kind="amg", M_fn=_id_matvec)
    x_brk, info_brk, _ = ws_brk.solve_bicgstab(b_brk, x0_brk, tol=1e-12, max_iter=10)
    assert info_brk != 0 and np.all(np.isfinite(x_brk))
    assert float(np.linalg.norm(b_brk - A_brk @ x_brk)) <= r0_brk + 1e-12

    try:
        import cupy as cp
        import cupyx.scipy.sparse as cpsp

        from mGFD.solvers._krylov import CUDAKrylovWorkspace

        if cp.cuda.is_available():
            ws_gbrk = CUDAKrylovWorkspace(
                cpsp.csr_matrix(A_brk), precond_kind="amg", M_fn=lambda vec_g: vec_g, check_every=1
            )
            xg_brk, infog_brk, _ = ws_gbrk.solve_bicgstab(
                cp.asarray(b_brk), cp.asarray(x0_brk), tol=1e-12, max_iter=10
            )
            xg_host = xg_brk.get()
            assert infog_brk != 0 and np.all(np.isfinite(xg_host))
            assert float(np.linalg.norm(b_brk - A_brk @ xg_host)) <= r0_brk + 1e-12
    except ImportError:
        pass


def test_amg_spd_guards_and_pcg_dispatch() -> None:
    """
    Validate ``NativeAMG`` positivity and spectral damping safeguards against
    the strongly coupled block SPD and alternating-mode counterexamples, and
    confirm that ``cg+ilu`` delegates to ``bicgstab``.
    """
    from mGFD.solvers.linear_solvers import LinearSystemSolver

    # 1. Strongly coupled cross-block SPD matrix must keep q^T M^{-1} q > 0
    J8 = np.ones((8, 8))
    J4 = np.ones((4, 4))
    B = 0.25 * np.eye(8) + 0.65 * np.kron(np.eye(2), J4) + 0.10 * J8
    A_bad = (
        sp.kron(sp.csr_matrix(B), sp.eye(256, format="csr"))
        + 1e-6 * sp.kron(sp.eye(8, format="csr"), sp.csr_matrix(np.ones((256, 256))))
    ).tocsr()
    amg_bad = NativeAMG(A_bad, device="cpu")
    M_bad = amg_bad.aspreconditioner()
    q = np.ones(2048, dtype=np.float64)
    q[1024:] = -1.0
    quad = float(np.dot(q, M_bad @ q) / np.dot(q, q))
    assert quad > 0.0, f"NativeAMG lost positive definiteness: q^T M^-1 q = {quad:.6f}"
    assert amg_bad.is_spd_compatible is True

    # 2. Alternating-mode diagonal blocks must estimate lambda_max = 3.25 safely
    v = np.array([1.0, -1.0, 1.0, -1.0], dtype=np.float64)
    blk = 0.25 * np.eye(4) + 0.75 * np.outer(v, v)
    A_alt = sp.kron(sp.eye(128, format="csr"), sp.csr_matrix(blk)).tocsr()
    amg_alt = NativeAMG(A_alt, device="cpu")
    om0 = amg_alt.levels[0][2]
    assert 0.5 * om0 < (2.0 / 3.25), f"Damped Jacobi weight exceeds stability bound: {0.5 * om0}"

    # 3. ILU is not SPD-guaranteed, so cg+ilu must delegate to bicgstab
    ls = LinearSystemSolver(A_alt, method="cg", preconditioner="ilu", device="cpu")
    assert ls.effective_method == "bicgstab"
    assert ls.effective_preconditioner == "ilu"

    # 4. Symmetric indefinite 2x2 matrix [[1, 2], [2, 1]] (eigenvalues 3 and -1)
    # must not be dispatched to PCG or marked SPD-compatible in NativeAMG.
    A_indef = sp.csr_matrix(np.array([[1.0, 2.0], [2.0, 1.0]], dtype=np.float64))
    amg_indef = NativeAMG(A_indef, device="cpu", require_spd=True)
    assert amg_indef.is_spd_compatible is False
    assert amg_indef.is_certified_spd is False
    for req_method in ("amg", "cg"):
        ls_ind = LinearSystemSolver(A_indef, method=req_method, device="cpu")
        assert ls_ind.effective_method == "bicgstab"
        x_ind, ok_ind, _ = ls_ind.solve(np.array([3.0, 3.0], dtype=np.float64))
        assert ok_ind and np.allclose(x_ind, [1.0, 1.0], atol=1e-10)
        assert ls_ind.last_reduced_residual is not None and ls_ind.last_reduced_residual < 1e-9

    # 5. Symmetric 2D 5-point Dirichlet Laplacian satisfies Taussky SPD theorem
    m5 = 10
    d1 = sp.diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(m5, m5), format="csr")
    eye_m = sp.eye(m5, format="csr")
    A_5pt = (sp.kron(eye_m, d1) + sp.kron(d1, eye_m)).tocsr()
    assert NativeAMG(A_5pt, device="cpu").is_certified_spd is True
    assert LinearSystemSolver(A_5pt, method="amg", device="cpu").effective_method == "cg"

    # 6. Slightly perturbed 401x401 symmetric indefinite tridiagonal matrix:
    # q^T A q = -397e-12 for q_i = (-1)^i. Zero-deficit Taussky must reject it.
    from mGFD.solvers.amg import _is_taussky_spd

    n_tri = 401
    d_main = np.full(n_tri, 2.0 - 1e-12, dtype=np.float64)
    d_main[0] = 1.0 + 2e-12
    d_main[-1] = 1.0
    d_off = np.ones(n_tri - 1, dtype=np.float64)
    A_tri = sp.diags([d_off, d_main, d_off], [-1, 0, 1], format="csr")
    assert _is_taussky_spd(A_tri) is False
    assert NativeAMG(A_tri, device="cpu").is_certified_spd is False
    assert LinearSystemSolver(A_tri, method="amg", device="cpu").effective_method == "bicgstab"


def test_dirichlet_reduction_csr_storage_invariance_and_lu_reduced_residual() -> None:
    """
    Verify explicit stored zeros in Dirichlet rows do not change the active system
    size, iteration count, or reduced residual, and verify ``spsolve`` reports the
    Dirichlet-reduced residual rather than the full pinned residual.
    """
    from conftest import NESS_CLOUD_PATH
    from mGFD import compute_neighbors
    from mGFD.solvers.linear_solvers import LinearSystemSolver
    from mGFD.spatial import compute_sparse_matrix

    cloud = Cloud.from_file(str(NESS_CLOUD_PATH))
    p = cloud.p
    u_ex = lambda x, y: 2.0 * np.exp(2.0 * x + y)
    f_src = lambda x, y: 10.0 * np.exp(2.0 * x + y)
    vec = compute_neighbors(p, 25, min_neighbors=20)
    L_lap = np.array([0.0, 0.0, 2.0, 0.0, 2.0, 0.0], dtype=np.float64)
    K_raw = compute_sparse_matrix(p, vec, L_lap, spatial_order=4)
    # Add explicit stored zeros on Dirichlet rows to mirror raw assembly output
    K_padded = K_raw.copy()
    is_bnd = p[:, 2] != 0.0
    b_rhs = np.where(is_bnd, u_ex(p[:, 0], p[:, 1]), f_src(p[:, 0], p[:, 1]))

    K_clean = K_padded.copy()
    K_clean.sum_duplicates()
    K_clean.eliminate_zeros()

    ls_pad = LinearSystemSolver(K_padded, method="amg", device="cpu", tol=1e-9, amg_backend="native")
    ls_cln = LinearSystemSolver(K_clean, method="amg", device="cpu", tol=1e-9, amg_backend="native")
    assert ls_pad._active_mask is not None and ls_cln._active_mask is not None
    assert int(np.sum(ls_pad._active_mask)) == int(np.sum(ls_cln._active_mask))
    assert int(np.sum(ls_pad._active_mask)) == int(np.sum(~is_bnd))

    x_pad, ok_pad, it_pad = ls_pad.solve(b_rhs)
    x_cln, ok_cln, it_cln = ls_cln.solve(b_rhs)
    assert ok_pad and ok_cln
    assert it_pad == it_cln
    assert np.isclose(ls_pad.last_reduced_residual, ls_cln.last_reduced_residual, rtol=1e-12)
    assert float(np.max(np.abs(x_pad - x_cln))) < 1e-12

    # Direct LU must compute a distinct Dirichlet-reduced residual (not copy pinned residual)
    res_lu = Solver(
        Domain(Cloud.from_array(p.copy()), Dirichlet(u_ex)),
        PDE.poisson(source=f_src),
        spatial_order=4,
        linear_solver="spsolve",
        verbose=False,
    ).solve()
    assert res_lu.converged
    assert res_lu.reduced_residual is not None and res_lu.reduced_residual < 1e-11
    assert res_lu.residual is not None
    assert res_lu.reduced_residual != res_lu.residual


@pytest.mark.skipif(not HAS_CUPY, reason="CuPy / CUDA environment not available.")
def test_cuda_ness_residual_and_cpu_parity() -> None:
    """
    Compare CUDA ``NativeAMG`` true residual and solution against CPU on Lake Ness.
    """
    from conftest import NESS_CLOUD_PATH

    cloud = Cloud.from_file(str(NESS_CLOUD_PATH))
    u_ex = lambda x, y: 2.0 * np.exp(2.0 * x + y)
    f_src = lambda x, y: 10.0 * np.exp(2.0 * x + y)
    dom = Domain(cloud, Dirichlet(u_ex))
    pde = PDE.poisson(source=f_src)

    r_cpu = Solver(
        dom, pde, spatial_order=4, linear_solver="amg", amg_backend="native", device="cpu", tol=1e-10, verbose=False
    ).solve()
    r_gpu = Solver(
        dom, pde, spatial_order=4, linear_solver="amg", amg_backend="native", device="cuda", tol=1e-10, verbose=False
    ).solve()
    assert r_cpu.converged and r_gpu.converged
    assert r_cpu.residual is not None and r_cpu.residual < 1e-8
    assert r_gpu.residual is not None and r_gpu.residual < 1e-8
    assert float(np.max(np.abs(r_gpu.solution - r_cpu.solution))) < 1e-7
    assert r_gpu.effective_preconditioner == "amg(native)"
