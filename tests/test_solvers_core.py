"""
tests.test_solvers_core - Unit Tests for Core OOP API and PDE Solvers

Overview:
    Validates core OOP interfaces (``Cloud``, ``BoundaryCondition``, ``Domain``, ``PDE``,
    ``Solver``, VTK export, geometry builders, and error metrics), callable-vs-array equivalence
    across orders 0/1/2, explicit parabolic stability on an irregular cloud, custom ``t_span`` /
    ``ic`` / ``bc`` / ``source`` handling (including non-vectorizable 3-arg callables), wave
    damping and ``symmetric=True`` properties, BDF2/3/4 time schemes, and missing-CuPy guards.

Public API:
    test_input_validation_and_exceptions               Validate OOP exception classes.
    test_oop_cloud_pde_and_result_api                  Validate Cloud, BCs, PDE factories, VTK, and error().
    test_stationary_poisson_and_array_equivalence      Validate Poisson accuracy and array parity.
    test_transient_heat_and_array_equivalence          Validate Heat accuracy, array parity, and explicit CFL.
    test_custom_t_span_independent_ic_bc_and_source    Validate t_span, ic/bc decoupling, and 3-arg callables.
    test_wave_accuracy_arrays_and_damping              Validate Wave accuracy, HHT damping, and symmetric=True.
    test_wave_irregular_star_cloud_stability           Validate Wave stability on a star cloud.
    test_gpu_without_cupy_raises_importerror           Validate ImportError without CuPy on CUDA.
    test_bdf_time_schemes_and_fourth_order_heat        Validate BDF2/3/4 schemes and O(dt^4) order.
    test_bdf4_startup_temporal_order                   Validate 4th-order BDF4 startup via Richardson CN.
    test_explicit_dt_grid_and_cfl_consistency          Validate reported dt, CFL scaling, and grid endpoints.
    test_explicit_wave_damping_linear_startup          Validate damped explicit wave startup on u = t.
    test_explicit_wave_damping_second_order            Validate 2nd-order centered explicit wave damping.
    test_explicit_overflow_status_and_unset_linear_solver  Validate explicit overflow flags and unset solver fields.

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

import csv
import sys
from pathlib import Path

import numpy as np
import pytest
from conftest import NESS_CLOUD_PATH, generate_square_cloud

from mGFD import PDE, Cloud, Dirichlet, Neumann, Solver
from mGFD.exceptions import CloudShapeError, InputTypeError, OperatorFormatError
from mGFD.spatial import compute_sparse_matrix
from mGFD.spatial.neighbors import compute_neighbors


def test_input_validation_and_exceptions() -> None:
    """
    Validate ``CloudShapeError``, ``InputTypeError``, and ``OperatorFormatError`` in the OOP API.
    """
    with pytest.raises(CloudShapeError, match="Point cloud 'p' must be a 2D numpy array"):
        Cloud.from_array([1, 2, 3])  # type: ignore[arg-type]

    cloud = Cloud.from_array(generate_square_cloud(5))
    with pytest.raises(
        InputTypeError,
        match="Boundary condition 'value' must be a callable, ndarray, or numeric constant.",
    ):
        cloud.set_boundary(Dirichlet("invalid_string"))  # type: ignore[arg-type]

    with pytest.raises(
        OperatorFormatError, match="Operator must be a numpy array with at least 5 coefficients"
    ):
        PDE(source=lambda x, y: 0.0, operator=np.array([1, 2]), order=0)  # type: ignore[arg-type]


def test_oop_cloud_pde_and_result_api(tmp_path: Path) -> None:
    """
    Validate ``Cloud`` properties/builders, BCs, ``PDE`` factories, VTK export, and ``error()``.
    """
    # 1. Cloud properties, neighbors, scalar/callable BCs, composite boundaries, and VTK export
    p = generate_square_cloud(6)
    cloud = Cloud.from_array(p)
    assert len(cloud) == cloud.num_nodes == 36
    assert np.array_equal(cloud.x, p[:, 0]) and np.array_equal(cloud.y, p[:, 1])
    assert np.array_equal(cloud.flags, p[:, 2])
    assert int(np.sum(cloud.interior_mask)) == 16 and int(np.sum(cloud.boundary_mask)) == 20

    vec = cloud.compute_neighbors(nvec=8)
    assert vec.shape == (36, 8) and cloud.neighbors is not None

    x = np.array([0.0, 0.5, 1.0])
    y = np.array([0.0, 0.5, 1.0])
    assert np.allclose(Dirichlet(5.0)(x, y), [5.0, 5.0, 5.0])
    assert np.allclose(Dirichlet(lambda xx, yy, t=0: xx + yy)(x, y), [0.0, 1.0, 2.0])
    assert np.allclose(Neumann(0.0)(x, y), [0.0, 0.0, 0.0])

    domain = cloud.set_boundary(
        [
            Dirichlet(0.0, where=lambda xx, yy: xx <= 0.5),
            Neumann(0.0, where=lambda xx, yy: xx > 0.5),
        ]
    )
    assert domain.has_neumann is True

    res = Solver(
        domain, PDE(operator=[0, 0, 2, 0, 2, 0], source=1.0, order=0), verbose=False
    ).solve()
    assert res.converged and np.all(np.isfinite(res.solution))

    vtk_file = tmp_path / "oop_export.vtp"
    assert res.export_vtk(str(vtk_file)) is True and vtk_file.exists()

    # 2. PDE convenience factories and validation
    pde_p = PDE.poisson(source=lambda xx, yy: -2.0 * np.sin(xx) * np.cos(yy))
    assert pde_p.order == 0 and np.allclose(pde_p.operator, [0.0, 0.0, 2.0, 0.0, 2.0, 0.0])
    assert "PDE(order=0" in repr(pde_p)

    pde_h = PDE.heat(nu=0.25, ic=0.0)
    assert pde_h.order == 1 and np.allclose(pde_h.operator, [0.0, 0.0, 0.5, 0.0, 0.5, 0.0])

    pde_w = PDE.wave(c=0.5, ic=0.0, g=0.0, damping=0.02, alpha=-0.05)
    assert pde_w.order == 2 and np.allclose(pde_w.operator, [0.0, 0.0, 0.5, 0.0, 0.5, 0.0])
    assert pde_w.damping == 0.02 and pde_w.alpha == -0.05

    pde_ad = PDE.advection_diffusion(vx=1.5, vy=-0.5, nu=0.1, reaction=-0.2, ic=0.0)
    assert pde_ad.order == 1 and np.allclose(pde_ad.operator, [-1.5, 0.5, 0.2, 0.0, 0.2, -0.2])

    pde_ad_stat = PDE.advection_diffusion(vx=1.0, vy=0.0, nu=0.05, order=0, source=0.0)
    assert pde_ad_stat.order == 0 and np.allclose(
        pde_ad_stat.operator, [-1.0, 0.0, 0.1, 0.0, 0.1, 0.0]
    )
    with pytest.raises(ValueError, match="advection_diffusion"):
        PDE.advection_diffusion(order=2)

    # 3. Cloud geometry builders and SolverResult.error() metrics
    sq = Cloud.unit_square(n=13, x_bounds=(-1.0, 1.0), y_bounds=(0.0, 2.0), jitter=0.15, seed=3)
    assert len(sq) == 169
    assert int(np.sum(sq.boundary_mask)) == 48 and int(np.sum(sq.interior_mask)) == 121
    assert np.all((sq.x >= -1.0) & (sq.x <= 1.0) & (sq.y >= 0.0) & (sq.y <= 2.0))

    dk = Cloud.disk(n_radial=10, radius=1.5, center=(0.5, -0.5), jitter=0.12, seed=5)
    assert int(np.sum(dk.boundary_mask)) > 0 and int(np.sum(dk.interior_mask)) > 0
    radii = np.hypot(dk.x - 0.5, dk.y + 0.5)
    assert np.allclose(radii[dk.boundary_mask], 1.5, atol=1e-12)
    assert np.all(radii[dk.interior_mask] < 1.5)

    u_ex = lambda xx, yy: np.sin(xx) * np.cos(yy)
    res_s = Solver(dk.set_boundary(Dirichlet(u_ex)), pde_p, spatial_order=4, verbose=False).solve()
    err_callable = res_s.error(u_ex)
    err_array = res_s.error(u_ex(dk.x, dk.y))
    assert res_s.converged and np.isclose(err_callable["rmse"], err_array["rmse"])
    assert err_callable["rmse"] < 1e-4 and err_callable["max_abs"] >= err_callable["rmse"]
    assert err_callable["rel_l2"] < 1e-4

    with pytest.raises(ValueError, match="n >= 3"):
        Cloud.unit_square(n=2)
    with pytest.raises(ValueError, match="radius > 0"):
        Cloud.disk(radius=0.0)


def test_stationary_poisson_and_array_equivalence() -> None:
    """
    Validate stationary Poisson accuracy and equivalence between callable and array inputs.
    """
    p = generate_square_cloud(21)
    phi = lambda x, y: 2.0 * np.exp(2.0 * x + y)
    f = lambda x, y: 10.0 * np.exp(2.0 * x + y)
    u_ex = phi(p[:, 0], p[:, 1])
    cloud = Cloud.from_array(p)

    res = Solver(
        cloud.set_boundary(Dirichlet(phi)),
        PDE(operator=[0, 0, 2, 0, 2, 0], source=f, order=0),
        verbose=False,
    ).solve()
    assert res.converged and float(np.sqrt(np.mean((res.solution - u_ex) ** 2))) < 5e-2

    p15 = generate_square_cloud(15)
    c15 = Cloud.from_array(p15)
    res_func = Solver(
        c15.set_boundary(Dirichlet(lambda x, y: x**2 + y**2)),
        PDE(operator=[0, 0, 2, 0, 2, 0], source=lambda x, y: -4.0, order=0),
        nvec=12,
        verbose=False,
    ).solve()
    res_arr = Solver(
        c15.set_boundary(Dirichlet(p15[:, 0] ** 2 + p15[:, 1] ** 2)),
        PDE(operator=[0, 0, 2, 0, 2, 0], source=-4.0, order=0),
        nvec=12,
        verbose=False,
    ).solve()
    assert float(np.max(np.abs(res_func.solution - res_arr.solution))) < 1e-12


def test_transient_heat_and_array_equivalence() -> None:
    """
    Validate 1st-order transient Heat accuracy, array equivalence, and explicit irregular stability.
    """
    p = generate_square_cloud(11)
    v = 0.2
    f_func = (
        lambda x, y, t=0.0, coef=None: np.exp(-2.0 * np.pi**2 * v * t)
        * np.cos(np.pi * x)
        * np.cos(np.pi * y)
    )
    ic = lambda x, y: np.cos(np.pi * x) * np.cos(np.pi * y)
    cloud = Cloud.from_array(p)

    # 1. Implicit heat accuracy
    res = Solver(
        cloud.set_boundary(Dirichlet(f_func)),
        PDE(operator=[0, 0, 2 * v, 0, 2 * v, 0], ic=ic, order=1),
        verbose=False,
    ).solve(dt=0.01)
    u_ex_end = f_func(p[:, 0], p[:, 1], 1.0)
    assert res.converged and float(np.sqrt(np.mean((res.solution[:, -1] - u_ex_end) ** 2))) < 1e-1

    # 2. Callable-vs-array boundary equivalence
    t_steps = 10
    T = np.linspace(0.0, 1.0, t_steps)
    f_arr = np.column_stack([f_func(p[:, 0], p[:, 1], tk) for tk in T])
    dt_val = 1.0 / (t_steps - 1)
    res_f = Solver(
        cloud.set_boundary(Dirichlet(f_func)),
        PDE(operator=[0, 0, 0.4, 0, 0.4, 0], ic=ic, order=1),
        verbose=False,
    ).solve(t_span=(0.0, 1.0), dt=dt_val)
    res_a = Solver(
        cloud.set_boundary(Dirichlet(f_arr)),
        PDE(operator=[0, 0, 0.4, 0, 0.4, 0], ic=ic, order=1),
        verbose=False,
    ).solve(t_span=(0.0, 1.0), dt=dt_val)
    assert float(np.max(np.abs(res_f.solution - res_a.solution))) < 1e-12

    # 3. Explicit parabolic advection-diffusion CFL stability on irregular Lake Ness cloud
    cloud_ness = Cloud.from_csv(str(NESS_CLOUD_PATH))
    nu, vx, vy = 0.05, 0.15, 0.10
    u_ad = lambda x, y, t: np.exp(-2.0 * nu * t) * np.sin(x - vx * t) * np.sin(y - vy * t)
    pde_ad = PDE.advection_diffusion(vx=vx, vy=vy, nu=nu, ic=lambda x, y: u_ad(x, y, 0.0))
    res_exp = Solver(
        cloud_ness.set_boundary(Dirichlet(u_ad)), pde_ad, implicit=False, cfl=0.5, verbose=False
    ).solve(t_span=(0.0, 0.2))
    assert res_exp.converged and np.all(np.isfinite(res_exp.solution))
    assert res_exp.error(u_ad)["rmse"] < 2e-2


def test_custom_t_span_independent_ic_bc_and_source() -> None:
    """
    Validate custom ``t_span`` intervals, decoupled ``ic``/``bc``, and scalar-time 3-arg callables.
    """
    p = np.array(
        [[0.0, 0.0, 0], [1.0, 0.0, 1], [-1.0, 0.0, 1], [0.0, 1.0, 1], [0.0, -1.0, 1]],
        dtype=np.float64,
    )
    cloud = Cloud.from_array(p)

    # 1. Custom physical t_span, decoupled ic/bc, and constant source forcing
    res_span = Solver(
        cloud.set_boundary(Dirichlet(0.0)),
        PDE(operator=[0, 0, 2, 0, 2, 0], ic=0.0, order=1),
        verbose=False,
    ).solve(t_span=(0.0, 100.0), dt=10.0)
    assert (
        res_span.solution.shape == (5, 11)
        and res_span.dt is not None
        and np.isclose(res_span.dt, 10.0)
    )

    res_icbc = Solver(
        cloud.set_boundary(Dirichlet(100.0)),
        PDE(operator=[0, 0, 2, 0, 2, 0], ic=20.0, order=1),
        verbose=False,
    ).solve(t_span=(0.0, 1.0), dt=0.25)
    assert np.allclose(res_icbc.solution[:, 0], 20.0) and np.allclose(
        res_icbc.solution[1:, 1:], 100.0
    )

    dom0 = cloud.set_boundary(Dirichlet(0.0))
    res_0 = Solver(
        dom0, PDE(operator=[0, 0, 2, 0, 2, 0], ic=0.0, source=0.0, order=1), verbose=False
    ).solve(t_span=(0.0, 1.0), dt=0.25)
    res_5 = Solver(
        dom0, PDE(operator=[0, 0, 2, 0, 2, 0], ic=0.0, source=5.0, order=1), verbose=False
    ).solve(t_span=(0.0, 1.0), dt=0.25)
    assert res_5.solution[0, -1] > res_0.solution[0, -1]

    # 2. 3-argument (x, y, t) non-vectorizable scalar-time BC and source callables
    u_nv = lambda x, y, t: ((1.0 + t) if t >= 0.0 else 1.0) * (x**2 + y**2)
    src_nv = lambda x, y, t: (x**2 + y**2) - 4.0 * ((1.0 + t) if t >= 0.0 else 1.0)
    p_sq = generate_square_cloud(n=13, jitter=0.12, seed=5)
    pde_nv = PDE.heat(nu=1.0, ic=lambda x, y: u_nv(x, y, 0.0), source=src_nv)
    res_nv = Solver(Cloud(p_sq).set_boundary(Dirichlet(u_nv)), pde_nv, verbose=False).solve(
        t_span=(0.0, 0.2), dt=0.01
    )
    ex_nv = u_nv(p_sq[:, 0], p_sq[:, 1], 0.2)
    boun_sq = p_sq[:, 2] == 1.0
    assert float(np.max(np.abs(res_nv.solution[boun_sq, -1] - ex_nv[boun_sq]))) < 1e-12
    assert res_nv.converged and res_nv.error(ex_nv)["rmse"] < 2e-3


def test_wave_accuracy_arrays_and_damping() -> None:
    """
    Validate 2nd-order Wave accuracy, array parity, HHT-alpha damping, and ``symmetric=True``.
    """
    p = generate_square_cloud(11)
    c = float(np.sqrt(0.5))
    f_func = lambda x, y, t=0.0, coef=None: np.cos(np.pi * t) * np.sin(np.pi * (x + y))
    ic = lambda x, y: np.sin(np.pi * (x + y))
    g_func = lambda x, y, t=0.0, coef=None: -np.pi * np.sin(np.pi * t) * np.sin(np.pi * (x + y))
    cloud = Cloud.from_array(p)

    # 1. Standard implicit wave accuracy and callable-vs-array equivalence
    res = Solver(
        cloud.set_boundary(Dirichlet(f_func)),
        PDE(operator=[0, 0, 2 * c**2, 0, 2 * c**2, 0], ic=ic, g=0.0, order=2),
        verbose=False,
    ).solve(dt=0.01)
    assert res.converged and res.error(f_func)["rmse"] < 2e-1

    t_steps = 10
    T = np.linspace(0.0, 1.0, t_steps)
    f_arr = np.column_stack([f_func(p[:, 0], p[:, 1], tk) for tk in T])
    g_arr = g_func(p[:, 0], p[:, 1], T[0])
    dt_val = 1.0 / (t_steps - 1)
    res_f = Solver(
        cloud.set_boundary(Dirichlet(f_func)),
        PDE(operator=[0, 0, 1.0, 0, 1.0, 0], ic=ic, g=g_func, order=2),
        verbose=False,
    ).solve(t_span=(0.0, 1.0), dt=dt_val)
    res_a = Solver(
        cloud.set_boundary(Dirichlet(f_arr)),
        PDE(operator=[0, 0, 1.0, 0, 1.0, 0], ic=ic, g=g_arr, order=2),
        verbose=False,
    ).solve(t_span=(0.0, 1.0), dt=dt_val)
    assert float(np.max(np.abs(res_f.solution - res_a.solution))) < 1e-12

    # 2. HHT-alpha damping stability
    pde_d = PDE(
        operator=[0, 0, 0.5, 0, 0.5, 0],
        ic=lambda x, y: np.exp(-50.0 * ((x - 0.5) ** 2 + (y - 0.5) ** 2)),
        g=0.0,
        order=2,
        coef={"damping": 0.01, "alpha": -0.05},
    )
    res_d = Solver(cloud.set_boundary(Dirichlet(0.0)), pde_d, verbose=False).solve(
        t_span=(0.0, 1.0)
    )
    assert np.all(np.isfinite(res_d.solution)) and float(np.max(np.abs(res_d.solution))) < 2.0

    # 3. Pure-Dirichlet symmetric=True stiffness properties and alpha=0.0 default parity
    p_j = generate_square_cloud(n=21, jitter=0.15, seed=13)
    inner = p_j[:, 2] == 0.0
    vec = compute_neighbors(p_j, 15, min_neighbors=9)
    K_sym = compute_sparse_matrix(p_j, vec, np.array([0.0, 0.0, 2.0, 0.0, 2.0]), symmetric=True)
    K_ii = K_sym[inner][:, inner]
    assert (K_ii - K_ii.T).tocsr().nnz == 0 and np.allclose(K_sym.diagonal()[~inner], 1.0)
    assert np.all(np.abs(np.asarray(K_sym[inner].sum(axis=1)).ravel()) <= 1e-12)
    assert float(np.max(np.linalg.eigvalsh(K_ii.toarray()))) <= 1e-12

    res_def = Solver(
        Cloud(p_j.copy()).set_boundary(Dirichlet(f_func)),
        PDE.wave(c=c, ic=ic, g=0.0),
        symmetric=True,
        verbose=False,
    ).solve(t_span=(0.0, 1.0), dt=0.01)
    res_a0 = Solver(
        Cloud(p_j.copy()).set_boundary(Dirichlet(f_func)),
        PDE.wave(c=c, ic=ic, g=0.0, alpha=0.0),
        symmetric=True,
        verbose=False,
    ).solve(t_span=(0.0, 1.0), dt=0.01)
    assert res_def.converged and res_def.error(f_func)["rmse"] < 4.5e-2
    assert float(np.max(np.abs(res_def.solution - res_a0.solution))) < 1e-14


def test_wave_irregular_star_cloud_stability(tmp_path: Path) -> None:
    """
    Validate Wave stability on a generated star-shaped natural point cloud inside ``tmp_path``.
    """
    theta = np.linspace(0.0, 2.0 * np.pi, 60)
    r_star = 0.5 + 0.15 * np.sin(5.0 * theta)
    contour_file = tmp_path / "star_contour.csv"
    cloud_file = tmp_path / "star_cloud.csv"

    with open(contour_file, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["x", "y"])
        for i in range(len(theta)):
            writer.writerow(
                [0.5 + r_star[i] * np.cos(theta[i]), 0.5 + r_star[i] * np.sin(theta[i])]
            )

    cloud = Cloud.generate_natural(
        str(contour_file), str(cloud_file), cloud_size=0.03, save=False, show=False
    )
    c = 0.8
    pde = PDE(
        operator=[0, 0, 2 * c**2, 0, 2 * c**2, 0],
        ic=lambda x, y: np.exp(-100.0 * ((x - 0.5) ** 2 + (y - 0.5) ** 2)),
        g=0.0,
        order=2,
    )
    res = Solver(cloud.set_boundary(Dirichlet(0.0)), pde, nvec=16, verbose=False).solve(
        t_span=(0.0, 1.0)
    )
    assert np.all(np.isfinite(res.solution)) and float(np.max(np.abs(res.solution))) < 1.5


def test_gpu_without_cupy_raises_importerror(monkeypatch: pytest.MonkeyPatch) -> None:
    """
    Validate that requesting ``device='cuda'`` without CuPy installed raises ``ImportError``.
    """
    monkeypatch.setitem(sys.modules, "cupy", None)
    cloud = Cloud.from_array(generate_square_cloud(3))
    solver = Solver(
        cloud.set_boundary(Dirichlet(0.0)), PDE.poisson(source=1.0), device="cuda", verbose=False
    )
    with pytest.raises(ImportError, match="CuPy is not installed"):
        solver.solve()


def test_bdf_time_schemes_and_fourth_order_heat() -> None:
    """
    Validate BDF2, BDF3, and BDF4 parabolic time schemes and automatic O(dt^4) convergence order.
    """
    # Exact quadratic polynomial in space => zero O(h^4) spatial error, isolating temporal order.
    cloud = Cloud.unit_square(n=11, jitter=0.12, seed=9)
    nu = 0.1
    u_ex = lambda x, y, t: np.exp(-2.0 * t) * (x**2 + y**2)
    src = lambda x, y, t: np.exp(-2.0 * t) * (-2.0 * (x**2 + y**2) - 4.0 * nu)
    dom = cloud.set_boundary(Dirichlet(u_ex))
    pde = PDE.heat(nu=nu, ic=lambda x, y: u_ex(x, y, 0.0), source=src)

    res_cn = Solver(dom, pde, spatial_order=4, time_scheme="theta", verbose=False).solve(
        t_span=(0.0, 0.5), dt=0.025
    )
    res_bdf2 = Solver(dom, pde, spatial_order=4, time_scheme="bdf2", verbose=False).solve(
        t_span=(0.0, 0.5), dt=0.025
    )
    res_bdf3 = Solver(dom, pde, spatial_order=4, time_scheme="bdf3", verbose=False).solve(
        t_span=(0.0, 0.5), dt=0.025
    )
    res_auto_coarse = Solver(dom, pde, spatial_order=4, time_scheme="auto", verbose=False).solve(
        t_span=(0.0, 0.5), dt=0.05
    )
    res_auto = Solver(dom, pde, spatial_order=4, time_scheme="auto", verbose=False).solve(
        t_span=(0.0, 0.5), dt=0.025
    )

    assert res_cn.converged and res_bdf2.converged and res_bdf3.converged and res_auto.converged
    err_cn = res_cn.error(u_ex)["rmse"]
    err_bdf3 = res_bdf3.error(u_ex)["rmse"]
    err_bdf4_c = res_auto_coarse.error(u_ex)["rmse"]
    err_bdf4 = res_auto.error(u_ex)["rmse"]
    err_full = res_auto.error(u_ex, final_only=False)["rmse"]
    bdf4_order = float(np.log(err_bdf4_c / err_bdf4) / np.log(2.0))

    assert err_bdf3 < 0.25 * err_cn
    assert err_bdf4 < 0.05 * err_cn
    assert bdf4_order > 3.5
    assert err_full < 1e-5

    with pytest.raises(ValueError, match="time_scheme"):
        Solver(dom, pde, time_scheme="rk99")


def test_bdf4_startup_temporal_order() -> None:
    """
    Validate full 4th-order temporal convergence of automatic ``BDF4`` on the
    spatially constant decay problem ``u(x, y, t) = exp(-t)`` using Richardson-
    extrapolated Crank-Nicolson startup steps.
    """
    p7 = Cloud.unit_square(n=7)
    u_ex = lambda x, y, t=0.0, c=None: np.exp(-t) * np.ones_like(x)
    pde = PDE(
        operator=[0.0, 0.0, 2.0, 0.0, 2.0, -1.0],
        ic=lambda x, y, t=0.0, c=None: np.ones_like(x),
        order=1,
    )
    dom = p7.set_boundary(Dirichlet(u_ex))
    c_idx = int(np.argmin((p7.p[:, 0] - 0.5) ** 2 + (p7.p[:, 1] - 0.5) ** 2))

    errs = []
    for n_int in (64, 128, 256):
        res = Solver(
            dom,
            pde,
            spatial_order=4,
            implicit=True,
            lam=0.5,
            time_scheme="auto",
            verbose=False,
        ).solve(t_span=(0.0, 1.0), dt=1.0 / n_int)
        assert res.converged
        assert res.solver_stats is not None and res.solver_stats["time_scheme"] == "bdf4"
        assert res.effective_linear_solver == "spsolve"
        assert res.residual is not None and res.residual < 1e-12
        errs.append(abs(float(res.solution[c_idx, -1]) - float(np.exp(-1.0))))

    order_1 = float(np.log2(errs[0] / errs[1]))
    order_2 = float(np.log2(errs[1] / errs[2]))
    assert 3.85 < order_1 < 4.15, f"Unexpected BDF4 order 64->128: {order_1:.3f}"
    assert 3.85 < order_2 < 4.15, f"Unexpected BDF4 order 128->256: {order_2:.3f}"


def test_explicit_dt_grid_and_cfl_consistency() -> None:
    """
    Validate that an explicit ``dt`` not dividing ``t_span`` reports the actual
    uniform step spacing, linearly scaled ``cfl``, and matching solutions for
    both heat and unfiltered wave solvers.
    """
    cloud = Cloud.unit_square(n=11)
    c_idx = int(np.argmin((cloud.x - 0.5) ** 2 + (cloud.y - 0.5) ** 2))

    # 1. Heat: u(x, y, t) = t with unit forcing over [0, 1]
    dom_h = cloud.set_boundary(Dirichlet(lambda x, y, t=0.0: t * np.ones_like(x)))
    pde_h = PDE.heat(nu=1.0, ic=0.0, source=1.0)
    res_h_030 = Solver(dom_h, pde_h, verbose=False).solve(t_span=(0.0, 1.0), dt=0.30)
    res_h_third = Solver(dom_h, pde_h, verbose=False).solve(t_span=(0.0, 1.0), dt=1.0 / 3.0)
    res_h_025 = Solver(dom_h, pde_h, verbose=False).solve(t_span=(0.0, 1.0), dt=0.25)

    assert res_h_030.t_steps == 4
    assert res_h_030.dt == pytest.approx(1.0 / 3.0, abs=1e-15)
    assert res_h_030.cfl is not None and res_h_third.cfl is not None and res_h_025.cfl is not None
    assert res_h_030.cfl == pytest.approx(res_h_third.cfl, rel=1e-14)
    assert res_h_025.cfl / res_h_third.cfl == pytest.approx(0.75, rel=1e-14)
    assert np.allclose(res_h_030.solution, res_h_third.solution, atol=1e-14)
    assert np.allclose(res_h_030.solution[c_idx, :], [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0], atol=1e-12)

    # 2. Undamped unfiltered wave: u(x, y, t) = t^2 with forcing 2 over [0, 1]
    dom_w = cloud.set_boundary(Dirichlet(lambda x, y, t=0.0: (t**2) * np.ones_like(x)))
    pde_w = PDE.wave(c=1.0, ic=0.0, g=0.0, source=2.0)
    res_w_030 = Solver(dom_w, pde_w, wave_filter=False, verbose=False).solve(
        t_span=(0.0, 1.0), dt=0.30
    )
    res_w_third = Solver(dom_w, pde_w, wave_filter=False, verbose=False).solve(
        t_span=(0.0, 1.0), dt=1.0 / 3.0
    )
    res_w_025 = Solver(dom_w, pde_w, wave_filter=False, verbose=False).solve(
        t_span=(0.0, 1.0), dt=0.25
    )

    assert res_w_030.t_steps == 4
    assert res_w_030.dt == pytest.approx(1.0 / 3.0, abs=1e-15)
    assert res_w_030.cfl is not None and res_w_third.cfl is not None and res_w_025.cfl is not None
    assert res_w_030.cfl == pytest.approx(res_w_third.cfl, rel=1e-14)
    assert res_w_025.cfl / res_w_third.cfl == pytest.approx(0.75, rel=1e-14)
    assert np.allclose(res_w_030.solution, res_w_third.solution, atol=1e-14)
    assert np.allclose(res_w_030.solution[c_idx, :], [0.0, 1.0 / 9.0, 4.0 / 9.0, 1.0], atol=1e-12)

    # 3. Non-positive explicit dt raises ValueError
    with pytest.raises(ValueError, match="positive"):
        Solver(dom_h, pde_h, verbose=False).solve(t_span=(0.0, 1.0), dt=0.0)
    with pytest.raises(ValueError, match="positive"):
        Solver(dom_h, pde_h, verbose=False).solve(t_span=(0.0, 1.0), dt=-0.1)


def test_explicit_wave_damping_linear_startup() -> None:
    """
    Validate that damped explicit leapfrog reproduces ``u(x, y, t) = t`` with
    ``c = 0.5``, ``damping = 1.0``, ``g = 1.0``, and ``source = 1.0``, including
    the exact ``-0.5 * damping * dt^2 * g`` acceleration term at step 1.
    """
    cloud = Cloud.unit_square(n=11)
    c_idx = int(np.argmin((cloud.x - 0.5) ** 2 + (cloud.y - 0.5) ** 2))
    dom = cloud.set_boundary(Dirichlet(lambda x, y, t=0.0: t * np.ones_like(x)))
    pde = PDE.wave(c=0.5, ic=0.0, g=1.0, source=1.0, damping=1.0)
    res = Solver(dom, pde, implicit=False, wave_filter=False, verbose=False).solve(
        t_span=(0.0, 1.0), dt=1.0 / 16.0
    )
    t_grid = np.linspace(0.0, 1.0, 17)
    assert res.converged is True
    assert res.effective_linear_solver is None
    assert res.effective_preconditioner is None
    assert res.solution[c_idx, 1] == pytest.approx(1.0 / 16.0, abs=1e-13)
    assert np.allclose(res.solution[c_idx, :], t_grid, atol=1e-12)


def test_explicit_wave_damping_second_order() -> None:
    """
    Validate second-order temporal convergence of centered velocity damping in
    explicit leapfrog on ``u(x, y, t) = 1 - exp(-t)`` with ``damping = 1.0``.
    """
    cloud = Cloud.unit_square(n=11)
    dom = cloud.set_boundary(Dirichlet(lambda x, y, t=0.0: (1.0 - np.exp(-t)) * np.ones_like(x)))
    pde = PDE.wave(c=0.5, ic=0.0, g=1.0, source=0.0, damping=1.0)
    errs = []
    for n_int in (32, 64, 128):
        res = Solver(
            dom, pde, spatial_order=2, implicit=False, wave_filter=False, verbose=False
        ).solve(t_span=(0.0, 1.0), dt=1.0 / n_int)
        assert res.converged is True
        exact_end = 1.0 - np.exp(-1.0)
        errs.append(float(np.max(np.abs(res.solution[:, -1] - exact_end))))
    order_1 = float(np.log2(errs[0] / errs[1]))
    order_2 = float(np.log2(errs[1] / errs[2]))
    assert 1.95 < order_1 < 2.05, f"Unexpected explicit damping order 32->64: {order_1:.3f}"
    assert 1.95 < order_2 < 2.05, f"Unexpected explicit damping order 64->128: {order_2:.3f}"
    assert errs[2] < 1e-5


def test_explicit_overflow_status_and_unset_linear_solver() -> None:
    """
    Validate that explicit Euler and leapfrog leave ``effective_linear_solver`` and
    ``effective_preconditioner`` unset, produce identical arrays regardless of the
    requested linear solver, and return ``converged=False`` after overflow.
    """
    # 1. Stable explicit Euler ignores linear_solver/preconditioner selection
    sq11 = Cloud.unit_square(n=11)
    u_ex_sin = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)
    dom11 = sq11.set_boundary(Dirichlet(0.0))
    pde11_h = PDE.heat(nu=1.0, ic=u_ex_sin)
    res_sp = Solver(
        dom11, pde11_h, implicit=False, linear_solver="spsolve", verbose=False
    ).solve(t_span=(0.0, 0.02), dt=0.001)
    res_amg = Solver(
        dom11, pde11_h, implicit=False, linear_solver="amg", verbose=False
    ).solve(t_span=(0.0, 0.02), dt=0.001)
    assert res_sp.converged is True and res_amg.converged is True
    assert res_sp.iterations == 0 and res_amg.iterations == 0
    assert res_sp.effective_linear_solver is None and res_sp.effective_preconditioner is None
    assert res_amg.effective_linear_solver is None and res_amg.effective_preconditioner is None
    assert np.allclose(res_sp.solution, res_amg.solution, atol=1e-15)

    pde11_w = PDE.wave(c=1.0, ic=u_ex_sin, g=0.0)
    res_w_ok = Solver(
        dom11, pde11_w, implicit=False, wave_filter=False, linear_solver="amg", verbose=False
    ).solve(t_span=(0.0, 0.05), dt=0.005)
    assert res_w_ok.converged is True and res_w_ok.iterations == 0
    assert res_w_ok.effective_linear_solver is None and res_w_ok.effective_preconditioner is None

    # 2. Unstable explicit Euler and leapfrog return converged=False on overflow
    sq21 = Cloud.unit_square(n=21)
    dom21 = sq21.set_boundary(Dirichlet(0.0))
    res_h_ovf = Solver(
        dom21, PDE.heat(nu=1.0, ic=u_ex_sin), implicit=False, verbose=False
    ).solve(t_span=(0.0, 60.0), dt=0.1)
    res_w_ovf = Solver(
        dom21, PDE.wave(c=1.0, ic=u_ex_sin, g=0.0), implicit=False, wave_filter=False, verbose=False
    ).solve(t_span=(0.0, 60.0), dt=0.1)
    assert res_h_ovf.converged is False and not np.all(np.isfinite(res_h_ovf.solution))
    assert res_w_ovf.converged is False and not np.all(np.isfinite(res_w_ovf.solution))
    assert res_h_ovf.effective_linear_solver is None and res_h_ovf.effective_preconditioner is None
    assert res_w_ovf.effective_linear_solver is None and res_w_ovf.effective_preconditioner is None
