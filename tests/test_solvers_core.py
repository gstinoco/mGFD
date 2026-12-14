"""
Test Core Solvers - Unit and regression tests for OOP API, stationary, parabolic, and wave solvers

Overview:
    Consolidates core OOP validation (Cloud, BoundaryCondition, Domain, PDE, Solver, VTK export),
    callable-vs-array equivalence across orders 0/1/2, custom t_span/ic/bc/source behavior,
    3-argument and non-vectorizable time-varying callables, explicit parabolic stability on
    Lake Ness, wave conservative symmetrization + HHT-alpha wave-speed invariance (CPU and CUDA),
    and CUDA missing-CuPy ImportError handling.

Public API:
    test_input_validation_and_exceptions                            Validates CloudShapeError, InputTypeError, OperatorFormatError.
    test_oop_cloud_boundaries_and_vtk_export                        Validates Cloud, Dirichlet/Neumann, composite BCs, and VTK export.
    test_stationary_poisson_and_array_equivalence                   Validates Poisson accuracy and callable-vs-array equivalence.
    test_transient_heat_and_array_equivalence                       Validates 1st-order Heat accuracy and callable-vs-array equivalence.
    test_explicit_parabolic_stability_on_lake_ness                  Validates explicit Heat & AdvDif stability on irregular Lake Ness.
    test_custom_t_span_independent_ic_bc_and_source                 Validates t_span scaling, independent ic/bc, and source injection.
    test_three_arg_and_non_vectorizable_time_varying_bc_and_source  Validates 3-arg and per-step non-vectorizable BC/source evaluation.
    test_wave_accuracy_arrays_and_damping                           Validates Wave accuracy, array equivalence, and HHT damping.
    test_wave_irregular_star_cloud_stability                        Validates long-horizon Wave stability on a generated star cloud.
    test_wave_symmetric_pure_dirichlet_and_hht_alpha_invariance     Validates boundary-preserving symmetry and HHT-alpha CPU/CUDA parity.
    test_gpu_without_cupy_raises_importerror                        Validates ImportError when CUDA is requested without CuPy.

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
from conftest import HAS_CUPY, NESS_CLOUD_PATH, generate_square_cloud

from mGFD import PDE, Cloud, Dirichlet, Neumann, Solver
from mGFD.exceptions import CloudShapeError, InputTypeError, OperatorFormatError
from mGFD.spatial import compute_sparse_matrix
from mGFD.spatial.neighbors import compute_neighbors


def test_input_validation_and_exceptions() -> None:
    """Validates CloudShapeError, InputTypeError, and OperatorFormatError across the OOP API."""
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


def test_oop_cloud_boundaries_and_vtk_export(tmp_path: Path) -> None:
    """Validates Cloud properties, scalar/callable BCs, composite set_boundary, and VTK export."""
    p = generate_square_cloud(6)
    cloud = Cloud.from_array(p)
    assert cloud.num_nodes == 36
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


def test_stationary_poisson_and_array_equivalence() -> None:
    """Validates stationary Poisson accuracy and exact equivalence between callable and array inputs."""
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
    """Validates 1st-order transient Heat accuracy and callable-vs-array equivalence."""
    p = generate_square_cloud(11)
    v = 0.2
    f_func = (
        lambda x, y, t=0.0, coef=None: np.exp(-2.0 * np.pi**2 * v * t)
        * np.cos(np.pi * x)
        * np.cos(np.pi * y)
    )
    ic = lambda x, y: np.cos(np.pi * x) * np.cos(np.pi * y)
    cloud = Cloud.from_array(p)

    res = Solver(
        cloud.set_boundary(Dirichlet(f_func)),
        PDE(operator=[0, 0, 2 * v, 0, 2 * v, 0], ic=ic, order=1),
        verbose=False,
    ).solve(dt=0.01)
    u_ex_end = f_func(p[:, 0], p[:, 1], 1.0)
    assert res.converged and float(np.sqrt(np.mean((res.solution[:, -1] - u_ex_end) ** 2))) < 1e-1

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


def test_explicit_parabolic_stability_on_lake_ness() -> None:
    """Validates explicit parabolic Heat and Advection-Diffusion stability and accuracy on Lake Ness."""
    cloud_ness = Cloud.from_csv(str(NESS_CLOUD_PATH))
    nu = 0.05
    u_heat = (
        lambda x, y, t: np.exp(-2.0 * nu * (np.pi**2) * t) * np.sin(np.pi * x) * np.sin(np.pi * y)
    )
    pde_h = PDE(
        operator=[0.0, 0.0, 2.0 * nu, 0.0, 2.0 * nu, 0.0],
        ic=lambda x, y: u_heat(x, y, 0.0),
        order=1,
    )
    res_h = Solver(
        cloud_ness.set_boundary(Dirichlet(u_heat)), pde_h, implicit=False, cfl=0.5, verbose=False
    ).solve(t_span=(0.0, 0.2))
    ex_h = u_heat(cloud_ness.p[:, 0], cloud_ness.p[:, 1], 0.2)
    assert res_h.converged and np.all(np.isfinite(res_h.solution))
    assert float(np.sqrt(np.mean((res_h.solution[:, -1] - ex_h) ** 2))) < 2e-2

    vx, vy = 0.15, 0.10
    u_ad = lambda x, y, t: np.exp(-2.0 * nu * t) * np.sin(x - vx * t) * np.sin(y - vy * t)
    pde_ad = PDE(
        operator=[-vx, -vy, 2.0 * nu, 0.0, 2.0 * nu, 0.0], ic=lambda x, y: u_ad(x, y, 0.0), order=1
    )
    res_ad = Solver(
        cloud_ness.set_boundary(Dirichlet(u_ad)), pde_ad, implicit=False, cfl=0.5, verbose=False
    ).solve(t_span=(0.0, 0.2))
    ex_ad = u_ad(cloud_ness.p[:, 0], cloud_ness.p[:, 1], 0.2)
    assert res_ad.converged and np.all(np.isfinite(res_ad.solution))
    assert float(np.sqrt(np.mean((res_ad.solution[:, -1] - ex_ad) ** 2))) < 2e-2


def test_custom_t_span_independent_ic_bc_and_source() -> None:
    """Validates custom physical t_span intervals, decoupled ic/bc values, and positive forcing injection."""
    p = np.array(
        [[0.0, 0.0, 0], [1.0, 0.0, 1], [-1.0, 0.0, 1], [0.0, 1.0, 1], [0.0, -1.0, 1]],
        dtype=np.float64,
    )
    cloud = Cloud.from_array(p)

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


def test_three_arg_and_non_vectorizable_time_varying_bc_and_source() -> None:
    """Validates strictly 3-argument and scalar-t non-vectorizable BC/source callables without freezing at t_0."""
    cloud = Cloud.from_csv(str(NESS_CLOUD_PATH))
    p = cloud.p
    boun = p[:, 2] == 1.0

    def bc_nonvec(x: np.ndarray, y: np.ndarray, t: float) -> np.ndarray:
        phase = 1.0 if t >= 0.0 else 0.0
        return phase * np.cos(np.pi * t) * np.sin(np.pi * (x + y))

    c = float(np.sqrt(0.5))
    pde_w = PDE(
        operator=[0.0, 0.0, 2.0 * c**2, 0.0, 2.0 * c**2, 0.0],
        ic=lambda x, y: bc_nonvec(x, y, 0.0),
        g=0.0,
        order=2,
    )
    res_w = Solver(cloud.set_boundary(Dirichlet(bc_nonvec)), pde_w, verbose=False).solve(
        t_span=(0.0, 0.5), dt=0.01
    )
    ex_w = bc_nonvec(p[:, 0], p[:, 1], 0.5)
    assert float(np.max(np.abs(res_w.solution[boun, -1] - ex_w[boun]))) < 1e-12
    assert float(np.sqrt(np.mean((res_w.solution[:, -1] - ex_w) ** 2))) < 2e-2

    def u_heat_lin(x: np.ndarray, y: np.ndarray, t: float) -> np.ndarray:
        mult = (1.0 + t) if t >= 0.0 else 1.0
        return mult * (x**2 + y**2)

    def src_nonvec(x: np.ndarray, y: np.ndarray, t: float) -> np.ndarray:
        mult = (1.0 + t) if t >= 0.0 else 1.0
        return (x**2 + y**2) - 4.0 * mult

    p_sq = generate_square_cloud(n=13, jitter=0.12, seed=5)
    pde_h = PDE(
        operator=[0.0, 0.0, 2.0, 0.0, 2.0, 0.0],
        ic=lambda x, y: u_heat_lin(x, y, 0.0),
        source=src_nonvec,
        order=1,
    )
    res_h = Solver(Cloud(p_sq).set_boundary(Dirichlet(u_heat_lin)), pde_h, verbose=False).solve(
        t_span=(0.0, 0.2), dt=0.01
    )
    ex_h = u_heat_lin(p_sq[:, 0], p_sq[:, 1], 0.2)
    assert res_h.converged and float(np.sqrt(np.mean((res_h.solution[:, -1] - ex_h) ** 2))) < 2e-3


def test_wave_accuracy_arrays_and_damping() -> None:
    """Validates 2nd-order Wave accuracy, callable-vs-array equivalence, and HHT-alpha velocity damping."""
    p = generate_square_cloud(11)
    c = float(np.sqrt(0.5))
    f_func = lambda x, y, t=0.0, coef=None: np.cos(np.pi * t) * np.sin(np.pi * (x + y))
    ic = lambda x, y: np.sin(np.pi * (x + y))
    g_func = lambda x, y, t=0.0, coef=None: -np.pi * np.sin(np.pi * t) * np.sin(np.pi * (x + y))
    cloud = Cloud.from_array(p)

    res = Solver(
        cloud.set_boundary(Dirichlet(f_func)),
        PDE(operator=[0, 0, 2 * c**2, 0, 2 * c**2, 0], ic=ic, g=0.0, order=2),
        verbose=False,
    ).solve(dt=0.01)
    assert (
        res.converged
        and float(np.sqrt(np.mean((res.solution[:, -1] - f_func(p[:, 0], p[:, 1], 1.0)) ** 2)))
        < 2e-1
    )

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


def test_wave_irregular_star_cloud_stability(tmp_path: Path) -> None:
    """Validates Wave stability on an irregular star-shaped natural point cloud without polluting cwd."""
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


def test_wave_symmetric_pure_dirichlet_and_hht_alpha_invariance() -> None:
    """Validates pure-Dirichlet symmetric=True properties, alpha=0.0 default, and HHT-alpha CPU/CUDA parity."""
    p = generate_square_cloud(n=21, jitter=0.15, seed=13)
    inner = p[:, 2] == 0.0
    boun = ~inner
    vec = compute_neighbors(p, 15, min_neighbors=9)
    L_lap = np.array([0.0, 0.0, 2.0, 0.0, 2.0], dtype=np.float64)
    K_raw = compute_sparse_matrix(p, vec, L_lap, symmetric=False)
    K_sym = compute_sparse_matrix(p, vec, L_lap, symmetric=True)

    K_ii = K_sym[inner][:, inner]
    assert (K_ii - K_ii.T).tocsr().nnz == 0
    assert np.all(np.abs(np.asarray(K_sym[inner].sum(axis=1)).ravel()) <= 1e-12)
    assert np.allclose(K_sym.diagonal()[boun], 1.0)
    assert float(np.max(np.linalg.eigvalsh(K_ii.toarray()))) <= 1e-12
    assert np.allclose(
        K_sym[inner][:, boun].toarray(),
        np.maximum(0.0, K_raw[inner][:, boun].toarray()),
        rtol=1e-12,
        atol=1e-12,
    )

    c = float(np.sqrt(0.5))
    u_ex = lambda x, y, t: np.cos(np.pi * t) * np.sin(np.pi * (x + y))
    pde0 = PDE(
        operator=[0.0, 0.0, 2.0 * c**2, 0.0, 2.0 * c**2, 0.0],
        ic=lambda x, y: u_ex(x, y, 0.0),
        g=0.0,
        order=2,
    )
    res_def = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde0, symmetric=True, verbose=False
    ).solve(t_span=(0.0, 1.0), dt=0.01)
    exact_end = u_ex(p[:, 0], p[:, 1], 1.0)
    rmses_cpu = {}
    sol_zero = None

    for alpha in (0.0, -0.05, -0.10, -0.30):
        pde_a = PDE(
            operator=[0.0, 0.0, 2.0 * c**2, 0.0, 2.0 * c**2, 0.0],
            ic=lambda x, y: u_ex(x, y, 0.0),
            g=0.0,
            order=2,
            coef={"alpha": alpha},
        )
        res_c = Solver(
            Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde_a, symmetric=True, verbose=False
        ).solve(t_span=(0.0, 1.0), dt=0.01)
        if alpha == 0.0:
            sol_zero = res_c.solution
        err_c = float(np.sqrt(np.mean((res_c.solution[:, -1] - exact_end) ** 2)))
        rmses_cpu[alpha] = err_c
        assert res_c.converged and err_c < 4.5e-2

        if HAS_CUPY:
            res_g = Solver(
                Cloud(p.copy()).set_boundary(Dirichlet(u_ex)),
                pde_a,
                device="cuda",
                symmetric=True,
                verbose=False,
            ).solve(t_span=(0.0, 1.0), dt=0.01)
            assert res_g.converged and float(np.max(np.abs(res_g.solution - res_c.solution))) < 1e-6

    res_asym = Solver(
        Cloud(p.copy()).set_boundary(Dirichlet(u_ex)), pde0, symmetric=False, verbose=False
    ).solve(t_span=(0.0, 1.0), dt=0.01)
    assert (
        res_asym.converged
        and float(np.sqrt(np.mean((res_asym.solution[:, -1] - exact_end) ** 2))) < 1.2e-2
    )
    assert sol_zero is not None and float(np.max(np.abs(res_def.solution - sol_zero))) < 1e-14
    assert max(rmses_cpu.values()) - min(rmses_cpu.values()) < 2e-3


def test_gpu_without_cupy_raises_importerror(monkeypatch: pytest.MonkeyPatch) -> None:
    """Validates ImportError when CUDA backend is requested without CuPy installed."""
    monkeypatch.setitem(sys.modules, "cupy", None)
    cloud = Cloud.from_array(generate_square_cloud(3))
    solver = Solver(
        cloud.set_boundary(Dirichlet(0.0)), PDE.poisson(source=1.0), device="cuda", verbose=False
    )
    with pytest.raises(ImportError, match="CuPy is not installed"):
        solver.solve()


def test_cloud_properties_and_pde_factories() -> None:
    """Validates Cloud.x/y/flags/__len__ and PDE convenience constructors."""
    p = generate_square_cloud(15, jitter=0.12, seed=7)
    cloud = Cloud.from_array(p)
    assert len(cloud) == cloud.num_nodes == p.shape[0]
    assert np.array_equal(cloud.x, p[:, 0])
    assert np.array_equal(cloud.y, p[:, 1])
    assert np.array_equal(cloud.flags, p[:, 2])

    pde_p = PDE.poisson(source=lambda x, y: 10.0 * np.exp(2.0 * x + y))
    assert pde_p.order == 0 and np.allclose(pde_p.operator, [0.0, 0.0, 2.0, 0.0, 2.0, 0.0])
    assert "PDE(order=0" in repr(pde_p)

    u_ex = lambda x, y: 2.0 * np.exp(2.0 * x + y)
    res_p = Solver(
        cloud.set_boundary(Dirichlet(u_ex)), pde_p, spatial_order=4, verbose=False
    ).solve()
    assert res_p.converged
    assert float(np.sqrt(np.mean((res_p.solution - u_ex(cloud.x, cloud.y)) ** 2))) < 1e-3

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


def test_cloud_geometry_builders_and_result_error() -> None:
    """Validates Cloud.unit_square, Cloud.disk, and SolverResult.error() for stationary and transient PDEs."""
    sq = Cloud.unit_square(n=13, x_bounds=(-1.0, 1.0), y_bounds=(0.0, 2.0), jitter=0.15, seed=3)
    assert len(sq) == 169
    assert int(np.sum(sq.boundary_mask)) == 48 and int(np.sum(sq.interior_mask)) == 121
    assert np.all((sq.x >= -1.0) & (sq.x <= 1.0) & (sq.y >= 0.0) & (sq.y <= 2.0))

    dk = Cloud.disk(n_radial=10, radius=1.5, center=(0.5, -0.5), jitter=0.12, seed=5)
    assert int(np.sum(dk.boundary_mask)) > 0 and int(np.sum(dk.interior_mask)) > 0
    radii = np.hypot(dk.x - 0.5, dk.y + 0.5)
    assert np.allclose(radii[dk.boundary_mask], 1.5, atol=1e-12)
    assert np.all(radii[dk.interior_mask] < 1.5)

    u_ex = lambda x, y: np.sin(x) * np.cos(y)
    res_s = Solver(
        dk.set_boundary(Dirichlet(u_ex)),
        PDE.poisson(source=lambda x, y: -2.0 * np.sin(x) * np.cos(y)),
        spatial_order=4,
        verbose=False,
    ).solve()
    err_callable = res_s.error(u_ex)
    err_array = res_s.error(u_ex(dk.x, dk.y))
    assert np.isclose(err_callable["rmse"], err_array["rmse"])
    assert err_callable["rmse"] < 1e-4 and err_callable["max_abs"] >= err_callable["rmse"]
    assert err_callable["rel_l2"] < 1e-4

    with pytest.raises(ValueError, match="n >= 3"):
        Cloud.unit_square(n=2)
    with pytest.raises(ValueError, match="radius > 0"):
        Cloud.disk(radius=0.0)


def test_bdf_time_schemes_and_fourth_order_heat() -> None:
    """Validates BDF2/3/4 parabolic time schemes and automatic O(h^4) BDF4 temporal order."""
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
