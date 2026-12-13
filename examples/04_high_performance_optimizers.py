"""Example 04: High-performance linear solvers (direct, NativeAMG, CUDA, matrix-free).

Compares CPU direct LU (``spsolve``), CPU ``NativeAMG``, optional CUDA GPU
acceleration, and matrix-free operator evaluation (``compute_K_matvec``) on an
advection-diffusion plume over a kite-shaped domain.
"""

import csv
import os
import tempfile

import numpy as np

from mGFD import PDE, Cloud, Dirichlet, Solver
from mGFD.spatial import compute_K_matvec


def main() -> None:
    """Benchmark direct, NativeAMG, CUDA, and matrix-free paths on a kite cloud."""
    kite_contour = [
        (1.00, 0.50),
        (0.85, 0.70),
        (0.50, 1.00),
        (0.15, 0.70),
        (0.00, 0.50),
        (0.15, 0.30),
        (0.50, 0.00),
        (0.85, 0.30),
    ]

    with tempfile.TemporaryDirectory() as tmpdir:
        contour_file = os.path.join(tmpdir, "kite_contour.csv")
        cloud_file = os.path.join(tmpdir, "kite_cloud.csv")
        with open(contour_file, "w", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(["x", "y"])
            writer.writerows(kite_contour)

        cloud = Cloud.generate_natural(
            contour_file, cloud_file, cloud_size=0.015, save=False, show=False
        )

    print(f"Generated {cloud}")

    domain = cloud.set_boundary(Dirichlet(0.0))
    ic_fn = lambda x, y: np.exp(-30.0 * ((x - 0.25) ** 2 + (y - 0.25) ** 2))
    source_fn = lambda x, y, t: 3.0 * np.exp(-30.0 * ((x - 0.25) ** 2 + (y - 0.25) ** 2))
    pde = PDE.advection_diffusion(vx=0.15, vy=0.15, nu=0.01, ic=ic_fn, source=source_fn)
    t_span = (0.0, 1.5)

    # 1. CPU direct sparse LU (spsolve)
    res_cpu = Solver(domain, pde, device="cpu", cfl=0.5, implicit=True, verbose=False).solve(
        t_span=t_span
    )
    print(f"CPU spsolve:   {res_cpu.compute_time:.4f} s ({res_cpu.t_steps} steps)")

    # 2. CPU zero-dependency NativeAMG
    res_amg = Solver(
        domain,
        pde,
        device="cpu",
        linear_solver="amg",
        amg_backend="native",
        cfl=0.5,
        implicit=True,
        verbose=False,
    ).solve(t_span=t_span)
    amg_diff = float(np.max(np.abs(res_amg.solution - res_cpu.solution)))
    print(f"CPU NativeAMG: {res_amg.compute_time:.4f} s (max diff vs spsolve: {amg_diff:.2e})")

    # 3. Optional CUDA GPU execution
    try:
        res_cuda = Solver(
            domain, pde, device="cuda", linear_solver="amg", cfl=0.5, implicit=True, verbose=False
        ).solve(t_span=t_span)
        cuda_diff = float(np.max(np.abs(res_cuda.solution - res_cpu.solution)))
        print(f"CUDA NativeAMG: {res_cuda.compute_time:.4f} s (max diff vs CPU: {cuda_diff:.2e})")
    except ImportError:
        print("CUDA NativeAMG: skipped (CuPy not installed)")

    # 4. Matrix-free operator evaluation via compute_K_matvec
    vec = cloud.compute_neighbors(nvec=15)
    assert pde.operator is not None
    matvec = compute_K_matvec(cloud.points, vec, pde.operator)
    Lu_end = matvec(res_cpu.solution[:, -1])
    print(f"Matrix-free ||K @ u_end||_2 = {float(np.linalg.norm(Lu_end)):.4e}")

    res_cpu.plot(
        save=False,
        show=True,
        filename="04_optimizers_result",
        title="mGFD Solution: Advection-Diffusion",
        t_span=t_span,
    )


if __name__ == "__main__":
    main()
