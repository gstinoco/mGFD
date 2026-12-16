"""
examples.04_high_performance_optimizers - Direct, NativeAMG, CUDA, and Matrix-Free Solvers

Overview:
    Compares CPU direct LU (``spsolve``), CPU ``NativeAMG``, optional CUDA GPU
    acceleration, and matrix-free operator evaluation (``compute_K_matvec``) on an
    advection-diffusion plume over a kite-shaped domain.

Public API:
    main        Benchmark direct, NativeAMG, CUDA, and matrix-free paths on a kite cloud.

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
    August, 2026.
Last Modification:
    December, 2026.
"""

import csv
import os
import tempfile

import numpy as np

from mGFD import PDE, Cloud, Dirichlet, Solver
from mGFD.spatial import compute_K_matvec


def main() -> None:
    """
    Benchmark direct, NativeAMG, CUDA, and matrix-free paths on a kite cloud.
    """
    # 1. Generate the kite-shaped point cloud and configure the advection-diffusion PDE.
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

    def ic_fn(x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """
        Evaluate the Gaussian initial plume distribution.

        Parameters
        ----------
        x : ndarray of float, shape (m,)
            Horizontal node coordinates.
        y : ndarray of float, shape (m,)
            Vertical node coordinates.

        Returns
        -------
        ndarray of float, shape (m,)
            Initial concentration field.
        """
        return np.exp(-30.0 * ((x - 0.25) ** 2 + (y - 0.25) ** 2))

    def source_fn(x: np.ndarray, y: np.ndarray, t: float) -> np.ndarray:
        """
        Evaluate the steady localized Gaussian plume source.

        Parameters
        ----------
        x : ndarray of float, shape (m,)
            Horizontal node coordinates.
        y : ndarray of float, shape (m,)
            Vertical node coordinates.
        t : float
            Current simulation time.

        Returns
        -------
        ndarray of float, shape (m,)
            Forcing values at ``(x, y, t)``.
        """
        _ = t
        return 3.0 * np.exp(-30.0 * ((x - 0.25) ** 2 + (y - 0.25) ** 2))

    domain = cloud.set_boundary(Dirichlet(0.0))
    pde = PDE.advection_diffusion(vx=0.15, vy=0.15, nu=0.01, ic=ic_fn, source=source_fn)
    t_span = (0.0, 1.5)

    # 2. CPU direct sparse LU (spsolve).
    res_cpu = Solver(domain, pde, device="cpu", cfl=0.5, implicit=True, verbose=False).solve(
        t_span=t_span
    )
    print(f"CPU spsolve:   {res_cpu.compute_time:.4f} s ({res_cpu.t_steps} steps)")

    # 3. CPU zero-dependency NativeAMG.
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

    # 4. Optional CUDA GPU execution.
    try:
        res_cuda = Solver(
            domain, pde, device="cuda", linear_solver="amg", cfl=0.5, implicit=True, verbose=False
        ).solve(t_span=t_span)
        cuda_diff = float(np.max(np.abs(res_cuda.solution - res_cpu.solution)))
        print(f"CUDA NativeAMG: {res_cuda.compute_time:.4f} s (max diff vs CPU: {cuda_diff:.2e})")
    except ImportError:
        print("CUDA NativeAMG: skipped (CuPy not installed)")

    # 5. Matrix-free operator evaluation via compute_K_matvec and visualization.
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
