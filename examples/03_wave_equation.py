"""Example 03: Second-order wave equation on a smooth star-shaped domain.

Solves ``u_tt + eta * u_t = c^2 * (u_xx + u_yy)`` with conservative Laplacian
symmetrization (``symmetric=True``), HHT-alpha numerical damping, and ParaView
VTK export.
"""

import csv
import os
import tempfile

import numpy as np

from mGFD import PDE, Cloud, Dirichlet, Solver


def main() -> None:
    """Run the damped hyperbolic wave tutorial on a parametric star cloud."""
    theta = np.linspace(0.0, 2.0 * np.pi, 150)
    r_star = 0.5 + 0.15 * np.sin(5.0 * theta)
    star_contour = [
        (0.5 + r_star[i] * np.cos(theta[i]), 0.5 + r_star[i] * np.sin(theta[i]))
        for i in range(len(theta))
    ]

    with tempfile.TemporaryDirectory() as tmpdir:
        contour_file = os.path.join(tmpdir, "star_contour_wave.csv")
        cloud_file = os.path.join(tmpdir, "star_cloud_wave.csv")
        with open(contour_file, "w", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(["x", "y"])
            writer.writerows(star_contour)

        cloud = Cloud.generate_natural(
            contour_file, cloud_file, cloud_size=0.02, save=False, show=False
        )

        print(f"Generated {cloud}")

        domain = cloud.set_boundary(Dirichlet(0.0))
        ic_fn = lambda x, y: np.exp(-100.0 * ((x - 0.5) ** 2 + (y - 0.5) ** 2))
        pde = PDE.wave(c=0.5, ic=ic_fn, g=0.0, damping=0.05, alpha=-0.25)

        t_span = (0.0, 3.0)
        solver = Solver(domain, pde, nvec=16, cfl=0.1, symmetric=True, verbose=True)
        result = solver.solve(t_span=t_span)

        print(
            f"Solved in {result.compute_time:.4f} s "
            f"(dt = {result.dt:.6f}, t_steps = {result.t_steps})"
        )

        vtk_path = os.path.join(tmpdir, "wave_solution.vtp")
        result.export_vtk(vtk_path)
        print(f"Exported ParaView series to {os.path.join(tmpdir, 'VTK')}")

    result.plot(
        save=False,
        show=True,
        filename="03_wave_result",
        title="mGFD Solution: Wave Equation",
        t_span=t_span,
    )


if __name__ == "__main__":
    main()
