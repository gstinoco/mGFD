"""Example 01: Stationary Poisson equation on a star-shaped domain.

Solves ``u_xx + u_yy = f(x, y)`` with exact Dirichlet boundary values using
fourth-order mGFD stencils and validates RMSE against the analytical solution.
"""

import csv
import os
import tempfile

import numpy as np

from mGFD import PDE, Cloud, Dirichlet, Solver


def main() -> None:
    """Run the stationary Poisson tutorial on a synthetic star cloud."""
    star_contour = [
        (0.50, 1.00),
        (0.65, 0.65),
        (1.00, 0.50),
        (0.65, 0.35),
        (0.50, 0.00),
        (0.35, 0.35),
        (0.00, 0.50),
        (0.35, 0.65),
    ]

    with tempfile.TemporaryDirectory() as tmpdir:
        contour_file = os.path.join(tmpdir, "star_contour.csv")
        cloud_file = os.path.join(tmpdir, "star_cloud.csv")
        with open(contour_file, "w", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(["x", "y"])
            writer.writerows(star_contour)

        cloud = Cloud.generate_natural(
            contour_file, cloud_file, cloud_size=0.03, save=False, show=False
        )

    print(f"Generated {cloud}")

    # Analytical solution u(x, y) = sin(pi x) sin(pi y) and forcing f = Lap(u)
    u_exact_fn = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)
    source_fn = lambda x, y: -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.sin(np.pi * y)

    domain = cloud.set_boundary(Dirichlet(u_exact_fn))
    # Equivalent to PDE(operator=[0, 0, 2, 0, 2, 0], source=source_fn, order=0)
    pde = PDE.poisson(source=source_fn)

    solver = Solver(domain, pde, spatial_order=4, linear_solver="amg", verbose=True)
    result = solver.solve()

    rmse = float(np.sqrt(np.mean((result.solution - u_exact_fn(cloud.x, cloud.y)) ** 2)))
    print(
        f"Solved in {result.compute_time:.4f} s | RMSE = {rmse:.3e} | iters = {result.iterations}"
    )

    result.plot(
        save=False,
        show=True,
        filename="01_poisson_result",
        title="mGFD Solution: Poisson on Star Domain",
    )


if __name__ == "__main__":
    main()
