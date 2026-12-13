"""Example 02: Transient heat equation on a star-shaped domain.

Solves ``u_t = nu * (u_xx + u_yy) + F(x, y, t)`` with time-dependent Dirichlet
boundaries and a localized pulsating heat source using Crank-Nicolson stepping.
"""

import csv
import os
import tempfile

import numpy as np

from mGFD import PDE, Cloud, Dirichlet, Solver


def main() -> None:
    """Run the transient heat diffusion tutorial on a synthetic star cloud."""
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

    nu = 0.08
    bc_fn = lambda x, y, t: (
        np.exp(-2.0 * (np.pi**2) * nu * t) * np.sin(np.pi * x) * np.sin(np.pi * y)
    )
    ic_fn = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)
    source_fn = lambda x, y, t: (
        10.0 * np.sin(4.0 * np.pi * t) * np.exp(-50.0 * ((x - 0.5) ** 2 + (y - 0.5) ** 2))
    )

    domain = cloud.set_boundary(Dirichlet(bc_fn))
    # Equivalent to PDE(operator=[0, 0, 2*nu, 0, 2*nu, 0], ic=ic_fn, source=source_fn, order=1)
    pde = PDE.heat(nu=nu, ic=ic_fn, source=source_fn)

    t_span = (0.0, 2.0)
    solver = Solver(domain, pde, nvec=15, cfl=0.5, verbose=True)
    result = solver.solve(t_span=t_span)

    print(
        f"Solved in {result.compute_time:.4f} s "
        f"(dt = {result.dt:.6f}, t_steps = {result.t_steps})"
    )
    result.plot(
        save=False,
        show=True,
        filename="02_heat_result",
        title="mGFD Solution: Heat Equation",
        t_span=t_span,
    )


if __name__ == "__main__":
    main()
