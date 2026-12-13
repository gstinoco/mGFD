"""Example 05: Custom anisotropic advection-diffusion-reaction PDE.

Demonstrates the general ``PDE(operator=...)`` interface with cross-derivative
and reaction terms:

    u_t = -0.5 u_x - 0.2 u_y + 0.1 u_xx + 0.05 u_xy + 0.01 u_yy - 2.0 u + F(x, y, t)
"""

import csv
import os
import tempfile

import numpy as np

from mGFD import PDE, Cloud, Dirichlet, Solver


def main() -> None:
    """Solve a custom anisotropic advection-diffusion-reaction PDE on a hexagon."""
    hexagon_contour = [
        (0.866, 0.50),
        (0.433, 1.00),
        (-0.433, 1.00),
        (-0.866, 0.50),
        (-0.433, 0.00),
        (0.433, 0.00),
    ]

    with tempfile.TemporaryDirectory() as tmpdir:
        contour_file = os.path.join(tmpdir, "hex_contour.csv")
        cloud_file = os.path.join(tmpdir, "hex_cloud.csv")
        with open(contour_file, "w", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(["x", "y"])
            writer.writerows(hexagon_contour)

        cloud = Cloud.generate_natural(
            contour_file, cloud_file, cloud_size=0.03, save=False, show=False
        )

    print(f"Generated {cloud}")

    domain = cloud.set_boundary(Dirichlet(0.0))

    # Operator convention: [D, E, 2*A, B, 2*C, F] for
    # L u = A u_xx + B u_xy + C u_yy + D u_x + E u_y + F u
    # (factors of 2 match the 1/2 coefficients on dx^2 and dy^2 in Taylor's expansion).
    custom_operator = [
        -0.50,  # D: u_x
        -0.20,  # E: u_y
        2.0 * 0.10,  # 2*A: u_xx (A = 0.10)
        0.05,  # B: u_xy
        2.0 * 0.01,  # 2*C: u_yy (C = 0.01)
        -2.00,  # F: reaction term u
    ]

    ic_fn = lambda x, y: np.exp(-50.0 * (x**2 + (y - 0.5) ** 2))
    source_fn = lambda x, y, t: (
        10.0 * np.sin(10.0 * np.pi * t) * np.exp(-100.0 * (x**2 + (y - 0.5) ** 2))
    )

    pde = PDE(operator=custom_operator, ic=ic_fn, source=source_fn, order=1)
    solver = Solver(domain, pde, nvec=15, cfl=0.3, upwind=True, verbose=True)
    result = solver.solve(t_span=(0.0, 1.0))

    print(f"Solved custom PDE in {result.compute_time:.4f} s ({result.t_steps} steps)")
    result.plot(save=False, show=True, title="Custom Anisotropic ADR PDE (mGFD)")


if __name__ == "__main__":
    main()
