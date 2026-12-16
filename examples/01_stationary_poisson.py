"""
examples.01_stationary_poisson - Stationary Poisson Equation on a Star Domain

Overview:
    Solves ``u_xx + u_yy = f(x, y)`` with exact Dirichlet boundary values using
    fourth-order mGFD stencils and validates RMSE against the analytical solution.

Public API:
    main        Run the stationary Poisson tutorial on a synthetic star cloud.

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


def main() -> None:
    """
    Run the stationary Poisson tutorial on a synthetic star cloud.
    """
    # 1. Generate a 2D point cloud from a star-shaped boundary contour.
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

    # 2. Define the analytical solution u(x, y) = sin(pi x) sin(pi y) and forcing f = Lap(u).
    def u_exact_fn(x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """
        Evaluate the exact analytical Poisson solution.

        Parameters
        ----------
        x : ndarray of float, shape (m,)
            Horizontal node coordinates.
        y : ndarray of float, shape (m,)
            Vertical node coordinates.

        Returns
        -------
        ndarray of float, shape (m,)
            Analytical field values at ``(x, y)``.
        """
        return np.sin(np.pi * x) * np.sin(np.pi * y)

    def source_fn(x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """
        Evaluate the Laplacian forcing term corresponding to ``u_exact_fn``.

        Parameters
        ----------
        x : ndarray of float, shape (m,)
            Horizontal node coordinates.
        y : ndarray of float, shape (m,)
            Vertical node coordinates.

        Returns
        -------
        ndarray of float, shape (m,)
            Forcing values at ``(x, y)``.
        """
        return -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.sin(np.pi * y)

    # 3. Configure boundary conditions, PDE, and fourth-order AMG solver.
    domain = cloud.set_boundary(Dirichlet(u_exact_fn))
    pde = PDE.poisson(source=source_fn)

    solver = Solver(domain, pde, spatial_order=4, linear_solver="amg", verbose=True)
    result = solver.solve()

    # 4. Evaluate RMSE against the exact solution and render the surface plot.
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
