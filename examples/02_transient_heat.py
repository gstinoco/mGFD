"""
examples.02_transient_heat - Transient Heat Equation on a Star Domain

Overview:
    Solves ``u_t = nu * (u_xx + u_yy) + F(x, y, t)`` with time-dependent Dirichlet
    boundaries and a localized pulsating heat source using Crank-Nicolson stepping.

Public API:
    main        Run the transient heat diffusion tutorial on a synthetic star cloud.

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
    Run the transient heat diffusion tutorial on a synthetic star cloud.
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

    # 2. Define thermal diffusivity, boundary values, initial field, and heat source.
    nu = 0.08

    def bc_fn(x: np.ndarray, y: np.ndarray, t: float) -> np.ndarray:
        """
        Evaluate the time-dependent Dirichlet boundary temperature.

        Parameters
        ----------
        x : ndarray of float, shape (m,)
            Horizontal boundary coordinates.
        y : ndarray of float, shape (m,)
            Vertical boundary coordinates.
        t : float
            Current simulation time.

        Returns
        -------
        ndarray of float, shape (m,)
            Prescribed boundary temperature values.
        """
        return np.exp(-2.0 * (np.pi**2) * nu * t) * np.sin(np.pi * x) * np.sin(np.pi * y)

    def ic_fn(x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """
        Evaluate the initial temperature profile at ``t = 0``.

        Parameters
        ----------
        x : ndarray of float, shape (m,)
            Horizontal node coordinates.
        y : ndarray of float, shape (m,)
            Vertical node coordinates.

        Returns
        -------
        ndarray of float, shape (m,)
            Initial temperature distribution.
        """
        return np.sin(np.pi * x) * np.sin(np.pi * y)

    def source_fn(x: np.ndarray, y: np.ndarray, t: float) -> np.ndarray:
        """
        Evaluate the localized pulsating heat source term.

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
            Source intensity at ``(x, y, t)``.
        """
        return 10.0 * np.sin(4.0 * np.pi * t) * np.exp(-50.0 * ((x - 0.5) ** 2 + (y - 0.5) ** 2))

    # 3. Assemble domain, heat PDE, and run transient integration.
    domain = cloud.set_boundary(Dirichlet(bc_fn))
    pde = PDE.heat(nu=nu, ic=ic_fn, source=source_fn)

    t_span = (0.0, 2.0)
    solver = Solver(domain, pde, nvec=15, cfl=0.5, verbose=True)
    result = solver.solve(t_span=t_span)

    # 4. Report runtime metrics and render the transient animation.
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
