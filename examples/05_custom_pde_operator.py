"""
examples.05_custom_pde_operator - Custom Anisotropic Advection-Diffusion-Reaction PDE

Overview:
    Demonstrates the general ``PDE(operator=...)`` interface with cross-derivative
    and reaction terms:
    ``u_t = -0.5 u_x - 0.2 u_y + 0.1 u_xx + 0.05 u_xy + 0.01 u_yy - 2.0 u + F(x, y, t)``.

Public API:
    main        Solve a custom anisotropic advection-diffusion-reaction PDE on a hexagon.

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
    Solve a custom anisotropic advection-diffusion-reaction PDE on a hexagon.
    """
    # 1. Generate a hexagonal point cloud with homogeneous Dirichlet boundaries.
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

    # 2. Define the custom operator [D, E, 2*A, B, 2*C, F], initial state, and forcing.
    # Factors of 2 match the 1/2 coefficients on dx^2 and dy^2 in Taylor's expansion.
    custom_operator = [
        -0.50,  # D: u_x
        -0.20,  # E: u_y
        2.0 * 0.10,  # 2*A: u_xx (A = 0.10)
        0.05,  # B: u_xy
        2.0 * 0.01,  # 2*C: u_yy (C = 0.01)
        -2.00,  # F: reaction term u
    ]

    def ic_fn(x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """
        Evaluate the Gaussian initial concentration profile.

        Parameters
        ----------
        x : ndarray of float, shape (m,)
            Horizontal node coordinates.
        y : ndarray of float, shape (m,)
            Vertical node coordinates.

        Returns
        -------
        ndarray of float, shape (m,)
            Initial state values.
        """
        return np.exp(-50.0 * (x**2 + (y - 0.5) ** 2))

    def source_fn(x: np.ndarray, y: np.ndarray, t: float) -> np.ndarray:
        """
        Evaluate the oscillatory localized source term.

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
        return 10.0 * np.sin(10.0 * np.pi * t) * np.exp(-100.0 * (x**2 + (y - 0.5) ** 2))

    # 3. Solve with upwind advection stencils and plot the resulting animation.
    pde = PDE(operator=custom_operator, ic=ic_fn, source=source_fn, order=1)
    solver = Solver(domain, pde, nvec=15, cfl=0.3, upwind=True, verbose=True)
    result = solver.solve(t_span=(0.0, 1.0))

    print(f"Solved custom PDE in {result.compute_time:.4f} s ({result.t_steps} steps)")
    result.plot(save=False, show=True, title="Custom Anisotropic ADR PDE (mGFD)")


if __name__ == "__main__":
    main()
