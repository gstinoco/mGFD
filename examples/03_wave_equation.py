"""
examples.03_wave_equation - Second-Order Wave Equation on a Smooth Star Domain

Overview:
    Solves ``u_tt + eta * u_t = c^2 * (u_xx + u_yy)`` with conservative Laplacian
    symmetrization (``symmetric=True``), HHT-alpha numerical damping, and ParaView
    VTK export.

Public API:
    main        Run the damped hyperbolic wave tutorial on a parametric star cloud.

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
    Run the damped hyperbolic wave tutorial on a parametric star cloud.
    """
    # 1. Sample a smooth five-lobe star boundary contour.
    theta = np.linspace(0.0, 2.0 * np.pi, 150)
    r_star = 0.5 + 0.15 * np.sin(5.0 * theta)
    star_contour = [
        (0.5 + r_star[i] * np.cos(theta[i]), 0.5 + r_star[i] * np.sin(theta[i]))
        for i in range(len(theta))
    ]

    def ic_fn(x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """
        Evaluate the Gaussian initial wave displacement at ``t = 0``.

        Parameters
        ----------
        x : ndarray of float, shape (m,)
            Horizontal node coordinates.
        y : ndarray of float, shape (m,)
            Vertical node coordinates.

        Returns
        -------
        ndarray of float, shape (m,)
            Initial wave displacement field.
        """
        return np.exp(-100.0 * ((x - 0.5) ** 2 + (y - 0.5) ** 2))

    # 2. Generate the point cloud, solve the damped wave PDE, and export VTK series.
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

    # 3. Render the transient wave animation.
    result.plot(
        save=False,
        show=True,
        filename="03_wave_result",
        title="mGFD Solution: Wave Equation",
        t_span=t_span,
    )


if __name__ == "__main__":
    main()
