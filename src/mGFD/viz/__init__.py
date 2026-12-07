"""
mGFD.viz - Visualization Utilities

Overview:
    Exposes plotting and animation utilities for point clouds as well as stationary and
    transient PDE solutions computed by mGFD.

Public API:
    plot_stationary         3D plot of a stationary solution (with optional exact comparison).
    plot_transient          Animated 3D visualization of a transient solution history.
    plot_transient_steps    Save multi-panel snapshots at representative time steps.
    create_visualization    Plot boundary and interior nodes of a generated point cloud.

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
        SIIIA-MATH: Soluciones de Ingeniería. México.

    Based on the theoretical concepts presented in:
        "mGFD: A meshless generalized finite difference method",
        Gerardo Tinoco-Guerrero, Francisco Javier Domínguez-Mota, José Alberto Guzmán-Torres,
        Gabriela Pedraza-Jiménez, José Gerardo Tinoco-Ruiz,
        Computers & Mathematics with Applications, Volume 195 (2025) 396-418.
        https://doi.org/10.1016/j.camwa.2025.07.034

Date:
    March, 2026.
Last Modification:
    December, 2026.
"""

from mGFD.cloud_generator.visualization import create_visualization                                                                     # Point cloud figure renderer.
from mGFD.viz.graph import plot_stationary, plot_transient, plot_transient_steps                                                        # PDE solution plotting helpers.

__all__ = [                                                                                                                             # Public visualization symbols.
    "plot_stationary",                                                                                                                  # Stationary solution plotter.
    "plot_transient",                                                                                                                   # Transient solution animator.
    "plot_transient_steps",                                                                                                             # Transient snapshot plotter.
    "create_visualization",                                                                                                             # Point cloud scatter renderer.
]                                                                                                                                       # End public exports.
