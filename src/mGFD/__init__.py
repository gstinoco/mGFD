"""
mGFD - Meshless Generalized Finite Differences for 2D PDEs

Overview:
    Top-level package entry point for the mGFD Python library, exposing the high-level
    object-oriented modeling interface, CPU and CUDA linear solvers, spatial stencil and
    adaptivity primitives, CFL time-stepping, and 2D point cloud generation routines.

Public API:
    __version__                 Package semantic version string.
    Cloud                       2D unstructured point cloud with flags, normals, and neighbors.
    Dirichlet                   Dirichlet boundary condition enforcing ``u = value``.
    Neumann                     Neumann boundary condition enforcing ``du/dn = value``.
    Domain                      Physical domain pairing a ``Cloud`` with boundary conditions.
    PDE                         Generalized linear 2D PDE definition and equation factories.
    Solver                      High-level CPU/CUDA PDE solver and h-adaptivity engine.
    SolverResult                Container for solution fields, neighbors, and solver telemetry.
    LinearSystemSolver          Direct, Krylov, and AMG linear system solver (CPU/CUDA).
    NativeAMG                   Native Algebraic Multigrid solver and preconditioner.
    solve_linear_system         Functional entry point for sparse linear system solves.
    compute_neighbors           Compute balanced 2D neighbor stars for every cloud node.
    compute_node_spacing        Compute minimum and average nearest-neighbor node spacing.
    compute_sparse_matrix       Assemble the sparse mGFD differential operator matrix.
    compute_gradient            Compute nodal spatial gradients on an unstructured point cloud.
    compute_error_indicator     Evaluate local a posteriori error indicators for adaptivity.
    refine_cloud                Insert certified interior nodes for meshless h-adaptivity.
    estimate_cfl_dt             Estimate stable time step, step count, and effective CFL.
    generate_cloud_natural      Generate an irregular 2D point cloud via Poisson-disk sampling.
    generate_cloud_regular      Generate a regular 2D grid point cloud inside a contour.
    reduce_points_by_region     Downsample cloud nodes selectively inside geometric regions.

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
    May, 2024.
Last Modification:
    December, 2026.
"""

from mGFD.cloud_generator import (
    generate_cloud_natural,
    generate_cloud_regular,
    reduce_points_by_region,
)
from mGFD.oop import PDE, Cloud, Dirichlet, Domain, Neumann, Solver
from mGFD.solvers.linear_solvers import LinearSystemSolver, NativeAMG, solve_linear_system
from mGFD.solvers.results import SolverResult
from mGFD.spatial.adaptivity import compute_error_indicator, compute_gradient, refine_cloud
from mGFD.spatial.gammas import compute_sparse_matrix
from mGFD.spatial.neighbors import compute_neighbors, compute_node_spacing
from mGFD.temporal.cfl import estimate_cfl_dt

# Semantic version.
__version__ = "0.13.3"

__all__ = [
    "__version__",
    "Cloud",
    "Dirichlet",
    "Neumann",
    "Domain",
    "PDE",
    "Solver",
    "SolverResult",
    "LinearSystemSolver",
    "NativeAMG",
    "solve_linear_system",
    "compute_neighbors",
    "compute_node_spacing",
    "compute_sparse_matrix",
    "compute_gradient",
    "compute_error_indicator",
    "refine_cloud",
    "estimate_cfl_dt",
    "generate_cloud_natural",
    "generate_cloud_regular",
    "reduce_points_by_region",
]
