"""Meshless Generalized Finite Differences (mGFD) for 2D PDEs.

Public API
----------
Cloud, Dirichlet, Neumann, Domain, PDE, Solver, SolverResult
    High-level object-oriented modeling and execution interface.
LinearSystemSolver, NativeAMG, solve_linear_system
    Direct, Krylov, and Algebraic Multigrid linear solvers (CPU and CUDA).
compute_neighbors, compute_node_spacing, compute_sparse_matrix,
compute_gradient, compute_error_indicator, refine_cloud, estimate_cfl_dt
    Spatial discretization, h-adaptivity, and CFL time-stepping primitives.
generate_cloud_natural, generate_cloud_regular, reduce_points_by_region
    2D point cloud generation and regional downsampling routines.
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
__version__ = "0.13.2"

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
