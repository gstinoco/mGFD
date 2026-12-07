"""
mGFD.solvers - Solver Result and Backend Infrastructure

Overview:
    This module provides the standardized SolverResult data structure for mGFD solvers.

Public API:
    SUPPORTED_AMG_BACKENDS      Tuple of supported AMG backend selectors ('auto', 'pyamg', 'native').
    SUPPORTED_LINEAR_SOLVERS    Tuple of supported linear solver names.
    SUPPORTED_PRECONDITIONERS   Tuple of supported preconditioner names.
    LinearSystemSolver          Reusable pre-factored / preconditioned linear solver (CPU & CUDA).
    NativeAMG                   Zero-dependency Smoothed Aggregation AMG V-cycle engine.
    SolverResult                Standardized solution container.
    solve_linear_system         One-shot sparse linear solve helper.

Credits:
    All the codes presented below were developed by:
        Dr. Gerardo Tinoco-Guerrero
        Dr. Francisco Javier Domínguez-Mota
        Dr. José Alberto Guzmán-Torres
        Universidad Michoacana de San Nicolás de Hidalgo
        gerardo.tinoco@umich.mx

Date:
    September, 2026.
"""

## Library importation.
from mGFD.solvers.linear_solvers import (                                                                                               # Preconditioned Krylov & AMG solvers.
    SUPPORTED_AMG_BACKENDS,                                                                                                             # Valid AMG backend selectors.
    SUPPORTED_LINEAR_SOLVERS,                                                                                                           # Valid linear solver names.
    SUPPORTED_PRECONDITIONERS,                                                                                                          # Valid preconditioner names.
    LinearSystemSolver,                                                                                                                 # Reusable preconditioned linear solver.
    NativeAMG,                                                                                                                          # Zero-dependency Smoothed Aggregation AMG.
    solve_linear_system,                                                                                                                # One-shot sparse linear solve helper.
)                                                                                                                                       # End linear solver imports.
from mGFD.solvers.results import SolverResult                                                                                           # Import standardized solver result container.

__all__ = [                                                                                                                             # List of public symbols exported.
    'SUPPORTED_AMG_BACKENDS',                                                                                                           # Valid AMG backend selectors.
    'SUPPORTED_LINEAR_SOLVERS',                                                                                                         # Valid linear solver names.
    'SUPPORTED_PRECONDITIONERS',                                                                                                        # Valid preconditioner names.
    'LinearSystemSolver',                                                                                                               # Reusable preconditioned linear solver.
    'NativeAMG',                                                                                                                        # Zero-dependency Smoothed Aggregation AMG.
    'SolverResult',                                                                                                                     # Standardized solution container.
    'solve_linear_system',                                                                                                              # One-shot sparse linear solve helper.
]                                                                                                                                       # End of exported symbols list.

