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

from mGFD.solvers.linear_solvers import (
    SUPPORTED_AMG_BACKENDS,
    SUPPORTED_LINEAR_SOLVERS,
    SUPPORTED_PRECONDITIONERS,
    LinearSystemSolver,
    NativeAMG,
    solve_linear_system,
)
from mGFD.solvers.results import SolverResult

__all__ = [
    "SUPPORTED_AMG_BACKENDS",
    "SUPPORTED_LINEAR_SOLVERS",
    "SUPPORTED_PRECONDITIONERS",
    "LinearSystemSolver",
    "NativeAMG",
    "SolverResult",
    "solve_linear_system",
]
