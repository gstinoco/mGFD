"""
mGFD.solvers - Solver Result and Backend Infrastructure

Overview:
    This module provides the standardized SolverResult data structure for mGFD solvers.

Public API:
    SUPPORTED_AMG_BACKENDS      Supported AMG backend selectors ('auto', 'pyamg', 'native').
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
    September, 2026.
Last Modification:
    December, 2026.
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
