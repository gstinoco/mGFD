"""
mGFD.oop - Object-Oriented Modeling Interface

Overview:
    Re-exports the primary user-facing modeling classes for building 2D point clouds,
    assigning Dirichlet and Neumann boundary conditions, defining linear PDEs, and running
    CPU or CUDA PDE solvers.

Public API:
    Cloud                       Point cloud geometry, flags, normals, and neighbor lists.
    BoundaryCondition           Base class for boundary value and flux specifications.
    Dirichlet                   Dirichlet boundary condition enforcing ``u = value``.
    Neumann                     Neumann boundary condition enforcing ``du/dn = value``.
    Domain                      Pairs a ``Cloud`` with one or more boundary conditions.
    PDE                         Generalized linear PDE definition with convenience factories.
    Solver                      High-level CPU/CUDA PDE execution and adaptive refinement engine.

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

from mGFD.oop.boundary import BoundaryCondition, Dirichlet, Neumann
from mGFD.oop.cloud import Cloud
from mGFD.oop.domain import Domain
from mGFD.oop.pde import PDE
from mGFD.oop.solver import Solver

__all__ = [
    "Cloud",
    "BoundaryCondition",
    "Dirichlet",
    "Neumann",
    "Domain",
    "PDE",
    "Solver",
]
