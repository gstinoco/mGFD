"""Object-oriented modeling interface for mGFD.

Public API
----------
Cloud
    Point cloud geometry, flags, normals, and neighbor lists.
BoundaryCondition, Dirichlet, Neumann
    Dirichlet and Neumann boundary specifications.
Domain
    Pairs a ``Cloud`` with one or more boundary conditions.
PDE
    Generalized linear PDE definition with convenience factories.
Solver
    High-level CPU/CUDA PDE execution and adaptive refinement engine.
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
