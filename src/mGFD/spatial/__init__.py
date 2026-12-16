"""
mGFD.spatial - Spatial Discretization Package

Overview:
    Core geometric and stencil operations for Generalized Finite Differences (GFD),
    including KDTree neighbor search (`neighbors.py`), Numba Taylor and Neumann
    stencil solvers (`stencils.py`), sparse and matrix-free operator assembly
    (`assembly.py`, `gammas.py`), ghost-node Neumann elimination (`ghost.py`),
    boundary normal estimation (`normals.py`), and meshless adaptivity (`adaptivity.py`).

Public API:
    SUPPORTED_ERROR_INDICATORS  Tuple of supported a posteriori error indicator method names.
    SUPPORTED_SPATIAL_ORDERS    Tuple of supported Taylor reconstruction spatial orders (2, 4).
    apply_ghost_neumann         Replace Neumann boundary rows with ghost-eliminated PDE rows.
    assemble_operator_matrix    Assemble sparse operator with operator-split upwind for mixed PDEs.
    compute_error_indicator     Compute local a posteriori error indicators at interior nodes.
    compute_gradient            Evaluate discrete spatial derivatives (u_x, u_y) via GFD stencils.
    compute_K_matvec            Build a matrix-free callable K @ x stencil operator.
    compute_sparse_matrix       Assemble sparse CSR stencil matrix with optional symmetrization.
    estimate_cloud_normals      Outward unit normal vector estimation for irregular 2D clouds.
    refine_cloud                Insert interior nodes around high-error regions without remeshing.
    supports_ghost_neumann      Check whether an operator supports ghost-node Neumann rows.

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

from mGFD.spatial.adaptivity import (
    SUPPORTED_ERROR_INDICATORS,
    compute_error_indicator,
    compute_gradient,
    refine_cloud,
)
from mGFD.spatial.assembly import assemble_operator_matrix, compute_K_matvec, compute_sparse_matrix
from mGFD.spatial.ghost import apply_ghost_neumann, supports_ghost_neumann
from mGFD.spatial.normals import estimate_cloud_normals
from mGFD.spatial.stencils import SUPPORTED_SPATIAL_ORDERS

__all__ = [
    "SUPPORTED_ERROR_INDICATORS",
    "SUPPORTED_SPATIAL_ORDERS",
    "apply_ghost_neumann",
    "assemble_operator_matrix",
    "compute_error_indicator",
    "compute_gradient",
    "compute_K_matvec",
    "compute_sparse_matrix",
    "estimate_cloud_normals",
    "refine_cloud",
    "supports_ghost_neumann",
]
