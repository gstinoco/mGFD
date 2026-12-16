"""
mGFD.spatial.gammas - Unified Facade for mGFD Stencils and Assembly

Overview:
    Re-exports the modular spatial discretization primitives split across:
      - `mGFD.spatial.stencils`: Numba JIT O(h^2)/O(h^3)/O(h^4) Taylor and Neumann solvers
      - `mGFD.spatial.assembly`: sparse, dense, matrix-free, and operator-split upwind assembly
      - `mGFD.spatial.ghost`: algebraic ghost-node elimination for Neumann boundaries

Public API:
    SUPPORTED_SPATIAL_ORDERS    Tuple of supported Taylor reconstruction spatial orders (2, 4).
    Cloud                       Build a full dense stencil matrix K.
    RHS                         Build RHS vector with Dirichlet/Neumann values and forcing.
    CloudStencil                Build compact (diag, w) stencil representation.
    compute_K_matvec            Build a matrix-free callable K @ x operator.
    compute_sparse_matrix       Assemble sparse CSR stencil matrix with optional symmetrization.
    assemble_operator_matrix    Assemble sparse operator with operator-split upwind for mixed PDEs.
    apply_ghost_neumann         Replace Neumann boundary rows with ghost-eliminated PDE rows.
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
    May, 2024.
Last Modification:
    December, 2026.
"""

from mGFD.spatial.assembly import (
    RHS,
    Cloud,
    CloudStencil,
    _assign_rhs_segment,
    assemble_operator_matrix,
    compute_K_matvec,
    compute_sparse_matrix,
)
from mGFD.spatial.ghost import apply_ghost_neumann, supports_ghost_neumann

# Modular re-exports for spatial stencil computation and matrix assembly.
from mGFD.spatial.stencils import (  # noqa: F401
    ORDER4_LEBESGUE_MAX,
    ORDER4_NEUMANN_LEBESGUE_MAX,
    SUPPORTED_SPATIAL_ORDERS,
    _compute_cloud_stencil_jit,
    _compute_K_matvec_numba,
    _parse_spatial_order,
    _solve_high_order_stencil_jit,
    _solve_neumann_stencil_jit,
    _solve_taylor_stencil_jit,
)

__all__ = [
    "SUPPORTED_SPATIAL_ORDERS",
    "Cloud",
    "RHS",
    "CloudStencil",
    "compute_K_matvec",
    "compute_sparse_matrix",
    "assemble_operator_matrix",
    "apply_ghost_neumann",
    "supports_ghost_neumann",
    "_assign_rhs_segment",
]
