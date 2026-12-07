"""
Spatial Discretization Module - mGFD Spatial

Overview:
    This package contains the core geometric operations for Generalized Finite Differences (GFD).
    It includes KDTree-based neighbor search algorithms (`neighbors.py`) and the assembly of 
    stencil weights / spatial derivatives (`gammas.py`).

Public API:
    SUPPORTED_ERROR_INDICATORS  Tuple of supported a posteriori error indicator method names.
    SUPPORTED_SPATIAL_ORDERS    Tuple of supported Taylor reconstruction spatial orders (2, 4).
    SUPPORTED_WEIGHT_KERNELS    Tuple of supported radial weight kernel names.
    compute_error_indicator     Compute local a posteriori error indicators at interior nodes.
    compute_gradient            Evaluate discrete spatial derivatives (u_x, u_y) via GFD stencils.
    estimate_cloud_normals      Outward unit normal vector estimation for irregular 2D clouds.
    evaluate_weight_kernel      Analytical evaluation of radial weight kernels w(r / R).
    refine_cloud                Insert new interior nodes around high-error regions without remeshing.

Credits:
    All the codes presented below were developed by:
        Dr. Gerardo Tinoco-Guerrero
        Dr. Francisco Javier Domínguez-Mota
        Dr. José Alberto Guzmán-Torres
        Universidad Michoacana de San Nicolás de Hidalgo
        gerardo.tinoco@umich.mx

    With the funding of:
        Secretary of Science, Humanities, Technology and Innovation, SECIHTI (Secretaria de Ciencia, Humanidades, Tecnología e Innovación). México.
        Coordination of Scientific Research, CIC-UMSNH (Coordinación de la Investigación Científica de la Universidad Michoacana de San Nicolás de Hidalgo, CIC-UMSNH). México.
        Aula CIMNE-Morelia. México.
        SIIIA-MATH: Soluciones de Ingeniería. México.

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

## Library importation.
from mGFD.spatial.adaptivity import (                                                                                                   # Meshless h-adaptivity and error estimation.
    SUPPORTED_ERROR_INDICATORS,                                                                                                         # Supported error indicator methods.
    compute_error_indicator,                                                                                                            # Local a posteriori error indicator.
    compute_gradient,                                                                                                                   # Discrete GFD spatial gradient.
    refine_cloud,                                                                                                                       # Dynamic interior node refinement.
)                                                                                                                                       # End of adaptivity imports.
from mGFD.spatial.assembly import assemble_operator_matrix, compute_sparse_matrix                                                       # Sparse and operator-split assembly.
from mGFD.spatial.kernels import SUPPORTED_SPATIAL_ORDERS, SUPPORTED_WEIGHT_KERNELS, evaluate_weight_kernel                             # Spatial orders and radial weight kernels.
from mGFD.spatial.normals import estimate_cloud_normals                                                                                 # Unit outward normal estimation.

__all__ = [                                                                                                                             # Exported symbols list.
    'SUPPORTED_ERROR_INDICATORS',                                                                                                       # Supported error indicator methods.
    'SUPPORTED_SPATIAL_ORDERS',                                                                                                         # Supported Taylor reconstruction orders.
    'SUPPORTED_WEIGHT_KERNELS',                                                                                                         # Supported radial weight kernel names.
    'assemble_operator_matrix',                                                                                                         # Operator-split upwind + balanced assembly.
    'compute_error_indicator',                                                                                                          # Local a posteriori error indicator.
    'compute_gradient',                                                                                                                 # Discrete GFD spatial gradient.
    'compute_sparse_matrix',                                                                                                            # Sparse CSR stencil matrix assembly.
    'estimate_cloud_normals',                                                                                                           # Outward normal estimation for point clouds.
    'evaluate_weight_kernel',                                                                                                           # Analytical radial weight kernel evaluation.
    'refine_cloud',                                                                                                                     # Dynamic interior node refinement.
]                                                                                                                                       # End of symbols list.
