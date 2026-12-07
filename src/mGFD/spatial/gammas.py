"""
Gammas - Unified Backward-Compatibility Facade for mGFD Stencils & Assembly

Overview:
    Re-exports the modular spatial discretization primitives split across:
      - `mGFD.spatial.kernels`: radial weight kernels (Wendland C2/C4, splines) and validators
      - `mGFD.spatial.stencils`: compiled Numba JIT O(h^2)/O(h^3)/O(h^4) and Neumann solvers
      - `mGFD.spatial.assembly`: sparse, dense, matrix-free, and operator-split upwind assembly

    Preserves 100% backward compatibility for all code importing `mGFD.spatial.gammas`.

Public API:
    SUPPORTED_WEIGHT_KERNELS    Tuple of canonical radial weight kernel names.
    SUPPORTED_SPATIAL_ORDERS    Tuple of supported Taylor reconstruction spatial orders (2, 4).
    evaluate_weight_kernel      Evaluate radial weight kernel w(r / R) analytically.
    Cloud                       Build a full dense stencil matrix K.
    RHS                         Build RHS vector with Dirichlet/Neumann values and forcing.
    CloudStencil                Build compact (diag, w) stencil representation.
    ApplyCloudStencil           Apply a CloudStencil (diag, w) to a nodal vector u.
    compute_K_matvec            Build a matrix-free callable K @ x operator.
    compute_sparse_matrix       Assemble sparse CSR stencil matrix with optional symmetrization.
    assemble_operator_matrix    Assemble sparse operator with operator-split upwind for mixed PDEs.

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
    May, 2024.
Last Modification:
    December, 2026.
"""

## Modular re-exports preserving exact backward compatibility.
from mGFD.spatial.kernels import (                                                                                                      # Radial weight kernels and constants.
    DEFAULT_SUPPORT_SCALE,                                                                                                              # 2nd-order support radius multiplier.
    KERNEL_CUBIC_SPLINE,                                                                                                                # Cubic B-spline code.
    KERNEL_INVERSE_DISTANCE,                                                                                                            # Inverse distance squared code.
    KERNEL_QUARTIC_SPLINE,                                                                                                              # Quartic spline code.
    KERNEL_UNWEIGHTED,                                                                                                                  # Unweighted code.
    KERNEL_WENDLAND_C2,                                                                                                                 # Wendland C2 code.
    KERNEL_WENDLAND_C4,                                                                                                                 # Wendland C4 code.
    ORDER4_LEBESGUE_MAX,                                                                                                                # 4th-order Lebesgue stability bound.
    ORDER4_SUPPORT_SCALE,                                                                                                               # 4th-order support radius multiplier.
    SUPPORTED_SPATIAL_ORDERS,                                                                                                           # Supported Taylor orders (2, 4).
    SUPPORTED_WEIGHT_KERNELS,                                                                                                           # Supported radial weight kernels.
    _compute_radial_weights_jit,                                                                                                        # Radial weight vector JIT kernel.
    _eval_smooth_kernel_scalar_jit,                                                                                                     # Scalar smooth kernel JIT evaluator.
    _parse_spatial_order,                                                                                                               # Spatial order validator.
    _parse_weight_kernel,                                                                                                               # Weight kernel validator.
    evaluate_weight_kernel,                                                                                                             # Analytical radial kernel evaluator.
)                                                                                                                                       # End kernel re-exports.
from mGFD.spatial.stencils import (                                                                                                     # Compiled JIT stencil solvers.
    _compute_K_matvec_numba,                                                                                                            # Parallel matrix-free matvec kernel.
    _compute_cloud_dense_jit,                                                                                                           # Dense cloud stencil kernel.
    _compute_cloud_stencil_jit,                                                                                                         # Compact cloud stencil kernel.
    _nnls_numba,                                                                                                                        # Lawson-Hanson NNLS kernel.
    _solve_high_order_stencil_jit,                                                                                                      # Stabilized O(h^4)->O(h^3) cascade kernel.
    _solve_neumann_stencil_jit,                                                                                                         # Shared Neumann boundary stencil kernel.
    _solve_order3_stencil_jit,                                                                                                          # 3rd-order 9-monomial SVD kernel.
    _solve_order4_stencil_jit,                                                                                                          # 4th-order 14-monomial SVD kernel.
)                                                                                                                                       # End stencil re-exports.
from mGFD.spatial.assembly import (                                                                                                     # High-level operator assembly routines.
    ApplyCloudStencil,                                                                                                                  # Apply compact (diag, w) stencil.
    Cloud,                                                                                                                              # Dense stencil matrix builder.
    CloudStencil,                                                                                                                       # Compact (diag, w) stencil builder.
    RHS,                                                                                                                                # Right-hand side vector assembler.
    assemble_operator_matrix,                                                                                                           # Operator-split upwind + balanced assembly.
    compute_K_matvec,                                                                                                                   # Matrix-free K @ x closure builder.
    compute_sparse_matrix,                                                                                                              # Sparse CSR stencil matrix builder.
)                                                                                                                                       # End assembly re-exports.

__all__ = [                                                                                                                             # Exported public API.
    "SUPPORTED_WEIGHT_KERNELS",                                                                                                         # Supported radial weight kernel names.
    "SUPPORTED_SPATIAL_ORDERS",                                                                                                         # Supported Taylor reconstruction orders.
    "evaluate_weight_kernel",                                                                                                           # Analytical kernel evaluation.
    "Cloud",                                                                                                                            # Dense matrix assembly.
    "RHS",                                                                                                                              # Right-hand side assembly.
    "CloudStencil",                                                                                                                     # Compact stencil builder.
    "ApplyCloudStencil",                                                                                                                # Compact stencil application.
    "compute_K_matvec",                                                                                                                 # Matrix-free matvec builder.
    "compute_sparse_matrix",                                                                                                            # Sparse CSR matrix assembly.
    "assemble_operator_matrix",                                                                                                         # Operator-split upwind + balanced assembly.
]                                                                                                                                       # End __all__.
