# Spatial Operators and Adaptivity (`mGFD.spatial`)

Low-level spatial discretization routines for assembling second- and fourth-order mGFD sparse matrices, matrix-free operators, outward boundary normals, ghost-node Neumann elimination, and meshless $h$-adaptivity.

::: mGFD.spatial
    options:
      members:
        - compute_sparse_matrix
        - assemble_operator_matrix
        - compute_K_matvec
        - estimate_cloud_normals
        - apply_ghost_neumann
        - supports_ghost_neumann
        - compute_gradient
        - compute_error_indicator
        - refine_cloud
        - SUPPORTED_SPATIAL_ORDERS
        - SUPPORTED_ERROR_INDICATORS
