# Operadores espaciales y adaptatividad (`mGFD.spatial`)

Rutinas de bajo nivel para ensamblar matrices dispersas de segundo y cuarto orden, evaluación libre de matriz, normales exteriores, eliminación de nodo fantasma para Neumann y refinamiento adaptativo sin malla.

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
