# Solvers y NativeAMG (`mGFD.solvers`)

Contenedor de resultados (`SolverResult`), envoltura reutilizable de álgebra lineal (`LinearSystemSolver`) y motor multimalla algebraico (`NativeAMG`) para CPU y CUDA.

::: mGFD.solvers
    options:
      members:
        - SolverResult
        - LinearSystemSolver
        - NativeAMG
        - solve_linear_system
        - SUPPORTED_LINEAR_SOLVERS
        - SUPPORTED_PRECONDITIONERS
        - SUPPORTED_AMG_BACKENDS
