# API Reference

This reference is generated directly from the NumPy-style docstrings in `src/mGFD/` using `mkdocstrings`.

| Module | Contents |
| :--- | :--- |
| [`mGFD.oop`](oop.md) | High-level object-oriented interface: `Cloud`, `BoundaryCondition`, `Dirichlet`, `Neumann`, `Domain`, `PDE`, `Solver` |
| [`mGFD.solvers`](solvers.md) | `SolverResult`, `LinearSystemSolver`, `NativeAMG`, `solve_linear_system`, solver constants |
| [`mGFD.spatial`](spatial.md) | Radial weight kernels, $O(h^2)/O(h^4)$ sparse and operator-split assembly, PCA outward normals, Dörfler $h$-adaptivity |
| [`mGFD.cloud_generator`](cloud-generator.md) | Natural Poisson-disk and regular 2D point cloud generation, boundary preservation, region reduction |
| [`mGFD.io`, `viz`, `utils`, `temporal`, `exceptions`](io-viz-utils.md) | Multi-format I/O, ParaView VTK export, plotting, Pandas/Xarray adapters, CFL estimator, custom exceptions |
