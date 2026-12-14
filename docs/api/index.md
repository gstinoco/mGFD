# API Reference

Every page in this section is generated directly from the NumPy-style docstrings in `src/mGFD/` using `mkdocstrings`. If you are new to `mGFD`, start with [Your First PDE (5 min)](../getting-started/first-pde.md) before browsing individual function signatures.

## Core modules

<div class="mgfd-cards" markdown="block">

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">High-level interface</span>

### `mGFD.oop`

Day-to-day modeling objects: `Cloud`, `Dirichlet`, `Neumann`, `Domain`, `PDE`, and `Solver`.

[Open mGFD.oop &rarr;](oop.md){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Linear algebra &amp; GPU</span>

### `mGFD.solvers`

`SolverResult`, `LinearSystemSolver`, `NativeAMG`, and `solve_linear_system` across CPU and CUDA.

[Open mGFD.solvers &rarr;](solvers.md){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Stencils &amp; adaptivity</span>

### `mGFD.spatial`

Second- and fourth-order sparse/matrix-free assembly, outward normals, ghost-node Neumann elimination, and Dörfler refinement.

[Open mGFD.spatial &rarr;](spatial.md){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Geometry &amp; CLI</span>

### `mGFD.cloud_generator`

Natural Poisson-disk and regular 2D point cloud generation, boundary preservation, region decimation, and `mgfd-cloud`.

[Open mGFD.cloud_generator &rarr;](cloud-generator.md){ .mgfd-card-link }
</div>

</div>

Additional utilities, multi-format loaders, ParaView VTK export, plotting routines, CFL estimation, and custom exception classes are documented in [I/O, Visualization, and Utilities](io-viz-utils.md).
