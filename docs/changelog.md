# Release Notes

Summary of API and numerical changes in recent `mGFD` releases. The complete repository changelog lives in [`CHANGELOG.md`](https://github.com/gstinoco/mGFD/blob/main/CHANGELOG.md), and cross-version numerical benchmark comparisons live in the [`mGFD-research` Version History](https://gstinoco.github.io/mGFD-research/results/version-history/).

## v0.13.4 (2027-01-01)

- Enforced full-degree scaled moment residual checks (degrees 1–4) with selective star enlargement before raising `ValueError`, unified weight-growth guards across matrix and matrix-free operators, canonicalized zero-eliminating CSR Dirichlet reduction, and keyed `Cloud` neighbor caches by geometry and solver settings.
- Upgraded `BDF3` and `BDF4` startup to fourth-order Richardson-extrapolated Crank-Nicolson substeps on active rows, centered damped explicit leapfrog updates, flagged nonfinite explicit histories, and aligned effective `dt` and scaled CFL reporting in `SolverResult`.
- Hardened `NativeAMG` and linear dispatch with numerical symmetry, Taussky SPD, and Cholesky checks; weighted block locality and Gershgorin guards for CPU Block-Parallel Symmetric Gauss-Seidel; deterministic spectral radius estimation; automatic `cg+ilu` delegation to `bicgstab`; and three-path GPU AMG dispatch with CUDA Graph and filter telemetry.
- Preserved island boundaries as `flag=2` with component-wise normal fitting, added constant-nullspace checks before pure-Neumann pinning, filtered exterior centroids in `get_valid_triangulation`, added `xlrd` to `mGFD[io]`, and expanded the `pytest` suite to 93 passing tests.

## v0.13.3 (2026-12-15)

- Added pre-allocated CPU and CUDA Krylov workspaces (`mGFD.solvers._krylov`) with parallel Numba CSR SpMV on large matrices (`nnz >= 250,000`), zero-allocation C++ SciPy `csr_matvec` on medium matrices, serial SIMD vector reductions without OpenBLAS thread contention, and CUDA Graph Jacobi-BiCGSTAB blocks for the GPU wave velocity filter.
- Upgraded `NativeAMG` (`mGFD.solvers.amg`) with a pure-Numba dense LU coarsest solver on CPU, locality-checked Hybrid Block-Parallel Symmetric Gauss-Seidel on large clouds (`nnz >= 450,000`), and a full multilevel CUDA Graph V-cycle written in native CUDA C kernels (`cp.RawModule`).
- Accelerated `estimate_cloud_normals` and `apply_ghost_neumann` (`mGFD.spatial.normals`, `mGFD.spatial.ghost`) via batched KD-tree queries, parallel Numba ghost assembly, and direct CSR row splicing without `K.tolil()`.
- Accelerated `mGFD.cloud_generator` across every stage: Numba-compiled 2D Bridson Poisson-disk sampling (22x to 183x faster natural clouds), single-allocation Voronoi flattening and safe-radius Lloyd relaxation, parallel Numba exact point-to-segment classification, chunked CSV export, and rasterized scatter layers inside SVG previews above 10,000 nodes.
- All changes preserve full API compatibility and match `v0.13.2` numerical accuracy across all 5,770 multi-lake validation runs in `mGFD-research` (2.10x faster overall, 3.12x faster on CUDA).

## v0.13.2 (2026-12-14)

- Added the third-order real resolvent velocity filter (`wave_filter=True`) for implicit hyperbolic waves (`order=2`), stabilizing both `spatial_order=2` and `spatial_order=4` simulations on irregular clouds. Default `Solver` settings for `order=2` are now `symmetric=False`, `wave_filter=True`, and `lam=0.25` (with optional `symmetric=True` preserved at second order).
- Added parameter-free algebraic ghost-node Neumann elimination (`apply_ghost_neumann` and `supports_ghost_neumann` in `mGFD.spatial`), enforcing normal fluxes along curved and irregular boundaries without enlarging the $m \times m$ sparse matrix.
- Upgraded outward boundary normal estimation (`mGFD.spatial.normals`) with separate outer and island KD-trees, local quadratic curve tangents on smooth arcs, and geometric angle bisectors at sharp corners.
- Added high-order implicit Backward Differentiation Formulas (`time_scheme="auto"`, `"theta"`, `"bdf2"`, `"bdf3"`, `"bdf4"`) on CPU and CUDA, selecting `BDF4` automatically when `spatial_order=4` on parabolic PDEs.
- Enabled cubic error cancellation on non-symmetric `spatial_order=2` interior stars.
- Added built-in geometry and error helpers: `Cloud.unit_square()`, `Cloud.disk()`, and `SolverResult.error(u_exact)`.
- Launched the bilingual (English and Spanish) Material for MkDocs documentation portal with beginner tutorials, Mermaid workflow diagrams, and collapsible technical notes.

## v0.13.1 (2026-12-13)

- Standardized on direct, parameter-free, row-scaled Moore-Penrose SVD Taylor stencils across `spatial_order=2` and `spatial_order=4`.
- Unified CPU and CUDA solver backends, added `PDE.poisson/heat/wave/advection_diffusion` factory methods and `Cloud.x/.y/.flags`, and fixed explicit parabolic CFL bounds plus exact HHT-$\alpha$ wave stepping.
- Launched the Material for MkDocs documentation portal, multi-OS CI matrix, and OIDC PyPI publishing.

## v0.13.0 (2026-12-06)

- Added `spatial_order=4` (14-monomial stencils, Lebesgue stability cascade, and direct Biharmonic operators), meshless Dörfler $h$-adaptivity (`Solver.solve_adaptive`), `NativeAMG` on CPU and CUDA, operator-split upwinding, true Neumann and mixed boundary conditions (`where=`), and multi-format I/O (VTK, GeoJSON, Parquet, NetCDF, Pandas, and Xarray).
