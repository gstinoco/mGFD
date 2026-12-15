# Release Notes

Summary of API and numerical changes in recent `mGFD` releases. The complete repository changelog lives in [`CHANGELOG.md`](https://github.com/gstinoco/mGFD/blob/main/CHANGELOG.md), and cross-version numerical benchmark comparisons live in the [`mGFD-research` Version History](https://gstinoco.github.io/mGFD-research/results/version-history/).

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
