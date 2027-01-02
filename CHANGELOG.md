# mGFD Library Changelog

All notable changes to the `mGFD` core Python library are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.13.4] - 2027-01-01

### Fixed
- Stencil and assembly guards (`mGFD.spatial.stencils`, `mGFD.spatial.assembly`, `mGFD.oop.cloud`):
  - Enforced full-degree scaled moment residual checks across degrees 1–4 with selective neighbor-ring expansion before raising `ValueError` on deficient layouts.
  - Unified weight-growth guards across matrix and matrix-free operators, canonicalized zero-eliminating CSR Dirichlet reduction, and keyed `Cloud` neighbor caches by coordinate fingerprint and solver settings.
- Temporal integration and explicit waves (`mGFD.solvers._backends.time_derivative1`, `mGFD.solvers._backends.time_derivative2`, `mGFD.solvers.results`):
  - Replaced `BDF3`/`BDF4` startup with fourth-order Richardson-extrapolated Crank-Nicolson substeps slicing active rows.
  - Centered damped explicit leapfrog updates and startup, flagged nonfinite explicit histories, and reported consistent effective `dt` and scaled CFL values in `SolverResult`.
- Linear solvers and `NativeAMG` (`mGFD.solvers.amg`, `mGFD.solvers.linear_solvers`, `mGFD.solvers._krylov`, `mGFD.solvers._backends.stationary`):
  - Added numerical symmetry, Taussky SPD, and Cholesky checks for automatic `amg` dispatch, plus weighted block locality and Gershgorin guards for CPU Block-Parallel Symmetric Gauss-Seidel.
  - Added deterministic spectral radius estimation, automatic `cg+ilu` delegation to `bicgstab`, three-path GPU AMG dispatch with CUDA Graph and wave-filter telemetry, and clarified stationary and transient residual semantics.
- Geometry, boundaries, and packaging (`mGFD.cloud_generator`, `mGFD.spatial.normals`, `mGFD.spatial.ghost`, `mGFD.utils.core_utils`, `pyproject.toml`):
  - Preserved island boundaries as `flag=2` with distinct `region` IDs and component-wise normal fitting, guarded pure-Neumann gauge pinning with constant-nullspace checks, filtered exterior centroids in `get_valid_triangulation`, and added `xlrd` to the `io` extra.
  - Expanded the regression suite from 76 to 93 passing `pytest` tests.

## [0.13.3] - 2026-12-15

### Changed
- Pre-allocated CPU and CUDA Krylov workspaces (`mGFD.solvers._krylov`, `mGFD.solvers.linear_solvers`, `mGFD.solvers._backends`):
  - Added reusable `CPUKrylovWorkspace` and `CUDAKrylovWorkspace` for PCG and BiCGSTAB to remove per-step vector allocations, Python loop overhead, and repeated host-device `.item()` synchronization stalls.
  - Added 4-way unrolled parallel Numba CSR SpMV (`nnz >= 250,000`), zero-allocation C++ SciPy `csr_matvec` for medium matrices (`30,000 <= nnz < 250,000`), serial SIMD fused vector reductions (`nrm2_cpu`), and serial-SpMV guards whenever paired with `SuperLU` or `spilu` to prevent OpenMP-vs-OpenBLAS thread-pool contention.
  - Captured multi-iteration Jacobi-BiCGSTAB blocks into native CUDA C `RawModule` CUDA Graphs on GPU to speed up transient wave velocity filtering (`F_3`), and routed CPU wave filtering (`m >= 15,000`) through Jacobi-BiCGSTAB without a second `SuperLU` factorization.
- Faster `NativeAMG` on CPU and CUDA (`mGFD.solvers.amg`):
  - Replaced CPU coarsest-level `SuperLU` solves (`n_c <= 400`) with a pure-Numba partial-pivoting dense LU solver (`_dense_lu_factor_jit` / `_dense_lu_solve_jit`), avoiding OpenBLAS thread wakeups during V-cycles.
  - Added deterministic Hybrid Block-Parallel Symmetric Gauss-Seidel on large CPU levels (`nnz >= 450,000` with `>= 80%` intra-block locality), keeping exact symmetry for PCG and falling back to serial Gauss-Seidel on arbitrarily ordered clouds.
  - Captured the complete multilevel GPU V-cycle into a single CUDA Graph built from native CUDA C kernels (`mgfd_jacobi_first`, `mgfd_jacobi_sweep`, `mgfd_csr_res`, `mgfd_csr_spmv`, `mgfd_csr_add_spmv`, `mgfd_dense_mv`), cutting per-V-cycle GPU launch latency by over 4x.
- Batched boundary geometry and CSR row splicing (`mGFD.spatial.normals`, `mGFD.spatial.ghost`):
  - Replaced per-node Python loops in `estimate_cloud_normals` with batched `cKDTree` queries and closed-form 2×2 Numba eigendecomposition.
  - Compiled ghost-node elimination (`_assemble_ghost_rows_jit`), interior Lebesgue guards (`_guard_interior_rows_jit`), and direct O(nnz) CSR row splicing (`_splice_csr_rows_jit`) in Numba, removing `K.tolil()` / `K_lil.tocsr()` sparse conversions.
- Faster point cloud generation (`mGFD.cloud_generator`):
  - Replaced SciPy's pure-Python `PoissonDisk` engine in `sampling.py` with a Numba-compiled 2D Bridson (2007) spatial-grid sampler operating directly on the domain bounding rectangle, speeding up natural cloud generation by 22x to 183x across irregular lake contours while keeping identical boundary nodes and isotropic spacing.
  - Accelerated `lloyd_relaxation` via single-allocation `vor.regions` flattening (`np.fromiter` + `itertools.chain.from_iterable`) and certified safe-radius boundary guards that skip redundant ray-casting for deep interior nodes.
  - Replaced Shapely `Point` distance loops in `classification.py` with parallel Numba exact point-to-segment distance checks (matching `regular` node labels identically), skipped unused 500×500 pairwise subsamples in `calculate_dynamic_boundary_refinement` when `cloud_size` is provided, replaced `csv.DictWriter`/`DictReader` in `io.py` with buffered chunk writes and binary line-count verification, used `np.vstack` block assembly in `generator.py`, and rasterized dense scatter layers (`N > 10,000`) inside SVG outputs in `visualization.py`.

## [0.13.2] - 2026-12-14

### Added
- Parameter-free ghost-node Neumann elimination (`mGFD.spatial.ghost`, `mGFD.spatial.gammas`, CPU and CUDA backends):
  - Added `apply_ghost_neumann` and `supports_ghost_neumann` to eliminate a virtual exterior ghost node $p_i^* = p_i + h_i \hat{n}_i$ along the outward normal directly from the local Taylor SVD PDE and normal-flux stencils without enlarging the $m \times m$ sparse matrix.
  - Added automatic Gershgorin-safe algebraic flux fallbacks on extreme sharp tips and surgical interior Lebesgue caps on rows adjacent to Neumann boundaries or fallback nodes.
  - Integrated ghost-node flux forcing across stationary (`stationary.py`), first-order transient (`time_derivative1.py`), and second-order transient (`time_derivative2.py`) solvers on CPU and CUDA, while keeping optional conservatively symmetrized $O(h^2)$ wave operators (`symmetric=True`) on algebraic Neumann rows.
- Third-order real resolvent velocity filter for hyperbolic waves (`mGFD.solvers._backends.time_derivative2`, `mGFD.oop.Solver`):
  - Added `wave_filter: bool = True` applying $F_3(v) = 3 R v - 3 R^2 v + R^3 v$ with $R = (I - \tau_f K)^{-1}$ and parameter-free cutoff $\tau_f = h_{\text{avg}}^2 / c^2$ after each implicit Newmark/HHT step, damping asymmetric high-frequency grid modes at $O(c/h)$ while keeping global filter error at $O(h^5)$ on smooth waves (preserving both $O(h^2)$ and $O(h^4)$ spatial convergence).
  - Added fourth-order boundary time derivatives (`_time_deriv4`) for filtered boundary velocities at `spatial_order=4`, pre-factorized SuperLU filtering on CPU `spsolve`, and fast Jacobi-BiCGSTAB filtering on iterative CPU and CUDA backends without constructing a second AMG hierarchy.
- High-order implicit BDF time integration (`mGFD.solvers._backends.time_derivative1`, `mGFD.oop.Solver`):
  - Added `time_scheme` (`"auto"`, `"theta"`, `"bdf2"`, `"bdf3"`, `"bdf4"`) on both CPU and CUDA backends, auto-selecting `BDF4` with substepped Crank-Nicolson Lagrange startup for `spatial_order=4` parabolic PDEs.
- Convenience geometry and error helpers (`mGFD.oop.cloud`, `mGFD.solvers.results`):
  - Added `Cloud.unit_square(...)`, `Cloud.disk(...)`, and `SolverResult.error(exact)`.

### Changed
- Changed `Solver` defaults for hyperbolic waves (`order=2`) to `symmetric=False`, `wave_filter=True`, and `lam=0.25` (trapezoidal Newmark-$\beta$, keeping `lam=0.5` Crank-Nicolson $\theta$ for `order=1`); Conservative Laplacian Symmetrization (`symmetric=True`) remains available at `spatial_order=2`.
- Improved outward boundary normal estimation (`mGFD.spatial.normals`): separated outer (`flag == 1`) and island (`flag == 2`) KD-trees, added sharp-corner and hairpin angle-bisector detection, quadratic local boundary curve fitting ($O(h^2)$ tangents on curved domains), and nearest-interior outward orientation with local curve-coherence flip checks.
- Enabled cubic (9-monomial) error cancellation on non-symmetric `spatial_order=2` interior stars (`mGFD.spatial.stencils`, `mGFD.spatial.assembly`).
- Bilingual documentation portal (`mkdocs.yml`, `docs/`, `pyproject.toml`): added English and Spanish Material for MkDocs portal via `mkdocs-static-i18n`, built-in beginner tutorials (`first-pde`, `concepts`, `boundary-conditions`, `defining-pdes`, `time-dependent`, `adaptivity`, `faq`), Mermaid workflow diagrams, and collapsible technical notes.
- Standardized institutional affiliation spelling to `SIIIA MATH` across source headers and documentation, with full cross-version experimental validation archived in `gstinoco/mGFD-research`.

## [0.13.1] - 2026-12-13

### Added
- Official documentation portal (`mkdocs.yml`, `docs/`, `.github/workflows/docs.yml`):
  - Configured Material for MkDocs with automatic light/dark switching tied to the `mGFD` SVG brand kit, MathJax equation rendering, interactive contour references to the [mGFD CloudGenerator](https://malla.umich.mx/CloudGenerator/) web interface, and automated NumPy-docstring API extraction via `mkdocstrings[python]` across all public subpackages (`mGFD.oop`, `mGFD.solvers`, `mGFD.spatial`, `mGFD.cloud_generator`, `mGFD.io`, `mGFD.viz`, `mGFD.utils`, `mGFD.temporal`, `mGFD.exceptions`).
  - Added optional `[docs]` dependency extra in `pyproject.toml` and automated GitHub Pages deployment on pushes to `main` with strict link and build validation (`mkdocs build --strict`) on pull requests.
- High-level OOP ergonomics (`mGFD.oop.cloud`, `mGFD.oop.pde`):
  - Added `.x`, `.y`, `.flags`, and `__len__` convenience properties on `Cloud`.
  - Added `PDE.poisson(...)`, `PDE.heat(...)`, `PDE.wave(...)`, `PDE.advection_diffusion(...)` factory constructors and a readable `__repr__` on `PDE`.
- Multi-OS CI/CD and Trusted Publishing workflows (`.github/workflows/python-tests.yml`, `.github/workflows/publish-pypi.yml`):
  - Expanded CI testing to Linux (Python 3.10 to 3.13), Windows (Python 3.11 and 3.13), and macOS (Python 3.11 and 3.13) with headless Matplotlib/PyVista env guards, strict `flake8` linting (`--max-line-length=120 --extend-ignore=E203,W503`), `pytest-cov` coverage reports, and automated `python -m build` + `twine check --strict` validation.
  - Added an OIDC Trusted Publishing workflow (`publish-pypi.yml`) triggered automatically on published GitHub Releases.
- Consolidated the test suite from 17 fragmented files (~4,040 lines) into 7 thematic modules plus shared `tests/conftest.py` (81 passing pytest checks), adding regression coverage for scale invariance across 6 orders of magnitude, quadratic consistency across non-elliptic operators, `Cloud` properties and `PDE` factory constructors, explicit parabolic CFL stability on Lake Ness, boundary-preserving wave symmetrization, exact HHT-α wave-speed invariance, 3-argument and non-vectorizable time-varying boundary/source dispatch, regional cloud decimation, CLI argument parsing, and Neumann single-ray / CUDA BiCGSTAB convergence.

### Changed
- Direct parameter-free SVD stencils (`mGFD.spatial`, `mGFD.oop.Solver`, CPU/CUDA backends): standardized spatial discretization on direct, parameter-free, row-scaled Moore-Penrose SVD Taylor stencils at both `spatial_order=2` and `spatial_order=4`. Stencils are strictly scale-invariant, exact on quadratic and quartic non-elliptic operators, and over 2x faster to assemble at $O(h^2)$.
- Changed default second-order wave integration parameter `alpha` from `-0.1` to `0.0` (energy-conserving trapezoidal Newmark-β) while keeping explicit `alpha in [-0.333, 0.0]` HHT-α damping available when requested.
- Core architecture deduplication and repository pruning (`mGFD.spatial`, `mGFD.solvers._backends`, `mGFD.cloud_generator`, `mGFD.exceptions`): unified $O(h^2)/O(h^3)/O(h^4)$ Taylor SVD stencils into `_solve_taylor_stencil_jit`, removed `_compute_cloud_dense_jit` (`Cloud` delegates directly to `compute_sparse_matrix`), unified callable and space-time boundary/source evaluation (`call_field_callable`, `evaluate_space_time_field`), merged the six duplicated CPU/CUDA backend modules into three unified modules (`stationary.py`, `time_derivative1.py`, `time_derivative2.py`) driven by `LinearSolverConfig` and `make_step_solver`, exported `compute_K_matvec` directly from `mGFD.spatial`, and removed unused helpers (`ApplyCloudStencil`, legacy `find_neighbors`, unused Poisson sampling wrappers, `filter_main_region_points_in_subregions`, and `ParameterError`) along with unreferenced logo variants in `docs/logo/`.
- Code formatting, NumPy docstrings, and block commentary (`src/mGFD/`, `tests/`, `examples/`, `pyproject.toml`): standardized formatting with `black` and `isort` at 100 columns, converted public docstrings to NumPy format (`Parameters` / `Returns` / `Raises`), and replaced mechanical column-136 per-line comments with detailed algorithmic block comments across all modules.
- Experimental validation (`gstinoco/mGFD-research`): archived the `v0.13.1` validation snapshot in `gstinoco/mGFD-research`.

### Fixed
- Explicit parabolic CFL (`mGFD.temporal.cfl`, `mGFD.oop.Solver`): added `implicit: bool = True` to `estimate_cfl_dt`, enforced the 2D von Neumann diffusive stability ceiling `(4*nu)/h_in_min^2 + V_adv/h_in_min + max(-F, 0)` over interior nodes when `order=1` and `implicit=False`, and aligned returned step counts `t = n_intervals + 1` with `np.linspace`. Fixes 20/20 explicit Heat and Advection-Diffusion divergences.
- Pure-Dirichlet conservative wave symmetrization (`mGFD.spatial.assembly`): unified `compute_sparse_matrix(..., symmetric=True)` to symmetrize strictly the interior-interior block $K_{\Omega\Omega}$ while keeping 100% of interior-to-boundary coefficients $K_{\Omega\Gamma}$ instead of halving them.
- Exact HHT-α time integration (`mGFD.solvers._backends.time_derivative2`): replaced the 3-level approximation whose stiffness coefficients summed to $1 + \alpha$ with the exact $(u, v, a)$ Hilber-Hughes-Taylor formulation (unit stiffness and forcing coefficient sums), removing wave-speed drift for all $\alpha \in [-1/3, 0]$.
- Time-varying 3-argument and non-vectorizable callables (`mGFD.oop.boundary`, `mGFD.solvers._backends._common`): fixed `BoundaryCondition.__call__` dispatch so 3-argument `(x, y, t)` callables run even when `coef=[]`, and updated boundary/source history evaluators to iterate over every time step instead of freezing `T[0]` when vectorized broadcasting fails.
- Neumann boundary stencils and CUDA convergence (`mGFD.spatial.stencils`, `mGFD.solvers._backends._common`): corrected the Neumann single-ray fallback formula to `1 / (dist * cos_theta)` with closest-inward ray selection (`dist / cos_theta`), tightened the $O(h^4)$ Lebesgue ceiling to `1.5` on stars touching Neumann boundaries to prevent Schur-complement instability on concave inlets, and added zero-overhead GPU Jacobi preconditioning (`maxiter=200`) to default CUDA BiCGSTAB.
- CLI help formatting (`mGFD.cloud_generator.cli`): escaped literal `%` characters (`%%`) in `mgfd-cloud reduce --help` so `argparse` renders the help message without raising `TypeError`.

## [0.13.0] - 2026-12-06

### Added
- Multi-format point cloud I/O and data adapters (`mGFD.io`, `mGFD.utils.adapters`, `mGFD.oop.Cloud`, `mGFD.solvers.SolverResult`):
  - Added `load_cloud` / `Cloud.from_file(path)` supporting `.csv`, `.txt`, `.dat`, `.npy`, `.npz`, `.vtk`/`.vtp`/`.vtu`/`.ply`/`.stl`/`.obj` (via PyVista, with automatic topological boundary detection on unflagged meshes), `.json`/`.geojson` (points and polygons with holes), and optional `.parquet`, `.xlsx`, and `.nc` files.
  - Added GeoJSON polygon contour support in `mGFD.cloud_generator.io.load_regions`.
  - Connected soft-dependency `pandas` and `xarray` adapters directly into `Cloud.from_array`, `SolverResult.to_dataframe()`, `SolverResult.to_xarray()`, and added multi-format `SolverResult.save()` (`.npy`, `.npz`, `.csv`, VTK, `.parquet`, `.nc`).
- Preconditioned Krylov solvers (PCG, BiCGSTAB, GMRES) and Algebraic Multigrid (AMG) (`mGFD.solvers.linear_solvers`, `mGFD.oop.Solver`):
  - Added selectable `linear_solver: str = "spsolve"` (`spsolve`, `cg`/`pcg`, `bicgstab`, `gmres`, `amg`), `preconditioner: Optional[str] = None` (`none`, `jacobi`, `ilu`, `amg`), `tol`, `max_iter`, and `amg_backend` (`auto`, `pyamg`, `native`) across all CPU and CUDA backends and `Solver`.
  - Implemented `NativeAMG`, a zero-dependency Aggregation AMG V-cycle engine with Numba JIT symmetric Gauss-Seidel smoothing on CPU, fused VRAM-resident damped Jacobi smoothing on CUDA GPUs, automatic SA-AMG / UA-AMG prolongator selection based on scale-invariant matrix asymmetry (which stabilizes convergence on strongly non-symmetric upwind advection and singular perturbation), and automatic `PyAMG` integration when `pip install mGFD[amg]` is installed.
  - Added reusable `LinearSystemSolver` (single setup plus warm-started implicit transient stepping on CPU and GPU VRAM), `solve_linear_system`, and telemetry fields `.linear_solver`, `.preconditioner`, and `.iterations` on `SolverResult`.
- Operator-split upwind assembly for mixed advection-diffusion (`mGFD.spatial.gammas`, all CPU/CUDA backends):
  - Added `assemble_operator_matrix` to discretize diffusive/reactive and boundary rows on quadrant-balanced isotropic stars while discretizing first-order advective terms on upwind-biased stars (with diagonal-sign Lebesgue protection for `spatial_order=4`), improving upwind accuracy and spectral stability for both $O(h^2)$ and $O(h^4)$ stencils.
- Fourth-order spatial Taylor reconstruction ($O(h^4)$) (`mGFD.spatial.gammas`, `mGFD.spatial.neighbors`, `mGFD.oop.Solver`):
  - Added selectable `spatial_order: int = 2` (`2` or `4`) across `Cloud`, `CloudStencil`, `compute_K_matvec`, `compute_sparse_matrix`, all CPU and CUDA solver backends, and `Solver` (auto-selecting `nvec=25` for `spatial_order=4`).
  - Implemented 14-monomial fourth-order dimensionless row-scaled Moore-Penrose SVD stencils with an $O(h^4) \to O(h^3) \to O(h^2)$ spectral Lebesgue stability cascade on one-sided boundary-adjacent stars and explicit support for 14- and 15-term fourth-order operators (such as the Biharmonic operator $\nabla^4 u + \sigma u$).
  - Added `min_neighbors: int = 9` to `mGFD.spatial.neighbors` (`compute_neighbors`, `find_neighbors_balanced`) and `Cloud.compute_neighbors` to guarantee sufficient quadrant-balanced neighbors for fourth-order stencils without changing second-order defaults.
- Meshless adaptive node refinement ($h$-adaptivity) (`mGFD.spatial.adaptivity`, `mGFD.oop.Solver`, `mGFD.solvers.results`):
  - Added `compute_gradient`, `compute_error_indicator` (`gradient`, `curvature`, hierarchical fourth-order defect `residual`, and `combined`), and `refine_cloud` (top-fraction and Dörfler bulk marking, 2:1 gradation closure, local Voronoi void centroids, and outward-normal interior certification for non-convex domains and holes).
  - Added `Solver.solve_adaptive(...)` and `SolverResult.adaptive_history` to run iterative solve-estimate-mark-refine workflows without remeshing while preserving Dirichlet, Neumann, and composite boundary conditions.
- Domain-aware safety guard for automatic cloud size calculation (`mGFD.cloud_generator.utils.utils`):
  - Implemented a domain-scale bounding box lower bound $h_{\text{safe\_min}} = \max(\Delta x, \Delta y) / 250.0$ in `calculate_cloud_size`.
  - Prevents runaway grid densities, quadratic memory growth, and out-of-memory crashes when reading dense boundary contours.
- Boundary point preservation with cyclic order retention (`mGFD.cloud_generator.core.point_generation.boundary`):
  - Implemented `extract_preserved_boundary` and `check_boundary_interior_consistency`.
  - Fixed perimeter traversal scrambling in `generate_boundary_points` via `np.sort(unique_indices)`.
- End-to-end `preserve_boundary` integration across the generation pipeline:
  - Plumbed `preserve_boundary: bool = False` through `regular_generation`, `poisson_generation`, `generator`, `mGFD.oop.Cloud`, and CLI (`mgfd-cloud generate --preserve-boundary`).
- True Neumann and mixed boundary conditions across all PDE solvers (`Stationary`, `TimeDerivative1`, `TimeDerivative2`):
  - Stationary solvers (`Stationary`): directional Taylor stencils for normal derivatives $L_{\hat{n}} = n_x \frac{\partial}{\partial x} + n_y \frac{\partial}{\partial y} = \nabla u \cdot \hat{n}$ with zero-sum central coefficients $\sum_{j=0}^{n_i} \Gamma_{i,j}^{(\hat{n})} = 0$, so discrete normal fluxes remain conserved.
  - Pure Neumann gauge pinning: automated reference node pinning $u(p_0) = 0$ on row 0 of the global sparse matrix, which removes the constant nullspace ($\nabla (u + C) \equiv \nabla u$) and restores non-singularity for direct LU factorization.
  - Transient parabolic solvers (`TimeDerivative1`, Heat and Advection-Diffusion): full space-time boundary support evaluating time-varying Neumann fluxes $g_N(x, y, t, \hat{n})$ on CPU and GPU CUDA backends.
  - Transient hyperbolic solvers (`TimeDerivative2`, Wave): reflective wall boundaries ($\partial u / \partial \hat{n} = 0$) and boundary flux excitation for acoustic/elastic wave modeling.
- Unit outward normal vector estimation (`mGFD.spatial.normals`):
  - Implemented `estimate_cloud_normals(p, n_boundary_neighbors=4, n_interior_neighbors=6)` using boundary PCA covariance decomposition for tangent extraction and interior centroid alignment so unit normals $\hat{n} = (n_x, n_y)$ point outward from arbitrary irregular boundaries.
- Quadrant-balanced neighborhood selection and spatial conditioning (`mGFD.spatial.neighbors`):
  - Implemented `_find_neighbors_balanced_jit` to partition candidate nodes into 4 Cartesian quadrants (NE, NW, SW, SE) around each point and run round-robin selection.
  - Coupled local geometric condition checking via `_check_stencil_condition_jit` to maintain $\kappa(M M^T) < 100$ and avoid degenerate one-sided stencils in sharp corners and tortuous coastlines.
- Boundary node interior coupling guarantee (`mGFD.spatial.neighbors`):
  - Extended `find_neighbors_balanced` to detect boundary nodes without interior neighbors and inject nearest interior candidates via KD-Tree queries, so stencils retain depth into the domain for normal directional derivatives.
- Neumann boundary cycle prevention and singularity elimination (`mGFD.spatial.gammas`):
  - Added a distance penalty (`penalty = 1000.0`) in `_compute_cloud_dense_jit` and `_compute_cloud_stencil_jit` when neighboring nodes are also Neumann boundary nodes, which breaks isolated boundary-to-boundary loops and prevents exact matrix singularity in SuperLU.
- Unified time-invariant system matrix for transient mixed BCs (CPU and CUDA):
  - Formulated the unified LHS matrix $A = Id_{\text{inner}} (c_{\text{lhs}} I - \beta_\alpha K_{\text{spatial}}) + Id_{\text{diri}} + Id_{\text{neu}} K_{\text{spatial}}$, so a single pre-factorization `factorized(A.tocsc())` at $t=0$ reduces each later time step to an $\mathcal{O}(1)$ forward/backward substitution.
- Object-oriented multi-boundary and spatial selector support (`mGFD.oop`):
  - Added `where: Optional[Callable[[np.ndarray, np.ndarray], np.ndarray]]` spatial filter to `BoundaryCondition`, `Dirichlet`, and `Neumann`.
  - Added `CompositeBoundary` in `mGFD.oop.domain` for `Domain(cloud, [bc1, bc2])` pairing and automatic node classification (`0=inner, 1=Dirichlet, 2=Neumann`).
  - Added automatic normal-aware evaluation in `Domain.classify_boundary_nodes()`: if a Neumann flux callable accepts 4 arguments `(x, y, nx, ny)` or 5/6 arguments `(x, y, t, [coef], nx, ny)`, outward normal components are injected automatically.
- Benchmark suite across 9 PDE families and 5 uniform scales (`gstinoco/mGFD-research`):
  - Generated 100 uniform natural point clouds across 20 lake geometries and 5 refinement scales, and separated the reproducible research scripts, 20 raw lake contours, metric tables, and analytical figures into the companion repository `gstinoco/mGFD-research` (with pre-generated clouds and Scale 2 visual media archived on Zenodo) while bundling a standalone 21 KB `tests/fixtures/Ness_scale1_cloud.csv` fixture for CI.
- Open-access community governance and vector brand kit (`CITATION.cff`, `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`, `.github/`, `docs/logo/`):
  - Added machine-readable citation metadata (`CITATION.cff`), contributor guidelines (`CONTRIBUTING.md`), Contributor Covenant v2.1 (`CODE_OF_CONDUCT.md`), and structured GitHub Issue Forms and Pull Request templates.
  - Replaced the legacy raster banner with a parametric radial-stencil SVG brand kit (`logo-light.svg`, `logo-dark.svg`, square icons, and transparent PNG fallback) wired with `<picture>` light/dark switching in `README.md`.

### Changed
- Core spatial, solver, and backend modularization (`mGFD.spatial`, `mGFD.solvers`, `mGFD.oop`):
  - Split `mGFD.spatial.gammas` (1,753 lines) into focused modules: `mGFD.spatial.stencils` (Numba JIT Taylor stencil solvers and shared Neumann directional solver) and `mGFD.spatial.assembly` (`Cloud`, `RHS`, `CloudStencil`, sparse and operator-split matrix assembly), keeping `mGFD.spatial.gammas` as a backward-compatibility facade and removing the unused legacy `BiCGStab` helper.
  - Extracted the Algebraic Multigrid engine (`NativeAMG`, `SUPPORTED_AMG_BACKENDS`, `_parse_amg_backend`, `_build_amg_preconditioner`, and CPU/GPU smoothers) into `mGFD.solvers.amg` while preserving all re-exports in `mGFD.solvers.linear_solvers`.
  - Extracted shared node classification, pure Neumann gauge pinning, boundary/initial/source evaluation, and explicit Neumann enforcement across all six CPU and CUDA backends into `mGFD.solvers._backends._common`.
  - Simplified `mGFD.oop.Solver.solve` into focused dispatch helpers (`_common_solver_kwargs`, `_load_backend`, `_resolve_boundaries`, `_resolve_time_stepping`).
- Flat `mGFD.cloud_generator` layout and package export cleanup (`mGFD.cloud_generator`, `mGFD.io`, `mGFD.viz`, `mGFD.utils`):
  - Flattened `mGFD.cloud_generator` from 21 files across 7 nested subdirectories into 10 flat modules, unifying regular-grid and Poisson-disk multi-region/hole sampling in `mGFD.cloud_generator.sampling` and consolidating planar geometry and Numba ray-casting helpers in `mGFD.cloud_generator.geometry`.
  - Exposed explicit `__all__` public APIs in `mGFD.io`, `mGFD.viz`, and `mGFD.utils`, updated the `mgfd-cloud` console entry point to `mGFD.cloud_generator.cli:main`, and removed duplicate author entries plus the unused `opencv-python-headless` dependency from `pyproject.toml`.

### Fixed
- GitHub Actions CI Python matrix and dependency manifests (`.github/workflows/python-tests.yml`, `pyproject.toml`, `requirements.txt`, `README.md`):
  - Dropped end-of-life Python 3.9 from the `ubuntu-latest` (Ubuntu 26.04) CI matrix (now testing Python 3.10 through 3.13) and updated `requires-python` to `>=3.10`.
  - Synchronized `requirements.txt` with the 7 core dependencies in `pyproject.toml`, removed unused `opencv-python-headless`, `joblib`, and `psutil` entries, documented optional dependency groups (`amg`, `io`, `gpu`, `test`), and added the `io` optional extra in `pyproject.toml`.
- Boundary-aware island preservation in Delaunay visualization (`mGFD.utils.core_utils`):
  - Updated `get_valid_triangulation` with `_extract_boundary_loops` (flag-aware 2-regular Delaunay boundary chaining and Shapely nesting) so closely spaced islands and narrow inter-island channels (e.g., Lake Pátzcuaro, Lake Huron, Lake Titicaca) stay open instead of fusing across triangles.
- Composite boundary binding in `Cloud.set_boundary` (`mGFD.oop.cloud`, `mGFD.oop.domain`):
  - Delegated `Cloud.set_boundary` to `Domain(self, bc_spec)` so passing `[Dirichlet(...), Neumann(...)]` builds a `CompositeBoundary` instead of wrapping the list inside a single `Dirichlet` instance.
- Selective interior conservative symmetrization for hyperbolic solvers with mixed Neumann boundaries (`mGFD.spatial.gammas`):
  - Implemented selective interior-interior block symmetrization $W_{\Omega\Omega}^{\text{sym}} = \frac{1}{2}(K_{\Omega\Omega} + K_{\Omega\Omega}^T)$ while preserving directed interior-to-boundary coupling edges and outward normal derivative stencils.
  - Resolves spectral instability on refined irregular point clouds (`Ness/4` maximum error dropped from $2,133.73 \to 0.146$, and `Zempoala/4` from $52.3 \to 0.078$).
- Meshless point cloud terminology and interface standardization:
  - Replaced legacy mesh-related helper names across documentation and code, renaming `compute_mesh_spacing` to `compute_node_spacing`.
  - Standardized OOP properties and results metrics across all research benchmarks and documentation.

## [0.12.1] - 2026-09-14

### Fixed
- Multi-region boundary leak and interior node invasion in Cloud Generator:
  - Multi-contour point-in-polygon ray casting (`jit_geometry.py`, `geometry.py`): implemented JIT-compiled `_is_point_in_polygon_with_holes_jit` and `_is_point_in_multipoly_with_holes_jit` with CSR flat arrays (`flat_ext, ext_offsets, flat_holes, hole_offsets`). Decomposed `Polygon` and `MultiPolygon` geometries so candidate points stay strictly inside exterior contours and outside all hole contours.
  - Lloyd relaxation Voronoi boundary drift prevention (`relaxation.py`): updated `_compute_relaxation_step_jit` and `lloyd_relaxation` to constrain Voronoi centroid updates against hole boundaries via multi-contour containment checks, so relaxed centroids never cross into interior voids or adjacent sub-regions.
  - Vectorized spatial filtering and polygon masking (`regular_generation.py`, `poisson_generation.py`): replaced OpenCV pixel rasterization with vectorized `shapely.contains_xy` checks for regular grid and Poisson-disk distributions, eliminating scanline aliasing, integer discretization artifacts, and `MultiPolygon` decomposition crashes. Added secondary containment filtering against all hole geometries.
  - Mutual exclusivity and region isolation in cloud orchestration (`generator.py`): added geometric filtering in `_generate_cloud_core` so Region 1 interior points never enter hole or sub-region interiors, and interior points of sub-regions $k \ge 2$ remain strictly inside region $k$.
  - GNU OpenMP fork safety in subregion generation (`regular_generation.py`, `poisson_generation.py`): replaced `ProcessPoolExecutor` with sequential processing in `generate_interior_regions_clouds` and `generate_interior_regions_clouds_poisson`, resolving POSIX/libgomp fork crashes when Numba JIT is active.
  - Unit tests for multi-region mutual exclusivity (`tests/test_cloud_generator.py`): added `test_multi_region_regular_exclusivity`, `test_multi_region_natural_exclusivity`, and `test_multi_contour_jit_containment` to verify 100% boundary compliance and 0 leaked interior nodes across regions.

## [0.12.0] - 2026-09-07

### Added
- Object-Oriented (OOP) interface package (`mGFD.oop`): refactored `mGFD` to expose an OOP API with `Cloud` (`.from_csv`, `.from_array`, `.generate_natural`, `.generate_regular`, `.compute_neighbors`), `Dirichlet` and `Neumann`, `Domain`, `PDE`, and `Solver` (unified front-end for CPU and CUDA backends).
- Coding style, block equal alignment, and inline comment standardization across the core library (`src/mGFD/`): audited and standardized all 53 Python modules with column 136 alignment for trailing `#` comments and vertical `=` alignment across sequential declaration blocks. Verified zero syntax errors and 34/34 passing unit tests.
- Convenience methods in `SolverResult`: added `.export_vtk("filename.vtu")` for ParaView exports and `.plot(save=..., show=...)` for 3D surface and animation visualization, with unit tests in `tests/test_oop.py` and a demo script in `examples/05_oop_interface.py`.
- Explicit `show: bool = False` parameter in Cloud Generator (`generator.py`, `visualization.py`): decoupled `save` (writing PNG/SVG files) from `show` (opening interactive `plt.show()` GUI windows) across `generate_cloud_natural`, `generate_cloud_regular`, `_generate_cloud_core`, and `create_visualization`. Running tests with `save=False, show=False` cut unit test execution from 28.98 s to 3.80 s (~7.6x speedup).
- Hilber-Hughes-Taylor ($\alpha$) numerical damping and velocity damping ($\eta u_t$) for `TimeDerivative2`: implemented the generalized HHT-$\alpha$ scheme ($\alpha \in [-0.333, 0.0]$, $\gamma = 0.5 - \alpha$, $\beta = 0.25(1-\alpha)^2$) and velocity damping (`damping: float = 0.0`) on CPU and CUDA backends, with unit tests in `tests/test_hht_alpha.py`.
- Conservative symmetrization for discrete Laplacian operators (`gammas.py`, `time_derivative2.py`, `solver.py`): implemented off-diagonal edge-symmetrization $W_{\text{sym}} = \frac{1}{2}(W + W^T)$ with row-sum diagonal reconstruction $D_{ii} = -\sum_{j \ne i} W_{\text{sym}, ij}$ in `compute_sparse_matrix`. The resulting discrete spatial operators satisfy $K = K^T \le 0$ with real non-positive eigenvalues ($\text{Im}(\lambda) \equiv 0$), removing non-conservative energy growth caused by asymmetric directed stencils. Integrated into `TimeDerivative2` CPU and CUDA backends and exposed via `Solver(..., symmetric=True)`.
- Unit test for conservative symmetrization (`tests/test_time_derivative2.py`): added tests validating `(K - K.T).nnz == 0`, row sums $\sum_j K_{ij} \le 0$, and bounded wave evolution on irregular clouds.
- Coding style and docstring overhaul of the test suite (`tests/`): refactored all 10 unit test files (`test_cfl.py`, `test_cloud_generator.py`, `test_data_arrays.py`, `test_enhanced_features.py`, `test_gpu.py`, `test_neighbors.py`, `test_oop.py`, `test_stationary.py`, `test_time_derivative1.py`, `test_time_derivative2.py`) with column 136 trailing comments, canonical file headers, docstrings, and type annotations (35/35 tests passing in 4.2 s).
- Interactive tutorial suite standardization (`examples/`): refactored all 5 tutorial scripts (`01_stationary_poisson.py`, `02_transient_heat.py`, `03_wave_equation.py`, `04_high_performance_optimizers.py`, `05_custom_pde_operator.py`) with canonical headers, docstrings, column 136 comment alignment, and automatic temporary CSV cleanup.
- Irregular point cloud long-term stability test: added `test_time_derivative2_irregular_cloud_stability` in `tests/test_time_derivative2.py` to check that `TimeDerivative2` remains bounded ($U_{\max} < 1.5$) over $t_{\text{span}}=(0.0, 2.0)$.

### Changed
- Unified solver architecture (`solver.py`): replaced legacy `isinstance` checks for PDE types with direct `pde.order` routing (`0` for stationary, `1` for first-order transient, `2` for second-order transient).
- Linear characteristic CFL scaling for implicit first-order PDEs (`cfl.py`): restored $\Delta t_{\max} = \text{CFL} \cdot (h_{\text{char}} / (V_{\text{adv}} + \sqrt{\nu}))$ in `estimate_cfl_dt` for `order == 1`. Because `TimeDerivative1` uses unconditionally stable implicit $\theta$-schemes (Crank-Nicolson / Backward Euler), parabolic $\Delta t \propto h^2$ limits are unnecessary. Execution takes 0.2 s to 6.0 s across Scales 1 to 4 while keeping second-order spatial accuracy ($\text{RMSE} \sim 10^{-7}$).
- Local coordinate scaling ($h_i$) for Taylor reconstruction stencils (`gammas.py`): implemented $h_i = \max_j \sqrt{dx_j^2 + dy_j^2}$ in `_compute_cloud_stencil_jit`, which reduces normal matrix condition numbers from $1.2 \times 10^{11}$ to $21.5$ and avoids floating-point coefficient spikes on non-convex clouds.
- Default `upwind=False` for wave equations (`order == 2`) in `Solver`: second-order wave equations default to isotropic balanced neighbors (`upwind_flag = False if self.upwind is None else self.upwind`) for symmetric Laplacian stencils.
- Advective velocity guard in upwind neighbor selection (`(a != 0.0 or b != 0.0)`): across all solver backends, zero advective velocity ($a=0, b=0$) enforces balanced distance neighbors.

### Fixed
- Mypy static type checking across OOP interface (`pde.py`, `domain.py`, `solver.py`): fixed all 50 mypy errors in CI (`mypy src/mGFD/ --config-file mypy.ini`) by typing `self.operator: Optional[np.ndarray]` in `PDE`, `self.boundary: BoundaryCondition` in `Domain`, and isolating backend imports (`solve_cpu as solve_cpu_stat/td1/td2`, `solve_cuda as solve_cuda_stat/td1/td2`) in `Solver` (0 issues in 53 source files).
- Wave instability on dense irregular point clouds (Scales 3 and 4): resolved exponential divergence in `TimeDerivative2` (`Ness/4` RMSE dropped from $6.65 \times 10^8 \to 2.01 \times 10^{-5}$, `Chapala/4` from $4.18 \times 10^7 \to 4.64 \times 10^{-5}$, `Erie/4` from $7.71 \times 10^6 \to 4.17 \times 10^{-5}$, `Malawi/4` from $2.79 \times 10^7 \to 3.10 \times 10^{-5}$, `Cuitzeo/4` from $2.70 \times 10^5 \to 4.73 \times 10^{-5}$, and `Alchichica/4` from $2,121.3 \to 1.46 \times 10^{-4}$). Conservative symmetrization restores stability and monotonic $\mathcal{O}(h^2)$ spatial convergence across all 20 benchmark lakes.
- Local spatial spacing ($h_{\min}$) in CFL time-stepping (`cfl.py`): updated `estimate_cfl_dt` to use $h_{\text{char}} = \max(h_{\min}, 0.25\,h_{\text{avg}})$ instead of global $h_{\text{avg}}$, so local Courant limits hold near concave corners and irregular boundaries where $h_{\min} \approx 0.5\,h_{\text{avg}}$.
- Wave equation operator consistency in examples (`03_wave_equation.py`): restored regular point cloud generation (`Cloud.generate_regular`) and standardized the operator vector to $[0, 0, 2c^2, 0, 2c^2, 0]$ to match the $(1/2)u_{xx}$ Taylor row convention (2,847 steps in ~0.5 s).

### Removed
- Legacy PDE subclasses (`pde.py`): removed `PoissonEquation`, `HeatEquation`, `WaveEquation`, and `AdvectionDiffusion` from `mGFD` and `mGFD.oop`. All tests, runners, and examples now instantiate `PDE` directly with explicit spatial operators and `order`.

## [0.11.1] - 2026-09-02
### Added
- Temporal discretization package (`mGFD.temporal`): created `estimate_cfl_dt` to compute stable time steps $\Delta t$ and Courant CFL numbers for first-order and second-order transient PDEs from characteristic node spacing ($h_{\text{avg}}$) and propagation speed scales ($V_{\text{adv}} + \sqrt{\nu}$). `TimeDerivative1` and `TimeDerivative2` support automatic step counts (`t=None`) from `cfl` (default 0.5) or custom `dt`.
- Physical time domains (`t_span`): added `t_span: Tuple[float, float] = (0.0, 1.0)` to `TimeDerivative1` and `TimeDerivative2` for arbitrary intervals $[t_{\text{start}}, t_{\text{end}}]$, and scaled animation titles (`plot_transient`, `plot_transient_steps`) and ParaView PVD timestamps (`export_transient_vtk`) accordingly.
- Independent initial (`ic`) and boundary (`bc`) conditions: added optional `ic` ($u_0(x, y)$ at $t_{\text{start}}$) and `bc` ($\phi(x, y, t)$) to `TimeDerivative1` and `TimeDerivative2`, with fallback to `f` for backward compatibility.
- Independent source term (`source`): added non-homogeneous forcing $F_{\text{source}}(x, y, t)$ to `TimeDerivative1` ($\partial u/\partial t = L u + F_{\text{source}}$) and `TimeDerivative2` ($\partial^2 u/\partial t^2 = L u + F_{\text{source}}$) for scalars, 1D/2D arrays, and callables on CPU and CUDA.
- CFL telemetry in `SolverResult`: added `dt`, `cfl`, and `t_steps` attributes while keeping tuple unpacking (`u_ap, vec = result`).
- Multi-threaded rendering (`imageio-ffmpeg`): auto-detected FFmpeg binaries in `mGFD.viz.graph` (`plot_transient`), which cut GIF compilation time per file from 4.19 s to 0.69 s (~6x speedup).

### Changed
- CUDA backend acceleration (~90x speedup): replaced CuPy's `cp_factorized` wrapper with GPU-native `bicgstab` iterative sparse solves and warm-start propagation (`x0 = u_ap_gpu[:, k-1]`) in `_backends/cuda/time_derivative1.py` and `time_derivative2.py`. Runtime dropped from 29.21 s to ~0.33 s for 500 time steps on NVIDIA GPUs.
- CPU solver acceleration: vectorized callable evaluation (`bc`, `ic`, `g`, `source`) across CPU and CUDA backends with 2-arg/4-arg fallback handlers (~40x less boundary evaluation overhead), reused pre-allocated `RHS` buffers in implicit CPU loops, and removed zero-fill allocations in Numba stencil assembly (`gammas.py`).
- Core library cleanup: removed unused imports across 12 modules (`stationary.py`, `gammas.py`, `neighbors.py`, `export_vtk.py`, `graph.py`, `core_utils.py`, `classification.py`, `poisson_generation.py`, `regular_generation.py`, `relaxation.py`, `visualization.py`, `cli.py`).

### Fixed
- CUDA backend missing `boun_idx` definition: defined CPU-side index arrays `boun_idx` and `inne_idx` in `_backends/cuda/time_derivative1.py` and `_backends/cuda/time_derivative2.py` before boundary evaluation, fixing `NameError: name 'boun_idx' is not defined` on 1D boundary functions.
- Pyright / Mypy type annotations: standardized type hints for `p`, `u`, `data`, and `triangles` across visualization and utility modules.

## [0.11.0] - 2026-08-27
### Added
- GPU acceleration (CuPy): integrated `device="cuda"` across `Stationary`, `TimeDerivative1`, and `TimeDerivative2` via `cupyx.scipy.sparse`.
- Krylov preconditioning: added `preconditioner="ilu"` and `"jacobi"` to all solvers.
- Matrix-free computing: implemented `matrix_free=True` using Numba JIT matrix-vector products via `scipy.sparse.linalg.LinearOperator`.
- Adaptive neighborhoods (dynamic `nvec`): KDTree search in `neighbors.py` builds density-aware, condition-aware stencils using `np.linalg.cond`.

## [0.10.0] - 2026-08-26
### Added
- `mGFD.exceptions` custom exception hierarchy (`mGFDError`, `CloudShapeError`, `InputTypeError`, `DimensionMismatchError`, `OperatorFormatError`, `ParameterError`).
- `mGFD.solvers.results` module defining the `SolverResult` dataclass.
- `mGFD.utils.adapters` for native Pandas DataFrames and Xarray DataArrays support.

[0.13.4]: https://github.com/gstinoco/mGFD/compare/v0.13.3...v0.13.4
[0.13.3]: https://github.com/gstinoco/mGFD/compare/v0.13.2...v0.13.3
[0.13.2]: https://github.com/gstinoco/mGFD/compare/v0.13.1...v0.13.2
[0.13.1]: https://github.com/gstinoco/mGFD/compare/v0.13.0...v0.13.1
[0.13.0]: https://github.com/gstinoco/mGFD/releases/tag/v0.13.0
[0.12.1]: https://github.com/gstinoco/mGFD/compare/v0.12.0...v0.12.1
[0.12.0]: https://github.com/gstinoco/mGFD/compare/v0.11.1...v0.12.0
[0.11.1]: https://github.com/gstinoco/mGFD/compare/v0.11.0...v0.11.1
[0.11.0]: https://github.com/gstinoco/mGFD/compare/v0.10.0...v0.11.0
[0.10.0]: https://github.com/gstinoco/mGFD/releases/tag/v0.10.0

