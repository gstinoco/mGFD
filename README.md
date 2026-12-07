# mGFD: Meshless Generalized Finite Differences

<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/logo/logo-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/logo/logo-light.svg">
  <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/logo/logo.png" alt="mGFD logo" width="640" style="margin: 20px 0;">
</picture>

[![GitHub](https://img.shields.io/badge/GitHub-Repository-black.svg?style=for-the-badge)](https://github.com/gstinoco/mGFD) 
[![Docs](https://img.shields.io/badge/Docs-GitHub%20Pages-0284C7.svg?style=for-the-badge)](https://gstinoco.github.io/mGFD/)
[![Research Lab](https://img.shields.io/badge/Research-mGFD--research-6D28D9.svg?style=for-the-badge)](https://github.com/gstinoco/mGFD-research)
[![PyPI](https://img.shields.io/pypi/v/mGFD?style=for-the-badge&logo=pypi&logoColor=white&color=blue)](https://pypi.org/project/mGFD/)
[![Python](https://img.shields.io/badge/Python-3.10+-blue.svg?style=for-the-badge&logo=python&logoColor=white)](https://www.python.org/downloads/) 
[![NumPy](https://img.shields.io/badge/NumPy-Scientific%20Computing-013243.svg?style=for-the-badge&logo=numpy)](https://numpy.org/) 
[![SciPy](https://img.shields.io/badge/SciPy-Numerical%20Algorithms-8CAAE6.svg?style=for-the-badge&logo=scipy&logoColor=white)](https://scipy.org/) 
[![CI Tests](https://img.shields.io/github/actions/workflow/status/gstinoco/mGFD/python-tests.yml?style=for-the-badge&label=CI%20Tests)](https://github.com/gstinoco/mGFD/actions/workflows/python-tests.yml)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.15658571-007ec6.svg?style=for-the-badge)](https://doi.org/10.5281/zenodo.15658571)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg?style=for-the-badge)](https://opensource.org/licenses/MIT)

A Python library for point cloud generation and partial differential equation solving on irregular domains using Generalized Finite Differences.

</div>

## Table of Contents
- [Overview and the Mathematical Core](#overview-and-the-mathematical-core)
- [Installation](#installation)
- [End-to-End Workflow: Lake Pátzcuaro](#end-to-end-workflow-lake-pátzcuaro)
- [Python API Reference](#python-api-reference)
  - [1. Object-Oriented Interface (`mGFD.oop`)](#1-object-oriented-interface-mgfdoop)
  - [2. Linear Solvers and Algebraic Multigrid (`mGFD.solvers`)](#2-linear-solvers-and-algebraic-multigrid-mgfdsolvers)
  - [3. Spatial Stencils, Weight Kernels, and Adaptivity (`mGFD.spatial`)](#3-spatial-stencils-weight-kernels-and-adaptivity-mgfdspatial)
  - [4. Cloud Generation (`mGFD.cloud_generator`)](#4-cloud-generation-mgfdcloud_generator)
  - [5. Multi-Format I/O and ParaView Export (`mGFD.io`)](#5-multi-format-io-and-paraview-export-mgfdio)
  - [6. Visualization and Triangulation Utilities (`mGFD.viz` and `mGFD.utils`)](#6-visualization-and-triangulation-utilities-mgfdviz-and-mgfdutils)
- [High Performance, GPU, and Conservative Symmetrization](#high-performance-gpu-and-conservative-symmetrization)
- [Benchmarks and Research Laboratory](#benchmarks-and-research-laboratory)
- [Repository Structure](#repository-structure)
- [Institutional Support and Funding](#institutional-support-and-funding)
- [Contributing and Citation](#contributing-and-citation)

## Overview and the Mathematical Core

`mGFD` is a meshless numerical library. Finite Elements and Finite Volumes require mesh generation, which becomes slow and topologically restrictive on irregular boundaries. `mGFD` avoids that step and discretizes Partial Differential Equations (PDEs) directly on unstructured point clouds.

This design fits real geographic and engineering domains such as natural lakes, archipelagos, fractured reservoirs, or custom mechanical geometries.

### The Generalized Differential Operator

Any linear second-order Partial Differential Equation can be specified with a 6-element coefficient vector. Fourth-order differential operators (such as the Biharmonic operator $\nabla^4 u + \sigma u$) accept explicit 14- or 15-element vectors when `spatial_order=4`.

Following [Tinoco-Guerrero et al. (2025)](https://doi.org/10.1016/j.camwa.2025.07.034), a general second-order linear PDE operator ($L u$) takes the form:

$$ L u = A u_{xx} + B u_{xy} + C u_{yy} + D u_x + E u_y + F u $$

With this convention, `mGFD` solves three families of PDEs directly by passing `[D, E, 2*A, B, 2*C, F]` to `PDE`:

1. Stationary problems ($L u = f(x, y)$, `order=0`), such as the Poisson equation $u_{xx} + u_{yy} = f(x, y)$. Here $A = 1$ and $C = 1$, so the operator vector is:
   ```python
   # [D, E, 2*A, B, 2*C, F]
   L_poisson = [0, 0, 2, 0, 2, 0]
   ```

2. First-order transients ($u_t = L u + F_{\text{source}}$, `order=1`), such as advection-diffusion $u_t = \nu(u_{xx} + u_{yy}) - (\alpha_1 u_x + \alpha_2 u_y) + F_{\text{source}}$. Here $D = -\alpha_1$, $E = -\alpha_2$, $A = \nu$, and $C = \nu$, which yields:
   ```python
   # [D, E, 2*A, B, 2*C, F]
   L_adv_diff = [-a1, -a2, 2*nu, 0, 2*nu, 0]
   ```

3. Second-order transients ($u_{tt} = L u + F_{\text{source}}$, `order=2`), such as the wave equation $u_{tt} = c^2 (u_{xx} + u_{yy})$. With $A = c^2$ and $C = c^2$, the vector is:
   ```python
   # [D, E, 2*A, B, 2*C, F]
   L_wave = [0, 0, 2*c**2, 0, 2*c**2, 0]
   ```

### Capabilities in `v0.13.0`

The package exposes a unified object-oriented API (`Cloud`, `Dirichlet`, `Neumann`, `Domain`, `PDE`, `Solver`, `SolverResult`) for stationary, parabolic, and hyperbolic problems. All solvers support Dirichlet, pure Neumann, and mixed Dirichlet-Neumann boundary conditions with PCA outward unit normal estimation (`estimate_normals`), directional Taylor stencils, automatic gauge pinning ($u(p_0) = 0$) for pure Neumann problems, and unified time-invariant LHS matrices for implicit stepping.

Spatial accuracy and stability rely on quadrant-balanced neighbor stars, six radial weight kernels (`unweighted`, `inverse_distance`, `wendland_c2`, `wendland_c4`, `cubic_spline`, `quartic_spline`), fourth-order 14-monomial Taylor stencils (`spatial_order=4`) with a spectral Lebesgue stability cascade ($`O(h^4) \to O(h^3) \to O(h^2)`$), operator-split upwinding for mixed advection-diffusion, and conservative Laplacian symmetrization ($`K = K^T \le 0`$) for irregular-cloud wave propagation. Meshless $h$-adaptivity is built into `Solver.solve_adaptive()` with `gradient`, `curvature`, hierarchical `residual`, and `combined` error indicators plus Dörfler marking and outward-normal-certified interior refinement (`refine_cloud`).

Large linear systems run through `spsolve`, `cg` (`pcg`), `bicgstab`, `gmres`, or `amg` with `jacobi`, `ilu`, and `amg` preconditioners on CPU and CUDA VRAM, combining optional `PyAMG` (`pip install mGFD[amg]`) with the zero-dependency Numba/CuPy Aggregation AMG engine (`NativeAMG`). The library also ships multi-format point cloud I/O (`.csv`, `.txt`, `.dat`, `.npy`, `.npz`, VTK/PLY/STL/OBJ, GeoJSON, Parquet, Excel, NetCDF) with Pandas/Xarray adapters, a 2D point cloud generator (`mgfd-cloud` CLI and Python API), automatic CFL time-stepping, boundary-aware Delaunay triangulation preserving closely spaced islands, ParaView `.vtp`/`.pvd` export, and FFmpeg-accelerated 3D Matplotlib rendering.

## Installation

`mGFD` requires Python `>= 3.10` and installs seven scientific dependencies (`numpy`, `scipy`, `matplotlib`, `pyvista`, `shapely`, `numba`, `imageio-ffmpeg`):

```bash
pip install mGFD
```

### Optional Extras

Install optional feature groups as needed:

```bash
# Optional PyAMG backend on CPU (NativeAMG works without this extra)
pip install "mGFD[amg]"

# Tabular and scientific I/O adapters (pandas, xarray, pyarrow, openpyxl, netCDF4)
pip install "mGFD[io]"

# Research benchmark table dependencies (pandas)
pip install "mGFD[benchmark]"

# Test suite runner (pytest)
pip install "mGFD[test]"
```

For NVIDIA GPU execution (`device="cuda"`), install `cupy` matching your local CUDA toolkit:

```bash
# CUDA 12.x
pip install cupy-cuda12x

# CUDA 11.x
pip install cupy-cuda11x
```

See the [CuPy Installation Guide](https://docs.cupy.dev/en/stable/install.html) for driver requirements.

### Development Installation from Source

Clone the repository and install in editable mode with test dependencies:

```bash
git clone https://github.com/gstinoco/mGFD.git
cd mGFD
pip install -e ".[test]"
```

This command installs both the `mGFD` package and the `mgfd-cloud` CLI utility.

## End-to-End Workflow: Lake Pátzcuaro

A complete run moves from a geographic contour CSV to a solved PDE and visual output in four steps. Below is a full workflow on Lake Pátzcuaro (Michoacán, Mexico).

### Step 1: Visual Contour Extraction
Trace the outer coastline and island contours from satellite imagery and export them to CSV (`Patzcuaro_contours.csv`) or GeoJSON.

> [!TIP]
> You can trace geographic boundaries and export them directly to CSV with the [mGFD CloudGenerator Web Tool](https://malla.umich.mx/CloudGenerator/).

<div align="center">
  <table>
    <tr>
      <td align="center"><b>Satellite Map</b></td>
      <td align="center"><b>Extracted Contours (CSV Plot)</b></td>
    </tr>
    <tr>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Patzcuaro.png" alt="Lake Patzcuaro Satellite" width="350" style="border-radius: 8px;"></td>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Patzcuaro_contours.png" alt="Lake Patzcuaro Contours" width="350" style="border-radius: 8px;"></td>
    </tr>
  </table>
</div>

### Step 2: Generate the Point Cloud (CLI)
Fill the interior of the contour with an unstructured Poisson-Disk point cloud using `mgfd-cloud`:

```bash
mgfd-cloud generate --input Patzcuaro_contours.csv --output Patzcuaro_cloud.csv --method natural --density 2
```

> [!TIP]
> Add `--preserve-boundary` to keep the exact input contour coordinates without resampling, or `--inside-regions` to populate interior islands as separate subdomains.

<div align="center">
  <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Patzcuaro_cloud.png" alt="Lake Patzcuaro Point Cloud (1,694 nodes)" width="420" style="border-radius: 8px;">
</div>

### Step 3: Solve in Python

#### Stationary Poisson with Fourth-Order Wendland $C^4$ and `NativeAMG`

```python
import numpy as np
from mGFD import Cloud, Domain, Dirichlet, PDE, Solver

# 1. Load point cloud (supports CSV, TXT, NPY/NPZ, VTK/STL/OBJ, GeoJSON, Parquet, NetCDF)
cloud = Cloud.from_file("Patzcuaro_cloud.csv")

# 2. Define Dirichlet boundary condition: u(x, y) = 2 * exp(2x + y)
bc = Dirichlet(lambda x, y: 2.0 * np.exp(2.0 * x + y))
domain = Domain(cloud, boundary=bc)

# 3. Define stationary Poisson PDE (order=0): u_xx + u_yy = 10 * exp(2x + y)
# Operator [D, E, 2*A, B, 2*C, F] -> Laplacian: [0, 0, 2, 0, 2, 0]
pde = PDE(
    operator=[0, 0, 2, 0, 2, 0],
    source=lambda x, y: 10.0 * np.exp(2.0 * x + y),
    order=0,
)

# 4. Configure and execute solver (CPU or CUDA; order 2 or 4; spsolve, Krylov, or AMG)
solver = Solver(
    domain,
    pde,
    device="cpu",
    spatial_order=4,
    weight_kernel="wendland_c4",
    linear_solver="amg",
    verbose=True,
)
result = solver.solve()

# 5. Export for ParaView (.vtp), save tabular/array output, and render 3D surface
result.export_vtk("Patzcuaro_Poisson.vtp")
result.plot(title="Lake Pátzcuaro Poisson Solution")
```

#### Meshless $h$-Adaptive Refinement (`Solver.solve_adaptive`)

For localized features such as steep Gaussian peaks or internal layers, run solve-estimate-mark-refine iterations directly on the point cloud without remeshing:

```python
adaptive_result = solver.solve_adaptive(
    max_levels=3,
    indicator="combined",
    dorfler_theta=0.45,
    tol=1e-4,
)

# Inspect per-level refinement telemetry and convert to a Pandas DataFrame
print(adaptive_result.adaptive_history)
df = adaptive_result.to_dataframe()
```

<div align="center">
  <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Patzcuaro_h_adaptivity.png" alt="Lake Patzcuaro meshless h-adaptivity progression" width="840"><br/>
  <sub>Four-level Dörfler meshless h-adaptivity on Lake Pátzcuaro (from 841 to 1,321 nodes) clustering points around a steep central peak while keeping all four islands intact.</sub>
</div>

### Step 4: Visualize Results

Calling `result.plot(save=True)` exports 3D perspective and top-view `.png` snapshots for stationary solutions and `.mp4`/`.gif` animations for transient runs. Boundary-aware Delaunay triangulation keeps concave bays and all four closely spaced islands open without bridging triangles.

<div align="center">
  <table>
    <tr>
      <td align="center"><b>Poisson (Stationary, O(h<sup>4</sup>))</b></td>
      <td align="center"><b>Heat (Parabolic, O(h<sup>4</sup>))</b></td>
      <td align="center"><b>Wave (Hyperbolic, O(h<sup>4</sup>))</b></td>
    </tr>
    <tr>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Poisson_Approximation.png" alt="Patzcuaro Poisson Perspective" width="300"></td>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Heat_Approximation.gif" alt="Patzcuaro Heat Perspective" width="300"></td>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Wave_Approximation.gif" alt="Patzcuaro Wave Perspective" width="300"></td>
    </tr>
    <tr>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Poisson_Approximation_top.png" alt="Patzcuaro Poisson Top View" width="300"></td>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Heat_Approximation_top.gif" alt="Patzcuaro Heat Top View" width="300"></td>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Wave_Approximation_top.gif" alt="Patzcuaro Wave Top View" width="300"></td>
    </tr>
  </table>
</div>

Additional standalone scripts live in `examples/`: [`01_stationary_poisson.py`](https://github.com/gstinoco/mGFD/blob/main/examples/01_stationary_poisson.py), [`02_transient_heat.py`](https://github.com/gstinoco/mGFD/blob/main/examples/02_transient_heat.py), [`03_wave_equation.py`](https://github.com/gstinoco/mGFD/blob/main/examples/03_wave_equation.py), [`04_high_performance_optimizers.py`](https://github.com/gstinoco/mGFD/blob/main/examples/04_high_performance_optimizers.py), and [`05_custom_pde_operator.py`](https://github.com/gstinoco/mGFD/blob/main/examples/05_custom_pde_operator.py).

## Python API Reference

All high-level classes and core routines are re-exported directly from top-level `mGFD` as well as their dedicated submodules.

### 1. Object-Oriented Interface (`mGFD.oop`)

The OOP interface splits a simulation into six classes: `Cloud` (geometry), `BoundaryCondition` (`Dirichlet` / `Neumann`), `Domain` (cloud paired with boundaries), `PDE` (differential operator and source terms), `Solver` (execution), and `SolverResult` (output arrays, export methods, and telemetry).

#### `Cloud`
Encapsulates point cloud geometry, boundary flags, outward normals, and neighbor stencils.

```python
class Cloud:
    def __init__(self, points: Any, neighbors: Optional[np.ndarray] = None) -> None
```

Factory methods:
- `Cloud.from_csv(filepath: str) -> Cloud`: Loads an `(m, 3)` cloud from CSV (`x, y, flag`).
- `Cloud.from_file(filepath: str, key: Optional[str] = None, verbose: bool = False) -> Cloud`: Loads a cloud from `.csv`, `.txt`, `.dat`, `.npy`, `.npz`, `.vtk`/`.vtp`/`.vtu`/`.ply`/`.stl`/`.obj`, `.json`/`.geojson`, `.parquet`, `.xlsx`/`.xls`, or `.nc`.
- `Cloud.from_array(array: Any) -> Cloud`: Instantiates from an `(m, 3)` NumPy array, Pandas DataFrame, or Xarray DataArray.
- `Cloud.generate_natural(csv_contour: str, output_csv: str = "generated_cloud.csv", cloud_size: Optional[float] = None, density_multiplier: float = 1.0, preserve_boundary: bool = False, inside_regions: bool = False, save: bool = False, show: bool = False) -> Cloud`: Generates a Poisson-Disk point cloud from a CSV or GeoJSON contour file.
- `Cloud.generate_regular(csv_contour: str, output_csv: str = "generated_cloud.csv", cloud_size: Optional[float] = None, density_multiplier: float = 1.0, preserve_boundary: bool = False, inside_regions: bool = False, save: bool = False, show: bool = False) -> Cloud`: Generates a regular grid point cloud from a contour file.

Key properties:
- `.points`: `(m, 3)` NumPy array `[x, y, flag]`.
- `.num_nodes`: Total number of nodes $m$ (also `len(cloud)`).
- `.interior_mask`: Boolean mask where `True` marks an interior node (`flag == 0`).
- `.boundary_mask`: Boolean mask where `True` marks a boundary node (`flag != 0`).
- `.neighbors`: `(m, nvec)` neighbor connectivity matrix (or `None` before computation).
- `.normals`: `(m, 2)` unit outward normal vectors at boundary nodes.

Methods:
- `compute_neighbors(nvec: int = 15, upwind: bool = False, a: float = 0.0, b: float = 0.0, min_neighbors: int = 9) -> np.ndarray`: Computes quadrant-balanced or upwind stencils (`min_neighbors=20` recommended for fourth-order stars).
- `estimate_normals(n_boundary_neighbors: int = 4, n_interior_neighbors: int = 6) -> np.ndarray`: Estimates and caches outward unit normals via boundary PCA and interior centroid orientation.
- `set_boundary(bc_spec: Any) -> Domain`: Pairs the cloud with a single `BoundaryCondition` or a list `[Dirichlet(...), Neumann(...)]` to form a `Domain`.
- `plot(save: bool = False, show: bool = True, filename: str = "cloud_plot") -> bool`: Renders a 2D scatter plot of the point cloud.

#### `BoundaryCondition` (`Dirichlet` and `Neumann`)
Specifies Dirichlet values ($u = g_D$) or Neumann normal fluxes ($\partial u / \partial \hat{n} = g_N$) from scalars, arrays, or callables, with optional spatial selectors (`where`):

```python
# Homogeneous Dirichlet (fixed boundary)
bc_diri = Dirichlet(value=0.0)

# Spatially varying Dirichlet condition
bc_diri = Dirichlet(lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y))

# Time-dependent Dirichlet condition
bc_diri = Dirichlet(lambda x, y, t: np.sin(x) * np.cos(t))

# Homogeneous Neumann condition (insulated / reflective wall: du/dn = 0)
bc_neu = Neumann(value=0.0)

# Normal-aware Neumann flux: callable receives (x, y, nx, ny) or (x, y, t, nx, ny)
bc_neu = Neumann(lambda x, y, nx, ny: 2.0 * nx + 1.0 * ny)

# Mixed Dirichlet-Neumann boundaries via spatial selectors
bc_d = Dirichlet(lambda x, y: 0.0, where=lambda x, y: x < 0.0)
bc_n = Neumann(lambda x, y, nx, ny: 1.0, where=lambda x, y: x >= 0.0)
domain = Domain(cloud, [bc_d, bc_n])
```

#### `Domain`
Pairs a `Cloud` with one or more boundary conditions:

```python
domain = Domain(cloud=cloud, boundary=bc)
# or from the cloud directly:
domain = cloud.set_boundary([bc_d, bc_n])
```

#### `PDE`
Defines arbitrary linear second-order or fourth-order PDEs without equation-specific subclasses:

```python
class PDE:
    def __init__(
        self,
        operator: Optional[Union[np.ndarray, List[float], Tuple[float, ...]]] = None,
        source: Optional[Union[Callable, float, Any]] = None,
        ic: Optional[Union[Callable, float, Any]] = None,
        g: Optional[Union[Callable, float, Any]] = None,
        coef: Optional[Any] = None,
        order: int = 1,
        damping: Optional[float] = None,
        alpha: Optional[float] = None,
    ) -> None
```

- `operator`: 6-element vector `[D, E, 2*A, B, 2*C, F]` for second-order PDEs ($L u = A u_{xx} + B u_{xy} + C u_{yy} + D u_x + E u_y + F u$), or 14/15-element vector for fourth-order operators with `spatial_order=4`.
- `order` (`int`): Temporal order: `0` for stationary ($L u = F_{\text{source}}$), `1` for first-order transient ($u_t = L u + F_{\text{source}}$), or `2` for second-order transient ($u_{tt} + \eta u_t = L u + F_{\text{source}}$).
- `source`: Forcing or source term $F_{\text{source}}(x, y)$ or $F_{\text{source}}(x, y, t)$ (scalar, callable, or array).
- `ic`: Initial state $u_0(x, y)$ at $t = t_{\text{start}}$ for transient problems.
- `g`: Initial velocity $u_t(x, y)$ at $t = t_{\text{start}}$ for `order=2` wave equations.
- `coef`: Optional physical parameters forwarded to analytical callables.
- `damping`: Optional physical or numerical velocity damping coefficient $\eta$ (`order=2`).
- `alpha`: Optional Hilber-Hughes-Taylor dissipation parameter $\alpha \in [-0.333, 0.0]$ (`order=2`).

#### `Solver`
Unified execution engine dispatching across CPU (SciPy/Numba) and CUDA GPU (CuPy) backends:

```python
solver = Solver(
    domain: Domain,
    pde: PDE,
    device: str = "cpu",                  # "cpu" or "cuda"
    cfl: float = 0.5,                     # Automatic CFL safety factor
    implicit: bool = True,                # Implicit time integration
    lam: float = 0.5,                     # Theta / Newmark parameter
    nvec: Optional[int] = None,           # Stencil size (defaults to 15 for order 2, 25 for order 4)
    upwind: Optional[bool] = None,        # Directional upwind stencils (auto-detected if None)
    verbose: bool = True,
    symmetric: bool = True,               # Conservative Laplacian symmetrization (order=2, spatial_order=2)
    weight_kernel: str = "unweighted",    # "unweighted", "inverse_distance", "wendland_c2", "wendland_c4", "cubic_spline", "quartic_spline"
    spatial_order: int = 2,               # Spatial Taylor order: 2 (5-term) or 4 (14-term)
    linear_solver: str = "spsolve",       # "spsolve", "cg" ("pcg"), "bicgstab", "gmres", or "amg"
    preconditioner: Optional[str] = None, # "none", "jacobi", "ilu", or "amg"
    tol: float = 1e-10,                   # Relative tolerance for iterative / AMG solvers
    max_iter: Optional[int] = None,       # Maximum Krylov / AMG iterations per solve
    amg_backend: str = "auto",            # "auto" (PyAMG on CPU if installed, else NativeAMG), "pyamg", or "native"
)

result: SolverResult = solver.solve(
    t_span: Tuple[float, float] = (0.0, 1.0),
    dt: Optional[float] = None,
)

adaptive_result: SolverResult = solver.solve_adaptive(
    t_span: Tuple[float, float] = (0.0, 1.0),
    dt: Optional[float] = None,
    max_levels: int = 3,                  # Maximum refinement passes
    tol: float = 1e-3,                    # Stopping tolerance on max interior indicator
    refine_fraction: float = 0.15,        # Top fraction of interior nodes marked per pass
    dorfler_theta: Optional[float] = None,# Optional Dorfler bulk marking threshold in (0, 1]
    indicator: str = "combined",          # "gradient", "curvature", "residual", or "combined"
    max_nodes: Optional[int] = None,      # Optional total node budget
    min_spacing_factor: float = 0.50,     # Minimum local spacing factor for inserted nodes
)
```

#### `SolverResult`
Container for PDE solution fields, export helpers, and solver telemetry.

Attributes:
- `.solution`: 1D `(m,)` array for stationary problems or 2D `(m, t)` array for transients.
- `.neighbors`: `(m, nvec)` spatial neighborhood list.
- `.compute_time`: Total wall-clock solve time in seconds.
- `.converged`: Boolean linear solver convergence flag.
- `.cfl`, `.dt`, `.t_steps`: Courant number, step size $\Delta t$, and step count for transient runs.
- `.p`: `(m, 3)` point cloud array for the solution (reflects the final cloud after `solve_adaptive()`).
- `.adaptive_history`: Per-level diagnostic list (`level`, `num_nodes`, `added_nodes`, `max_indicator`, `rms_indicator`, `compute_time`) populated by `solve_adaptive()`.
- `.linear_solver`, `.preconditioner`, `.iterations`: Linear algebra backend, preconditioner, and total Krylov/AMG iterations recorded during execution.

Methods:
- `.export_vtk(filepath: str, p: Optional[np.ndarray] = None) -> bool`: Exports directly to ParaView `.vtp` format.
- `.save(filepath: str, p: Optional[np.ndarray] = None, verbose: bool = False) -> str`: Saves results to `.npy`, `.npz`, `.csv`, `.vtp`/`.vtk`, `.parquet`, or `.nc`.
- `.to_dataframe(p: Optional[np.ndarray] = None)`: Converts coordinates and solution fields into a Pandas `DataFrame` (requires `pandas`).
- `.to_xarray(p: Optional[np.ndarray] = None)`: Converts solution fields into an Xarray `DataArray` or `Dataset` (requires `xarray`).
- `.plot(p: Optional[np.ndarray] = None, save: bool = False, show: bool = True, filename: str = "solution_plot", title: str = "mGFD Solution", t_span: Tuple[float, float] = (0.0, 1.0)) -> None`: Renders 3D surfaces or transient animations.
- Backward-compatible tuple unpacking: `u_ap, vec = result`.

### 2. Linear Solvers and Algebraic Multigrid (`mGFD.solvers`)

The linear algebra layer is usable directly through `Solver` or standalone for custom sparse systems on CPU and CUDA GPU:

```python
class LinearSystemSolver:
    def __init__(
        self,
        A: sp.spmatrix,
        method: str = "spsolve",
        preconditioner: Optional[str] = None,
        device: str = "cpu",
        tol: float = 1e-10,
        max_iter: Optional[int] = None,
        amg_backend: str = "auto",
        gmres_restart: int = 50,
        verbose: bool = False,
    ) -> None

def solve_linear_system(
    A: sp.spmatrix,
    b: np.ndarray,
    method: str = "spsolve",
    preconditioner: Optional[str] = None,
    device: str = "cpu",
    tol: float = 1e-10,
    max_iter: Optional[int] = None,
    x0: Optional[np.ndarray] = None,
    amg_backend: str = "auto",
    verbose: bool = False,
) -> Tuple[np.ndarray, bool, int]
```

`NativeAMG` builds a multilevel Aggregation AMG hierarchy with Numba JIT symmetric Gauss-Seidel smoothing on CPU and fused VRAM-resident damped Jacobi smoothing on CUDA GPUs. It automatically chooses Smoothed Aggregation (SA-AMG) for symmetric/elliptic systems and switches to Unsmoothed Aggregation (UA-AMG) when scale-invariant diagonal-normalized matrix asymmetry exceeds `0.50` (such as upwind singular perturbation).

### 3. Spatial Stencils, Weight Kernels, and Adaptivity (`mGFD.spatial`)

Low-level spatial routines exported from `mGFD.spatial` (and top-level `mGFD`):
- `compute_sparse_matrix(p, vec, L, symmetric=False, bc_types=None, normals=None, weight_kernel="unweighted", spatial_order=2, diag_sign_guard=0) -> csr_matrix`: Assembles the global sparse GFD operator matrix $K$.
- `assemble_operator_matrix(p, L, nvec, vec=None, upwind=False, vel_sign=-1.0, symmetric=False, bc_types=None, normals=None, weight_kernel="unweighted", spatial_order=2) -> Tuple[csr_matrix, np.ndarray]`: Performs operator-split upwinding (isotropic stars for diffusion/reaction/boundaries, upwind stars for advective transport).
- `evaluate_weight_kernel(r, support_radius, weight_kernel="wendland_c2") -> np.ndarray`: Evaluates compact radial weight functions (`SUPPORTED_WEIGHT_KERNELS`).
- `estimate_cloud_normals(p, n_boundary_neighbors=4, n_interior_neighbors=6) -> np.ndarray`: Computes outward unit boundary normals via local PCA.
- `compute_gradient(p, vec, u, weight_kernel="wendland_c2", spatial_order=2) -> Tuple[np.ndarray, np.ndarray]`: Recovers $(u_x, u_y)$ on scattered nodes.
- `compute_error_indicator(p, vec, u, operator=None, source=None, method="combined", weight_kernel="wendland_c2") -> np.ndarray`: Evaluates a posteriori nodal indicators (`gradient`, `curvature`, `residual`, `combined`).
- `refine_cloud(p, indicator, refine_fraction=0.15, dorfler_theta=None, min_spacing_factor=0.5, max_new_points=None, normals=None) -> np.ndarray`: Inserts certified interior nodes at local Voronoi void centroids with 2:1 gradation closure.

### 4. Cloud Generation (`mGFD.cloud_generator`)

#### Command-Line Interface (`mgfd-cloud`)

```bash
mgfd-cloud generate -i INPUT.csv -o OUTPUT.csv -m {natural,regular} [-d DENSITY] [--inside-regions] [--preserve-boundary]
mgfd-cloud reduce -i INPUT.csv -o OUTPUT.csv -m MULTIPLIER
```

- `generate`: Fills a CSV or GeoJSON boundary contour with interior nodes via Poisson-Disk (`natural`) or grid (`regular`) sampling. Flags `-d`/`--density` scale node density, `--inside-regions` populates islands as separate subdomains, and `--preserve-boundary` retains exact input contour coordinates without resampling.
- `reduce`: Downsamples an existing cloud by integer multiplier `-m`.

#### Python Generation Functions

```python
def generate_cloud_natural(
    csv_file: str,
    output_file: str,
    inside_regions: bool = False,
    cloud_size: Optional[float] = None,
    density_multiplier: float = 1.0,
    preserve_boundary: bool = False,
    save: bool = True,
    show: bool = False,
) -> Dict[str, Any]

def generate_cloud_regular(
    csv_file: str,
    output_file: str,
    inside_regions: bool = False,
    cloud_size: Optional[float] = None,
    density_multiplier: float = 1.0,
    preserve_boundary: bool = False,
    save: bool = True,
    show: bool = False,
) -> Dict[str, Any]

def reduce_points_by_region(
    input_csv: str,
    output_csv: str,
    multiplier: int = 2,
) -> Optional[List[Dict[str, Any]]]
```

### 5. Multi-Format I/O and ParaView Export (`mGFD.io`)

```python
def load_cloud(file_path: str, key: Optional[str] = None, verbose: bool = False) -> np.ndarray
def load_points(file_path: str, verbose: bool = False) -> np.ndarray
def save_solution(p: np.ndarray, u_ap: np.ndarray, filepath: str, verbose: bool = False) -> str
def export_vtk(p: np.ndarray, u_ap: np.ndarray, filepath: str, verbose: bool = True) -> bool

def export_stationary_vtk(
    p: np.ndarray,
    u_ap: np.ndarray,
    out_dir: str,
    basename: str = "Stationary_Solution",
    cloud_path: Optional[str] = None,
    verbose: bool = True,
) -> None

def export_transient_vtk(
    p: np.ndarray,
    u_ap: np.ndarray,
    out_dir: str,
    basename: str = "Transient_Solution",
    t: Optional[int] = None,
    T: Optional[np.ndarray] = None,
    t_span: Tuple[float, float] = (0.0, 1.0),
    cloud_path: Optional[str] = None,
    verbose: bool = True,
) -> None
```

`load_cloud` reads `.csv`, `.txt`, `.dat`, `.npy`, `.npz`, `.vtk`/`.vtp`/`.vtu`/`.ply`/`.stl`/`.obj` (with automatic topological boundary detection via PyVista when no explicit flag column exists), `.json`/`.geojson` (points and polygons with holes), and optional `.parquet`, `.xlsx`/`.xls`, and `.nc` files (`pip install "mGFD[io]"`).

### 6. Visualization and Triangulation Utilities (`mGFD.viz` and `mGFD.utils`)

```python
def plot_stationary(
    p: Union[np.ndarray, Any],
    u: Union[np.ndarray, Any],
    save: bool = False,
    show: bool = True,
    nom: str = "",
    title: str = "Solution",
    verbose: bool = True,
) -> None

def plot_transient(
    p: Union[np.ndarray, Any],
    u: Union[np.ndarray, Any],
    save: bool = False,
    show: bool = True,
    nom: str = "",
    title: str = "Solution",
    verbose: bool = True,
    t_span: Tuple[float, float] = (0.0, 1.0),
) -> None

def get_valid_triangulation(
    p: Union[np.ndarray, Any],
    nom: Optional[str] = None,
) -> Optional[Union[np.ndarray, Any]]
```

Because `mGFD` is meshless, PDE solvers never build triangulations during numerical integration. `get_valid_triangulation` is invoked only for 3D Matplotlib rendering and ParaView exports; it reconstructs closed outer and island boundary loops from node flags (`p[:, 2]`) so concave bays, closely spaced islands, and narrow inter-island channels (such as all four islands in Lake Pátzcuaro) stay open without bridging triangles, caching results to `_triangulation.csv` when `nom` is provided.

## High Performance, GPU, and Conservative Symmetrization

### 1. Conservative Laplacian Symmetrization (`symmetric=True`)

On unstructured point clouds, nearest-neighbor stencils form asymmetric directed graphs: node $j$ can appear in node $i$'s stencil while $i$ does not appear in $j$'s stencil. In hyperbolic wave equations ($u_{tt} = c^2 \nabla^2 u$), that asymmetry introduces skew-symmetric components that inject numerical energy into high-frequency modes and trigger exponential blow-up on fine irregular clouds.

`mGFD` resolves this with conservative Laplacian symmetrization:

$$ W_{\text{sym}} = \frac{1}{2}\left(W + W^T\right), \quad D_{ii} = -\sum_{j \ne i} W_{\text{sym}, ij}, \quad K = K^T \le 0 $$

Enforcing $K = K^T$ keeps every discrete spatial eigenvalue real ($\text{Im}(\lambda) \equiv 0$). Row-sum diagonal balance guarantees $\lambda \le 0$, which prevents anti-diffusion growth and preserves discrete energy across all 20 benchmark lakes and 5 refinement scales. For mixed Dirichlet-Neumann waves, symmetrization is applied selectively to the interior-interior block $K_{\Omega\Omega}$ while preserving outward normal flux stencils on Neumann rows.

### 2. Numerical Damping (HHT-α and Velocity Damping)

For long transient wave runs, two controls on `PDE` suppress high-frequency spatial dispersion. Setting `alpha` in $[-0.333, 0.0]$ activates the Hilber-Hughes-Taylor $\alpha$-scheme, dissipating spurious high-frequency modes without degrading second-order accuracy. Setting `damping` adds a velocity drag term $\eta u_t$ to attenuate shock waves and boundary reflections.

### 3. Matrix-Free CPU Operators (`mGFD.spatial.assembly`)

Direct sparse solvers assemble a global $M \times M$ matrix, which requires significant RAM once $M$ reaches millions of nodes. With `compute_K_matvec` (built on `CloudStencil`), Numba JIT parallel closures evaluate matrix-vector products $K \cdot x$ directly from point coordinates and neighbor indices for matrix-free Krylov solvers:

```python
import scipy.sparse.linalg as spla
from mGFD import Cloud
from mGFD.spatial.assembly import compute_K_matvec

cloud = Cloud.from_file("Patzcuaro_cloud.csv")
vec = cloud.compute_neighbors(nvec=15)
matvec = compute_K_matvec(cloud.points, vec, [0, 0, 2, 0, 2, 0], weight_kernel="wendland_c4")
K_op = spla.LinearOperator((cloud.num_nodes, cloud.num_nodes), matvec=matvec)
```

### 4. GPU Acceleration and Preconditioned Krylov / `NativeAMG`

When an NVIDIA GPU and `cupy` are installed, setting `device="cuda"` with `linear_solver="amg"` (or `"cg"`, `"bicgstab"`, `"gmres"`) runs linear solves directly in GPU VRAM with warm-start state propagation across transient time steps:

```python
solver = Solver(
    domain,
    pde,
    device="cuda",
    spatial_order=4,
    weight_kernel="wendland_c4",
    linear_solver="amg",
    cfl=0.5,
)
result = solver.solve(t_span=(0.0, 1.0))
```

Preconditioners include diagonal scaling (`preconditioner="jacobi"`) on CPU and GPU, incomplete LU (`preconditioner="ilu"`) on CPU, and Smoothed/Unsmoothed Aggregation Multigrid (`preconditioner="amg"`) on both CPU and CUDA VRAM.

## Benchmarks and Research Laboratory

Full mathematical derivations, 20 natural lake geometries (Lake Pátzcuaro, Loch Ness, Lake Baikal, Caspian Sea, Lake Titicaca, Lake Huron, and 14 others), and reproducible benchmark scripts live in the companion repository [gstinoco/mGFD-research](https://github.com/gstinoco/mGFD-research).

Across **100 area-calibrated natural point clouds** (20 lakes $\times$ 5 refinement scales, spanning 418 to 46,229 nodes; median Scale 5 $N_{\text{med}} = 36{,}501$), the `v0.13.0` laboratory completed **7,270 validated runs with zero failures**: 5,490 primary benchmark simulations across 9 PDE families (`Poisson`, `Poisson_Neumann`, `Perturbation`, `Heat`, `Heat_Neumann`, `Advection_Diffusion`, `Advection_Reaction_Diffusion`, `Wave`, and `Wave_Neumann`) plus 1,780 focused study runs on radial weight kernels, fourth-order Biharmonic operators, Dörfler $h$-adaptivity, and CPU/CUDA `NativeAMG` scaling.

At Scale 5, `O(h^4)` with `wendland_c4` cuts median RMSE by `1.95Mx` on `Poisson` (`7.42e-11`, up to `29.32Mx` on `Malawi`), `599kx` on `Advection_Reaction_Diffusion` (`2.62e-10`), `446x` on `Heat` (`1.08e-07`), and `374x` on `Advection_Diffusion` (`1.49e-07`). On CUDA (`NVIDIA GeForce RTX 4060`), `NativeAMG` beats `CPU spsolve` on 8 of 9 PDE families at `O(h^4)` Scale 5 (up to `3.17x` on `Wave`, `2.22x` on `Advection_Reaction_Diffusion`, `1.88x` on `Wave_Neumann`, `1.87x` on `Advection_Diffusion`, and `1.64x` on `Poisson`). Focused studies reach `8.29e-11` RMSE on the coupled fourth-order Biharmonic problem (`28,450x` below `O(h^2)`), match uniform `O(h^2)` Scale 4 accuracy on Lake Pátzcuaro with `6.8x` fewer nodes via `Solver.solve_adaptive()`, and verify 100% unconditional stability of `O(h^2)` Conservative Laplacian Symmetrization on all 20 lakes and 5 scales.

<div align="center">
  <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/benchmarks/fig1_convergence_o2_vs_o4.png" alt="Spatial convergence across 20 lakes and 9 PDE families" width="840"><br/>
  <sub>Median and IQR spatial error convergence across 20 real lakes and 9 PDE families (Scales 1 to 5, 5,490 benchmark runs).</sub>
</div>

<br/>

<div align="center">
  <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/benchmarks/fig7_cpu_vs_cuda_speedup.png" alt="Scale 5 NativeAMG speedup vs CPU spsolve" width="840"><br/>
  <sub>Scale 5 median speedup of CPU NativeAMG and CUDA NativeAMG relative to CPU spsolve across all 20 lakes and 9 PDE families.</sub>
</div>

In [gstinoco/mGFD-research](https://github.com/gstinoco/mGFD-research), [METHODOLOGY.md](https://github.com/gstinoco/mGFD-research/blob/main/METHODOLOGY.md) details the single-index Taylor formulations, radial weight kernels, fourth-order Lebesgue cascade, operator-split upwinding, conservative wave symmetrization, $h$-adaptivity, and `NativeAMG`; [DATASETS.md](https://github.com/gstinoco/mGFD-research/blob/main/DATASETS.md) catalogs all 100 clouds with exact node counts and spacings; and [RESULTS.md](https://github.com/gstinoco/mGFD-research/blob/main/RESULTS.md) presents all 7 analytical figures, convergence tables, and the Zenodo dataset archive ([DOI: 10.5281/zenodo.24913186](https://doi.org/10.5281/zenodo.24913186)) containing the 100 pre-generated lake clouds and Scale 2 visual media.

## Repository Structure

```text
mGFD/
├── docs/                     # MkDocs Material portal, brand kit (SVG/PNG/HTML), Pátzcuaro media, figures, partners
├── mkdocs.yml                # Material for MkDocs and mkdocstrings configuration (GitHub Pages)
├── src/mGFD/                 # Core Python library (published to PyPI, requires Python >= 3.10)
│   ├── oop/                  # Object-Oriented API (Cloud, BoundaryCondition, Domain, PDE, Solver)
│   ├── cloud_generator/      # Flat 10-module point cloud generator & CLI (mgfd-cloud)
│   ├── spatial/              # Kernels, JIT stencils, assembly, neighbors, normals, h-adaptivity
│   ├── temporal/             # CFL time-step estimation
│   ├── solvers/              # SolverResult, LinearSystemSolver, NativeAMG, and CPU/CUDA _backends/
│   ├── io/                   # Multi-format cloud I/O and ParaView VTP/PVD export
│   ├── utils/                # Pandas/Xarray adapters and boundary-aware Delaunay triangulations
│   └── viz/                  # Matplotlib 3D surfaces and FFmpeg-accelerated animations
├── examples/                 # 5 runnable tutorials (Poisson, Heat, Wave, CPU/CUDA, custom PDE)
├── tests/                    # 17 unit test modules and standalone fixtures (134 passing pytest checks)
├── CITATION.cff              # Machine-readable software and paper citation metadata
├── CONTRIBUTING.md           # Contributor workflow, coding standards, and validation checks
├── CODE_OF_CONDUCT.md        # Community standards (Contributor Covenant 2.1)
├── pyproject.toml            # PEP 621 package metadata and optional dependency extras
└── requirements.txt          # Core runtime dependencies and documented optional groups
```

Reproducible multi-lake benchmark scripts, raw lake contours, convergence tables, and publication figures are maintained separately in [gstinoco/mGFD-research](https://github.com/gstinoco/mGFD-research) to keep this library repository compact and easy to clone.

## Institutional Support and Funding

This software and its theoretical foundation were developed at the Universidad Michoacana de San Nicolás de Hidalgo (UMSNH) with institutional research partners.

<div align="center">
  <table>
    <tr>
      <td align="center" width="25%">
        <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/partners/umsnh.webp" alt="UMSNH" height="70"><br/>
        <b>Universidad Michoacana de San Nicolás de Hidalgo</b>
      </td>
      <td align="center" width="25%">
        <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/partners/secihti.webp" alt="SECIHTI" height="70"><br/>
        <b>Secretaría de Ciencia, Humanidades, Tecnología e Innovación (SECIHTI)</b>
      </td>
      <td align="center" width="25%">
        <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/partners/cimne.webp" alt="Aula CIMNE" height="70"><br/>
        <b>Aula CIMNE-Morelia</b>
      </td>
      <td align="center" width="25%">
        <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/partners/siiia.webp" alt="SIIIA-MATH" height="70"><br/>
        <b>SIIIA-MATH: Soluciones de Ingeniería</b>
      </td>
    </tr>
  </table>
</div>

### Authors and Core Developers
- Dr. Gerardo Tinoco-Guerrero (Universidad Michoacana de San Nicolás de Hidalgo), [gerardo.tinoco@umich.mx](mailto:gerardo.tinoco@umich.mx)
- Dr. Francisco Javier Domínguez-Mota (Universidad Michoacana de San Nicolás de Hidalgo), [francisco.mota@umich.mx](mailto:francisco.mota@umich.mx)
- Dr. José Alberto Guzmán-Torres (Universidad Michoacana de San Nicolás de Hidalgo), [jose.alberto.guzman@umich.mx](mailto:jose.alberto.guzman@umich.mx)

## Contributing and Citation

### Contributing
Contributions are welcome under the [Code of Conduct](https://github.com/gstinoco/mGFD/blob/main/CODE_OF_CONDUCT.md). Full setup instructions, coding conventions, and pull request checks are documented in [CONTRIBUTING.md](https://github.com/gstinoco/mGFD/blob/main/CONTRIBUTING.md). To propose a change:

1. Fork the repository and create a feature branch (`git checkout -b feat/new-capability`).
2. Follow PEP-8 conventions (including trailing inline `#` comments aligned to column 136 and `if verbose:` console guards).
3. Run static typing and unit tests (`mypy src/mGFD/ --config-file mypy.ini` and `pytest tests/`).
4. Open a pull request using the repository template.

### Citation
This project is released under the MIT License. Software releases are archived on Zenodo ([all versions DOI: 10.5281/zenodo.15658571](https://doi.org/10.5281/zenodo.15658571); [v0.13.0 DOI: 10.5281/zenodo.24913006](https://doi.org/10.5281/zenodo.24913006)), and machine-readable metadata is available in [CITATION.cff](https://github.com/gstinoco/mGFD/blob/main/CITATION.cff) (also accessible via GitHub's "Cite this repository" button). If you use `mGFD` in academic work, cite the reference paper:

```bibtex
@article{tinoco2025mgfd,
  title={mGFD: A meshless generalized finite difference method},
  author={Tinoco-Guerrero, Gerardo and Domínguez-Mota, Francisco Javier and Guzmán-Torres, José Alberto and Pedraza-Jiménez, Gabriela and Tinoco-Ruiz, José Gerardo},
  journal={Computers & Mathematics with Applications},
  volume={195},
  pages={396--418},
  year={2025},
  publisher={Elsevier},
  doi={10.1016/j.camwa.2025.07.034}
}
```

<div align="center">
<br/>
<i>Open-source meshless PDE library under the MIT License.</i>
<br/><br/>
<a href="https://github.com/gstinoco/mGFD/issues">Report a Bug</a> | <a href="https://github.com/gstinoco/mGFD/discussions">Discussions</a> | <a href="mailto:gerardo.tinoco@umich.mx">Contact Author</a>
</div>
