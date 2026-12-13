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
[![CI Tests](https://img.shields.io/github/actions/workflow/status/gstinoco/mGFD/python-tests.yml?style=for-the-badge&label=CI%20Tests)](https://github.com/gstinoco/mGFD/actions/workflows/python-tests.yml)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.15658571-007ec6.svg?style=for-the-badge)](https://doi.org/10.5281/zenodo.15658571)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg?style=for-the-badge)](https://opensource.org/licenses/MIT)

A Python library for unstructured 2D point cloud generation and partial differential equation solving on irregular domains with interior islands using Meshless Generalized Finite Differences.

</div>

## Table of Contents
- [Overview and PDE Formulation](#overview-and-pde-formulation)
- [Installation](#installation)
- [Quickstart: Lake Pátzcuaro](#quickstart-lake-pátzcuaro)
- [Documentation and Module Map](#documentation-and-module-map)
- [Benchmarks and Research Laboratory](#benchmarks-and-research-laboratory)
- [Repository Structure](#repository-structure)
- [Institutional Support, Contributing, and Citation](#institutional-support-contributing-and-citation)

## Overview and PDE Formulation

`mGFD` discretizes stationary elliptic (`order=0`), transient parabolic (`order=1`), and transient hyperbolic (`order=2`) Partial Differential Equations directly on scattered 2D point clouds without polygonal meshing. Spatial stencils use parameter-free, row-scaled Moore-Penrose SVD Taylor reconstruction at second (`spatial_order=2`) and fourth (`spatial_order=4`) order, paired with quadrant-balanced stars, operator-split upwinding, conservative interior Laplacian symmetrization for waves, Dörfler $h$-adaptivity (`Solver.solve_adaptive()`), and CPU/CUDA `NativeAMG` linear solvers.

### Standard Equations and General Linear Operator

Common equations can be defined directly with the convenience constructors on `PDE`:

```python
from mGFD import PDE

pde_poisson = PDE.poisson(source=f)                                       # u_xx + u_yy = f
pde_heat = PDE.heat(nu=0.1, ic=u0, source=f)                              # u_t = nu (u_xx + u_yy) + f
pde_wave = PDE.wave(c=0.5, ic=u0, g=0.0, alpha=0.0)                       # u_tt = c^2 (u_xx + u_yy)
pde_adv = PDE.advection_diffusion(vx=1.0, vy=0.5, nu=0.02, ic=u0)         # u_t = nu Lap(u) - v.grad(u)
```

For arbitrary linear PDEs (including anisotropic diffusion, mixed derivatives $u_{xy}$, reaction terms, or 14/15-term fourth-order operators such as the Biharmonic operator $\nabla^4 u + \sigma u$), pass the general operator vector to `PDE(operator=..., order=...)`. Following [Tinoco-Guerrero et al. (2025)](https://doi.org/10.1016/j.camwa.2025.07.034):

$$ L u = A u_{xx} + B u_{xy} + C u_{yy} + D u_x + E u_y + F u $$

Because the second-order Taylor terms carry a factor of $1/2$ ($\frac{1}{2}\Delta x^2 u_{xx}$ and $\frac{1}{2}\Delta y^2 u_{yy}$), the 6-element operator vector is `[D, E, 2*A, B, 2*C, F]`.

## Installation

`mGFD` requires Python `>= 3.10` and installs cleanly from PyPI:

```bash
pip install mGFD
```

Optional extras and GPU support:

```bash
pip install "mGFD[amg]"        # Optional PyAMG backend on CPU (NativeAMG works without this)
pip install "mGFD[io]"         # Pandas, Xarray, Parquet, Excel, and NetCDF I/O adapters
pip install cupy-cuda12x       # NVIDIA GPU execution (device="cuda") for CUDA 12.x
pip install -e ".[test,docs]"  # Local editable install for development and documentation builds
```

## Quickstart: Lake Pátzcuaro

A complete simulation moves from geographic shoreline contours to solved PDE fields and 3D output in four steps.

### 1. Extract Contours and Generate the Point Cloud

Trace outer shorelines and interior island contours with the [mGFD CloudGenerator Web Tool](https://malla.umich.mx/CloudGenerator/) (CSV or GeoJSON), then generate an unstructured Poisson-disk cloud via the `mgfd-cloud` CLI or `Cloud.generate_natural()`:

```bash
mgfd-cloud generate --input Patzcuaro_contours.csv --output Patzcuaro_cloud.csv --method natural --density 2
```

<div align="center">
  <table>
    <tr>
      <td align="center"><b>Satellite Map</b></td>
      <td align="center"><b>Extracted Contours</b></td>
      <td align="center"><b>Point Cloud (1,694 nodes)</b></td>
    </tr>
    <tr>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Patzcuaro.png" alt="Lake Patzcuaro Satellite" width="260" style="border-radius: 8px;"></td>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Patzcuaro_contours.png" alt="Lake Patzcuaro Contours" width="260" style="border-radius: 8px;"></td>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Patzcuaro_cloud.png" alt="Lake Patzcuaro Point Cloud" width="260" style="border-radius: 8px;"></td>
    </tr>
  </table>
</div>

### 2. Solve with Fourth-Order Stencils and `NativeAMG`

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

# Load point cloud (supports CSV, TXT, NPY/NPZ, VTK/STL/OBJ, GeoJSON, Parquet, NetCDF)
cloud = Cloud.from_file("Patzcuaro_cloud.csv")

# Bind Dirichlet boundary condition and Poisson PDE: u_xx + u_yy = 10 * exp(2x + y)
u_exact = lambda x, y: 2.0 * np.exp(2.0 * x + y)
domain = Domain(cloud, Dirichlet(u_exact))
pde = PDE.poisson(source=lambda x, y: 10.0 * np.exp(2.0 * x + y))

# Solve at 4th order using NativeAMG (switch device="cuda" for GPU acceleration)
solver = Solver(domain, pde, spatial_order=4, linear_solver="amg", device="cpu")
result = solver.solve()

rmse = float(np.sqrt(np.mean((result.solution - u_exact(cloud.x, cloud.y)) ** 2)))
print(f"RMSE = {rmse:.2e} | iterations = {result.iterations}")
result.export_vtk("Patzcuaro_Poisson.vtp")
result.plot(title="Lake Pátzcuaro Poisson Solution")
```

### 3. Meshless $h$-Adaptivity (`Solver.solve_adaptive`)

Refine localized peaks or steep internal layers directly on the point cloud without remeshing:

```python
adaptive = solver.solve_adaptive(max_levels=3, indicator="combined", dorfler_theta=0.45, tol=1e-4)
for step in adaptive.adaptive_history:
    print(f"Level {step['level']}: N={step['num_nodes']} (+{step['added_nodes']})")
```

<div align="center">
  <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Patzcuaro_h_adaptivity.png" alt="Lake Patzcuaro meshless h-adaptivity progression" width="820"><br/>
  <sub>Four-level Dörfler meshless h-adaptivity on Lake Pátzcuaro (841 to 1,321 nodes), clustering points around a steep central peak while keeping all four islands intact.</sub>
</div>

### 4. Boundary-Aware 3D Visualization and Runnable Examples

Calling `result.plot(save=True)` exports 3D perspective and top-view `.png` snapshots for stationary PDEs and `.mp4`/`.gif` animations for transient runs, keeping concave bays and closely spaced islands open via boundary-aware Delaunay triangulation.

<div align="center">
  <table>
    <tr>
      <td align="center"><b>Poisson (Stationary, O(h<sup>4</sup>))</b></td>
      <td align="center"><b>Heat (Parabolic, O(h<sup>4</sup>))</b></td>
      <td align="center"><b>Wave (Hyperbolic, O(h<sup>2</sup>))</b></td>
    </tr>
    <tr>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Poisson_Approximation.png" alt="Patzcuaro Poisson Perspective" width="280"></td>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Heat_Approximation.gif" alt="Patzcuaro Heat Perspective" width="280"></td>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Wave_Approximation.gif" alt="Patzcuaro Wave Perspective" width="280"></td>
    </tr>
    <tr>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Poisson_Approximation_top.png" alt="Patzcuaro Poisson Top View" width="280"></td>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Heat_Approximation_top.gif" alt="Patzcuaro Heat Top View" width="280"></td>
      <td><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Wave_Approximation_top.gif" alt="Patzcuaro Wave Top View" width="280"></td>
    </tr>
  </table>
</div>

Five self-contained tutorial scripts live in `examples/`: [`01_stationary_poisson.py`](https://github.com/gstinoco/mGFD/blob/main/examples/01_stationary_poisson.py), [`02_transient_heat.py`](https://github.com/gstinoco/mGFD/blob/main/examples/02_transient_heat.py), [`03_wave_equation.py`](https://github.com/gstinoco/mGFD/blob/main/examples/03_wave_equation.py), [`04_high_performance_optimizers.py`](https://github.com/gstinoco/mGFD/blob/main/examples/04_high_performance_optimizers.py), and [`05_custom_pde_operator.py`](https://github.com/gstinoco/mGFD/blob/main/examples/05_custom_pde_operator.py).

## Documentation and Module Map

Full user guides, mathematical notes, and auto-generated API documentation live at [gstinoco.github.io/mGFD](https://gstinoco.github.io/mGFD/).

| Subpackage | Core Exports | Documentation |
| :--- | :--- | :--- |
| `mGFD.oop` | `Cloud`, `Dirichlet`, `Neumann`, `Domain`, `PDE`, `Solver` | [OOP API](https://gstinoco.github.io/mGFD/api/oop/) · [Quickstart](https://gstinoco.github.io/mGFD/getting-started/quickstart/) |
| `mGFD.solvers` | `SolverResult`, `LinearSystemSolver`, `NativeAMG`, `solve_linear_system` | [Solvers & GPU Guide](https://gstinoco.github.io/mGFD/guide/solvers-and-gpu/) · [API](https://gstinoco.github.io/mGFD/api/solvers/) |
| `mGFD.spatial` | `compute_sparse_matrix`, `assemble_operator_matrix`, `compute_K_matvec`, `estimate_cloud_normals`, `compute_gradient`, `compute_error_indicator`, `refine_cloud` | [Mathematical Model](https://gstinoco.github.io/mGFD/guide/mathematical-model/) · [API](https://gstinoco.github.io/mGFD/api/spatial/) |
| `mGFD.cloud_generator` | `generate_cloud_natural`, `generate_cloud_regular`, `reduce_points_by_region`, `mgfd-cloud` CLI | [Cloud Generation](https://gstinoco.github.io/mGFD/guide/cloud-generation/) · [API](https://gstinoco.github.io/mGFD/api/cloud-generator/) |
| `mGFD.io` / `viz` / `utils` | `load_cloud`, `save_solution`, `export_vtk`, `plot_stationary`, `plot_transient`, `get_valid_triangulation`, Pandas/Xarray adapters | [I/O & Visualization](https://gstinoco.github.io/mGFD/guide/io-and-visualization/) · [API](https://gstinoco.github.io/mGFD/api/io-viz-utils/) |
| `mGFD.temporal` / `exceptions` | `estimate_cfl_dt`, `mGFDError`, `CloudShapeError`, `OperatorFormatError` | [I/O, Utils & CFL API](https://gstinoco.github.io/mGFD/api/io-viz-utils/) |

## Benchmarks and Research Laboratory

Full mathematical derivations, 20 real-world lake geometries (Lake Pátzcuaro, Loch Ness, Lake Baikal, Caspian Sea, Lake Titicaca, Lake Huron, and 14 others), and reproducible scripts are maintained in [gstinoco/mGFD-research](https://github.com/gstinoco/mGFD-research) (100 pre-generated clouds and Scale 2 visual archive on Zenodo: [DOI: 10.5281/zenodo.24913186](https://doi.org/10.5281/zenodo.24913186)).

Across **100 area-calibrated point clouds** (20 lakes $\times$ 5 scales, 418 to 46,229 nodes; median Scale 5 $N_{\text{med}} = 36{,}501$), the `v0.13.1` suite completed **5,770 validated runs with zero execution errors** (4,590 primary runs across 9 PDE families plus 1,180 study runs on fourth-order Biharmonic operators, Dörfler $h$-adaptivity, and CPU/CUDA `NativeAMG` scaling):

- **Fourth-order accuracy at Scale 5:** `spatial_order=4` cuts median RMSE by `1.50Mx` on `Poisson` (`6.44e-11`, up to `8.00Mx` on `Ladoga`), `37.8kx` on `Advection_Reaction_Diffusion` (`5.46e-10`), `90.1x` on `Heat` (`1.07e-07`), and `88.9x` on `Advection_Diffusion` (`1.49e-07`). The coupled Biharmonic BVP reaches `8.16e-11` (`504,555x` below `O(h^2)`).
- **Unconditional `O(h^2)` wave stability:** Conservative Laplacian Symmetrization (`symmetric=True`) converges on `2,295 / 2,295` runs across all 20 lakes, 9 PDEs, and 5 scales with zero divergences (`Wave` RMSE `1.46e-03`).
- **CUDA `NativeAMG` speedups (`RTX 4060`):** Faster than `CPU spsolve` on 8 of 9 PDEs at `O(h^4)` Scale 5 (`4.63x` `Wave_Neumann`, `3.97x` `Wave`, `2.58x` `Poisson`, `2.23x` `Advection_Reaction_Diffusion`, `1.94x` `Advection_Diffusion` and `Poisson_Neumann`) and `3.29x` on `O(h^2)` `Wave`.

<div align="center">
  <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/benchmarks/fig1_convergence_o2_vs_o4.png" alt="Spatial convergence across 20 lakes and 9 PDE families" width="840"><br/>
  <sub>Median and IQR spatial error convergence across 20 real lakes and 9 PDE families (Scales 1 to 5, 4,590 primary runs, mGFD v0.13.1).</sub>
</div>

<br/>

<div align="center">
  <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/benchmarks/fig6_cpu_vs_cuda_speedup.png" alt="Scale 5 NativeAMG speedup vs CPU spsolve" width="840"><br/>
  <sub>Scale 5 median speedup of CPU NativeAMG and CUDA NativeAMG relative to CPU spsolve across all 20 lakes and 9 PDE families (mGFD v0.13.1).</sub>
</div>

## Repository Structure

```text
mGFD/
├── src/mGFD/                 # Installable Python package (PyPI, Python >= 3.10)
│   ├── oop/                  # Cloud, Dirichlet, Neumann, Domain, PDE, Solver
│   ├── spatial/              # JIT Taylor stencils, assembly, neighbors, normals, h-adaptivity
│   ├── solvers/              # SolverResult, LinearSystemSolver, NativeAMG, unified CPU/CUDA _backends/
│   ├── temporal/             # CFL time-step estimation
│   ├── cloud_generator/      # 2D point cloud generator and mgfd-cloud CLI
│   ├── io/, utils/, viz/     # Multi-format I/O, VTK export, adapters, triangulation, 3D plotting
├── docs/                     # Material for MkDocs portal and visual assets
├── examples/                 # 5 standalone runnable tutorials
├── tests/                    # 7 thematic pytest modules and fixtures (81 passing tests)
└── pyproject.toml            # PEP 621 package metadata, extras, black/isort config
```

## Institutional Support, Contributing, and Citation

`mGFD` is developed at the Universidad Michoacana de San Nicolás de Hidalgo (UMSNH) by Dr. Gerardo Tinoco-Guerrero ([gerardo.tinoco@umich.mx](mailto:gerardo.tinoco@umich.mx)), Dr. Francisco Javier Domínguez-Mota ([francisco.mota@umich.mx](mailto:francisco.mota@umich.mx)), and Dr. José Alberto Guzmán-Torres ([jose.alberto.guzman@umich.mx](mailto:jose.alberto.guzman@umich.mx)).

<div align="center">
  <table>
    <tr>
      <td align="center" width="25%">
        <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/partners/umsnh.webp" alt="UMSNH" height="65"><br/>
        <b>UMSNH</b>
      </td>
      <td align="center" width="25%">
        <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/partners/secihti.webp" alt="SECIHTI" height="65"><br/>
        <b>SECIHTI</b>
      </td>
      <td align="center" width="25%">
        <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/partners/cimne.webp" alt="Aula CIMNE" height="65"><br/>
        <b>Aula CIMNE-Morelia</b>
      </td>
      <td align="center" width="25%">
        <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/partners/siiia.webp" alt="SIIIA-MATH" height="65"><br/>
        <b>SIIIA-MATH</b>
      </td>
    </tr>
  </table>
</div>

Contributions are welcome under [CODE_OF_CONDUCT.md](https://github.com/gstinoco/mGFD/blob/main/CODE_OF_CONDUCT.md); see [CONTRIBUTING.md](https://github.com/gstinoco/mGFD/blob/main/CONTRIBUTING.md) for local formatting (`black`/`isort`), linting (`flake8`), static typing (`mypy`), and test commands.

This project is released under the MIT License. Software releases are archived on Zenodo ([all versions DOI: 10.5281/zenodo.15658571](https://doi.org/10.5281/zenodo.15658571)), and machine-readable metadata lives in [CITATION.cff](https://github.com/gstinoco/mGFD/blob/main/CITATION.cff). If you use `mGFD` in academic work, please cite:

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
