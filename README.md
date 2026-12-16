# mGFD: Meshless Generalized Finite Differences

<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/logo/logo-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/logo/logo-light.svg">
  <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/logo/logo.png" alt="mGFD logo" width="640" style="margin: 20px 0;">
</picture>

[![GitHub](https://img.shields.io/badge/GitHub-Repository-black.svg?style=for-the-badge)](https://github.com/gstinoco/mGFD)
[![Docs EN](https://img.shields.io/badge/Docs-English-0284C7.svg?style=for-the-badge)](https://gstinoco.github.io/mGFD/)
[![Docs ES](https://img.shields.io/badge/Docs-Espa%C3%B1ol-0369A1.svg?style=for-the-badge)](https://gstinoco.github.io/mGFD/es/)
[![Research Portal](https://img.shields.io/badge/Research-mGFD--research-6D28D9.svg?style=for-the-badge)](https://gstinoco.github.io/mGFD-research/)
[![PyPI](https://img.shields.io/pypi/v/mGFD?style=for-the-badge&logo=pypi&logoColor=white&color=blue)](https://pypi.org/project/mGFD/)
[![Python](https://img.shields.io/badge/Python-3.10+-blue.svg?style=for-the-badge&logo=python&logoColor=white)](https://www.python.org/downloads/)
[![CI Tests](https://img.shields.io/github/actions/workflow/status/gstinoco/mGFD/python-tests.yml?style=for-the-badge&label=CI%20Tests)](https://github.com/gstinoco/mGFD/actions/workflows/python-tests.yml)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.15658571-007ec6.svg?style=for-the-badge)](https://doi.org/10.5281/zenodo.15658571)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg?style=for-the-badge)](https://opensource.org/licenses/MIT)

Solve 2D partial differential equations directly on scattered point clouds without building a mesh. Supports irregular shapes with interior islands, second- and fourth-order accuracy, adaptive node refinement, and CPU/CUDA GPU acceleration.

</div>

## Table of Contents
- [Why mGFD?](#why-mgfd)
- [Installation](#installation)
- [Your First PDE in 12 Lines](#your-first-pde-in-12-lines)
- [Real Geometry Walkthrough: Lake Pátzcuaro](#real-geometry-walkthrough-lake-pátzcuaro)
- [Documentation Portal (English & Español)](#documentation-portal-english--español)
- [Research Companion & Validation](#research-companion--validation)
- [Repository Structure](#repository-structure)
- [Institutional Support, Contributing, and Citation](#institutional-support-contributing-and-citation)

## Why mGFD?

Traditional PDE solvers split a 2D region into triangles or quadrilaterals, which gets tedious on irregular coastlines with narrow bays and interior islands. `mGFD` skips polygonal meshing altogether: pass `(x, y, flag)` coordinates, assign `Dirichlet` or `Neumann` rules, pick a `PDE`, and call `Solver(...).solve()`.

Four objects cover almost every workflow:

- `Cloud`: stores 2D coordinates and boundary flags (`unit_square()`, `disk()`, `from_file()`, `generate_natural()`).
- `Domain`: pairs a `Cloud` with `Dirichlet` and `Neumann` conditions (including mixed walls via `where=`).
- `PDE`: builds standard equations (`poisson()`, `heat()`, `wave()`, `advection_diffusion()`) or any custom linear differential operator.
- `Solver`: runs second- or fourth-order stencils, adaptive refinement (`solve_adaptive()`), `spsolve`, `NativeAMG`, and CUDA execution.

<details>
<summary>Mathematical details: general operator vector and numerical methods under the hood</summary>

`mGFD` builds local Taylor finite-difference stencils directly via a parameter-free, row-scaled Moore-Penrose SVD pseudoinverse at second (`spatial_order=2`, with cubic cancellation on interior stars) and fourth (`spatial_order=4`, 14-monomial stars with a row-level Lebesgue stability cascade) order. Mixed Neumann walls use parameter-free algebraic ghost-node elimination (`apply_ghost_neumann`), fourth-order parabolic runs automatically select `BDF4`, and implicit waves apply a third-order real resolvent velocity filter (`wave_filter=True`, with optional `symmetric=True` at second order).

For custom linear operators beyond the four named constructors, write your PDE as:

```text
L u = A u_xx + B u_xy + C u_yy + D u_x + E u_y + F u
```

and pass `[D, E, 2*A, B, 2*C, F]` to `PDE(operator=..., order=...)` (the factors of `2` match the `(1/2) dx²` and `(1/2) dy²` terms in Taylor's expansion). At `spatial_order=4`, 14- and 15-term vectors also assemble direct fourth-order operators such as the Biharmonic equation `∇⁴u + σu`. Full derivations live in [Mathematical Model](https://gstinoco.github.io/mGFD/guide/mathematical-model/) and [Tinoco-Guerrero et al. (2025)](https://doi.org/10.1016/j.camwa.2025.07.034).

</details>

## Installation

`mGFD` requires Python `>= 3.10` and runs on Linux, Windows, and macOS:

```bash
pip install mGFD
```

Optional packages for GPU execution, tabular/NetCDF I/O, or development:

```bash
pip install cupy-cuda12x       # NVIDIA GPU acceleration (device="cuda") for CUDA 12.x
pip install "mGFD[io]"         # Pandas, Xarray, Parquet, Excel, and NetCDF I/O adapters
pip install "mGFD[amg]"        # Optional PyAMG backend on CPU (NativeAMG works without it)
pip install -e ".[test,docs]"  # Local editable install for tests and bilingual docs
```

## Your First PDE in 12 Lines

Copy and run this script immediately after `pip install mGFD` (no external files needed). It creates a 961-node square cloud, solves `∇²u = -2π² sin(πx) sin(πy)` at fourth order, and checks the analytical error:

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.unit_square(n=31)
u_exact = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)
f_source = lambda x, y: -2.0 * (np.pi**2) * u_exact(x, y)

domain = Domain(cloud, Dirichlet(0.0))
pde = PDE.poisson(source=f_source)
result = Solver(domain, pde, spatial_order=4, verbose=False).solve()

print(result.error(u_exact))   # RMSE = 4.33e-05 (44x lower than spatial_order=2)
```

For step-by-step examples covering disks, insulated Neumann walls, heat diffusion, waves, and adaptive refinement, open [Your First PDE (5 min)](https://gstinoco.github.io/mGFD/getting-started/first-pde/) ([Versión en español](https://gstinoco.github.io/mGFD/es/getting-started/first-pde/)).

## Real Geometry Walkthrough: Lake Pátzcuaro

On irregular geographic shapes or domains with interior holes, trace contours visually in the [mGFD CloudGenerator Web Tool](https://malla.umich.mx/CloudGenerator/) (CSV or GeoJSON), or download [`Patzcuaro_contours.csv`](https://raw.githubusercontent.com/gstinoco/mGFD-research/main/data/Patzcuaro/Patzcuaro_contours.csv) to try this example directly, then generate a Poisson-disk cloud via `mgfd-cloud` or `Cloud.generate_natural()` and solve at fourth order with `NativeAMG`:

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

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.from_file("Patzcuaro_cloud.csv")
u_exact = lambda x, y: 2.0 * np.exp(2.0 * x + y)

domain = Domain(cloud, Dirichlet(u_exact))
pde = PDE.poisson(source=lambda x, y: 10.0 * np.exp(2.0 * x + y))

# Switch device="cuda" on NVIDIA GPUs; no other line changes
result = Solver(domain, pde, spatial_order=4, linear_solver="amg", device="cpu").solve()
print(result.error(u_exact), "| iterations:", result.iterations)

result.export_vtk("Patzcuaro_Poisson.vtp")
result.plot(title="Lake Pátzcuaro Poisson Solution")
```

Calling `solver.solve_adaptive(max_levels=4, indicator="combined", dorfler_theta=0.45)` concentrates extra nodes strictly around steep localized peaks while keeping shorelines and interior islands intact, and `result.plot(save=True)` produces boundary-aware 3D snapshots and animations:

<div align="center">
  <img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/Patzcuaro/Patzcuaro_h_adaptivity.png" alt="Lake Patzcuaro meshless h-adaptivity progression" width="820"><br/>
  <sub>Four-level adaptive node refinement on Lake Pátzcuaro (841 to 1,321 nodes) around a central Gaussian peak, keeping all four interior islands open.</sub>
</div>

<br/>

<div align="center">
  <table>
    <tr>
      <td align="center"><b>Poisson (Stationary, O(h<sup>4</sup>))</b></td>
      <td align="center"><b>Heat (Parabolic, O(h<sup>4</sup>))</b></td>
      <td align="center"><b>Wave (Hyperbolic)</b></td>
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

Five self-contained tutorial scripts also live under `examples/`: [`01_stationary_poisson.py`](https://github.com/gstinoco/mGFD/blob/main/examples/01_stationary_poisson.py), [`02_transient_heat.py`](https://github.com/gstinoco/mGFD/blob/main/examples/02_transient_heat.py), [`03_wave_equation.py`](https://github.com/gstinoco/mGFD/blob/main/examples/03_wave_equation.py), [`04_high_performance_optimizers.py`](https://github.com/gstinoco/mGFD/blob/main/examples/04_high_performance_optimizers.py), and [`05_custom_pde_operator.py`](https://github.com/gstinoco/mGFD/blob/main/examples/05_custom_pde_operator.py).

## Documentation Portal (English & Español)

The full documentation portal ships in **English** ([gstinoco.github.io/mGFD](https://gstinoco.github.io/mGFD/)) and **Español** ([gstinoco.github.io/mGFD/es](https://gstinoco.github.io/mGFD/es/)). Every guide opens with plain explanations and self-contained Python snippets, while advanced derivations sit neatly inside collapsible notes.

| Topic | English | Español |
| :--- | :--- | :--- |
| Getting started & concepts | [5-min Tutorial](https://gstinoco.github.io/mGFD/getting-started/first-pde/) · [Core Concepts](https://gstinoco.github.io/mGFD/getting-started/concepts/) | [Tutorial de 5 min](https://gstinoco.github.io/mGFD/es/getting-started/first-pde/) · [Conceptos básicos](https://gstinoco.github.io/mGFD/es/getting-started/concepts/) |
| Clouds & boundaries | [Point Clouds](https://gstinoco.github.io/mGFD/guide/cloud-generation/) · [Boundary Conditions](https://gstinoco.github.io/mGFD/guide/boundary-conditions/) | [Nubes de puntos](https://gstinoco.github.io/mGFD/es/guide/cloud-generation/) · [Condiciones de frontera](https://gstinoco.github.io/mGFD/es/guide/boundary-conditions/) |
| PDEs, time & adaptivity | [Defining PDEs](https://gstinoco.github.io/mGFD/guide/defining-pdes/) · [Time-Dependent](https://gstinoco.github.io/mGFD/guide/time-dependent/) · [Adaptivity](https://gstinoco.github.io/mGFD/guide/adaptivity/) | [Definir ecuaciones](https://gstinoco.github.io/mGFD/es/guide/defining-pdes/) · [Transitorios](https://gstinoco.github.io/mGFD/es/guide/time-dependent/) · [Adaptatividad](https://gstinoco.github.io/mGFD/es/guide/adaptivity/) |
| Solvers, I/O & theory | [Solvers & GPU](https://gstinoco.github.io/mGFD/guide/solvers-and-gpu/) · [I/O & Viz](https://gstinoco.github.io/mGFD/guide/io-and-visualization/) · [Mathematical Model](https://gstinoco.github.io/mGFD/guide/mathematical-model/) | [Solvers y GPU](https://gstinoco.github.io/mGFD/es/guide/solvers-and-gpu/) · [Archivos y visualización](https://gstinoco.github.io/mGFD/es/guide/io-and-visualization/) · [Modelo matemático](https://gstinoco.github.io/mGFD/es/guide/mathematical-model/) |
| API & troubleshooting | [API Reference](https://gstinoco.github.io/mGFD/api/) · [FAQ](https://gstinoco.github.io/mGFD/reference/faq/) | [Referencia de la API](https://gstinoco.github.io/mGFD/es/api/) · [Dudas frecuentes](https://gstinoco.github.io/mGFD/es/reference/faq/) |

## Research Companion & Validation

Independent experimental validation, multi-resolution geographic datasets, convergence studies, CPU vs CUDA `NativeAMG` scaling curves, and version-to-version benchmark comparisons are maintained separately in **[gstinoco/mGFD-research](https://github.com/gstinoco/mGFD-research)** and browsable in the bilingual research portal ([English](https://gstinoco.github.io/mGFD-research/) · [Español](https://gstinoco.github.io/mGFD-research/es/)). Companion datasets are archived on Zenodo ([DOI: 10.5281/zenodo.24913186](https://doi.org/10.5281/zenodo.24913186)).

## Repository Structure

```text
mGFD/
├── src/mGFD/                 # Installable Python package (PyPI, Python >= 3.10)
│   ├── oop/                  # Cloud, Dirichlet, Neumann, Domain, PDE, Solver
│   ├── spatial/              # JIT Taylor stencils, ghost-node Neumann, assembly, neighbors, normals, h-adaptivity
│   ├── solvers/              # SolverResult, LinearSystemSolver, NativeAMG, unified CPU/CUDA _backends/
│   ├── temporal/             # CFL time-step estimation
│   ├── cloud_generator/      # 2D point cloud generator and mgfd-cloud CLI
│   ├── io/, utils/, viz/     # Multi-format I/O, VTK export, adapters, triangulation, 3D plotting
├── docs/                     # Bilingual (EN/ES) Material for MkDocs portal and visual assets
├── examples/                 # 5 standalone runnable tutorials
├── tests/                    # 7 thematic pytest modules and fixtures (76 passing tests)
└── pyproject.toml            # PEP 621 package metadata, extras, black/isort config
```

## Institutional Support, Contributing, and Citation

`mGFD` is developed at the Universidad Michoacana de San Nicolás de Hidalgo (UMSNH) by Dr. Gerardo Tinoco-Guerrero ([gerardo.tinoco@umich.mx](mailto:gerardo.tinoco@umich.mx)), Dr. Francisco Javier Domínguez-Mota ([francisco.mota@umich.mx](mailto:francisco.mota@umich.mx)), and Dr. José Alberto Guzmán-Torres ([jose.alberto.guzman@umich.mx](mailto:jose.alberto.guzman@umich.mx)).

<div align="center">
  <table>
    <tr>
      <td align="center" width="25%">
        <a href="https://malla.umich.mx/"><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/partners/umsnh.webp" alt="UMSNH" height="96"><br/><b>UMSNH</b></a>
      </td>
      <td align="center" width="25%">
        <a href="https://secihti.mx/"><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/partners/secihti.webp" alt="SECIHTI" height="96"><br/><b>SECIHTI</b></a>
      </td>
      <td align="center" width="25%">
        <a href="https://aulas.cimne.com/"><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/partners/cimne.webp" alt="Aula CIMNE" height="96"><br/><b>Aula CIMNE-Morelia</b></a>
      </td>
      <td align="center" width="25%">
        <a href="https://siiia.com.mx/"><img src="https://raw.githubusercontent.com/gstinoco/mGFD/main/docs/partners/siiia.webp" alt="SIIIA MATH" height="96"><br/><b>SIIIA MATH</b></a>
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
