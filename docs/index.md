---
title: Home
hide:
  - navigation
  - toc
---

<div class="mgfd-hero" markdown="block">

![mGFD logo](logo/logo-light.svg){ .mgfd-wordmark .logo-light-only }
![mGFD logo](logo/logo-dark.svg){ .mgfd-wordmark .logo-dark-only }

<p class="mgfd-hero-lead">
Python library for 2D unstructured point cloud generation and partial differential equation solving on irregular domains with interior islands using Meshless Generalized Finite Differences.
</p>

<div class="mgfd-badges">
  <a href="https://pypi.org/project/mGFD/"><img src="https://img.shields.io/pypi/v/mGFD?color=0284C7&style=flat-square" alt="PyPI"></a>
  <a href="https://www.python.org/downloads/"><img src="https://img.shields.io/badge/Python-3.10+-0F172A?style=flat-square" alt="Python 3.10+"></a>
  <a href="https://github.com/gstinoco/mGFD/actions/workflows/python-tests.yml"><img src="https://img.shields.io/github/actions/workflow/status/gstinoco/mGFD/python-tests.yml?style=flat-square&label=CI%20Tests" alt="CI Tests"></a>
  <a href="https://doi.org/10.5281/zenodo.15658571"><img src="https://img.shields.io/badge/Software%20DOI-10.5281%2Fzenodo.15658571-007ec6?style=flat-square" alt="Software DOI"></a>
  <a href="https://doi.org/10.5281/zenodo.24913186"><img src="https://img.shields.io/badge/Dataset%20DOI-10.5281%2Fzenodo.24913186-2E8B57?style=flat-square" alt="Dataset DOI"></a>
  <a href="https://github.com/gstinoco/mGFD-research"><img src="https://img.shields.io/badge/Research-mGFD--research-6D28D9?style=flat-square" alt="Research Lab"></a>
</div>

[Get Started](getting-started/installation.md){ .md-button .md-button--primary }
[Lake Pátzcuaro Quickstart](getting-started/quickstart.md){ .md-button }
[API Reference](api/index.md){ .md-button }

</div>

## Core capabilities

`mGFD` solves stationary elliptic, transient parabolic, and transient hyperbolic PDEs directly on unstructured point clouds without polygonal meshing. Outer shorelines and interior island contours can be traced graphically in the [mGFD CloudGenerator](https://malla.umich.mx/CloudGenerator/) web interface or loaded from CSV and GeoJSON files.

- **Second- and fourth-order Taylor stencils:** parameter-free, scale-invariant Moore-Penrose SVD stencils (`spatial_order=2` with cubic error cancellation and `spatial_order=4`). Fourth-order 14-monomial stars include a spectral Lebesgue cascade ($O(h^4) \to O(h^3) \to O(h^2)$), automatic `BDF4` parabolic integration, third-order real resolvent wave filtering (`wave_filter=True`), and direct 14- and 15-term operators such as the Biharmonic operator $\nabla^4 u + \sigma u$ without auxiliary variables.
- **Dirichlet, Neumann, and mixed boundaries:** separated outer/island quadratic and corner-bisector outward unit normals (`estimate_normals`), parameter-free ghost-node Neumann elimination (`apply_ghost_neumann`), automatic pure-Neumann gauge pinning, and spatial boundary selectors (`where=...`).
- **Meshless $h$-adaptivity:** `Solver.solve_adaptive()` pairs gradient, curvature, hierarchical residual, and combined error indicators with Dörfler bulk marking and interior-certified node insertion around non-convex shorelines and islands.
- **CPU and CUDA `NativeAMG` scalability:** direct `spsolve` alongside preconditioned Krylov (`cg`, `bicgstab`, `gmres`) and zero-dependency Aggregation AMG (`NativeAMG`) on Numba CPU and CUDA VRAM, plus an optional `PyAMG` bridge and matrix-free `compute_K_matvec`.
- **Multi-format I/O and boundary-aware triangulation:** unified ingestion and export across `.csv`, `.npy`/`.npz`, VTK/PLY/STL/OBJ, GeoJSON, Parquet, and NetCDF, paired with island-preserving Delaunay triangulation for Matplotlib and ParaView `.vtp`/`.pvd`.

## Quick install

```bash
pip install mGFD
```

Optional extras cover `PyAMG` (`pip install "mGFD[amg]"`), tabular and scientific file formats (`pip install "mGFD[io]"`), and CUDA acceleration via a toolkit-matched `cupy` wheel. See [Installation](getting-started/installation.md) for platform instructions.

## Minimal example

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.from_file("cloud.csv")
domain = Domain(
    cloud,
    Dirichlet(lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)),
)
pde = PDE.poisson(
    source=lambda x, y: -2.0 * (np.pi**2) * np.sin(np.pi * x) * np.sin(np.pi * y),
)
solver = Solver(
    domain,
    pde,
    spatial_order=4,
    linear_solver="amg",
    device="cpu",
)
result = solver.solve()
```

## Institutional support

`mGFD` is developed at the Universidad Michoacana de San Nicolás de Hidalgo (UMSNH) with research and industry partners.

<div class="mgfd-partners" markdown="block">
<div class="mgfd-partner-card" markdown="block">
![UMSNH](partners/umsnh.webp)

Universidad Michoacana de San Nicolás de Hidalgo
</div>
<div class="mgfd-partner-card" markdown="block">
![SECIHTI](partners/secihti.webp)

SECIHTI
</div>
<div class="mgfd-partner-card" markdown="block">
![Aula CIMNE-Morelia](partners/cimne.webp)

Aula CIMNE-Morelia
</div>
<div class="mgfd-partner-card" markdown="block">
![SIIIA MATH](partners/siiia.webp)

SIIIA MATH
</div>
</div>
