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
Solve 2D partial differential equations directly on scattered point clouds, without building a mesh. Design irregular shapes with interior islands, run second- or fourth-order stencils, and accelerate large simulations on CPU or NVIDIA CUDA GPUs.
</p>

<div class="mgfd-badges">
  <a href="https://pypi.org/project/mGFD/"><img src="https://img.shields.io/pypi/v/mGFD?color=0284C7&style=flat-square" alt="PyPI"></a>
  <a href="https://www.python.org/downloads/"><img src="https://img.shields.io/badge/Python-3.10+-0F172A?style=flat-square" alt="Python 3.10+"></a>
  <a href="https://github.com/gstinoco/mGFD/actions/workflows/python-tests.yml"><img src="https://img.shields.io/github/actions/workflow/status/gstinoco/mGFD/python-tests.yml?style=flat-square&label=CI%20Tests" alt="CI Tests"></a>
  <a href="https://doi.org/10.5281/zenodo.15658571"><img src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.15658571-007ec6?style=flat-square" alt="Software DOI"></a>
  <a href="https://opensource.org/licenses/MIT"><img src="https://img.shields.io/badge/License-MIT-475569?style=flat-square" alt="MIT License"></a>
</div>

<div class="mgfd-hero-actions" markdown="block">
[Your First PDE (5 min)](getting-started/first-pde.md){ .md-button .md-button--primary }
[Core Concepts](getting-started/concepts.md){ .md-button }
[Installation](getting-started/installation.md){ .md-button }
[API Reference](api/index.md){ .md-button }
</div>

</div>

<div class="mgfd-stats">
  <div class="mgfd-stat">
    <span class="mgfd-stat-value">Meshless 2D</span>
    <span class="mgfd-stat-label">Scattered <code>(x, y, flag)</code> clouds with irregular edges and islands</span>
  </div>
  <div class="mgfd-stat">
    <span class="mgfd-stat-value">O(h&sup2;) &amp; O(h&sup4;)</span>
    <span class="mgfd-stat-label">Parameter-free Taylor SVD stencils, auto-BDF4, and wave filter</span>
  </div>
  <div class="mgfd-stat">
    <span class="mgfd-stat-value">Mixed BCs</span>
    <span class="mgfd-stat-label">Dirichlet, ghost-node Neumann, and spatial rules via <code>where=</code></span>
  </div>
  <div class="mgfd-stat">
    <span class="mgfd-stat-value">CPU &amp; CUDA</span>
    <span class="mgfd-stat-label">Direct LU, built-in <code>NativeAMG</code>, and GPU acceleration</span>
  </div>
</div>

## Pick your starting point

Whether you are running your first numerical PDE or deploying fourth-order solvers on real geographic domains, start with the track that fits your goal.

<div class="mgfd-cards" markdown="block">

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Step 01 · Beginner</span>

### Solve a PDE in 5 minutes

Install `mGFD`, generate a square or disk cloud in one line, and solve Poisson with exact error checks. No external files or mesh generators needed.

[Start the 5-minute tutorial &rarr;](getting-started/first-pde.md){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Step 02 · Intuition</span>

### Understand how mGFD works

Learn why scattered points replace triangles, what boundary flags mean, and how `Cloud`, `Domain`, `PDE`, and `Solver` fit together.

[Read Core Concepts &rarr;](getting-started/concepts.md){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Step 03 · Real Domains</span>

### Work with irregular shapes and islands

Trace shorelines and interior holes in the web [mGFD CloudGenerator](https://malla.umich.mx/CloudGenerator/), load CSV or GeoJSON contours, and follow the Lake Pátzcuaro walkthrough.

[Open Lake Pátzcuaro walkthrough &rarr;](getting-started/quickstart.md){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Step 04 · Scale &amp; Theory</span>

### High accuracy, GPUs, and math

Switch to `spatial_order=4`, refine peaks adaptively, accelerate large clouds with `NativeAMG` on CUDA, or inspect the complete mathematical formulation.

[Explore Solvers &amp; GPU &rarr;](guide/solvers-and-gpu.md){ .mgfd-card-link }
</div>

</div>

## Four building blocks, one workflow

Every simulation in `mGFD` follows the same four-step pipeline, whether you solve a steady temperature profile on a square or a wave propagating around four volcanic islands.

```mermaid
flowchart LR
    A["1. Cloud<br/>(x, y, flag) points"] --> B["2. Domain<br/>Cloud + Boundary rules"]
    B --> C["3. PDE<br/>Equation &amp; initial state"]
    C --> D["4. Solver<br/>CPU or CUDA run"]
    D --> E["5. SolverResult<br/>Plot, error, VTK, CSV"]
```

## A complete 12-line example

Copy and run this script immediately after `pip install mGFD`. It creates a unit square cloud, sets exact boundary values, solves $\nabla^2 u = -2\pi^2 \sin(\pi x)\sin(\pi y)$ at fourth order, and prints the numerical error.

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.unit_square(n=31)                                      # (1)!
u_exact = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)
f_source = lambda x, y: -2.0 * (np.pi**2) * u_exact(x, y)

domain = Domain(cloud, Dirichlet(u_exact))                           # (2)!
pde = PDE.poisson(source=f_source)                                   # (3)!
result = Solver(domain, pde, spatial_order=4, verbose=False).solve() # (4)!

print(result.error(u_exact))                                         # (5)!
```

1. Generates 961 points on $[0, 1]^2$ with interior (`flag=0`) and perimeter (`flag=1`) labels automatically.
2. Attaches a Dirichlet boundary condition ($u = u_{\text{exact}}$ on the perimeter) to the cloud.
3. Defines the stationary Poisson equation $u_{xx} + u_{yy} = f(x, y)$.
4. Builds fourth-order local stencils on every interior star and solves the sparse linear system.
5. Compares the numerical field against `u_exact` and returns `rmse`, `max_abs`, and `rel_l2` (RMSE `4.33e-05` on just 961 nodes, 44x sharper than second order).

??? note "Under the hood: why no mesh or tuning parameters are needed"
    Instead of triangulating the domain, `mGFD` picks a small star of nearby points around each node and fits a local Taylor polynomial directly through a dimensionless Moore-Penrose SVD pseudoinverse. There are no user-tuned shape parameters to calibrate, and the same formulation handles second-order stencils, fourth-order stencils, mixed Neumann boundaries via ghost-node elimination, automatic `BDF4` parabolic integration, and third-order resolvent wave filtering. See [Mathematical Model](guide/mathematical-model.md) for the full derivation.

## Institutional support

`mGFD` is developed at the Universidad Michoacana de San Nicolás de Hidalgo (UMSNH) with research and industry partners in Mexico.

<div class="mgfd-partners" markdown="block">

<div class="mgfd-partner-card" markdown="block">
[![UMSNH](partners/umsnh.webp)](https://malla.umich.mx/)

[Universidad Michoacana de San Nicolás de Hidalgo](https://malla.umich.mx/)
</div>

<div class="mgfd-partner-card" markdown="block">
[![SECIHTI](partners/secihti.webp)](https://secihti.mx/)

[SECIHTI](https://secihti.mx/)
</div>

<div class="mgfd-partner-card" markdown="block">
[![Aula CIMNE-Morelia](partners/cimne.webp)](https://aulas.cimne.com/)

[Aula CIMNE-Morelia](https://aulas.cimne.com/)
</div>

<div class="mgfd-partner-card" markdown="block">
[![SIIIA MATH](partners/siiia.webp)](https://siiia.com.mx/)

[SIIIA MATH](https://siiia.com.mx/)
</div>

</div>
