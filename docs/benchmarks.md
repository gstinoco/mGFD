# Research and Validation

`mGFD` keeps the core Python library separate from experimental validation studies. All numerical benchmarks, convergence orders, solver scaling studies, version-to-version comparisons, and geographic point-cloud datasets live in the companion repository **[gstinoco/mGFD-research](https://github.com/gstinoco/mGFD-research)** and its interactive web portal at **[gstinoco.github.io/mGFD-research](https://gstinoco.github.io/mGFD-research/)**.

## What lives in `mGFD-research`

<div class="mgfd-cards" markdown="block">

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Datasets</span>

### Real geographic domains

Boundary contours, area-calibrated multi-resolution clouds, and visual galleries archived permanently on Zenodo ([DOI: 10.5281/zenodo.24913186](https://doi.org/10.5281/zenodo.24913186)).

[Browse 20 lake datasets &rarr;](https://gstinoco.github.io/mGFD-research/datasets/){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Results</span>

### Convergence &amp; GPU scaling

Full accuracy tables, observed spatial convergence rates, Biharmonic and adaptivity studies, CPU vs CUDA `NativeAMG` timings, and release comparisons.

[Explore benchmark results &rarr;](https://gstinoco.github.io/mGFD-research/results/){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Theory</span>

### Extended methodology

Step-by-step derivations of row-scaled SVD stencils, ghost-node Neumann elimination, operator-split upwinding, `BDF4`, and third-order resolvent wave filtering.

[Read full methodology &rarr;](https://gstinoco.github.io/mGFD-research/methodology/){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Reproducibility</span>

### Automated benchmark pipeline

Resumable Python runners, versioned CSV metric snapshots, and plotting scripts to reproduce every published figure or benchmark a new `mGFD` release locally.

[Open reproducible workflow &rarr;](https://gstinoco.github.io/mGFD-research/reproducibility/){ .mgfd-card-link }
</div>

</div>

## Graphical contour editor

To trace custom irregular boundaries and interior islands visually over maps or reference sketches, use the web application **[mGFD CloudGenerator](https://malla.umich.mx/CloudGenerator/)** (Pedraza-Jiménez et al., 2025, *Software Impacts*, [DOI: 10.1016/j.simpa.2024.100721](https://doi.org/10.1016/j.simpa.2024.100721)).
