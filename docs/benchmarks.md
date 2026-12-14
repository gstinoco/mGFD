# Benchmarks and Reproducibility

All mathematical derivations, 20 raw geographic lake contours, convergence tables, and 6 publication figures are maintained in the companion repository [gstinoco/mGFD-research](https://github.com/gstinoco/mGFD-research). The 100 pre-generated area-calibrated point clouds and 196 Scale 2 visual/ParaView assets are archived on Zenodo ([DOI: 10.5281/zenodo.24913186](https://doi.org/10.5281/zenodo.24913186)).

## `v0.13.2` validation matrix

Across **100 natural point clouds** (20 real-world lakes $\times$ 5 uniform refinement scales, spanning 418 to 46,229 nodes with Scale 5 median $N_{\text{med}} = 36{,}501$), the `mGFD v0.13.2` laboratory completed **5,770 validated runs with zero execution errors** using direct, parameter-free Moore-Penrose SVD stencils, ghost-node Neumann elimination, automatic `BDF4` parabolic integration, and third-order real resolvent wave filtering:

- **4,590 primary benchmark runs** (`3,600 CPU + 990 CUDA`) across 9 canonical PDE families (`Poisson`, `Poisson_Neumann`, `Perturbation`, `Heat`, `Heat_Neumann`, `Advection_Diffusion`, `Advection_Reaction_Diffusion`, `Wave`, and `Wave_Neumann`) on CPU and NVIDIA CUDA (`GeForce RTX 4060`).
- **1,180 focused study runs** on five representative lakes (`Zirahuen`, `Patzcuaro`, `Huron`, `Titicaca`, and `Ness`): direct and coupled fourth-order Biharmonic operators across Scales 1 to 5 (100 runs), Dörfler $h$-adaptivity (80 runs), and CPU/CUDA `NativeAMG` scaling across Scales 1 to 5 (1,000 runs).

## Spatial convergence ($O(h^2)$ vs $O(h^4)$)

At Scale 5, `spatial_order=4` reaches median RMSE **`6.44e-11`** on `Poisson` (`17.7kx` below `O(h^2)`, peaking at `115kx` on `Ladoga`), **`9.16e-11`** on `Heat` (`2,227x` below `O(h^2)` and `1,172x` below `v0.13.1` via automatic `BDF4`), **`1.75e-09`** on `Advection_Diffusion` (`432x` below `O(h^2)`), and **`4.30e-10`** on `Advection_Reaction_Diffusion` (`856x` below `O(h^2)`). Parameter-free ghost-node Neumann elimination drives `Poisson_Neumann` to **`5.80e-07`** (`34,797x` below `v0.13.1`), `Heat_Neumann` to **`1.18e-07`** (`3,955x` below `v0.13.1`), and `Wave_Neumann` to **`3.29e-07`** (`796,971x` below `v0.13.1`) at `O(h^4)`. With the default third-order real resolvent velocity filter (`wave_filter=True`), `Wave` drops to **`1.19e-06`** at `O(h^2)` (`1,227x` below `v0.13.1`, order `2.24`) and **`8.58e-08`** at `O(h^4)` (`16.7x` below `O(h^2)`, order `3.16`, down to `7.34e-09` on `Baikal`). On the coupled fourth-order Biharmonic BVP, `O(h^4)` reaches `8.16e-11` RMSE (`16,291x` below `O(h^2)`). All **4,590** primary runs (`2,295 O(h^2)` and `2,295 O(h^4)`) converge across all 20 lakes, 9 PDE families, and 5 scales with zero divergences.

<figure class="mgfd-figure" markdown="block">
![Spatial convergence across 20 lakes and 9 PDE families](benchmarks/fig1_convergence_o2_vs_o4.png)
<figcaption markdown="span">Median and interquartile range spatial convergence over 20 real-world lake geometries and 9 PDE families (Scales 1 to 5, 4,590 primary runs, mGFD v0.13.2).</figcaption>
</figure>

## CPU and CUDA `NativeAMG` scaling

At Scale 5 `O(h^4)`, `CUDA NativeAMG` runs faster than direct `CPU spsolve` on **8 of 9 PDE families**: up to **5.95x** on `Wave`, **4.25x** on `Wave_Neumann`, **2.70x** on `Advection_Reaction_Diffusion`, **2.58x** on `Poisson` (`1.10 s` vs `2.84 s`), and **2.11x** on `Advection_Diffusion`. At `O(h^2)` Scale 5, `CUDA NativeAMG` outperforms `CPU spsolve` on **all 9 PDE families**, reaching **5.15x** on `Wave`, **4.03x** on `Wave_Neumann`, **2.92x** on `Advection_Reaction_Diffusion`, **1.99x** on `Advection_Diffusion`, and **1.76x** on `Poisson`. On strongly non-symmetric upwind `Perturbation` ($D = 10^{-5}$), `CPU BiCGSTAB + ILU` solves Scale 5 in 2 iterations (`6.14 s`).

<figure class="mgfd-figure" markdown="block">
![Scale 5 NativeAMG speedup vs CPU spsolve](benchmarks/fig6_cpu_vs_cuda_speedup.png)
<figcaption markdown="span">Scale 5 median speedup of CPU NativeAMG and CUDA NativeAMG relative to CPU spsolve across all 20 lakes and 9 PDE families (mGFD v0.13.2).</figcaption>
</figure>

## Reproduce and compare versions

```bash
git clone https://github.com/gstinoco/mGFD-research.git
cd mGFD-research
pip install -r requirements.txt

# Fetch the 100 pre-generated clouds from Zenodo (DOI: 10.5281/zenodo.24913186)
python3 codes/download_data.py

# Run focused studies and primary benchmark, archiving versioned CSV snapshots
python3 codes/run_studies.py
NUMBA_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 codes/run_benchmark.py --workers 6 --archive
python3 codes/plot_results.py
python3 codes/compare_versions.py v0.13.1 v0.13.2 --scale 5 --plot
```

For full tables, per-lake convergence orders, and spectral wave stability analysis, see [RESULTS.md](https://github.com/gstinoco/mGFD-research/blob/main/RESULTS.md) and [METHODOLOGY.md](https://github.com/gstinoco/mGFD-research/blob/main/METHODOLOGY.md) in `gstinoco/mGFD-research`.
