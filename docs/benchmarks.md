# Benchmarks and Reproducibility

All mathematical derivations, 20 raw geographic lake contours, convergence tables, and 6 publication figures are maintained in the companion repository [gstinoco/mGFD-research](https://github.com/gstinoco/mGFD-research). The 100 pre-generated area-calibrated point clouds and 196 Scale 2 visual/ParaView assets are archived on Zenodo ([DOI: 10.5281/zenodo.24913186](https://doi.org/10.5281/zenodo.24913186)).

## `v0.13.1` validation matrix

Across **100 natural point clouds** (20 real-world lakes $\times$ 5 uniform refinement scales, spanning 418 to 46,229 nodes with Scale 5 median $N_{\text{med}} = 36{,}501$), the `mGFD v0.13.1` laboratory completed **5,770 validated runs with zero execution errors** using direct, parameter-free Moore-Penrose SVD stencils:

- **4,590 primary benchmark runs** (`3,600 CPU + 990 CUDA`) across 9 canonical PDE families (`Poisson`, `Poisson_Neumann`, `Perturbation`, `Heat`, `Heat_Neumann`, `Advection_Diffusion`, `Advection_Reaction_Diffusion`, `Wave`, and `Wave_Neumann`) on CPU and NVIDIA CUDA (`GeForce RTX 4060`).
- **1,180 focused study runs** on five representative lakes (`Zirahuen`, `Patzcuaro`, `Huron`, `Titicaca`, and `Ness`): direct and coupled fourth-order Biharmonic operators across Scales 1 to 5 (100 runs), Dörfler $h$-adaptivity (80 runs), and CPU/CUDA `NativeAMG` scaling across Scales 1 to 5 (1,000 runs).

## Spatial convergence ($O(h^2)$ vs $O(h^4)$)

At Scale 5, `spatial_order=4` lowers median RMSE by **1.50Mx** on `Poisson` (`6.44e-11`, empirical slope $p = 4.20$, peaking at `8.00Mx` on `Ladoga`), **37.8kx** on `Advection_Reaction_Diffusion` (`5.46e-10`, $p = 3.69$), **90.1x** on `Heat` (`1.07e-07`, $p = 1.91$), and **88.9x** on `Advection_Diffusion` (`1.49e-07`, $p = 1.98$). On the coupled fourth-order Biharmonic BVP, `O(h^4)` reaches `8.16e-11` RMSE (`504,555x` below `O(h^2)`). At `O(h^2)`, all 20 lakes converge with zero divergences across all 9 PDE families and all 5 scales (`2,295 / 2,295` runs), including long-horizon `Wave` (`1.46e-03`) via Conservative Laplacian Symmetrization (`symmetric=True`).

<figure class="mgfd-figure" markdown="block">
![Spatial convergence across 20 lakes and 9 PDE families](benchmarks/fig1_convergence_o2_vs_o4.png)
<figcaption markdown="span">Median and interquartile range spatial convergence over 20 real-world lake geometries and 9 PDE families (Scales 1 to 5, 4,590 primary runs, mGFD v0.13.1).</figcaption>
</figure>

## CPU and CUDA `NativeAMG` scaling

At Scale 5 `O(h^4)`, `CUDA NativeAMG` runs faster than direct `CPU spsolve` on **8 of 9 PDE families**: up to **4.63x** on `Wave_Neumann`, **3.97x** on `Wave`, **2.58x** on `Poisson` (`0.79 s` vs `2.04 s`), **2.23x** on `Advection_Reaction_Diffusion`, and **1.94x** on `Advection_Diffusion` and `Poisson_Neumann`. At `O(h^2)` Scale 5, `CUDA NativeAMG` reaches **3.29x** on `Wave`, **2.27x** on `Wave_Neumann`, **2.01x** on `Advection_Reaction_Diffusion`, and **1.59x** on `Poisson`. On strongly non-symmetric upwind `Perturbation` ($D = 10^{-5}$), `CPU BiCGSTAB + ILU` solves Scale 5 in 2 iterations (`3.17 s`).

<figure class="mgfd-figure" markdown="block">
![Scale 5 NativeAMG speedup vs CPU spsolve](benchmarks/fig6_cpu_vs_cuda_speedup.png)
<figcaption markdown="span">Scale 5 median speedup of CPU NativeAMG and CUDA NativeAMG relative to CPU spsolve across all 20 lakes and 9 PDE families (mGFD v0.13.1).</figcaption>
</figure>

## Reproduce the experiments

```bash
git clone https://github.com/gstinoco/mGFD-research.git
cd mGFD-research
pip install -r requirements.txt

# Fetch the 100 pre-generated clouds from Zenodo (DOI: 10.5281/zenodo.24913186)
python3 codes/download_data.py

# Run focused studies and primary benchmark
python3 codes/run_studies.py
NUMBA_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 codes/run_benchmark.py --resume --workers 4
python3 codes/plot_results.py
```

For full tables, per-lake convergence orders, and spectral wave stability analysis, see [RESULTS.md](https://github.com/gstinoco/mGFD-research/blob/main/RESULTS.md) and [METHODOLOGY.md](https://github.com/gstinoco/mGFD-research/blob/main/METHODOLOGY.md) in `gstinoco/mGFD-research`.
