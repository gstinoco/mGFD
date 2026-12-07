# Benchmarks and Reproducibility

All mathematical derivations, 20 raw geographic lake contours, convergence tables, and 7 publication figures are maintained in the companion repository [gstinoco/mGFD-research](https://github.com/gstinoco/mGFD-research). The 100 pre-generated area-calibrated point clouds and 196 Scale 2 visual/ParaView assets are archived on Zenodo ([DOI: 10.5281/zenodo.24913186](https://doi.org/10.5281/zenodo.24913186)).

## Validation matrix (`v0.13.0`)

Across **100 natural point clouds** (20 real-world lakes $\times$ 5 uniform refinement scales, spanning 418 to 46,229 nodes with Scale 5 median $N_{\text{med}} = 36{,}501$), `mGFD v0.13.0` completed **7,270 validated runs with zero failures**:

- **5,490 primary benchmark runs** across 9 canonical PDE families (`Poisson`, `Poisson_Neumann`, `Perturbation`, `Heat`, `Heat_Neumann`, `Advection_Diffusion`, `Advection_Reaction_Diffusion`, `Wave`, and `Wave_Neumann`) on CPU and NVIDIA CUDA (`GeForce RTX 4060`).
- **1,780 focused study runs** on the five representative lakes (`Zirahuen`, `Patzcuaro`, `Huron`, `Titicaca`, and `Ness`): 6-kernel radial weight ablation (600 runs), direct and coupled fourth-order Biharmonic operators across Scales 1 to 5 (100 runs), Dörfler $h$-adaptivity (80 runs), and CPU/CUDA `NativeAMG` scaling across Scales 1 to 5 (1,000 runs).

## Spatial convergence ($O(h^2)$ vs $O(h^4)$)

At Scale 5, `spatial_order=4` with `wendland_c4` lowers median RMSE by **1.95Mx** on `Poisson` (`7.42e-11`, peaking at `29.32Mx` on `Malawi`), **599kx** on `Advection_Reaction_Diffusion` (`2.62e-10`), **446x** on `Heat` (`1.08e-07`), and **374x** on `Advection_Diffusion` (`1.49e-07`). On the coupled fourth-order Biharmonic BVP, `O(h^4)` reaches `8.29e-11` RMSE (`28,450x` below `O(h^2)`).

<figure class="mgfd-figure" markdown="block">
![Spatial convergence across 20 lakes and 9 PDE families](benchmarks/fig1_convergence_o2_vs_o4.png)
<figcaption markdown="span">Median and interquartile range spatial convergence over 20 real-world lake geometries and 9 PDE families (Scales 1 to 5, 5,490 runs).</figcaption>
</figure>

## CPU and CUDA `NativeAMG` scaling

At Scale 5 `O(h^4)`, `CUDA NativeAMG` runs faster than direct `CPU spsolve` on **8 of 9 PDE families**: up to **3.17x** on `Wave`, **2.22x** on `Advection_Reaction_Diffusion`, **1.88x** on `Wave_Neumann`, **1.87x** on `Advection_Diffusion`, and **1.64x** on `Poisson`. On strongly non-symmetric upwind `Perturbation` ($D = 10^{-5}$), `CPU BiCGSTAB + ILU` solves Scale 5 in 2 iterations (`3.08 s`).

<figure class="mgfd-figure" markdown="block">
![Scale 5 NativeAMG speedup vs CPU spsolve](benchmarks/fig7_cpu_vs_cuda_speedup.png)
<figcaption markdown="span">Scale 5 median speedup of CPU NativeAMG and CUDA NativeAMG relative to CPU spsolve across all 20 lakes and 9 PDE families.</figcaption>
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
NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 codes/run_benchmark.py --resume --workers 4
python3 codes/plot_results.py
```

For full tables, per-lake convergence orders, and spectral wave stability analysis, see [RESULTS.md](https://github.com/gstinoco/mGFD-research/blob/main/RESULTS.md) and [METHODOLOGY.md](https://github.com/gstinoco/mGFD-research/blob/main/METHODOLOGY.md) in `gstinoco/mGFD-research`.
