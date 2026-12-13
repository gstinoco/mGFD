# Runnable Examples

The repository includes five self-contained scripts under [`examples/`](https://github.com/gstinoco/mGFD/tree/main/examples). Each script generates its own synthetic non-convex domain, runs the solver end to end, reports error metrics against an exact analytical solution, and writes outputs to disk.

| Script | PDE & Configuration | Key Features Shown |
| :--- | :--- | :--- |
| [`01_stationary_poisson.py`](https://github.com/gstinoco/mGFD/blob/main/examples/01_stationary_poisson.py) | Stationary Poisson on a star domain | `Cloud.generate_natural`, `Dirichlet`, `PDE.poisson`, `spatial_order=4`, `NativeAMG`, 3D plot |
| [`02_transient_heat.py`](https://github.com/gstinoco/mGFD/blob/main/examples/02_transient_heat.py) | Transient Heat equation (`order=1`) | `PDE.heat`, time-dependent Dirichlet boundary conditions, Crank-Nicolson stepping, 3D animation |
| [`03_wave_equation.py`](https://github.com/gstinoco/mGFD/blob/main/examples/03_wave_equation.py) | Second-order Wave equation (`order=2`) | `PDE.wave`, `symmetric=True` Conservative Laplacian Symmetrization, HHT-α damping, ParaView `.vtp`/`.pvd` export |
| [`04_high_performance_optimizers.py`](https://github.com/gstinoco/mGFD/blob/main/examples/04_high_performance_optimizers.py) | Transient Advection-Diffusion solver benchmark | `PDE.advection_diffusion`, CPU `spsolve` vs `NativeAMG` vs CUDA routing, matrix-free `compute_K_matvec` |
| [`05_custom_pde_operator.py`](https://github.com/gstinoco/mGFD/blob/main/examples/05_custom_pde_operator.py) | Anisotropic Advection-Reaction-Diffusion on a hexagon | Custom `PDE(operator=..., order=1)` with mixed derivative $u_{xy}$, `upwind=True` operator-split upwinding |

## Running the scripts locally

Clone the repository and execute any script directly:

```bash
git clone https://github.com/gstinoco/mGFD.git
cd mGFD
pip install -e .
python examples/01_stationary_poisson.py
```

On headless servers, prepend `MPLBACKEND=Agg PYVISTA_OFF_SCREEN=true`.
