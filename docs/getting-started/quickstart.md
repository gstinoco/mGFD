# Quickstart: Lake Pátzcuaro

This walkthrough follows a complete meshless PDE pipeline on Lake Pátzcuaro (a non-convex volcanic basin with four interior islands): generating an unstructured point cloud from boundary polygons, solving stationary and transient PDEs with fourth-order `wendland_c4` stencils and `NativeAMG`, and applying meshless $h$-adaptivity around a localized peak.

## 1. Input geometry and cloud generation

Starting from outer shoreline and island polygons (`.csv` or `.geojson`), `Cloud.generate_natural()` builds an area-calibrated Poisson-disk point cloud with Lloyd relaxation while preserving interior holes.

!!! tip "Graphical contour creation with mGFD CloudGenerator"
    Boundary and island contours can be traced directly in the [mGFD CloudGenerator](https://malla.umich.mx/CloudGenerator/) web interface over satellite imagery or custom geometry sketches, then exported as CSV files ready for `Cloud.generate_natural()` and `Cloud.generate_regular()`.

<figure class="mgfd-figure" markdown="block">
<div class="mgfd-figure-grid" markdown="span">
![Lake Pátzcuaro satellite view](../Patzcuaro/Patzcuaro.png)
![Lake Pátzcuaro boundary contours](../Patzcuaro/Patzcuaro_contours.png)
![Lake Pátzcuaro point cloud with four islands](../Patzcuaro/Patzcuaro_cloud.png)
</div>
<figcaption markdown="span">Satellite silhouette, extracted boundary polygons, and natural point cloud on Lake Pátzcuaro (four interior islands preserved).</figcaption>
</figure>

```python
from mGFD.oop import Cloud

cloud = Cloud.generate_natural(
    boundary_file="Patzcuaro_contours.csv",
    save_file="Patzcuaro_cloud.csv",
    cloud_size=0.014,
    visualize=True,
)
```

You can also load an existing cloud from `.csv`, `.npy`, `.vtp`, `.geojson`, or `.parquet`:

```python
cloud = Cloud.from_file("Patzcuaro_cloud.csv")
print(f"Loaded {cloud.num_nodes} nodes ({cloud.num_interior} interior, {cloud.num_boundary} boundary)")
```

## 2. Stationary Poisson with fourth-order `wendland_c4` and `NativeAMG`

Solve $\nabla^2 u = 10 e^{2x+y}$ with exact Dirichlet boundary values $u(x, y) = 2 e^{2x+y}$:

```python
import numpy as np
from mGFD.oop import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.from_file("Patzcuaro_cloud.csv")
u_exact = lambda x, y: 2.0 * np.exp(2.0 * x + y)

domain = Domain(cloud, Dirichlet(u_exact))
pde = PDE(
    operator=[0, 0, 2, 0, 2, 0],
    order=0,
    source=lambda x, y: 10.0 * np.exp(2.0 * x + y),
)

solver = Solver(
    domain,
    pde,
    spatial_order=4,
    weight_kernel="wendland_c4",
    linear_solver="amg",
    preconditioner="amg",
    backend="cpu",
)
result = solver.solve()

err = np.sqrt(np.mean((result.solution - u_exact(cloud.x, cloud.y)) ** 2))
print(f"RMSE = {err:.2e} | iterations = {result.iterations}")
result.plot(save_path="Poisson_Approximation.png")
```

On the 1,694-node Scale 2 Lake Pátzcuaro cloud, this configuration reaches `RMSE = 4.43e-08`.

## 3. Transient heat and wave equations

Transient solvers accept `order=1` (parabolic Crank-Nicolson / $\theta$-method) and `order=2` (hyperbolic Newmark-β / HHT-α with Conservative Laplacian Symmetrization on irregular clouds).

=== "Heat Equation (`order=1`)"

    ```python
    from mGFD.oop import Dirichlet, Domain, PDE, Solver

    domain = Domain(cloud, Dirichlet(lambda x, y, t: np.exp(-0.5 * t) * np.sin(np.pi * x) * np.sin(np.pi * y)))
    pde = PDE(
        operator=[0, 0, 0.2, 0, 0.2, 0],
        order=1,
        ic=lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y),
    )
    solver = Solver(
        domain,
        pde,
        spatial_order=4,
        weight_kernel="wendland_c4",
        linear_solver="amg",
        preconditioner="amg",
        cfl=0.8,
    )
    heat_res = solver.solve(t_span=(0.0, 1.0))
    ```

=== "Wave Equation (`order=2`)"

    ```python
    from mGFD.oop import Dirichlet, Domain, PDE, Solver

    domain = Domain(cloud, Dirichlet(0.0))
    pde = PDE(
        operator=[0, 0, 2.0, 0, 2.0, 0],
        order=2,
        ic=lambda x, y: np.exp(-60.0 * ((x - 0.45) ** 2 + (y - 0.50) ** 2)),
        g=0.0,
    )
    solver = Solver(
        domain,
        pde,
        spatial_order=2,
        weight_kernel="wendland_c4",
        symmetric=True,
        cfl=0.5,
    )
    wave_res = solver.solve(t_span=(0.0, 1.0))
    ```

<figure class="mgfd-figure" markdown="block">
<div class="mgfd-figure-grid" markdown="span">
![Poisson approximation on Lake Pátzcuaro](../Patzcuaro/Poisson_Approximation.png)
![Heat animation on Lake Pátzcuaro](../Patzcuaro/Heat_Approximation.gif)
![Wave animation on Lake Pátzcuaro](../Patzcuaro/Wave_Approximation.gif)
</div>
<figcaption markdown="span">Boundary-aware 3D visualizations on Lake Pátzcuaro (Poisson stationary field, transient Heat diffusion, and transient Wave propagation preserving all four islands).</figcaption>
</figure>

## 4. Meshless $h$-adaptivity around a sharp peak

When a solution has steep localized gradients, `Solver.solve_adaptive()` refines nodes strictly inside the domain without global remeshing:

```python
xc, yc, alpha = 0.45, 0.50, 80.0
u_peak = lambda x, y: np.exp(-alpha * ((x - xc) ** 2 + (y - yc) ** 2))
f_peak = lambda x, y: (
    4.0 * alpha * (alpha * ((x - xc) ** 2 + (y - yc) ** 2) - 1.0) * u_peak(x, y)
)

domain = Domain(cloud, Dirichlet(u_peak))
pde = PDE(operator=[0, 0, 2, 0, 2, 0], order=0, source=f_peak)
solver = Solver(domain, pde, spatial_order=4, weight_kernel="wendland_c4")

result = solver.solve_adaptive(
    max_levels=4,
    indicator="combined",
    dorfler_theta=0.45,
)
for step in result.adaptive_history:
    print(f"Level {step['level']}: N={step['n_nodes']}")
```

<figure class="mgfd-figure" markdown="block">
![Meshless h-adaptivity on Lake Pátzcuaro](../Patzcuaro/Patzcuaro_h_adaptivity.png)
<figcaption markdown="span">Dörfler $h$-adaptive refinement around an $\alpha = 80$ Gaussian peak on Lake Pátzcuaro, matching uniform second-order Scale 4 accuracy with 6.8x fewer nodes.</figcaption>
</figure>

Next: inspect the five self-contained scripts in [Runnable Examples](../examples/index.md) or review the [Mathematical Model](../guide/mathematical-model.md).
