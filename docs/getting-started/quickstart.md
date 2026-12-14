# Quickstart: Lake Pátzcuaro

This walkthrough follows a complete meshless PDE pipeline on Lake Pátzcuaro (a non-convex volcanic basin with four interior islands): generating an unstructured point cloud from boundary polygons, solving stationary and transient PDEs with fourth-order Taylor stencils and `NativeAMG`, and applying meshless $h$-adaptivity around a localized peak.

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
from mGFD import Cloud

cloud = Cloud.generate_natural(
    csv_contour="Patzcuaro_contours.csv",
    output_csv="Patzcuaro_cloud.csv",
    cloud_size=0.014,
    save=True,
)
```

You can also load an existing cloud from `.csv`, `.npy`, `.vtp`, `.geojson`, or `.parquet`:

```python
cloud = Cloud.from_file("Patzcuaro_cloud.csv")
print(
    f"Loaded {cloud.num_nodes} nodes "
    f"({int(cloud.interior_mask.sum())} interior, {int(cloud.boundary_mask.sum())} boundary)"
)
```

## 2. Stationary Poisson at fourth order with `NativeAMG`

Solve $\nabla^2 u = 10 e^{2x+y}$ with exact Dirichlet boundary values $u(x, y) = 2 e^{2x+y}$:

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.from_file("Patzcuaro_cloud.csv")
u_exact = lambda x, y: 2.0 * np.exp(2.0 * x + y)

domain = Domain(cloud, Dirichlet(u_exact))
# Equivalent to PDE(operator=[0, 0, 2, 0, 2, 0], order=0, source=...)
pde = PDE.poisson(source=lambda x, y: 10.0 * np.exp(2.0 * x + y))

solver = Solver(
    domain,
    pde,
    spatial_order=4,
    linear_solver="amg",
    device="cpu",
)
result = solver.solve()

err = np.sqrt(np.mean((result.solution - u_exact(cloud.x, cloud.y)) ** 2))
print(f"RMSE = {err:.2e} | iterations = {result.iterations}")
result.plot(save=True, filename="Poisson_Approximation")
```

On the 1,694-node Scale 2 Lake Pátzcuaro cloud, this configuration reaches `RMSE = 1.28e-07` in 14 iterations using parameter-free Moore-Penrose SVD stencils.

## 3. Transient heat and wave equations

Transient solvers accept `order=1` (parabolic Crank-Nicolson / $\theta$-method and automatic `BDF4` at fourth order) and `order=2` (hyperbolic Newmark-$\beta$ / HHT-$\alpha$ with third-order real resolvent velocity filtering on irregular clouds).

=== "Heat Equation (`order=1`)"

    ```python
    from mGFD import Dirichlet, Domain, PDE, Solver

    domain = Domain(cloud, Dirichlet(lambda x, y, t: np.exp(-0.5 * t) * np.sin(np.pi * x) * np.sin(np.pi * y)))
    pde = PDE.heat(
        nu=0.1,
        ic=lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y),
    )
    solver = Solver(
        domain,
        pde,
        spatial_order=4,
        linear_solver="amg",
        cfl=0.8,
    )
    heat_res = solver.solve(t_span=(0.0, 1.0))
    ```

=== "Wave Equation (`order=2`)"

    ```python
    from mGFD import Dirichlet, Domain, PDE, Solver

    domain = Domain(cloud, Dirichlet(0.0))
    pde = PDE.wave(
        c=1.0,
        ic=lambda x, y: np.exp(-60.0 * ((x - 0.45) ** 2 + (y - 0.50) ** 2)),
        g=0.0,
    )
    solver = Solver(
        domain,
        pde,
        spatial_order=4,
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
pde = PDE.poisson(source=f_peak)
solver = Solver(domain, pde, spatial_order=4)

result = solver.solve_adaptive(
    max_levels=4,
    indicator="combined",
    dorfler_theta=0.45,
)
for step in result.adaptive_history:
    print(f"Level {step['level']}: N={step['num_nodes']}")
```

<figure class="mgfd-figure" markdown="block">
![Meshless h-adaptivity on Lake Pátzcuaro](../Patzcuaro/Patzcuaro_h_adaptivity.png)
<figcaption markdown="span">Dörfler $h$-adaptive refinement around an $\alpha = 80$ Gaussian peak on Lake Pátzcuaro, matching uniform second-order Scale 4 accuracy with 6.8x fewer nodes.</figcaption>
</figure>

Next: inspect the five self-contained scripts in [Runnable Examples](../examples/index.md) or review the [Mathematical Model](../guide/mathematical-model.md).
