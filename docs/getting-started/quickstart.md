# Real Geometry: Lake Pátzcuaro

This walkthrough follows a complete simulation on **Lake Pátzcuaro**, a non-convex Mexican basin containing four interior islands. You will move from geographic boundary contours to a generated point cloud, stationary and transient PDE solutions, and local adaptive refinement.

## 1. Trace contours and generate the point cloud

To turn any real shape (a map, microscopy image, or CAD silhouette) into a point cloud, trace the outer shoreline and interior island loops as closed polygons in CSV or GeoJSON format.

!!! tip "Trace shapes visually with mGFD CloudGenerator"
    You can draw outer boundaries and interior holes directly over satellite imagery or custom sketches in the [mGFD CloudGenerator](https://malla.umich.mx/CloudGenerator/) web application, then export a CSV contour file ready for `Cloud.generate_natural()` or `mgfd-cloud generate`.

<figure class="mgfd-figure" markdown="block">
<div class="mgfd-figure-grid" markdown="span">
![Lake Pátzcuaro satellite view](../Patzcuaro/Patzcuaro.png)
![Lake Pátzcuaro boundary contours](../Patzcuaro/Patzcuaro_contours.png)
![Lake Pátzcuaro point cloud with four islands](../Patzcuaro/Patzcuaro_cloud.png)
</div>
<figcaption markdown="span">Satellite silhouette, extracted boundary polygons, and natural Poisson-disk point cloud on Lake Pátzcuaro (four interior islands preserved).</figcaption>
</figure>

Once you have a contour file (you can download [`Patzcuaro_contours.csv`](https://raw.githubusercontent.com/gstinoco/mGFD-research/main/data/Patzcuaro/Patzcuaro_contours.csv) directly from [mGFD-research](https://github.com/gstinoco/mGFD-research)), generate an organic Poisson-disk point cloud in one call:

```python
from mGFD import Cloud

cloud = Cloud.generate_natural(
    csv_contour="Patzcuaro_contours.csv",
    output_csv="Patzcuaro_cloud.csv",
    cloud_size=0.014,
    save=True,
)
```

You can also reload any saved cloud later with `Cloud.from_file()`:

```python
cloud = Cloud.from_file("Patzcuaro_cloud.csv")
print(
    f"Loaded {len(cloud)} nodes "
    f"({int(cloud.interior_mask.sum())} interior, {int(cloud.boundary_mask.sum())} boundary)"
)
```

## 2. Stationary Poisson at fourth order with `NativeAMG`

Solve $\nabla^2 u = 10 e^{2x+y}$ with exact boundary values $u(x, y) = 2 e^{2x+y}$ on the outer shore and all four islands:

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.from_file("Patzcuaro_cloud.csv")
u_exact = lambda x, y: 2.0 * np.exp(2.0 * x + y)

domain = Domain(cloud, Dirichlet(u_exact))
pde = PDE.poisson(source=lambda x, y: 10.0 * np.exp(2.0 * x + y))

solver = Solver(
    domain,
    pde,
    spatial_order=4,
    linear_solver="amg",                                             # (1)!
    device="cpu",                                                    # (2)!
)
result = solver.solve()

print(result.error(u_exact), "| iterations:", result.iterations)
result.plot(save=True, filename="Poisson_Approximation")
```

1. Uses the built-in `NativeAMG` multigrid solver, which scales cleanly to tens of thousands of nodes.
2. Switch to `device="cuda"` on an NVIDIA GPU with CuPy installed; no other line changes.

On this 1,694-node Lake Pátzcuaro cloud, `NativeAMG` converges in 15 iterations with `RMSE = 1.28e-07`.

## 3. Transient heat and wave simulations

The exact same `cloud` runs time-dependent diffusion (`order=1`) or wave propagation (`order=2`):

=== "Heat equation (`order=1`)"

    ```python
    from mGFD import Dirichlet, Domain, PDE, Solver

    domain = Domain(
        cloud,
        Dirichlet(lambda x, y, t: np.exp(-0.5 * t) * np.sin(np.pi * x) * np.sin(np.pi * y)),
    )
    pde = PDE.heat(
        nu=0.1,
        ic=lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y),
    )
    solver = Solver(
        domain,
        pde,
        spatial_order=4,     # Auto-selects 4th-order BDF4 time integration
        linear_solver="amg",
        cfl=0.8,
    )
    heat_res = solver.solve(t_span=(0.0, 1.0))
    ```

=== "Wave equation (`order=2`)"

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
        spatial_order=4,     # Uses Newmark-beta + 3rd-order resolvent filter F3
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
<figcaption markdown="span">Boundary-aware 3D visualizations on Lake Pátzcuaro: stationary Poisson field, transient Heat diffusion, and transient Wave propagation preserving all four islands.</figcaption>
</figure>

## 4. Concentrate nodes around a localized peak

When a solution varies sharply in only one small area, refining the whole basin uniformly wastes memory and compute time. `Solver.solve_adaptive()` automatically locates the steep region and adds points only where needed, without crossing coastlines or leaking inside islands:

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
    print(f"Level {step['level']}: N={step['num_nodes']} (+{step['added_nodes']})")
```

<figure class="mgfd-figure" markdown="block">
![Meshless h-adaptivity on Lake Pátzcuaro](../Patzcuaro/Patzcuaro_h_adaptivity.png)
<figcaption markdown="span">Four-level adaptive node refinement around an $\alpha = 80$ Gaussian peak on Lake Pátzcuaro, concentrating points near the peak while keeping all four interior islands open.</figcaption>
</figure>

??? note "Under the hood: why islands stay open in both plots and adaptivity"
    1. **Separate boundary loops:** `mGFD` tracks outer shoreline nodes (`flag = 1`) and island shoreline nodes (`flag = 2`) in independent KD-trees for outward normals and geometric containment checks.
    2. **Zero-leakage insertion:** every candidate node generated during `solve_adaptive()` is checked against nearby boundary spacings and outward normal half-planes so no node ever lands outside the lake or inside an island.
    3. **Boundary-aware plotting:** `get_valid_triangulation()` strips triangles that bridge concave bays or cover island holes before handing the surface to Matplotlib or ParaView.

Next step: browse the five self-contained scripts in [Runnable Examples](../examples/index.md) or jump into the task-focused [User Guide](../guide/cloud-generation.md).
