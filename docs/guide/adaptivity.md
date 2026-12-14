# Adaptive Refinement

When a solution has a sharp peak, a hot spot, or a thin boundary layer, placing dense nodes across the whole domain wastes memory and runtime. `Solver.solve_adaptive()` automatically finds where the solution changes fastest and inserts new points strictly in those regions, without touching your boundary conditions or generating a mesh.

## Minimal adaptive example

Here is a Poisson problem with a narrow Gaussian peak centered at $(0.5, 0.5)$ starting from a coarse 441-node square:

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.unit_square(n=21)
alpha = 80.0
u_peak = lambda x, y: np.exp(-alpha * ((x - 0.5) ** 2 + (y - 0.5) ** 2))
f_peak = lambda x, y: (
    4.0 * alpha * (alpha * ((x - 0.5) ** 2 + (y - 0.5) ** 2) - 1.0) * u_peak(x, y)
)

domain = Domain(cloud, Dirichlet(u_peak))
pde = PDE.poisson(source=f_peak)
solver = Solver(domain, pde, spatial_order=4, verbose=False)

result = solver.solve_adaptive(
    max_levels=3,                    # (1)!
    indicator="combined",            # (2)!
    dorfler_theta=0.45,              # (3)!
    tol=1e-4,                        # (4)!
)

for step in result.adaptive_history:
    print(
        f"Level {step['level']}: N={step['num_nodes']} "
        f"(+{step['added_nodes']} nodes) | max indicator={step['max_indicator']:.2e}"
    )
print("Final error:", result.error(u_peak))
```

1. Maximum number of solve-mark-refine iterations beyond the initial coarse solve.
2. Error indicator used to rank which nodes need extra resolution.
3. Fraction of total squared error targeted for refinement at each level (between `0` and `1`).
4. Stops early if the maximum indicator drops below this threshold.

## Choosing an error indicator

| Indicator | What it detects | Best suited for |
| :--- | :--- | :--- |
| `"combined"` (default) | Scaled blend of gradient, curvature, and hierarchical residual | General problems when you are unsure where the error concentrates |
| `"gradient"` | Steep slopes $\|\nabla u\|$ | Shock-like fronts, sharp transitions, boundary layers |
| `"curvature"` | High second derivatives $\|\nabla^2 u\|$ | Peaks, valleys, point-like sources |
| `"residual"` | Difference between $O(h^4)$ and $O(h^2)$ local reconstructions | Smooth solutions where you want strict polynomial error estimation |

## Practical tuning tips

- Start with `dorfler_theta=0.4` to `0.5`. Larger values (like `0.7`) add more nodes per level and reach target accuracy in fewer iterations; smaller values (like `0.25`) produce tighter local clusters around narrow features.
- `result.p` holds the final refined point cloud coordinates, so `result.error(u_peak)`, `result.plot()`, and `result.export_vtk()` automatically use the refined cloud.
- On non-convex domains with interior islands, `solve_adaptive()` focuses new points strictly around steep features while preventing any inserted node from leaking outside shorelines or inside holes.

<figure class="mgfd-figure" markdown="block">
![Meshless h-adaptivity on Lake Pátzcuaro](../Patzcuaro/Patzcuaro_h_adaptivity.png)
<figcaption markdown="span">Four-level adaptive refinement clustering nodes strictly around an $\alpha = 80$ Gaussian peak on Lake Pátzcuaro while keeping all four interior islands open.</figcaption>
</figure>

??? note "Under the hood: Dörfler bulk marking, 2:1 gradation, and zero-leakage insertion"
    At each level, `Solver.solve_adaptive()` runs four stages:
    1. **Estimate (`compute_error_indicator`):** computes a nodal indicator $\eta_i$ across interior nodes.
    2. **Mark (Dörfler bulk criterion):** sorts nodes by decreasing $\eta_i$ and marks the smallest subset $\mathcal{M}$ capturing $\sum_{i \in \mathcal{M}} \eta_i^2 \ge \theta \sum_i \eta_i^2$, followed by a 2:1 local gradation pass so adjacent node spacings never jump abruptly.
    3. **Insert (`refine_cloud`):** around each marked node, places candidate interior points at the largest empty angular-sector centroids.
    4. **Certify containment:** screens every candidate against local boundary spacing ratios and outward-normal half-planes so no inserted node can ever escape a concave coastline or enter an interior island.

Next step: scale large clouds with `NativeAMG` and NVIDIA GPUs in [Solvers and GPU](solvers-and-gpu.md).
