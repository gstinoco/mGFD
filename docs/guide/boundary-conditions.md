# Boundary Conditions

A PDE needs rules along the edges of the domain (and around any interior islands). `mGFD` wraps those rules in `Dirichlet` and `Neumann` objects and binds them to your point cloud inside a `Domain`.

## Dirichlet vs Neumann in plain words

| Condition | Class | Physical meaning | Mathematical form |
| :--- | :--- | :--- | :--- |
| Fixed value | `Dirichlet(value)` | The field is held at a known value (fixed temperature, clamped membrane) | $u = g_D$ |
| Prescribed flux | `Neumann(value)` | Flow crossing the wall is prescribed (`0.0` = insulated or reflecting wall) | $\dfrac{\partial u}{\partial \hat{n}} = g_N$ |

Both classes accept a constant number (`0.0`), a Python function (`lambda x, y: ...`), or a NumPy array / Pandas table.

## Applying one condition to the whole boundary

Pass a single `Dirichlet` or `Neumann` object directly to `Domain`:

=== "Constant value"

    ```python
    from mGFD import Cloud, Dirichlet, Domain

    cloud = Cloud.unit_square(n=25)
    domain = Domain(cloud, Dirichlet(0.0))
    ```

=== "Spatially varying function"

    ```python
    import numpy as np
    from mGFD import Cloud, Dirichlet, Domain

    cloud = Cloud.unit_square(n=25)
    domain = Domain(cloud, Dirichlet(lambda x, y: np.sin(np.pi * x) + y))
    ```

=== "Time-varying boundary"

    ```python
    import numpy as np
    from mGFD import Cloud, Dirichlet, Domain

    cloud = Cloud.unit_square(n=25)
    domain = Domain(
        cloud,
        Dirichlet(lambda x, y, t: np.exp(-0.5 * t) * np.sin(np.pi * x)),
    )
    ```

## Mixing Dirichlet and Neumann with `where=`

Most engineering problems mix boundary types on different parts of the perimeter: for instance, heating one wall while insulating the other three. Pass a list of rules to `Domain`, and give each rule a boolean selector `where(x, y)`:

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, Neumann, PDE, Solver

cloud = Cloud.unit_square(n=31)

domain = Domain(
    cloud,
    [
        Dirichlet(100.0, where=lambda x, y: x <= 1e-12),   # Hot left wall (u = 100)
        Dirichlet(20.0, where=lambda x, y: x >= 1.0 - 1e-12),  # Cool right wall (u = 20)
        Neumann(0.0, where=lambda x, y: (y <= 1e-12) | (y >= 1.0 - 1e-12)),  # Insulated top & bottom
    ],
)

result = Solver(domain, PDE.poisson(source=0.0), spatial_order=4, verbose=False).solve()
print(f"Temperature range: {result.solution.min():.1f} to {result.solution.max():.1f}")
```

!!! note "Rule precedence on shared corners"
    `Domain` evaluates boundary rules in the order you list them. If a corner point matches two `where=` selectors, the later rule in the list wins. Put your base condition first and any local overrides after it.

## Normal-aware Neumann functions

When testing against an analytical solution $u(x, y)$ on a curved boundary (such as a disk or a lake), the outward normal derivative is $\nabla u \cdot \hat{n} = u_x n_x + u_y n_y$. If your `Neumann` function accepts **4 arguments** `(x, y, nx, ny)` (or **5 arguments** `(x, y, t, nx, ny)` for transient problems), `mGFD` computes the outward unit normals automatically and passes `nx` and `ny` into your function:

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, Neumann, PDE, Solver

disk = Cloud.disk(n_radial=14, radius=1.0, jitter=0.10, seed=3)
u_exact = lambda x, y: np.exp(0.5 * x) * np.cos(0.5 * y)

def exact_flux(x, y, nx, ny):
    ux = 0.5 * np.exp(0.5 * x) * np.cos(0.5 * y)
    uy = -0.5 * np.exp(0.5 * x) * np.sin(0.5 * y)
    return ux * nx + uy * ny

domain = Domain(
    disk,
    [
        Dirichlet(u_exact, where=lambda x, y: x <= 0.0),
        Neumann(exact_flux, where=lambda x, y: x > 0.0),
    ],
)

res = Solver(domain, PDE.poisson(source=0.0), spatial_order=4, verbose=False).solve()
print("Mixed Neumann error on curved disk:", res.error(u_exact))
```

## Pure-Neumann stationary problems

In a stationary elliptic problem where every single wall is Neumann (no Dirichlet node anywhere), adding any constant $C$ to $u$ leaves both $\nabla^2 u$ and $\partial u / \partial \hat{n}$ unchanged. `mGFD` detects this case automatically and pins one reference node ($u(p_0) = 0$) so the linear system has a unique solution without extra setup.

??? note "Under the hood: outward normals and ghost-node Neumann elimination"
    1. **Outward unit normals (`estimate_cloud_normals`):** outer contours (`flag = 1`) and island contours (`flag = 2`) use separate KD-trees. On smooth boundary segments, local quadratic curve fitting yields $O(h^2)$ tangents; on sharp corners and narrow peninsulas, `mGFD` switches to the geometric angle bisector and orients each normal outward using the nearest interior node.
    2. **Parameter-free ghost-node elimination (`apply_ghost_neumann`):** for every Neumann node $p_i$ on a diffusive or wave PDE, `mGFD` places a virtual exterior ghost point $p_i^* = p_i + h_i \hat{n}_i$, builds the local Taylor SVD stencils for both the PDE operator $L u(p_i)$ and the normal flux $\partial u / \partial \hat{n}(p_i)$, and eliminates $u_*$ algebraically. The sparse matrix remains $m \times m$ with zero extra unknowns, and curved walls keep high-order accuracy. Only on rare sharp tips that violate Gershgorin dominance does an individual row fall back to a directional flux stencil.

Next step: learn how to write standard and custom equations in [Defining PDEs](defining-pdes.md).
