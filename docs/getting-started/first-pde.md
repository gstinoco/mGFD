# Your First PDE in 5 Minutes

This tutorial walks through a working simulation from scratch using built-in geometries. You do not need external files, a mesh generator, or prior knowledge of generalized finite differences.

## 1. Create a domain and solve Poisson

Suppose you want to find a steady temperature field $u(x, y)$ inside the square $[0, 1] \times [0, 1]$ governed by the Poisson equation:

$$\frac{\partial^2 u}{\partial x^2} + \frac{\partial^2 u}{\partial y^2} = -2\pi^2 \sin(\pi x)\sin(\pi y), \qquad u = 0 \text{ on the boundary.}$$

We know the exact solution is $u(x, y) = \sin(\pi x)\sin(\pi y)$, so we can measure the accuracy directly.

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

# Step 1: Create a point cloud on [0, 1] x [0, 1] (31 x 31 = 961 nodes)
cloud = Cloud.unit_square(n=31)                                      # (1)!

# Step 2: Set the temperature to 0 along the four edges
domain = Domain(cloud, Dirichlet(0.0))                               # (2)!

# Step 3: Define the Poisson equation with its heat source
u_exact = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)
f_source = lambda x, y: -2.0 * (np.pi**2) * u_exact(x, y)
pde = PDE.poisson(source=f_source)                                   # (3)!

# Step 4: Solve and check the error against the analytical solution
result = Solver(domain, pde, verbose=False).solve()                  # (4)!
metrics = result.error(u_exact)
print(f"O(h^2) RMSE = {metrics['rmse']:.2e} | max error = {metrics['max_abs']:.2e}")
```

1. `Cloud.unit_square(n=31)` generates a `(961, 3)` array where interior nodes carry `flag = 0` and perimeter nodes carry `flag = 1`.
2. `Dirichlet(0.0)` fixes $u = 0$ on every boundary node.
3. `PDE.poisson(...)` builds the stationary Laplacian operator $u_{xx} + u_{yy} = f(x, y)$ automatically.
4. `Solver(...).solve()` finds neighbors, assembles the sparse system, and returns a `SolverResult`.

On 961 nodes, this second-order run takes a fraction of a second and produces an RMSE of `1.91e-03`.

## 2. Jump to fourth-order accuracy in one argument

Pass `spatial_order=4` to `Solver` without changing the cloud, boundary, or equation:

```python
result_o4 = Solver(domain, pde, spatial_order=4, verbose=False).solve()
metrics_o4 = result_o4.error(u_exact)
print(f"O(h^4) RMSE = {metrics_o4['rmse']:.2e} | max error = {metrics_o4['max_abs']:.2e}")
```

On the exact same 961 points, the RMSE drops by `44x` (from `1.91e-03` down to `4.33e-05`). Because fourth-order error shrinks with $h^4$ instead of $h^2$, that gap grows quickly as you increase node density.

## 3. Switch to a curved shape with insulated walls

Real problems rarely live on squares with fixed values everywhere. Here is a circular disk (`Cloud.disk`) where the right half has a fixed value (`Dirichlet`) and the left half is insulated (`Neumann`, zero outward flux $\partial u / \partial \hat{n} = 0$):

```python
from mGFD import Neumann

disk = Cloud.disk(n_radial=14, radius=1.0, jitter=0.15, seed=7)      # (1)!

mixed_domain = Domain(
    disk,
    [
        Dirichlet(lambda x, y: 1.0 + 0.5 * y, where=lambda x, y: x >= 0.0),  # (2)!
        Neumann(0.0, where=lambda x, y: x < 0.0),                            # (3)!
    ],
)

pde_disk = PDE.poisson(source=-2.0)
disk_res = Solver(mixed_domain, pde_disk, spatial_order=4, verbose=False).solve()

print(f"Solved on {len(disk)} irregular disk nodes in {disk_res.compute_time:.3f} s")
# disk_res.plot(title="Poisson on a Disk with Mixed BCs")
```

1. `jitter=0.15` perturbs interior nodes so the cloud is genuinely unstructured.
2. Applies a prescribed value on boundary points with $x \ge 0$.
3. Enforces an insulated wall ($\partial u / \partial \hat{n} = 0$) on boundary points with $x < 0$.

## 4. Animate a time-dependent problem

To solve the heat equation $u_t = \nu \nabla^2 u$ over $t \in [0, 0.5]$, swap `PDE.poisson` for `PDE.heat` and pass `t_span` to `solve()`:

```python
heat_pde = PDE.heat(nu=0.1, ic=u_exact)
heat_res = Solver(domain, heat_pde, spatial_order=4, verbose=False).solve(t_span=(0.0, 0.5))

u_heat_exact = lambda x, y, t: np.exp(-0.2 * (np.pi**2) * t) * u_exact(x, y)
print("Heat final-time error:", heat_res.error(u_heat_exact))
print(f"Shape: {heat_res.solution.shape} ({heat_res.t_steps} time steps, dt={heat_res.dt:.4f})")
```

`Solver` picks a safe time step automatically from the point spacing and diffusivity, and switches to fourth-order `BDF4` time integration whenever `spatial_order=4`.

??? note "Under the hood: what mGFD did automatically in those four steps"
    1. **Balanced stars:** around every node, `mGFD` searches four directional quadrants (`find_neighbors_balanced`) so neighbors surround the point evenly, even with `jitter=0.15` or concave walls.
    2. **Direct Taylor stencils:** at each star, a small row-scaled Moore-Penrose SVD system produces local finite-difference coefficients with zero user-tuned shape parameters.
    3. **Ghost-node Neumann walls:** on the insulated half of the disk, `mGFD` estimates smooth outward unit normals and eliminates a virtual exterior ghost point algebraically, preserving fourth-order accuracy without enlarging the matrix.
    4. **Automatic `BDF4`:** on the fourth-order heat run, `time_scheme="auto"` upgrades Crank-Nicolson to fourth-order Backward Differentiation so temporal error matches the fourth-order spatial stencil.

## Where to go next

- Want the intuition behind point clouds, flags, and local stars? Continue to [Core Concepts](concepts.md).
- Ready to model a real coastline with islands? Jump to [Real Geometry (Lake Pátzcuaro)](quickstart.md).
- Need custom boundary rules or waves? Browse the [User Guide](../guide/boundary-conditions.md).
