# Core Concepts

This page explains the four ideas behind `mGFD` in plain language. You can read it in five minutes before digging into the specialized guides.

## Why solve PDEs without a mesh?

Classic finite element and finite volume tools require dividing a 2D shape into non-overlapping triangles or quadrilaterals. On simple rectangles that takes milliseconds. On a natural coastline with peninsulas, narrow inlets, and four interior islands, building a valid mesh with good triangle angles can take hours of manual cleanup, and refining one region forces re-triangulating neighboring elements.

`mGFD` skips polygonal connectivity. It stores only a list of 2D node coordinates `(x, y)` and a label telling whether each point lies inside the domain or on a boundary. To estimate derivatives at a point $p_i$, the solver looks up its closest neighbors in four compass quadrants and writes a local finite-difference formula directly on that small star. Adding points around a sharp feature only inserts new `(x, y)` rows.

```mermaid
flowchart LR
    subgraph Mesh["Traditional Mesh Workflow"]
        M1["Boundary Polygon"] --> M2["Triangulation &amp; Cleanup"]
        M2 --> M3["Element Quality Checks"]
        M3 --> M4["PDE Assembly"]
    end
    subgraph CloudFlow["mGFD Meshless Workflow"]
        C1["Boundary Polygon"] --> C2["Scattered Points (x, y, flag)"]
        C2 --> C3["Local Neighbor Stars"]
        C3 --> C4["PDE Assembly"]
    end
```

## Point clouds and node flags

Every cloud in `mGFD` is stored internally as an `(N, 3)` NumPy array with columns `[x, y, flag]`. That single integer flag tells the solver how to treat each node:

| Flag | Meaning | Role during a solve |
| :---: | :--- | :--- |
| `0` | Interior node | Satisfies the PDE using a local star of neighboring nodes |
| `1` | Outer boundary node | Enforces a `Dirichlet` value or `Neumann` normal flux |
| `2` | Interior island / hole boundary | Treated as a boundary with its own separate outward normal loop |

You can inspect these groups at any time using `cloud.x`, `cloud.y`, `cloud.flags`, `cloud.interior_mask`, `cloud.boundary_mask`, and `len(cloud)`.

## The four objects in `mGFD.oop`

Every high-level script separates geometry, boundary physics, equation, and numerical settings into four small objects. Keeping them separate means you can swap a square for a lake, change a boundary from fixed to insulated, or move from CPU to GPU by editing one line.

```mermaid
flowchart TD
    CL["Cloud<br/>Where are the points?"] --> DM["Domain<br/>What happens on the walls?"]
    BC["Dirichlet / Neumann<br/>Boundary conditions"] --> DM
    DM --> SV["Solver<br/>How should we solve it?"]
    PD["PDE<br/>Which physics equation?"] --> SV
    SV --> RS["SolverResult<br/>Solution, error, plots, exports"]
```

| Object | Question it answers | Common constructors |
| :--- | :--- | :--- |
| `Cloud` | Where are the nodes? | `Cloud.unit_square()`, `Cloud.disk()`, `Cloud.from_file()`, `Cloud.generate_natural()` |
| `Domain` | What happens on the boundary? | `Domain(cloud, Dirichlet(...))`, `Domain(cloud, [Dirichlet(...), Neumann(...)])` |
| `PDE` | Which equation governs the interior? | `PDE.poisson()`, `PDE.heat()`, `PDE.wave()`, `PDE.advection_diffusion()`, `PDE(operator=...)` |
| `Solver` | How accurate and how fast? | `Solver(domain, pde, spatial_order=4, linear_solver="amg", device="cpu")` |

## Choosing `spatial_order=2` vs `spatial_order=4`

`mGFD` provides two spatial accuracy levels on the same point cloud. With `spatial_order=2` (default), each star uses 15 neighbors and reproduces quadratic polynomials (with cubic error cancellation on smooth interior stars), making it fast for quick prototypes or very coarse clouds. Switching to `spatial_order=4` uses 25 neighbors per star to reproduce quartic polynomials, cutting errors by $10\times$ to $100{,}000\times$ on smooth solutions over the exact same nodes and automatically pairing with fourth-order `BDF4` time stepping on parabolic PDEs.

For most production studies on clouds with a few hundred points or more, `spatial_order=4` delivers far higher accuracy per second of compute time than refining a second-order cloud.

## Stationary vs transient equations

The integer `pde.order` tells `Solver` how time enters the equation:

| `pde.order` | Physical class | Equation form | How you run it |
| :---: | :--- | :--- | :--- |
| `0` | Stationary (steady state) | $L u = f(x, y)$ | `solver.solve()` |
| `1` | Parabolic / transport (heat, diffusion) | $u_t = L u + f(x, y, t)$ | `solver.solve(t_span=(0.0, 1.0))` |
| `2` | Hyperbolic (waves, vibrations) | $u_{tt} + \eta u_t = L u + f(x, y, t)$ | `solver.solve(t_span=(0.0, 1.0))` |

When `t_span` is passed without an explicit `dt`, `Solver` estimates a safe time step automatically using the `cfl` parameter and the cloud's local node spacing.

??? note "Under the hood: local stars, scale invariance, and stability guards"
    1. **Quadrant-balanced stars:** near concave corners or narrow bays, pure nearest-neighbor search often picks points only on one side. `find_neighbors_balanced` selects neighbors round-robin across four Cartesian quadrants around $p_i$ until angular conditioning satisfies $\kappa(M M^T) < 100$.
    2. **Scale-invariant Taylor systems:** before calling the Moore-Penrose SVD pseudoinverse, local offsets are divided by the star radius $r_{\max}$. That makes the stencils identical whether your domain is $10^{-4}\text{ m}$ wide or $10^{5}\text{ m}$ wide.
    3. **Row-level stability guards:** if a fourth-order star near a very sharp shoreline spike produces oscillating coefficients (a high Lebesgue ratio $\Lambda_i$), `mGFD` steps only that single row down to order 3 or order 2 while keeping fourth-order accuracy across the interior.

Next step: apply these four building blocks to a real basin with four islands in [Real Geometry (Lake Pátzcuaro)](quickstart.md).
