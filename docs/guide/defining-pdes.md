# Defining PDEs

The `PDE` class describes the differential equation you want to solve inside the domain. For the four most common physical equations, use the built-in named constructors; for anything else, pass the general coefficient vector directly.

## Standard equations (one-line constructors)

| Constructor | Physical equation | Time order | Typical uses |
| :--- | :--- | :---: | :--- |
| `PDE.poisson(source=f)` | $u_{xx} + u_{yy} = f(x, y)$ | `0` | Steady heat, electrostatics, pressure fields |
| `PDE.heat(nu=..., ic=..., source=...)` | $u_t = \nu (u_{xx} + u_{yy}) + f$ | `1` | Diffusion, cooling, chemical spreading |
| `PDE.wave(c=..., ic=..., g=..., damping=...)` | $u_{tt} + \eta u_t = c^2 (u_{xx} + u_{yy}) + f$ | `2` | Acoustic waves, vibrating membranes, ripples |
| `PDE.advection_diffusion(vx=..., vy=..., nu=..., reaction=...)` | $u_t = \nu \nabla^2 u - v_x u_x - v_y u_y + \sigma u + f$ | `1` (or `0`) | Pollutant plumes, fluid transport, steady layers |

```python
import numpy as np
from mGFD import PDE

u0 = lambda x, y: np.exp(-40.0 * ((x - 0.5) ** 2 + (y - 0.5) ** 2))

pde_poisson = PDE.poisson(source=lambda x, y: -2.0 * np.ones_like(x))
pde_heat = PDE.heat(nu=0.05, ic=u0)
pde_wave = PDE.wave(c=1.0, ic=u0, g=0.0, damping=0.0)
pde_transport = PDE.advection_diffusion(vx=1.0, vy=0.4, nu=0.02, reaction=-0.1, ic=u0)
```

Every `source`, `ic` (initial state $u(x, y, t_0)$), and `g` (initial velocity $u_t(x, y, t_0)$) accepts a constant number, a Python function `(x, y)` or `(x, y, t)`, or a nodal NumPy array.

## Writing a custom linear PDE

If your equation has anisotropic diffusion ($A \ne C$), a mixed derivative ($B u_{xy}$), or custom reaction terms, write it in the general linear form:

$$L u = A u_{xx} + B u_{xy} + C u_{yy} + D u_x + E u_y + F_{\text{react}} u,$$

and pass the 6-element operator list **`[D, E, 2*A, B, 2*C, F_react]`** to `PDE(operator=..., order=...)`.

!!! warning "Notice the factor of 2 on $u_{xx}$ and $u_{yy}$"
    In Taylor's expansion, the second-derivative terms carry a factor of $1/2$ ($\frac{1}{2}\Delta x^2 u_{xx}$ and $\frac{1}{2}\Delta y^2 u_{yy}$), so the operator vector multiplies $A$ and $C$ by `2`, while $B$ stays multiplied by `1`. For example, the standard Laplacian $u_{xx} + u_{yy}$ is `[0, 0, 2, 0, 2, 0]`.

Here is an anisotropic advection-reaction-diffusion equation $u_t = 0.2 u_{xx} + 0.1 u_{xy} + 0.08 u_{yy} - 0.6 u_x - 0.3 u_y - 0.5 u$:

```python
from mGFD import PDE

A, B, C = 0.2, 0.1, 0.08
D, E, F_react = -0.6, -0.3, -0.5

custom_pde = PDE(
    operator=[D, E, 2.0 * A, B, 2.0 * C, F_react],
    ic=lambda x, y: np.exp(-30.0 * ((x - 0.4) ** 2 + (y - 0.5) ** 2)),
    order=1,
)
```

## Handling strong advection (`upwind=True`)

When transport velocity $(v_x, v_y)$ is much larger than diffusion $\nu$ (high Péclet number, such as `nu=1e-5` with `vx=1.0`), centered stencils can produce ripples near steep fronts. Pass `upwind=True` to `Solver`:

```python
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.unit_square(n=31)
domain = Domain(cloud, Dirichlet(0.0))
pde = PDE.advection_diffusion(vx=1.0, vy=0.5, nu=1e-4, source=1.0, order=0)

result = Solver(domain, pde, spatial_order=4, upwind=True, verbose=False).solve()
```

`mGFD` keeps the diffusive term on an omnidirectional balanced star while moving only the advective gradient onto upstream neighbors.

??? note "Under the hood: operator-split upwinding and 14/15-term Biharmonic operators"
    1. **Operator-split upwinding (`assemble_operator_matrix`):** instead of placing the entire operator on one-sided upstream nodes (which degrades diffusion accuracy), `mGFD` splits $L u = (A u_{xx} + B u_{xy} + C u_{yy} + F u) + (D u_x + E u_y)$. Diffusion and reaction assemble on balanced stars, advection assembles on the upstream half-plane $\vec{v} \cdot (\Delta x, \Delta y) \le 0$, and both sparse matrices add together cleanly at both `spatial_order=2` and `spatial_order=4`.
    2. **Direct fourth-order operators (14 or 15 entries):** with `spatial_order=4`, the local Taylor basis includes fourth derivatives ($u_{xxxx}, u_{xxxy}, u_{xxyy}, u_{xyyy}, u_{yyyy}$). You can pass a 14-term or 15-term vector directly to `PDE(operator=..., order=0)` to assemble operators such as the Biharmonic equation $\nabla^4 u + \sigma u = u_{xxxx} + 2 u_{xxyy} + u_{yyyy} + \sigma u$ without introducing auxiliary variables:
       ```python
       # 15-term Biharmonic operator: [Dx, Dy, Dxx, Dxy, Dyy, Dxxx, Dxxy, Dxyy, Dyyy, Dxxxx, Dxxxy, Dxxyy, Dxyyy, Dyyyy, F_react]
       # Factorial weights: 4! = 24 for u_xxxx and u_yyyy; 2!*2! = 4 for u_xxyy -> 2 * 4 = 8
       L_biharmonic = [0, 0, 0, 0, 0, 0, 0, 0, 0, 24.0, 0, 8.0, 0, 24.0, 3.0]
       ```

Next step: control time steps, parabolic `BDF4`, and wave propagation in [Time-Dependent Problems](time-dependent.md).
