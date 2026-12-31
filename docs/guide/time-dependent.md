# Time-Dependent Problems

Whenever your PDE evolves in time (`order=1` for heat and transport, or `order=2` for waves), call `solver.solve(t_span=(t_start, t_end))`. `mGFD` chooses a safe time step automatically, builds a single time-invariant sparse matrix once at $t_0$, and returns the full space-time trajectory in `result.solution` with shape `(num_nodes, t_steps)`.

## Parabolic problems (`order=1`: heat and transport)

For diffusion and advection-diffusion equations, the defaults handle both accuracy and stability automatically:

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.unit_square(n=25)
u_exact = lambda x, y, t: np.exp(-0.2 * (np.pi**2) * t) * np.sin(np.pi * x) * np.sin(np.pi * y)

domain = Domain(cloud, Dirichlet(u_exact))
pde = PDE.heat(nu=0.1, ic=lambda x, y: u_exact(x, y, 0.0))

solver = Solver(
    domain,
    pde,
    spatial_order=4,     # time_scheme="auto" picks 4th-order BDF4
    cfl=0.8,
    verbose=False,
)
result = solver.solve(t_span=(0.0, 0.5))

print("Final-time error:", result.error(u_exact))
print("Full history error:", result.error(u_exact, final_only=False))
```

### Selecting a parabolic time scheme (`time_scheme`)

| `time_scheme` | Method | When to use |
| :--- | :--- | :--- |
| `"auto"` (default) | Crank-Nicolson at `O(h^2)`, `BDF4` at `O(h^4)` | Recommended default for almost every run |
| `"theta"` | Implicit $\theta$-method (controlled by `lam`, default `0.5`) | Set `lam=1.0` for Backward Euler when strong temporal damping is wanted |
| `"bdf2"`, `"bdf3"`, `"bdf4"` | 2nd- to 4th-order Backward Differentiation | Explicit control over temporal order |

You can also run explicit forward Euler with `implicit=False`. When `dt=None`, `estimate_cfl_dt` computes a spacing-based estimate (flooring the interior spacing at $0.25\,h_{\text{avg}}$ in `temporal/cfl.py`). On homogeneous Dirichlet problems, actual stability depends on the spectrum of $I + \Delta t K$ on active nodes, so this spacing estimate gives no general guarantee on irregular stars.

## Hyperbolic waves (`order=2`: acoustic and elastic waves)

Second-order wave equations require both an initial displacement `ic` and an initial velocity `g` (default `0.0`):

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.disk(n_radial=14, radius=1.0, jitter=0.12, seed=5)
ic = lambda x, y: np.exp(-25.0 * (x**2 + y**2))

domain = Domain(cloud, Dirichlet(0.0))
pde = PDE.wave(c=1.0, ic=ic, g=0.0, damping=0.0)

solver = Solver(
    domain,
    pde,
    spatial_order=4,     # Uses trapezoidal Newmark + 3rd-order resolvent filter F3
    cfl=0.5,
    verbose=False,
)
result = solver.solve(t_span=(0.0, 1.0))
print(f"Ran {result.t_steps} steps (dt = {result.dt:.5f}) in {result.compute_time:.3f} s")
```

### Controlling wave stability and dissipation

By default (`symmetric=False`, `wave_filter=True`, `lam=0.25`), `mGFD` runs energy-conserving trapezoidal Newmark-$\beta$ paired with a parameter-free third-order real resolvent velocity filter $F_3$. This keeps both `spatial_order=2` and `spatial_order=4` waves (with Dirichlet or mixed Neumann walls) stable over thousands of time steps on irregular clouds without clipping stencil accuracy.

| Option | Effect | When to change it |
| :--- | :--- | :--- |
| `wave_filter=True` (default) | Damps only grid-scale asymmetric noise while keeping smooth waves accurate to $O(h^5)$ | Leave `True` for general irregular clouds at `O(h^2)` and `O(h^4)` |
| `symmetric=True` | Forces a strictly symmetric interior matrix $K_{\Omega\Omega} = K_{\Omega\Omega}^T \le 0$ at `spatial_order=2` | Only when strict discrete matrix symmetry is required (`wave_filter` turns off automatically) |
| `damping=eta` on `PDE.wave` | Adds physical velocity damping $+\eta u_t$ | Modeling friction or absorbing media |
| `alpha` on `PDE.wave` | Hilber-Hughes-Taylor dissipation ($\alpha \in [-0.333, 0.0]$, default `0.0`) | Adding mild high-frequency time-integrator damping |

## Setting `dt` manually vs automatic `cfl`

If you pass `dt` directly to `solver.solve(t_span=(0.0, 1.0), dt=0.01)`, `mGFD` keeps both endpoints of `t_span` by rounding the interval count to `n_intervals = max(1, round((t_end - t_start) / dt))` and integrating with the uniform spacing `(t_end - t_start) / n_intervals`. For steps that divide the duration evenly, the spacing equals the requested value; otherwise `SolverResult.dt` reports the actual spacing used and `SolverResult.cfl` scales linearly to match it. When `dt=None` (default), `estimate_cfl_dt` computes a spacing-aware increment automatically from `cfl`:

- Smaller `cfl` (such as `0.25` to `0.5`) buys finer temporal resolution at the price of extra steps.
- Larger `cfl` (such as `0.8` to `1.5`) runs faster on implicit parabolic PDEs. Crank-Nicolson ($\theta = 0.5$) and backward Euler ($\theta = 1.0$) are $A$-stable for dissipative operators, while `BDF4` has a stability sector of about $73.35^\circ$ (Hairer and Wanner, Section V.2), so moderate step sizes remain advisable for advection-dominated problems.

??? note "Under the hood: auto-BDF4 startup and the F3 resolvent velocity filter"
    1. **Auto-BDF4 startup:** because `BDF4` needs four time levels, `mGFD` bootstraps the first three steps using substepped Crank-Nicolson ($n_{\text{sub}} = 4$ and $8$) with Lagrange-interpolated boundary and source data, combined by Richardson extrapolation $(4 u_{\text{fine}} - u_{\text{coarse}}) / 3$ to achieve fourth-order starting accuracy. It then marches the rest of the horizon with a single pre-factorized matrix $I - \frac{12}{25}\Delta t \, K$.
    2. **Why raw $k$-NN waves grow without filtering:** unstructured neighbor graphs contain ~20% one-way edges, so $K \ne K^T$. Even when $\max \operatorname{Re}(\lambda) < 0$, high-frequency grid modes appear as complex conjugate pairs $\lambda = -\mu \pm i\omega$ with positive semi-discrete growth rate $\operatorname{Re}(\sqrt{\lambda}) \approx |\omega| / (2\sqrt{\mu}) \propto c/h > 0$.
    3. **Third-order real resolvent filter $F_3$:** applying $F_3(\mathbf{v}) = 3 R \mathbf{v} - 3 R^2 \mathbf{v} + R^3 \mathbf{v}$ with $R = (I - \tau_f K)^{-1}$ and $\tau_f = h_{\text{avg}}^2 / c^2$ gives modal response $F_3(\lambda) = 1 + (\tau_f \lambda)^3 / (1 - \tau_f \lambda)^3 = 1 - O((k h_{\text{avg}})^6)$ per step. Physical waves accumulate only $O(h^5)$ global filter error (below $O(h^2)$ and $O(h^4)$), while grid modes decay at rate $O(c/h)$. On GPU, $I - \tau_f K$ has $O(1)$ conditioning independent of $N$ and needs no second AMG hierarchy.

Next step: focus extra nodes only where your solution changes sharply in [Adaptive Refinement](adaptivity.md).

## Linear solver behavior on transient runs

For stationary solves (`order=0`), `spsolve` verifies finiteness plus a pinned residual threshold of $\max(10^3\,\text{tol}, 10^{-6})$ and computes both `residual` and `reduced_residual`. On transient CPU solves (`order=1` or `2`), `spsolve` reuses one LU factorization per distinct system matrix (one for $\theta$, three for `BDF4` with its Richardson startup, and two on small wave clouds using a direct CPU filter) and checks finiteness only (`reduced_residual=None`). Paths routed through `LinearSystemSolver` report `reduced_residual` from the last main solve; both transient CPU `spsolve` and the full-system CUDA Jacobi-`bicgstab` fallback (selected automatically when requesting `linear_solver="spsolve"` with `preconditioner="none"` on transient CUDA runs) leave `reduced_residual=None`. Explicit runs (`implicit=False`) perform no linear solves (`effective_linear_solver=None`, `effective_preconditioner=None`) and return `converged=True` solely when every sample in the computed history is finite (without bounding temporal discretization error).
