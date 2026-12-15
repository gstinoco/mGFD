# Troubleshooting and FAQ

Practical answers to the questions and error messages users run into most often.

## General questions

### Do I need a mesh generator like Gmsh?

No. `mGFD` works directly from `(x, y, flag)` node coordinates. For rectangular or circular test domains, use `Cloud.unit_square()` or `Cloud.disk()`. For arbitrary shapes with interior holes, draw the boundary polygon in the [mGFD CloudGenerator](https://malla.umich.mx/CloudGenerator/) web app and call `Cloud.generate_natural()`.

### Should I use `spatial_order=2` or `spatial_order=4`?

Start with `spatial_order=4` whenever your cloud has at least ~150 nodes and a smooth solution. On the exact same nodes, fourth-order stencils cut errors by $10\times$ to $100{,}000\times$ and enable `BDF4` automatically on parabolic PDEs. Keep `spatial_order=2` for very coarse clouds (< 80 nodes) or explicit `symmetric=True` waves.

### When should I switch from `spsolve` to `NativeAMG` or CUDA?

Below ~10,000 nodes, CPU `spsolve` is usually fastest because SuperLU factorizes the sparse matrix once at $t = 0$. Above ~10,000 nodes, `linear_solver="amg"` lowers memory usage and beats `spsolve` on stationary elliptic problems, while `device="cuda"` with `linear_solver="amg"` accelerates large clouds and long transient simulations. Detailed hardware comparisons live in the [`mGFD-research` Scaling Studies](https://gstinoco.github.io/mGFD-research/results/studies/).

### How do I mix fixed values and insulated walls on different edges?

Pass a list of `Dirichlet` and `Neumann` rules to `Domain(cloud, [...])`, each with a `where=lambda x, y: ...` boolean selector. See [Boundary Conditions](../guide/boundary-conditions.md) for complete examples, including normal-aware Neumann callables `(x, y, nx, ny)`.

## Common errors and how to fix them

### `CloudShapeError: Point cloud 'p' must be a 2D numpy array with shape (m, 2) or (m, 3)`

Your input array has the wrong number of dimensions or columns. Make sure it has shape `(N, 3)` with columns `[x, y, flag]` (or `(N, 2)` when loading plain coordinates). If you have separate 1D vectors `x`, `y`, `flags`, combine them with `np.column_stack([x, y, flags])`.

### `OperatorFormatError: Operator must be a numpy array with at least 5 coefficients`

When building a custom `PDE(operator=...)`, supply 6 coefficients `[D, E, 2*A, B, 2*C, F]` (or 5 if $F = 0$), or 14/15 coefficients for a fourth-order operator like Biharmonic. Remember that `u_xx` and `u_yy` are multiplied by `2`. For standard equations, prefer `PDE.poisson()`, `PDE.heat()`, `PDE.wave()`, and `PDE.advection_diffusion()`.

### `ModuleNotFoundError: No module named 'cupy'`

You requested `device="cuda"`, which requires a CuPy wheel matched to your installed NVIDIA CUDA toolkit:

```bash
pip install cupy-cuda12x   # For CUDA 12.x
```

If your machine has no NVIDIA GPU, set `device="cpu"`.

### Matplotlib or PyVista crashes on a remote Linux server (`DISPLAY` error)

Headless servers and Docker containers have no graphical window manager. Export these two environment variables before running Python, and pass `show=False` to `result.plot()`:

```bash
export MPLBACKEND=Agg
export PYVISTA_OFF_SCREEN=true
python my_simulation.py
```

### My explicit parabolic simulation takes very small time steps

With `implicit=False` on `order=1` (Heat / Advection-Diffusion), explicit Euler must obey the 2D diffusive stability limit $\Delta t \le C \cdot h_{\min}^2 / (4\nu)$, which scales quadratically with spacing. Switch back to `implicit=True` (the default) to take much larger time steps stably.

### My iterative solver did not reach tight accuracy on a long wave simulation

On GPU or CPU iterative solves spanning thousands of wave steps, the default `tol=1e-10` can accumulate small per-step residuals over time. Lower `tol` (for example `tol=1e-11`) or switch to `linear_solver="spsolve"` when direct-solver precision is required.

### Oscillations appear in an advection-dominated problem (`nu << |v|`)

Enable operator-split upwinding on `Solver`:

```python
solver = Solver(domain, pde, spatial_order=4, upwind=True)
```

For stationary singular perturbation problems (`nu ~ 1e-5`), pairing `upwind=True` with `linear_solver="bicgstab", preconditioner="ilu"` on CPU converges in roughly 2 iterations.
