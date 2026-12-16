# Solvers and GPU Acceleration

`mGFD` separates the physics (point cloud, boundary rules, PDE) from the linear algebra engine. The exact same script runs with direct sparse LU (`spsolve`), iterative Krylov solvers (`cg`, `bicgstab`, `gmres`), built-in Algebraic Multigrid (`NativeAMG`), optional `PyAMG`, or NVIDIA CUDA GPU execution by changing one or two arguments on `Solver`.

## Which solver should I choose?

Use this quick decision path when setting up a simulation:

```mermaid
flowchart TD
    Q1{"How many nodes?"} -->|"< 10,000 nodes"| S1["CPU spsolve (default)<br/>Fast, exact, zero setup"]
    Q1 -->|">= 10,000 nodes"| Q2{"Have an NVIDIA GPU<br/>with CuPy?"}
    Q2 -->|"Yes"| Q3{"Advection-dominated<br/>(D << 1)?"}
    Q3 -->|"No"| S2["device='cuda', linear_solver='amg'<br/>Fastest on large clouds and long transients"]
    Q3 -->|"Yes"| S3["CPU bicgstab + ilu<br/>(converges in a few iterations)"]
    Q2 -->|"No (CPU only)"| Q4{"Stationary elliptic or<br/>advection-dominated?"}
    Q4 -->|"Elliptic (Poisson / Neumann)"| S4["CPU linear_solver='amg'<br/>Lower memory and faster than spsolve"]
    Q4 -->|"Advection-dominated"| S3
    Q4 -->|"Short/medium transient"| S1
```

### Practical recipes by PDE class

| PDE class | Best CPU setup | Best CUDA GPU setup |
| :--- | :--- | :--- |
| Stationary Poisson / mixed Neumann | `linear_solver="amg"` | `device="cuda", linear_solver="amg"` |
| Transient Heat / Advection-Diffusion | `spsolve` (small $N$) or `amg` (large $N$) | `device="cuda", linear_solver="amg"` |
| Transient Wave ($O(h^2)$ or $O(h^4)$) | `spsolve` (strictest accuracy) or `amg` | `device="cuda", linear_solver="amg"` |
| Advection-dominated `Perturbation` ($D \ll 1$) | `linear_solver="bicgstab", preconditioner="ilu"` | CPU `bicgstab` + `ilu` or `spsolve` |

## Switching between CPU and CUDA GPU

Pass `linear_solver`, `preconditioner`, `tol`, and `device` directly to `Solver`:

=== "CPU Direct (`spsolve`)"

    ```python
    from mGFD import Solver

    solver = Solver(
        domain,
        pde,
        spatial_order=4,
        linear_solver="spsolve",
        device="cpu",
    )
    result = solver.solve()
    ```

=== "CPU `NativeAMG`"

    ```python
    from mGFD import Solver

    solver = Solver(
        domain,
        pde,
        spatial_order=4,
        linear_solver="amg",
        amg_backend="auto",      # Uses PyAMG if installed, otherwise built-in NativeAMG
        tol=1e-10,
        device="cpu",
    )
    result = solver.solve()
    print(f"Solver: {result.linear_solver} | iterations: {result.iterations}")
    ```

=== "NVIDIA CUDA (`NativeAMG`)"

    ```python
    from mGFD import Solver

    solver = Solver(
        domain,
        pde,
        spatial_order=4,
        linear_solver="amg",
        tol=1e-10,
        device="cuda",
    )
    result = solver.solve()
    ```

!!! tip "Precision on long transient GPU wave runs"
    When marching thousands of wave steps with iterative solvers, tiny per-step residuals accumulate gently over time. If you need direct-solver precision on very large clouds with many time steps, tighten `tol` (for example `tol=1e-11`).

## Matrix-free evaluation (`compute_K_matvec`)

For very large clouds where assembling an explicit sparse CSR matrix would exceed available RAM, `compute_K_matvec` builds a Numba JIT closure that computes $K \mathbf{x}$ directly from node coordinates and neighbor lists:

```python
from scipy.sparse.linalg import LinearOperator, bicgstab
from mGFD.spatial import compute_K_matvec

matvec = compute_K_matvec(
    cloud.points,
    cloud.neighbors,
    L=[0, 0, 2, 0, 2, 0],
    spatial_order=4,
)
op = LinearOperator((len(cloud), len(cloud)), matvec=matvec)
u, info = bicgstab(op, rhs, rtol=1e-10)
```

??? note "Under the hood: how `NativeAMG` adapts across PDE types"
    `NativeAMG` (`mGFD.solvers.amg`) is a zero-dependency Aggregation Algebraic Multigrid V-cycle solver that runs identically on Numba CPU and CUDA VRAM:
    1. **Exact Dirichlet elimination and sign normalization:** `LinearSystemSolver` eliminates identity Dirichlet rows before setup and normalizes interior rows into positive-diagonal form ($D_s A x = D_s b$).
    2. **Automatic SA-AMG vs UA-AMG selection:** before building the hierarchy, `NativeAMG` measures the scale-invariant matrix asymmetry $\alpha_{\text{asym}} = \|D^{-1} A - (D^{-1} A)^T\|_F / \|D^{-1} A\|_F$. Symmetric and moderately non-symmetric operators ($\alpha_{\text{asym}} \le 0.50$) use Smoothed Aggregation (SA-AMG); strongly non-symmetric upwind advection ($\alpha_{\text{asym}} > 0.50$) switches to Unsmoothed Aggregation (UA-AMG) to prevent unstable coarse coupling.
    3. **Hardware-matched smoothers and warm starts:** CPU runs use Numba JIT symmetric forward/backward Gauss-Seidel (switching automatically to Hybrid Block-Parallel Symmetric Gauss-Seidel on large locally ordered clouds) paired with a pure-Numba dense LU coarsest solver and pre-allocated Krylov workspaces. CUDA runs stay inside GPU VRAM by capturing the entire multilevel damped-Jacobi V-cycle into a single CUDA Graph built from native CUDA C kernels (`cp.RawModule`). On transient PDEs, the hierarchy is built once at $t = 0$ and each time step warm-starts from $\mathbf{u}^n$.

Next step: load external point clouds, export ParaView surfaces, and render animations in [I/O and Visualization](io-and-visualization.md).
