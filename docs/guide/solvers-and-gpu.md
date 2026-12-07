# Solvers, Algebraic Multigrid, and GPU Acceleration

`mGFD` decouples spatial stencil assembly from linear algebra execution so the same PDE script runs with direct sparse LU, preconditioned Krylov methods, `NativeAMG`, `PyAMG`, or CUDA GPU acceleration.

## Selecting a linear solver and preconditioner

Pass `linear_solver`, `preconditioner`, `amg_backend`, and `backend` directly to `Solver`:

```python
from mGFD.oop import Solver

solver = Solver(
    domain,
    pde,
    spatial_order=4,
    weight_kernel="wendland_c4",
    linear_solver="amg",       # "spsolve", "cg"/"pcg", "bicgstab", "gmres", "amg"
    preconditioner="amg",      # None/"none", "jacobi", "ilu", "amg"
    amg_backend="auto",        # "auto", "native", "pyamg"
    tol=1e-10,
    max_iter=1000,
    backend="cpu",             # "cpu" or "cuda"
)
result = solver.solve()
print(result.linear_solver, result.preconditioner, result.iterations)
```

### Practical recommendations by PDE class

| PDE Class | Recommended CPU Setup | Recommended CUDA Setup |
| :--- | :--- | :--- |
| Stationary Poisson / mixed Neumann | `linear_solver="amg"`, `preconditioner="amg"` | `backend="cuda"`, `linear_solver="amg"` |
| Transient Heat / Advection-Diffusion | `spsolve` (small $N$) or `amg` (large $N$) | `backend="cuda"`, `linear_solver="amg"` |
| Transient Wave ($O(h^2)$, `symmetric=True`) | `linear_solver="amg"` (warm-started) | `backend="cuda"`, `linear_solver="amg"` |
| Advection-dominated `Perturbation` ($D \ll 1$) | `linear_solver="bicgstab"`, `preconditioner="ilu"` | `spsolve` on CPU or `bicgstab` + `jacobi` |

## How `NativeAMG` works

`NativeAMG` (`mGFD.solvers.amg`) is a zero-dependency Aggregation Algebraic Multigrid V-cycle engine:

- **Exact Dirichlet elimination and sign normalization:** `LinearSystemSolver` eliminates trivial Dirichlet identity rows before setup and normalizes interior rows into positive-diagonal M-matrix form ($D_s A x = D_s b$).
- **Automatic SA-AMG / UA-AMG selection:** computes the scale-invariant diagonal-normalized asymmetry $\alpha_{\text{asym}} = \|D^{-1} A - (D^{-1} A)^T\|_F / \|D^{-1} A\|_F$. Symmetric and moderately non-symmetric operators ($\alpha_{\text{asym}} \le 0.50$) use Smoothed Aggregation (SA-AMG); strongly non-symmetric upwind advection ($\alpha_{\text{asym}} > 0.50$) switches to Unsmoothed Aggregation (UA-AMG).
- **CPU and CUDA smoothers:** Numba JIT symmetric forward/backward Gauss-Seidel on CPU (preserving preconditioner symmetry for PCG) and a VRAM-resident fused `@cp.fuse()` damped Jacobi V-cycle with GPU coarse direct solve on CUDA.
- **Warm-started transient stepping:** the multilevel hierarchy is constructed once at $t = 0$ and reused at every time step, warm-starting from $\mathbf{u}^n$ (often converging in 1 to 3 iterations per step).

When `pyamg` is installed (`pip install "mGFD[amg]"`), `amg_backend="auto"` uses `pyamg.smoothed_aggregation_solver` on CPU and `NativeAMG` on CUDA.

## Matrix-free operators (`compute_K_matvec`)

For very large clouds where assembling an explicit CSR matrix is memory-bound, `CloudStencil` and `compute_K_matvec` build a Numba JIT closure that evaluates $K \mathbf{x}$ directly from point coordinates and neighbor indices:

```python
from scipy.sparse.linalg import LinearOperator, bicgstab
from mGFD.spatial import compute_K_matvec

matvec, diag = compute_K_matvec(
    cloud.points,
    cloud.neighbors,
    L=[0, 0, 2, 0, 2, 0],
    spatial_order=4,
    weight_kernel="wendland_c4",
)
op = LinearOperator((cloud.num_nodes, cloud.num_nodes), matvec=matvec)
u, info = bicgstab(op, rhs, rtol=1e-10)
```
