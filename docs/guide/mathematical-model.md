# Mathematical Model

This page collects the mathematical formulation behind `mGFD` for researchers, graduate students, and readers who want the exact equations. You do not need to read this page to use the library; start with [Your First PDE (5 min)](../getting-started/first-pde.md) or [Core Concepts](../getting-started/concepts.md) for practical tutorials.

Full proofs and extended derivations appear in [Tinoco-Guerrero et al. (2025)](https://doi.org/10.1016/j.camwa.2025.07.034). Companion benchmark methodology also lives in the [mGFD-research Methodology Portal](https://gstinoco.github.io/mGFD-research/methodology/).

## 1. General linear PDE operator

A second-order spatial differential operator $L$ takes the form

$$
L u = A u_{xx} + B u_{xy} + C u_{yy} + D u_x + E u_y + F u,
$$

encoded in `PDE(operator=...)` as the 6-element vector `[D, E, 2*A, B, 2*C, F]`. The factors of `2` on $u_{xx}$ and $u_{yy}$ match the $\frac{1}{2}\Delta x^2$ and $\frac{1}{2}\Delta y^2$ coefficients in Taylor's expansion. When `spatial_order=4`, `operator` also accepts explicit 14- or 15-element vectors for direct fourth-order differential operators such as the Biharmonic operator $\nabla^4 u + \sigma u$.

The temporal order is controlled by `order`:

| `order` | Continuous PDE | Default implicit integrator |
| :---: | :--- | :--- |
| `0` | $L u = F_{\text{source}}$ | Direct or preconditioned sparse solve |
| `1` | $u_t = L u + F_{\text{source}}$ | Crank-Nicolson ($\theta = 0.5$) at `O(h^2)`; `BDF4` at `O(h^4)` (`time_scheme="auto"`) |
| `2` | $u_{tt} + \eta u_t = L u + F_{\text{source}}$ | Trapezoidal Newmark-$\beta$ ($\beta = 0.25$) / HHT-$\alpha$ ($\alpha = 0.0$) + $F_3$ filter |

## 2. Dimensionless Moore-Penrose SVD Taylor stencils

Around each node $p_i = (x_i, y_i)$, `find_neighbors_balanced` picks a quadrant-balanced neighbor star $\{p_j\}_{j=1}^{n_i}$ and approximates $L u(p_i)$ as

$$
L_0 u(p_i) = \Gamma_0 u(p_i) + \sum_{j=1}^{n_i} \Gamma_j u(p_j), \qquad \Gamma_0 = F(p_i) - \sum_{j=1}^{n_i} \Gamma_j.
$$

Normalizing relative offsets by the local star radius $r_{\max} = \max_j \|p_j - p_i\|_2$ gives dimensionless coordinates $\hat{x}_j = (x_j - x_i) / r_{\max}$ and $\hat{y}_j = (y_j - y_i) / r_{\max}$. Matching Taylor terms up to degree 2 (or degree 4) yields an underdetermined row-scaled consistency system $\hat{M} \boldsymbol{\Gamma} = \hat{\boldsymbol{\beta}}$, solved directly via the minimum Euclidean-norm Moore-Penrose SVD pseudoinverse:

$$
\boldsymbol{\Gamma} = \hat{M}^+ \hat{\boldsymbol{\beta}} = \arg\min_{\hat{M}\boldsymbol{\Gamma} = \hat{\boldsymbol{\beta}}} \|\boldsymbol{\Gamma}\|_2.
$$

This formulation uses no radial shape parameter and is invariant under uniform coordinate dilation. Accepted full-degree rows verify a scaled moment reproduction residual $\le 10^{-6}$; on smooth data with bounded scaled weight norms $R^r \sum_j |\Gamma_j|$ (where $r$ is the derivative order), exact reproduction through polynomial degree $q$ leaves an $O(h^{q+1-r})$ local defect. Downgraded rows do not preserve quartic reproduction, and stars that fail moment checks at every eligible degree are enlarged or raise a `ValueError` naming the offending nodes.

## 3. Fourth-order Lebesgue stability cascade

With `spatial_order=4`, `mGFD` solves a 14-monomial Taylor system (default `nvec=25`). One-sided stars near sharp inlets or closely spaced islands can produce alternating signs that destabilize global matrices. Every diffusive or elliptic row therefore verifies $\Gamma_0 < 0$ alongside the local Lebesgue stability ratio:

$$
\Lambda_i = \frac{1}{|\Gamma_0|} \sum_{j=1}^{n_i} |\Gamma_j| \le \Lambda_{\max},
$$

using $\Lambda_{\max} = 6.0$ in the interior (`ORDER4_LEBESGUE_MAX`) and, on the non-ghost algebraic-Neumann path, $\Lambda_{\max} = 1.5$ on stars touching Neumann boundary nodes (`ORDER4_NEUMANN_LEBESGUE_MAX`) to reduce Schur-complement feedback (and `ORDER2_DEG3_LEBESGUE_MAX` on `O2` degree-3 upgrades). When no third- or fourth-derivative terms appear in the operator, any candidate exceeding this ceiling steps down individually to a 9-monomial cubic stencil and, if required, to the final moment-compatible second-order SVD fallback. That degree-2 fallback intentionally bypasses the Lebesgue and diagonal-sign candidate filters so no interior row is dropped. On the default ghost-Neumann path, `assemble_operator_matrix` runs without `bc_types`, and `apply_ghost_neumann` applies its own interior post-pass (`2.5` / `1.5`, Section 4). Because $\Lambda_{\max} > 1$ still permits Gershgorin disks to cross the imaginary axis, this guard filters extreme oscillatory weights; it does not guarantee $\max \operatorname{Re}(\lambda) < 0$ or universal fourth-order global accuracy on every geometry.

## 4. Ghost-node Neumann elimination

Outward unit normals $\hat{n}_i = (n_x, n_y)$ are computed in `estimate_cloud_normals` with separate KD-trees for outer (`flag = 1`) and island (`flag = 2`) contours, refining smooth segments via local quadratic curve tangents ($O(h^2)$) and sharp corners via geometric angle bisectors.

On every Neumann boundary node $p_i \in \Gamma_N$ for diffusive or wave operators, `apply_ghost_neumann` introduces a virtual exterior node $p_i^* = p_i + h_i \hat{n}_i$ and builds the local Taylor SVD stencils for both the PDE operator and the outward normal derivative on $\{p_i^*\} \cup \mathcal{S}_i$:

$$
L_0 u(p_i) = g_0 u_i + \sum_{j \in \mathcal{S}_i} g_j u_j + g_* u_*, \qquad \frac{\partial u}{\partial \hat{n}}(p_i) \approx a_0 u_i + \sum_{j \in \mathcal{S}_i} a_j u_j + a_* u_* = g_N(p_i).
$$

Eliminating $u_*$ algebraically yields a single $m \times m$ boundary row with zero extra unknowns:

$$
L_0 u(p_i) = (g_0 - c_i a_0) u_i + \sum_{j \in \mathcal{S}_i} (g_j - c_i a_j) u_j + c_i g_N(p_i), \qquad c_i = \frac{g_*}{a_*}.
$$

Each row checks physical flux signs, Lebesgue ratio ($\Lambda_i \le 2.5$), and Gershgorin dominance on the Neumann subblock, falling back per row to a zero-sum directional flux stencil on extreme tips. After assembling those boundary rows, `apply_ghost_neumann` runs a separate interior post-pass capping `O4` interior stars touching ordinary Neumann nodes at $\Lambda_{\max} = 2.5$ (`GHOST_INTERIOR_NEUMANN_LEBESGUE_MAX`) and any interior star touching an algebraic flux fallback at $\Lambda_{\max} = 1.5$ (`GHOST_FALLBACK_INTERIOR_LEBESGUE_MAX`), again stepping down to the unguarded moment-compatible degree-2 fallback when needed. On pure-Neumann stationary systems with a constant nullspace (such as a pure-Neumann Laplacian, which has a zero mode before gauge fixing), `mGFD` pins one reference node ($u(p_0) = 0$) and checks the original unpinned residual separately to flag incompatible flux data (reaction-damped operators such as $\Delta u - u = f$ stay unpinned).

## 5. Operator-split upwinding

For mixed advection-diffusion (`upwind=True`), `assemble_operator_matrix` splits $L u = (A u_{xx} + B u_{xy} + C u_{yy} + F u) + (D u_x + E u_y)$. Diffusive and reactive terms assemble on isotropic balanced stars while first-order advective terms assemble on upstream half-plane stars ($\vec{v}(p_i) \cdot (\Delta x_j, \Delta y_j) \le 0$) and sum into the same sparse matrix $K$, avoiding both oscillatory instabilities and artificial crosswind diffusion.

## 6. Third-order resolvent wave filtering and optional symmetrization

Directed $k$-NN graphs on irregular clouds contain 18% to 24% one-way edges, yielding $K_{\text{skew}} = \frac{1}{2}(K - K^T) \ne 0$. High-frequency grid modes appear as complex conjugate pairs $\lambda = -\mu \pm i \omega$ whose semi-discrete wave growth rate is $\operatorname{Re}(\sqrt{\lambda}) \approx |\omega| / (2\sqrt{\mu}) \propto c/h > 0$.

By default (`symmetric=False`, `wave_filter=True`), implicit hyperbolic solves apply a parameter-free third-order real resolvent velocity filter after each Newmark/HHT step:

$$
R = (I - \tau_f K)^{-1}, \qquad \tau_f = \frac{h_{\text{avg}}^2}{c^2}, \qquad F_3(\mathbf{v}) = 3 R \mathbf{v} - 3 R^2 \mathbf{v} + R^3 \mathbf{v}.
$$

Its modal response is $F_3(\lambda) = 1 + (\tau_f \lambda)^3 / (1 - \tau_f \lambda)^3 = 1 - O((k h_{\text{avg}})^6)$ per step. Cumulative filter error over $O(1/h)$ steps is $O(h^5)$ on resolved waves (strictly below both $O(h^2)$ and $O(h^4)$ spatial truncation error), while grid-scale modes decay at $O(c/h)$. Because $I - \tau_f K$ has an $O(1)$ condition number independent of $N$, iterative CPU and CUDA runs solve it in a few Jacobi-BiCGSTAB iterations without building a second AMG hierarchy.

When strictly symmetric interior operators are explicitly requested at second order (`spatial_order=2, symmetric=True`), `mGFD` symmetrizes positive off-diagonal interior entries $G_{\Omega\Omega} = \max(0, K_{\Omega\Omega,\text{off}})$ while keeping 100% of interior-to-boundary coupling $K_{\Omega\Gamma}$:

$$
G_{\Omega\Omega,\text{sym}} = \frac{1}{2}(G_{\Omega\Omega} + G_{\Omega\Omega}^T), \qquad D_{ii} = -\sum_{j \ne i} G_{ij}, \qquad K_{\Omega\Omega} = K_{\Omega\Omega}^T \le 0,
$$

ensuring strictly real non-positive interior eigenvalues ($\operatorname{Im}(\lambda) \equiv 0$) without needing `wave_filter`.
