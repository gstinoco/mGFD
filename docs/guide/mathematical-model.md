# Mathematical Model

`mGFD` discretizes linear partial differential equations on an unstructured cloud of $m$ points $P = \{p_i = (x_i, y_i)\}_{i=1}^m$ without polygonal meshing. Full step-by-step derivations appear in [METHODOLOGY.md](https://github.com/gstinoco/mGFD-research/blob/main/METHODOLOGY.md) and [Tinoco-Guerrero et al. (2025)](https://doi.org/10.1016/j.camwa.2025.07.034).

## General linear PDE operator

A second-order spatial differential operator $L$ takes the form

$$
L u = A u_{xx} + B u_{xy} + C u_{yy} + D u_x + E u_y + F u,
$$

encoded in `PDE(operator=...)` as the 6-element vector `[D, E, 2*A, B, 2*C, F]` (the factors of `2` on $u_{xx}$ and $u_{yy}$ match the $\frac{1}{2}\Delta x^2$ and $\frac{1}{2}\Delta y^2$ coefficients in Taylor's expansion). For standard problems, `PDE.poisson()`, `PDE.heat()`, `PDE.wave()`, and `PDE.advection_diffusion()` build this vector automatically. When `spatial_order=4`, `operator` also accepts explicit 14- or 15-element vectors for direct fourth-order differential operators such as the Biharmonic operator $\nabla^4 u + \sigma u$.

The temporal order is controlled by `order`:

- `order=0`: stationary elliptic problems ($L u = F_{\text{source}}$).
- `order=1`: first-order parabolic transients ($u_t = L u + F_{\text{source}}$), integrated with the implicit $\theta$-method (default Crank-Nicolson, $\theta = 0.5$) or explicit Euler with automatic 2D von Neumann diffusive CFL estimation ($\Delta t \propto h_{\text{in,min}}^2 / 4\nu$).
- `order=2`: second-order hyperbolic waves ($u_{tt} + \eta u_t = L u + F_{\text{source}}$), integrated with explicit leapfrog or implicit Newmark-β / Hilber-Hughes-Taylor (HHT-α, default $\alpha = 0.0$ for energy conservation).

## Local Taylor stencils

Around each node $p_i$, `mGFD` selects a quadrant-balanced neighbor star $\{p_j\}_{j=1}^{n_i}$ (`find_neighbors_balanced`) and approximates $L u(p_i)$ as

$$
L_0 u(p_i) = \Gamma_0 u(p_i) + \sum_{j=1}^{n_i} \Gamma_j u(p_j), \qquad \Gamma_0 = F(p_i) - \sum_{j=1}^{n_i} \Gamma_j.
$$

The local Taylor consistency system $M \boldsymbol{\Gamma} = \boldsymbol{\beta}$ is solved directly through a parameter-free, row-scaled Moore-Penrose SVD pseudoinverse. Neighbor offsets are normalized by the star radius $r_{\max} = \max_j \|p_j - p_i\|_2$ ($\hat{x}_j = \Delta x_j / r_{\max}$, $\hat{y}_j = \Delta y_j / r_{\max}$), making the dimensionless Vandermonde matrix invariant across arbitrary physical scales (from micrometer domains to continental basins) while reproducing quadratic polynomials at `spatial_order=2` and quartic polynomials at `spatial_order=4` to machine precision.

## Fourth-order Lebesgue stability cascade

With `spatial_order=4`, `mGFD` solves a 14-monomial Taylor system (default `nvec=25`). Near sharp inlets or closely spaced islands, one-sided stars can generate large alternating stencil coefficients. Every diffusive row checks $\Gamma_0 < 0$ and the local Lebesgue ratio

$$
\Lambda_i = \frac{1}{|\Gamma_0|} \sum_{j=1}^{n_i} |\Gamma_j| \le \Lambda_{\max},
$$

with $\Lambda_{\max} = 6.0$ in the interior and a tighter $\Lambda_{\max} = 1.5$ on stars touching Neumann boundary nodes to prevent Schur-complement boundary feedback. Rows that exceed this bound step down individually to a 9-monomial cubic stencil ($O(h^3)$) and, if needed, to the second-order SVD stencil ($O(h^2)$). Interior stars remain at fourth order across almost the entire domain.

## Mixed boundary conditions and operator-split upwinding

- **Dirichlet ($\Gamma_D$):** enforced directly via exact identity rows ($u(p_i) = g_D$).
- **Neumann ($\Gamma_N$):** outward unit normals $\hat{n}_i = (n_x, n_y)$ are computed via boundary PCA (`estimate_normals`), normal fluxes use zero-sum directional stencils ($\Gamma_0^{(\hat{n})} + \sum_j \Gamma_j^{(\hat{n})} = 0$) with boundary-cycle protection, and pure-Neumann stationary problems automatically pin one reference gauge node ($u(p_0) = 0$).
- **Operator-split upwinding:** for mixed advection-diffusion (`upwind=True`), diffusive/reactive terms assemble on isotropic balanced stars while first-order advective terms assemble on upstream half-plane stars ($\vec{v}(p_i) \cdot (\Delta x_j, \Delta y_j) \le 0$) and sum into the same sparse operator $K$.

## Conservative Laplacian symmetrization for waves

Directed $k$-NN graphs on irregular clouds contain 18% to 24% one-way edges, producing skew-symmetric components $K_{\text{skew}} = \frac{1}{2}(K - K^T) \ne 0$ that pump artificial energy into undamped wave equations. At second order (`spatial_order=2`, `symmetric=True`), `mGFD` symmetrizes the positive off-diagonal interior-interior entries $G_{\Omega\Omega} = \max(0, K_{\Omega\Omega,\text{off}})$ while preserving 100% of the interior-to-boundary entries $K_{\Omega\Gamma}$ and rebalancing the interior diagonal:

$$
G_{\Omega\Omega,\text{sym}} = \frac{1}{2}(G_{\Omega\Omega} + G_{\Omega\Omega}^T), \qquad D_{ii} = -\sum_{j \ne i} G_{ij}, \qquad K_{\Omega\Omega} = K_{\Omega\Omega}^T \le 0.
$$

Every eigenvalue of the active interior operator becomes strictly real and non-positive ($\operatorname{Im}(\lambda) \equiv 0$), giving unconditional stability over long wave integration horizons on arbitrary irregular clouds without attenuating boundary coupling.
