# Mathematical Model

`mGFD` discretizes linear partial differential equations on an unstructured cloud of $m$ points $P = \{p_i = (x_i, y_i)\}_{i=1}^m$ without polygonal meshing. Full step-by-step derivations appear in [METHODOLOGY.md](https://github.com/gstinoco/mGFD-research/blob/main/METHODOLOGY.md) and [Tinoco-Guerrero et al. (2025)](https://doi.org/10.1016/j.camwa.2025.07.034).

## General linear PDE operator

A second-order spatial differential operator $L$ takes the form

$$
L u = A u_{xx} + B u_{xy} + C u_{yy} + D u_x + E u_y + F u,
$$

encoded in `PDE(operator=...)` as the 6-element vector `[D, E, 2*A, B, 2*C, F]` (constants or callables `(x, y)` / `(x, y, t)`). When `spatial_order=4`, `operator` also accepts explicit 14- or 15-element vectors for direct fourth-order differential operators such as the Biharmonic operator $\nabla^4 u + \sigma u$.

The temporal order is controlled by `order`:

- `order=0`: stationary elliptic problems ($L u = F_{\text{source}}$).
- `order=1`: first-order parabolic transients ($u_t = L u + F_{\text{source}}$), integrated with the implicit $\theta$-method (default Crank-Nicolson, $\theta = 0.5$).
- `order=2`: second-order hyperbolic waves ($u_{tt} + \eta u_t = L u + F_{\text{source}}$), integrated with Newmark-β or Hilber-Hughes-Taylor (HHT-α).

## Local Taylor stencils and radial weight kernels

Around each node $p_i$, `mGFD` selects a quadrant-balanced neighbor star $\{p_j\}_{j=1}^{n_i}$ (`find_neighbors_balanced`) and approximates $L u(p_i)$ as

$$
L_0 u(p_i) = \Gamma_0 u(p_i) + \sum_{j=1}^{n_i} \Gamma_j u(p_j), \qquad \Gamma_0 = F(p_i) - \sum_{j=1}^{n_i} \Gamma_j.
$$

Local displacements are scaled by the compact support radius $R = 1.2\,h_i$ ($R = 1.25\,h_i$ at fourth order) so matrix conditioning stays invariant across physical scales. Six radial weight kernels control how strongly nearby versus distant star neighbors enter the weighted least-squares solve:

| `weight_kernel` | Formula $w(q)$ on $q = r_j / R \in [0, 1)$ | Smoothness |
| :--- | :--- | :--- |
| `"unweighted"` | $1$ | Constant baseline |
| `"inverse_distance"` | $1 / (q^2 + 10^{-6})$ | Singular at $q \to 0$ |
| `"wendland_c2"` | $(1 - q)_+^4 (4q + 1)$ | $C^2$ compact support |
| `"wendland_c4"` | $(1 - q)_+^6 (\frac{35}{3} q^2 + 6q + 1)$ | $C^4$ compact support |
| `"cubic_spline"` | Piecewise cubic B-spline | $C^2$ compact support |
| `"quartic_spline"` | $(1 - q)_+^3 (3q + 1)$ | $C^2$ compact support |

For positive diffusive/elliptic operators at second order, `mGFD` enforces $\Gamma_j \ge 0$ via weighted NNLS so the assembled matrix obeys the discrete maximum principle.

## Fourth-order Lebesgue stability cascade

With `spatial_order=4`, `mGFD` solves a 14-monomial Taylor system (default `nvec=25`). Near sharp inlets or closely spaced islands, one-sided stars can generate destabilizing alternating weights. Every diffusive row therefore checks $\Gamma_0 < 0$ and the local Lebesgue ratio

$$
\Lambda_i = \frac{1}{|\Gamma_0|} \sum_{j=1}^{n_i} |\Gamma_j| \le 6.0.
$$

Rows that fail this check step down individually to a 9-monomial cubic stencil ($O(h^3)$) and, if needed, to the positive M-matrix $O(h^2)$ stencil. Interior stars stay at fourth order across almost the entire domain.

## Mixed boundary conditions and operator-split upwinding

- **Dirichlet ($\Gamma_D$):** enforced directly via exact identity rows ($u(p_i) = g_D$).
- **Neumann ($\Gamma_N$):** outward unit normals $\hat{n}_i = (n_x, n_y)$ are computed via boundary PCA (`estimate_normals`), normal fluxes use zero-sum directional stencils ($\Gamma_0^{(\hat{n})} + \sum_j \Gamma_j^{(\hat{n})} = 0$) with boundary-cycle protection, and pure-Neumann stationary problems automatically pin one reference gauge node ($u(p_0) = 0$).
- **Operator-split upwinding:** for mixed advection-diffusion (`upwind=True`), diffusive/reactive terms assemble on isotropic balanced stars while first-order advective terms assemble on upstream half-plane stars ($\vec{v}(p_i) \cdot (\Delta x_j, \Delta y_j) \le 0$) and sum into the same sparse operator $K$.

## Conservative Laplacian symmetrization for waves

Directed $k$-NN graphs on irregular clouds contain 18% to 24% one-way edges, producing skew-symmetric components $K_{\text{skew}} = \frac{1}{2}(K - K^T) \ne 0$ that pump artificial energy into undamped wave equations. At second order (`spatial_order=2`, `symmetric=True`), `mGFD` symmetrizes the positive off-diagonal graph weights and rebalances the diagonal:

$$
W_{\text{sym}} = \frac{1}{2}(W + W^T), \qquad D_{ii} = -\sum_{j \ne i} (W_{\text{sym}})_{ij}, \qquad K_{\text{cons}} = K_{\text{cons}}^T \le 0.
$$

Every eigenvalue becomes strictly real and non-positive ($\operatorname{Im}(\lambda) \equiv 0$), giving unconditional stability over long wave integration horizons on arbitrary irregular clouds.
