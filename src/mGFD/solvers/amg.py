"""
Algebraic Multigrid (AMG) Engine - mGFD Solvers

Overview:
    Provides the built-in zero-dependency Aggregation AMG V-cycle engine (`NativeAMG`) and the
    optional `PyAMG` bridge for O(N) mesh-independent preconditioning on CPU and CUDA GPUs:
      - Numba JIT 3-pass uncoupled greedy strength-of-connection aggregation
      - Adaptive Smoothed Aggregation (SA-AMG) for symmetric/elliptic/Neumann systems and
        Unsmoothed Aggregation (UA-AMG, P = T, R = T^T) for strongly non-symmetric upwind
        advection operators (||D^{-1} A - (D^{-1} A)^T||_F / ||D^{-1} A||_F > 0.50)
      - Symmetric forward/backward Numba Gauss-Seidel smoothing on CPU (exact symmetry for PCG)
      - 100% VRAM-resident fused damped Jacobi V-cycle + GPU dense coarse inverse on CUDA

Public API:
    SUPPORTED_AMG_BACKENDS      Tuple of supported AMG backend selectors ('auto', 'pyamg', 'native').
    NativeAMG                   Zero-dependency Aggregation AMG V-cycle class (CPU & CUDA).

Credits:
    All the codes presented below were developed by:
        Dr. Gerardo Tinoco-Guerrero
        Dr. Francisco Javier Domínguez-Mota
        Dr. José Alberto Guzmán-Torres
        Universidad Michoacana de San Nicolás de Hidalgo
        gerardo.tinoco@umich.mx

    With the funding of:
        Secretary of Science, Humanities, Technology and Innovation, SECIHTI (Secretaria de Ciencia, Humanidades, Tecnología e Innovación). México.
        Coordination of Scientific Research, CIC-UMSNH (Coordinación de la Investigación Científica de la Universidad Michoacana de San Nicolás de Hidalgo, CIC-UMSNH). México.
        Aula CIMNE-Morelia. México.
        SIIIA-MATH: Soluciones de Ingeniería. México.

    Based on the theoretical concepts presented in:
        "mGFD: A meshless generalized finite difference method",
        Gerardo Tinoco-Guerrero, Francisco Javier Domínguez-Mota, José Alberto Guzmán-Torres,
        Gabriela Pedraza-Jiménez, José Gerardo Tinoco-Ruiz,
        Computers & Mathematics with Applications, Volume 195 (2025) 396-418.
        https://doi.org/10.1016/j.camwa.2025.07.034

Date:
    December, 2026.
Last Modification:
    December, 2026.
"""

## Library importation.
import logging                                                                                                                          # Structured logging without naked prints.
import numpy as np                                                                                                                      # Core numerical operations.
import numba as nb                                                                                                                      # JIT compilation for AMG kernels.
import scipy.sparse as sp                                                                                                               # Sparse matrix containers.
import scipy.sparse.linalg as spla                                                                                                      # SciPy sparse linear algebra.

from typing import Any, Callable, List, Optional, Tuple                                                                                 # Type hinting interfaces.

logger = logging.getLogger(__name__)                                                                                                    # Module level logger.

## Supported AMG backend names.
SUPPORTED_AMG_BACKENDS: Tuple[str, ...] = (                                                                                             # Canonical AMG backend selectors.
    "auto",                                                                                                                             # Prefer PyAMG on CPU when installed, else native.
    "pyamg",                                                                                                                            # Explicit PyAMG smoothed aggregation backend.
    "native",                                                                                                                           # Built-in Numba/CuPy Aggregation AMG.
)                                                                                                                                       # End supported AMG backends.

def _parse_amg_backend(amg_backend: Optional[str]) -> str:                                                                              # Validate and normalize AMG backend selector.
    """
    _parse_amg_backend
    Validate and normalize the AMG backend selector ('auto', 'pyamg', 'native').

    Input:
        amg_backend     Optional[str]   AMG backend selector or None.

    Output:
        normalized      str             Canonical AMG backend name.
    """
    if amg_backend is None:                                                                                                             # Default None to 'auto'.
        return "auto"                                                                                                                   # Return canonical 'auto'.
    if not isinstance(amg_backend, str):                                                                                                # Enforce string type.
        raise ValueError(                                                                                                               # Raise descriptive validation error.
            f"Unsupported amg_backend '{amg_backend}'. Supported backends: {SUPPORTED_AMG_BACKENDS}."                                   # Error detail.
        )                                                                                                                               # End ValueError.
    key = amg_backend.strip().lower()                                                                                                   # Normalize whitespace and casing.
    if key not in SUPPORTED_AMG_BACKENDS:                                                                                               # Reject unknown backend names.
        raise ValueError(                                                                                                               # Raise descriptive error.
            f"Unsupported amg_backend '{amg_backend}'. Supported backends: {SUPPORTED_AMG_BACKENDS}."                                   # Error detail.
        )                                                                                                                               # End ValueError.
    return key                                                                                                                          # Return canonical backend name.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Compile O(nnz) greedy AMG aggregation via JIT.
def _greedy_aggregate_jit(indptr: np.ndarray, indices: np.ndarray, data: np.ndarray,                                                    # CSR graph arrays.
                          n: int, theta: float) -> Tuple[np.ndarray, int]:                                                              # Return aggregate IDs and aggregate count.
    """
    _greedy_aggregate_jit
    Three-pass uncoupled strength-of-connection aggregation for Aggregation AMG.

    Input:
        indptr          n + 1           ndarray[int]    CSR row pointers.
        indices         nnz             ndarray[int]    CSR column indices.
        data            nnz             ndarray[float]  CSR non-zero entries.
        n                               int             Number of rows/nodes at current level.
        theta                           float           Strength-of-connection drop threshold.

    Output:
        agg             n               ndarray[int64]  Coarse aggregate index assigned to each fine node.
        n_agg                           int             Total number of coarse aggregates created.
    """
    agg     = np.full(n, -1, dtype=np.int64)                                                                                            # Initialize unassigned aggregate labels.
    row_max = np.zeros(n, dtype=np.float64)                                                                                             # Maximum off-diagonal magnitude per row.

    for i in range(n):                                                                                                                  # Compute row-wise off-diagonal peak magnitude.
        mval = 0.0                                                                                                                      # Current maximum.
        for p in range(indptr[i], indptr[i + 1]):                                                                                       # Scan row i entries.
            j = indices[p]                                                                                                              # Column index.
            if j != i:                                                                                                                  # Skip main diagonal.
                av = abs(data[p])                                                                                                       # Off-diagonal magnitude.
                if av > mval:                                                                                                           # Update maximum.
                    mval = av                                                                                                           # Store larger magnitude.
        row_max[i] = mval                                                                                                               # Save row maximum.

    # Pass 1: form root aggregates from nodes whose entire strong neighborhood is free
    n_agg = 0                                                                                                                           # Coarse aggregate counter.
    for i in range(n):                                                                                                                  # Scan fine nodes.
        if agg[i] != -1:                                                                                                                # Skip already aggregated nodes.
            continue                                                                                                                    # Advance to next node.
        thr = theta * row_max[i]                                                                                                        # Strength threshold for row i.
        if thr <= 0.0:                                                                                                                  # Isolated node with zero off-diagonals.
            agg[i] = n_agg                                                                                                              # Create singleton aggregate.
            n_agg += 1                                                                                                                  # Increment aggregate count.
            continue                                                                                                                    # Advance to next node.
        all_free   = True                                                                                                               # Flag checking strong neighbors are unassigned.
        has_strong = False                                                                                                              # Flag verifying at least one strong neighbor.
        for p in range(indptr[i], indptr[i + 1]):                                                                                       # Inspect row i strong connections.
            j = indices[p]                                                                                                              # Neighbor column index.
            if j != i and abs(data[p]) >= thr:                                                                                          # Strong off-diagonal edge.
                has_strong = True                                                                                                       # Mark strong connection found.
                if agg[j] != -1:                                                                                                        # Neighbor already assigned.
                    all_free = False                                                                                                    # Cannot form root aggregate here.
                    break                                                                                                               # Exit inner scan.
        if has_strong and all_free:                                                                                                     # Form new root aggregate centered at i.
            agg[i] = n_agg                                                                                                              # Assign center node to aggregate.
            for p in range(indptr[i], indptr[i + 1]):                                                                                   # Absorb all strong neighbors.
                j = indices[p]                                                                                                          # Neighbor column index.
                if j != i and abs(data[p]) >= thr:                                                                                      # Strong neighbor.
                    agg[j] = n_agg                                                                                                      # Assign neighbor to aggregate.
            n_agg += 1                                                                                                                  # Increment aggregate count.

    # Pass 2: attach remaining unaggregated nodes to their strongest aggregated neighbor
    for i in range(n):                                                                                                                  # Scan leftover fine nodes.
        if agg[i] != -1:                                                                                                                # Skip already aggregated nodes.
            continue                                                                                                                    # Advance to next node.
        best_agg = -1                                                                                                                   # Best target aggregate ID.
        best_val = 0.0                                                                                                                  # Strongest coupling magnitude.
        for p in range(indptr[i], indptr[i + 1]):                                                                                       # Inspect neighbors of i.
            j = indices[p]                                                                                                              # Neighbor column index.
            if j != i and agg[j] != -1:                                                                                                 # Already-aggregated neighbor.
                av = abs(data[p])                                                                                                       # Coupling magnitude.
                if av > best_val:                                                                                                       # Stronger coupling found.
                    best_val = av                                                                                                       # Update best magnitude.
                    best_agg = agg[j]                                                                                                   # Update best aggregate ID.
        if best_agg != -1:                                                                                                              # Attach to strongest adjacent aggregate.
            agg[i] = best_agg                                                                                                           # Assign aggregate label.

    # Pass 3: group any remaining unaggregated nodes into new aggregates with free neighbors
    for i in range(n):                                                                                                                  # Final sweep for remaining nodes.
        if agg[i] != -1:                                                                                                                # Skip assigned nodes.
            continue                                                                                                                    # Advance to next node.
        agg[i] = n_agg                                                                                                                  # Start new aggregate at i.
        thr    = theta * row_max[i]                                                                                                     # Row strength threshold.
        for p in range(indptr[i], indptr[i + 1]):                                                                                       # Absorb any free strong neighbors.
            j = indices[p]                                                                                                              # Neighbor index.
            if j != i and agg[j] == -1 and abs(data[p]) >= thr:                                                                         # Free strong neighbor.
                agg[j] = n_agg                                                                                                          # Assign to new aggregate.
        n_agg += 1                                                                                                                      # Increment aggregate count.

    return agg, n_agg                                                                                                                   # Return aggregate labels and coarse count.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Compile forward Gauss-Seidel sweep via JIT.
def _gauss_seidel_fwd_jit(indptr: np.ndarray, indices: np.ndarray, data: np.ndarray,                                                    # CSR matrix arrays.
                          diag_inv: np.ndarray, x: np.ndarray, b: np.ndarray) -> None:                                                  # In-place solution update.
    """
    _gauss_seidel_fwd_jit
    Perform one in-place forward Gauss-Seidel smoothing sweep on A x = b in CSR format.

    Input:
        indptr          n + 1           ndarray[int]    CSR row pointers.
        indices         nnz             ndarray[int]    CSR column indices.
        data            nnz             ndarray[float]  CSR non-zero entries.
        diag_inv        n               ndarray[float]  Reciprocal main diagonal 1 / A_ii.
        x               n               ndarray[float]  Current iterate (updated in-place).
        b               n               ndarray[float]  Right-hand side vector.

    Output:
        None
    """
    n = x.shape[0]                                                                                                                      # Number of unknowns.
    for i in range(n):                                                                                                                  # Forward row sweep.
        s = b[i]                                                                                                                        # Initialize residual accumulator.
        for p in range(indptr[i], indptr[i + 1]):                                                                                       # Scan row i non-zeros.
            j = indices[p]                                                                                                              # Column index.
            if j != i:                                                                                                                  # Subtract off-diagonal contributions.
                s -= data[p] * x[j]                                                                                                     # Accumulate off-diagonal product.
        x[i] = s * diag_inv[i]                                                                                                          # Update unknown i.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Compile backward Gauss-Seidel sweep via JIT.
def _gauss_seidel_bwd_jit(indptr: np.ndarray, indices: np.ndarray, data: np.ndarray,                                                    # CSR matrix arrays.
                          diag_inv: np.ndarray, x: np.ndarray, b: np.ndarray) -> None:                                                  # In-place solution update.
    """
    _gauss_seidel_bwd_jit
    Perform one in-place backward Gauss-Seidel smoothing sweep on A x = b in CSR format.

    Paired with _gauss_seidel_fwd_jit as pre/post-smoother, preserves exact symmetry of the V-cycle
    preconditioner whenever A is symmetric positive definite (required for PCG).

    Input:
        indptr          n + 1           ndarray[int]    CSR row pointers.
        indices         nnz             ndarray[int]    CSR column indices.
        data            nnz             ndarray[float]  CSR non-zero entries.
        diag_inv        n               ndarray[float]  Reciprocal main diagonal 1 / A_ii.
        x               n               ndarray[float]  Current iterate (updated in-place).
        b               n               ndarray[float]  Right-hand side vector.

    Output:
        None
    """
    n = x.shape[0]                                                                                                                      # Number of unknowns.
    for i in range(n - 1, -1, -1):                                                                                                      # Backward row sweep.
        s = b[i]                                                                                                                        # Initialize residual accumulator.
        for p in range(indptr[i], indptr[i + 1]):                                                                                       # Scan row i non-zeros.
            j = indices[p]                                                                                                              # Column index.
            if j != i:                                                                                                                  # Subtract off-diagonal contributions.
                s -= data[p] * x[j]                                                                                                     # Accumulate off-diagonal product.
        x[i] = s * diag_inv[i]                                                                                                          # Update unknown i.

_GPU_JACOBI_KERNEL: Any = None                                                                                                          # Lazily compiled CuPy fused Jacobi kernel.

def _get_gpu_jacobi_kernel() -> Any:                                                                                                    # Return cached fused GPU Jacobi update.
    """
    _get_gpu_jacobi_kernel
    Lazily compile and cache a fused CuPy elementwise kernel for damped Jacobi updates
    x <- x + w_dinv * (b - Ax), reducing GPU kernel-launch latency inside AMG V-cycles.

    Input:
        None

    Output:
        kernel                          Callable        Fused CuPy elementwise Jacobi update function.
    """
    global _GPU_JACOBI_KERNEL                                                                                                           # Module-level cached kernel handle.
    if _GPU_JACOBI_KERNEL is None:                                                                                                      # Compile once on first CUDA AMG use.
        import cupy as cp                                                                                                               # Deferred CuPy import for CPU safety.

        @cp.fuse()                                                                                                                      # Fuse subtract, multiply, and add into 1 kernel.
        def _jacobi_update(x: Any, w_dinv: Any, b: Any, Ax: Any) -> Any:                                                                # Elementwise damped Jacobi update.
            return x + w_dinv * (b - Ax)                                                                                                # Single fused VRAM pass.

        _GPU_JACOBI_KERNEL = _jacobi_update                                                                                             # Cache compiled kernel.
    return _GPU_JACOBI_KERNEL                                                                                                           # Return cached fused kernel.

class NativeAMG:                                                                                                                        # Built-in Aggregation AMG class.
    """
    NativeAMG
    Zero-dependency Aggregation Algebraic Multigrid (SA-AMG / UA-AMG) V-cycle preconditioner and solver.

    Constructs a multilevel Galerkin hierarchy A_{l+1} = R_l A_l P_l using uncoupled greedy
    strength-of-connection aggregation, selecting Smoothed Aggregation for symmetric/elliptic/Neumann
    matrices and Unsmoothed Aggregation (P = T, R = T^T) for strongly non-symmetric upwind transport.
    Executes symmetric forward/backward Numba Gauss-Seidel smoothing on CPU and 100% VRAM-resident
    fused damped Jacobi smoothing with a GPU coarse-level direct inverse on CUDA devices.
    """
    def __init__(self,                                                                                                                  # Initialize AMG hierarchy.
                 A: sp.spmatrix,                                                                                                        # Positive-diagonal sparse system matrix.
                 max_coarse: int = 300,                                                                                                 # Coarsest level direct solve threshold.
                 strength_theta: float = 0.08,                                                                                          # Strength-of-connection threshold.
                 max_levels: int = 15,                                                                                                  # Maximum hierarchy depth.
                 smooth_sweeps: int = 1,                                                                                                # Pre/post smoothing sweeps per level.
                 smooth_prolongator: Optional[bool] = None,                                                                             # Optional SA vs UA prolongator override.
                 device: str = "cpu") -> None:                                                                                          # Target execution device ('cpu' or 'cuda').
        """
        __init__
        Build the multilevel Aggregation AMG hierarchy for sparse matrix A.

        Input:
            A                   n x n       spmatrix        Sparse system matrix (preferably positive diagonal).
            max_coarse                      int             Maximum dimension of coarsest direct level (default: 300).
            strength_theta                  float           Strength-of-connection threshold (default: 0.08).
            max_levels                      int             Maximum number of multigrid levels (default: 15).
            smooth_sweeps                   int             Number of pre/post smoothing sweeps (default: 1).
            smooth_prolongator              Optional[bool]  Force smoothed (True) or unsmoothed (False) prolongator, or None for auto.
            device                          str             Target backend ('cpu' or 'cuda'). Default is 'cpu'.
        """
        self.device        = device.lower()                                                                                             # Execution hardware target.
        self.smooth_sweeps = max(1, int(smooth_sweeps))                                                                                 # Pre/post sweep count.
        self.levels: List[Tuple[sp.csr_matrix, np.ndarray, float, Optional[sp.csr_matrix], Optional[sp.csr_matrix]]] = []               # CPU level hierarchy storage.
        self._coarse_solve: Optional[Callable[[np.ndarray], np.ndarray]] = None                                                         # CPU coarsest-level LU solver.
        self._gpu_levels: List[Tuple[Any, Any, Any, Any]] = []                                                                          # CUDA VRAM level storage (A, w_dinv, P, R).
        self._coarse_inv_gpu: Any = None                                                                                                # CUDA VRAM dense coarse inverse.
        self._gpu_jacobi_fn: Any = None                                                                                                 # Fused CUDA Jacobi update kernel.

        # 1. Construct multilevel Galerkin hierarchy on CPU CSR matrices
        A_cur = A.tocsr().astype(np.float64)                                                                                            # Normalize input to float64 CSR.
        if smooth_prolongator is None:                                                                                                  # Auto-detect prolongator smoothing from asymmetry.
            d0        = np.asarray(A_cur.diagonal(), dtype=np.float64)                                                                  # Fine main diagonal for scale invariance.
            d0_inv    = np.where(np.abs(d0) > 1e-15, 1.0 / d0, 0.0)                                                                     # Safe inverse diagonal.
            A_norm    = (sp.diags(d0_inv, format="csr") @ A_cur).tocsr()                                                                # Row-normalized operator D^{-1} A.
            diff_norm = A_norm - A_norm.T                                                                                               # Skew-symmetric part of D^{-1} A.
            if diff_norm.nnz == 0:                                                                                                      # Exactly symmetric normalized operator.
                use_smoothed = True                                                                                                     # Use Smoothed Aggregation (SA-AMG).
            else:                                                                                                                       # Measure scale-invariant relative asymmetry.
                asym_ratio   = float(spla.norm(diff_norm)) / max(float(spla.norm(A_norm)), 1e-30)                                       # Diagonal-normalized asymmetry metric.
                use_smoothed = (asym_ratio <= 0.50)                                                                                     # Unsmoothed UA-AMG for strong upwind transport.
        else:                                                                                                                           # Explicit caller override.
            use_smoothed = bool(smooth_prolongator)                                                                                     # Apply requested prolongator mode.
        self.use_smoothed_prolongator: bool = use_smoothed                                                                              # Expose active aggregation mode.

        for _ in range(max(1, int(max_levels))):                                                                                        # Build coarse levels iteratively.
            n        = int(A_cur.shape[0])                                                                                              # Dimension at current level.
            diag     = np.asarray(A_cur.diagonal(), dtype=np.float64)                                                                   # Main diagonal entries.
            diag_inv = np.where(np.abs(diag) > 1e-15, 1.0 / diag, 0.0)                                                                  # Safe reciprocal diagonal.

            if n <= int(max_coarse):                                                                                                    # Coarsest level reached.
                self.levels.append((A_cur, diag_inv, 1.0, None, None))                                                                  # Register coarsest level.
                break                                                                                                                   # Stop coarsening.

            agg, n_agg = _greedy_aggregate_jit(                                                                                         # Partition fine nodes into aggregates.
                A_cur.indptr, A_cur.indices, A_cur.data, n, float(strength_theta)                                                       # Pass CSR arrays and strength threshold.
            )                                                                                                                           # Retrieve aggregate assignment.
            if n_agg >= int(0.85 * n) or n_agg < 2:                                                                                     # Stop if coarsening ratio stalls.
                self.levels.append((A_cur, diag_inv, 1.0, None, None))                                                                  # Register coarsest level.
                break                                                                                                                   # Stop coarsening.

            T = sp.csr_matrix((np.ones(n, dtype=np.float64), (np.arange(n), agg)), shape=(n, n_agg))                                    # Tentative piecewise-constant prolongator.

            # Estimate spectral radius rho(D^{-1} A) via 8 power iterations for optimal damping
            if use_smoothed or self.device != "cpu":                                                                                    # Needed for SA smoothing or GPU Jacobi weight.
                v = np.ones(n, dtype=np.float64) / np.sqrt(float(n))                                                                    # Initial unit vector.
                for _p in range(8):                                                                                                     # Power-iteration loop.
                    w  = diag_inv * (A_cur @ v)                                                                                         # Apply D^{-1} A.
                    nw = float(np.linalg.norm(w))                                                                                       # Compute vector norm.
                    if nw <= 1e-15:                                                                                                     # Degenerate zero-operator guard.
                        break                                                                                                           # Exit power loop.
                    v = w / nw                                                                                                          # Normalize iterate.
                rho   = max(float(np.linalg.norm(diag_inv * (A_cur @ v))), 1.0)                                                         # Safe spectral radius estimate.
                omega = 4.0 / (3.0 * rho)                                                                                               # Vanek-Mandel-Brezina damping parameter.
            else:                                                                                                                       # CPU unsmoothed aggregation skips power loop.
                omega = 1.0                                                                                                             # Unused on CPU Gauss-Seidel UA-AMG.

            if use_smoothed:                                                                                                            # Smoothed Aggregation prolongator (SA-AMG).
                Dinv_A = sp.diags(diag_inv, format="csr") @ A_cur                                                                       # Scaled operator D^{-1} A.
                P      = (T - omega * (Dinv_A @ T)).tocsr()                                                                             # Smoothed prolongator P.
            else:                                                                                                                       # Unsmoothed Finite-Volume prolongator (UA-AMG).
                P = T                                                                                                                   # Preserve upwind monotonicity on coarse grid.
            R     = P.T.tocsr()                                                                                                         # Galerkin restriction R = P^T.
            self.levels.append((A_cur, diag_inv, omega, P, R))                                                                          # Store fine-to-coarse level operators.
            A_cur = (R @ A_cur @ P).tocsr()                                                                                             # Assemble Galerkin coarse matrix A_c.
        else:                                                                                                                           # Max levels reached without breaking.
            diag_c     = np.asarray(A_cur.diagonal(), dtype=np.float64)                                                                 # Coarsest diagonal.
            diag_inv_c = np.where(np.abs(diag_c) > 1e-15, 1.0 / diag_c, 0.0)                                                            # Coarsest reciprocal diagonal.
            self.levels.append((A_cur, diag_inv_c, 1.0, None, None))                                                                    # Register final coarsest level.

        # 2. Prepare coarsest solver and optional CUDA VRAM hierarchy transfer
        A_coarsest = self.levels[-1][0]                                                                                                 # Extract coarsest CSR matrix.
        if self.device == "cpu":                                                                                                        # CPU direct coarse factorization.
            try:                                                                                                                        # Attempt SuperLU pre-factorization.
                self._coarse_solve = spla.factorized(A_coarsest.tocsc())                                                                # Pre-factorize coarsest operator once.
            except RuntimeError:                                                                                                        # Singular coarsest block fallback.
                A_pinv             = np.linalg.pinv(A_coarsest.toarray())                                                               # Dense pseudoinverse fallback.
                self._coarse_solve = lambda rhs: A_pinv @ rhs                                                                           # Assign pseudoinverse closure.
        else:                                                                                                                           # Upload hierarchy to CUDA GPU VRAM.
            import cupy as cp                                                                                                           # CuPy GPU arrays.
            import cupyx.scipy.sparse as cpsp                                                                                           # CuPy sparse CSR matrices.

            self._gpu_jacobi_fn = _get_gpu_jacobi_kernel()                                                                              # Fetch cached fused GPU Jacobi kernel.
            for A_l, dinv_l, om_l, P_l, R_l in self.levels:                                                                             # Transfer each level once to VRAM.
                if P_l is None or R_l is None:                                                                                          # Coarsest level on GPU.
                    A_dense              = A_l.toarray()                                                                                # Convert small coarse matrix to dense.
                    try:                                                                                                                # Exact dense inverse if non-singular.
                        A_inv = np.linalg.inv(A_dense)                                                                                  # Compute exact inverse.
                    except np.linalg.LinAlgError:                                                                                       # Singular coarse fallback.
                        A_inv = np.linalg.pinv(A_dense)                                                                                 # Compute Moore-Penrose pseudoinverse.
                    self._coarse_inv_gpu = cp.asarray(A_inv, dtype=cp.float64)                                                          # Store small dense inverse in VRAM.
                    self._gpu_levels.append((cpsp.csr_matrix(A_l), None, None, None))                                                   # Store coarsest GPU level tuple.
                else:                                                                                                                   # Fine/intermediate GPU level.
                    wj_l       = 0.5 * om_l                                                                                             # Optimal damped Jacobi weight 2 / (3 rho).
                    w_dinv_gpu = cp.asarray(wj_l * dinv_l, dtype=cp.float64)                                                            # Pre-scaled inverse diagonal in VRAM.
                    self._gpu_levels.append(                                                                                            # Upload level CSR matrices to VRAM.
                        (cpsp.csr_matrix(A_l), w_dinv_gpu, cpsp.csr_matrix(P_l), cpsp.csr_matrix(R_l))                                  # VRAM-resident operators.
                    )                                                                                                                   # Append GPU level.

    @property                                                                                                                           # Number of levels property.
    def num_levels(self) -> int:                                                                                                        # Return multilevel hierarchy depth.
        """
        num_levels
        Return total number of levels in the multigrid hierarchy.

        Input:
            None

        Output:
            depth           int             Number of AMG levels (>= 1).
        """
        return len(self.levels)                                                                                                         # Return level count.

    @property                                                                                                                           # Operator complexity property.
    def operator_complexity(self) -> float:                                                                                             # Compute standard AMG operator complexity.
        """
        operator_complexity
        Compute AMG operator complexity: sum_l nnz(A_l) / nnz(A_0).

        Input:
            None

        Output:
            complexity      float           Total non-zeros across all levels divided by fine-level nnz.
        """
        nnz0 = max(1, int(self.levels[0][0].nnz))                                                                                       # Fine-level non-zero count.
        return float(sum(int(lv[0].nnz) for lv in self.levels)) / float(nnz0)                                                           # Return operator complexity ratio.

    def _vcycle_cpu(self, lvl: int, b: np.ndarray) -> np.ndarray:                                                                       # Recursive CPU symmetric V-cycle.
        """
        _vcycle_cpu
        Apply one symmetric AMG V-cycle on CPU using forward/backward Numba Gauss-Seidel smoothing.

        Input:
            lvl             int             Current hierarchy level index.
            b               n_l ndarray     Right-hand side vector at level lvl.

        Output:
            x               n_l ndarray     Approximate solution vector at level lvl.
        """
        A, diag_inv, _, P, R = self.levels[lvl]                                                                                         # Unpack level operators.
        if P is None or R is None:                                                                                                      # Coarsest direct solve.
            assert self._coarse_solve is not None                                                                                       # Guaranteed during __init__.
            return np.asarray(self._coarse_solve(b), dtype=np.float64)                                                                  # Solve coarsest level directly.

        x = np.zeros_like(b, dtype=np.float64)                                                                                          # Zero initial guess for preconditioner.
        for _ in range(self.smooth_sweeps):                                                                                             # Forward Gauss-Seidel pre-smoothing.
            _gauss_seidel_fwd_jit(A.indptr, A.indices, A.data, diag_inv, x, b)                                                          # In-place forward sweep.
        r  = b - A @ x                                                                                                                  # Compute fine residual.
        rc = R @ r                                                                                                                      # Restrict residual to coarse grid.
        ec = self._vcycle_cpu(lvl + 1, rc)                                                                                              # Recursive coarse-grid correction.
        x += P @ ec                                                                                                                     # Prolongate correction to fine grid.
        for _ in range(self.smooth_sweeps):                                                                                             # Backward Gauss-Seidel post-smoothing.
            _gauss_seidel_bwd_jit(A.indptr, A.indices, A.data, diag_inv, x, b)                                                          # In-place backward sweep.
        return x                                                                                                                        # Return smoothed V-cycle update.

    def _vcycle_gpu(self, lvl: int, b: Any) -> Any:                                                                                     # Recursive VRAM-resident CUDA V-cycle.
        """
        _vcycle_gpu
        Apply one VRAM-resident AMG V-cycle on CUDA GPU using fused damped Jacobi pre/post-smoothing.

        Input:
            lvl             int             Current hierarchy level index.
            b               n_l cp.ndarray  Right-hand side vector in GPU VRAM.

        Output:
            x               n_l cp.ndarray  Approximate solution vector in GPU VRAM.
        """
        A, w_dinv, P, R = self._gpu_levels[lvl]                                                                                         # Unpack VRAM level operators.
        if P is None or R is None:                                                                                                      # Coarsest direct solve in VRAM.
            return self._coarse_inv_gpu @ b                                                                                             # Single GPU dense matvec (zero sync).

        j_fn = self._gpu_jacobi_fn                                                                                                      # Fused Jacobi update kernel.
        x    = w_dinv * b                                                                                                               # First pre-smoothing sweep from x = 0.
        for _ in range(self.smooth_sweeps):                                                                                             # Additional damped Jacobi pre-sweep.
            x = j_fn(x, w_dinv, b, A @ x)                                                                                               # Fused VRAM Jacobi smoothing step.
        r  = b - A @ x                                                                                                                  # Fine residual in VRAM.
        ec = self._vcycle_gpu(lvl + 1, R @ r)                                                                                           # Recursive coarse solve in VRAM.
        x  = x + P @ ec                                                                                                                 # Prolongate correction in VRAM.
        for _ in range(self.smooth_sweeps + 1):                                                                                         # Symmetric damped Jacobi post-sweeps.
            x = j_fn(x, w_dinv, b, A @ x)                                                                                               # Fused VRAM Jacobi smoothing step.
        return x                                                                                                                        # Return smoothed VRAM vector.

    def aspreconditioner(self) -> Any:                                                                                                  # Return LinearOperator preconditioner M.
        """
        aspreconditioner
        Wrap the AMG V-cycle as a SciPy or CuPy LinearOperator suitable for Krylov solvers.

        Input:
            None

        Output:
            M               LinearOperator  AMG V-cycle preconditioner operator.
        """
        n = int(self.levels[0][0].shape[0])                                                                                             # Fine-level system dimension.
        if self.device == "cpu":                                                                                                        # SciPy CPU LinearOperator.
            return spla.LinearOperator((n, n), matvec=lambda b: self._vcycle_cpu(0, b), dtype=np.float64)                               # Return CPU V-cycle operator.
        import cupyx.scipy.sparse.linalg as cpspla                                                                                      # CuPy linear operator wrapper.
        return cpspla.LinearOperator((n, n), matvec=lambda b: self._vcycle_gpu(0, b), dtype=np.float64)                                 # Return GPU V-cycle operator.

    def solve(self, b: Any, x0: Optional[Any] = None, tol: float = 1e-10, maxiter: int = 100) -> Any:                                   # Standalone stationary V-cycle solver.
        """
        solve
        Solve A x = b using standalone AMG V-cycle iterations (primarily useful for diagnostics).

        Input:
            b               n ndarray       Right-hand side vector (NumPy on CPU, CuPy on GPU).
            x0              Optional        Optional initial guess vector.
            tol             float           Relative residual stopping tolerance (default: 1e-10).
            maxiter         int             Maximum number of V-cycle iterations (default: 100).

        Output:
            x               n ndarray       Approximate solution vector.
        """
        if self.device == "cpu":                                                                                                        # CPU standalone V-cycle loop.
            A0     = self.levels[0][0]                                                                                                  # Fine matrix.
            b_arr  = np.asarray(b, dtype=np.float64)                                                                                    # Normalize RHS.
            x      = np.zeros_like(b_arr) if x0 is None else np.asarray(x0, dtype=np.float64).copy()                                    # Initial iterate.
            b_norm = max(float(np.linalg.norm(b_arr)), 1e-30)                                                                           # RHS norm for relative tolerance.
            for _ in range(int(maxiter)):                                                                                               # Iterate V-cycles.
                r = b_arr - A0 @ x                                                                                                      # Current residual.
                if float(np.linalg.norm(r)) / b_norm <= tol:                                                                            # Check relative convergence.
                    break                                                                                                               # Converged.
                x += self._vcycle_cpu(0, r)                                                                                             # Apply V-cycle error correction.
            return x                                                                                                                    # Return solution.
        import cupy as cp                                                                                                               # GPU standalone V-cycle loop.
        A0_gpu = self._gpu_levels[0][0]                                                                                                 # Fine VRAM matrix.
        b_gpu  = cp.asarray(b, dtype=cp.float64)                                                                                        # Ensure VRAM RHS.
        x_gpu  = cp.zeros_like(b_gpu) if x0 is None else cp.asarray(x0, dtype=cp.float64).copy()                                        # Initial VRAM iterate.
        b_norm = max(float(cp.linalg.norm(b_gpu)), 1e-30)                                                                               # RHS norm.
        for _ in range(int(maxiter)):                                                                                                   # Iterate VRAM V-cycles.
            r_gpu = b_gpu - A0_gpu @ x_gpu                                                                                              # Residual in VRAM.
            if float(cp.linalg.norm(r_gpu)) / b_norm <= tol:                                                                            # Check relative convergence.
                break                                                                                                                   # Converged.
            x_gpu = x_gpu + self._vcycle_gpu(0, r_gpu)                                                                                  # Apply GPU V-cycle correction.
        return x_gpu                                                                                                                    # Return VRAM solution.

def _build_amg_preconditioner(A: sp.csr_matrix,                                                                                         # Construct AMG preconditioner M.
                              device: str = "cpu",                                                                                      # Target backend ('cpu' or 'cuda').
                              amg_backend: str = "auto",                                                                                # Backend selector ('auto', 'pyamg', 'native').
                              verbose: bool = False) -> Tuple[Any, str]:                                                                # Return (LinearOperator M, active backend name).
    """
    _build_amg_preconditioner
    Build an Algebraic Multigrid V-cycle preconditioner using PyAMG (when requested/installed on CPU)
    or the built-in zero-dependency NativeAMG engine (CPU and CUDA GPU).

    Input:
        A               n x n           csr_matrix      Positive-diagonal sparse system matrix.
        device                          str             Target hardware backend ('cpu' or 'cuda').
        amg_backend                     str             AMG backend selector ('auto', 'pyamg', 'native').
        verbose                         bool            Enable structured logging of selected AMG engine.

    Output:
        M                               LinearOperator  AMG V-cycle preconditioner operator.
        backend_used                    str             Actual backend used ('pyamg' or 'native').
    """
    backend_norm = _parse_amg_backend(amg_backend)                                                                                      # Validate AMG backend selector.

    if device == "cpu" and backend_norm in ("auto", "pyamg"):                                                                           # Check PyAMG availability on CPU.
        try:                                                                                                                            # Attempt optional PyAMG import.
            import pyamg                                                                                                                # type: ignore[import-not-found]
            ml = pyamg.smoothed_aggregation_solver(A.tocsr())                                                                           # Build PyAMG smoothed aggregation hierarchy.
            if verbose:                                                                                                                 # Log PyAMG selection when verbose.
                logger.info(f"\tAMG preconditioner initialized via PyAMG ({len(ml.levels)} levels).")                                   # Progress message.
            return ml.aspreconditioner(cycle="V"), "pyamg"                                                                              # Return PyAMG V-cycle preconditioner.
        except ImportError:                                                                                                             # PyAMG not installed.
            if backend_norm == "pyamg":                                                                                                 # Explicit PyAMG requested -> fail fast.
                raise ImportError(                                                                                                      # Raise actionable installation error.
                    "PyAMG is not installed. Install it with 'pip install mGFD[amg]' or use amg_backend='native'."                      # Helpful guidance.
                )                                                                                                                       # End ImportError.

    if device == "cuda" and backend_norm == "pyamg":                                                                                    # PyAMG is CPU-only -> clarify clearly.
        if verbose:                                                                                                                     # Inform user of automatic native GPU AMG.
            logger.info("\tPyAMG is CPU-only; using VRAM-resident NativeAMG on CUDA.")                                                  # Progress note.

    amg = NativeAMG(A, device=device)                                                                                                   # Build zero-dependency NativeAMG hierarchy.
    if verbose:                                                                                                                         # Log NativeAMG hierarchy summary.
        logger.info(                                                                                                                    # Structured setup log.
            f"\tAMG preconditioner initialized via NativeAMG on {device.upper()} "                                                      # Backend and hardware.
            f"({amg.num_levels} levels, complexity={amg.operator_complexity:.2f})."                                                     # Depth and operator complexity.
        )                                                                                                                               # End log message.
    return amg.aspreconditioner(), "native"                                                                                             # Return NativeAMG preconditioner.
