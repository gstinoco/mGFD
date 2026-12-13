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
        Secretary of Science, Humanities, Technology and Innovation, SECIHTI. México.
        Coordination of Scientific Research, CIC-UMSNH. México.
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

import logging
from typing import Any, Callable, List, Optional, Tuple

import numba as nb
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

logger = logging.getLogger(__name__)

# Supported AMG backend names.
SUPPORTED_AMG_BACKENDS: Tuple[str, ...] = (
    "auto",
    "pyamg",
    "native",
)


def _parse_amg_backend(amg_backend: Optional[str]) -> str:
    """
    _parse_amg_backend
    Validate and normalize the AMG backend selector ('auto', 'pyamg', 'native').

    Input:
        amg_backend     Optional[str]   AMG backend selector or None.

    Output:
        normalized      str             Canonical AMG backend name.
    """
    if amg_backend is None:
        return "auto"
    if not isinstance(amg_backend, str):
        raise ValueError(
            f"Unsupported amg_backend '{amg_backend}'. Supported backends: {SUPPORTED_AMG_BACKENDS}."
        )
    key = amg_backend.strip().lower()
    if key not in SUPPORTED_AMG_BACKENDS:
        raise ValueError(
            f"Unsupported amg_backend '{amg_backend}'. Supported backends: {SUPPORTED_AMG_BACKENDS}."
        )
    return key


@nb.njit(cache=True, fastmath=True)
def _greedy_aggregate_jit(
    indptr: np.ndarray, indices: np.ndarray, data: np.ndarray, n: int, theta: float
) -> Tuple[np.ndarray, int]:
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
    # Precompute the largest off-diagonal magnitude in each row to define
    # strong couplings |A_ij| >= theta * max_{k != i} |A_ik|.
    agg = np.full(n, -1, dtype=np.int64)
    row_max = np.zeros(n, dtype=np.float64)

    for i in range(n):
        mval = 0.0
        for p in range(indptr[i], indptr[i + 1]):
            j = indices[p]
            if j != i:
                av = abs(data[p])
                if av > mval:
                    mval = av
        row_max[i] = mval

    # Pass 1: form root aggregates from nodes whose entire strong neighborhood is free
    n_agg = 0
    for i in range(n):
        if agg[i] != -1:
            continue
        thr = theta * row_max[i]
        if thr <= 0.0:
            agg[i] = n_agg
            n_agg += 1
            continue
        all_free = True
        has_strong = False
        for p in range(indptr[i], indptr[i + 1]):
            j = indices[p]
            if j != i and abs(data[p]) >= thr:
                has_strong = True
                if agg[j] != -1:
                    all_free = False
                    break
        if has_strong and all_free:
            agg[i] = n_agg
            for p in range(indptr[i], indptr[i + 1]):
                j = indices[p]
                if j != i and abs(data[p]) >= thr:
                    agg[j] = n_agg
            n_agg += 1

    # Pass 2: attach remaining unaggregated nodes to their strongest aggregated neighbor
    for i in range(n):
        if agg[i] != -1:
            continue
        best_agg = -1
        best_val = 0.0
        for p in range(indptr[i], indptr[i + 1]):
            j = indices[p]
            if j != i and agg[j] != -1:
                av = abs(data[p])
                if av > best_val:
                    best_val = av
                    best_agg = agg[j]
        if best_agg != -1:
            agg[i] = best_agg

    # Pass 3: group any remaining unaggregated nodes into new aggregates with free neighbors
    for i in range(n):
        if agg[i] != -1:
            continue
        agg[i] = n_agg
        thr = theta * row_max[i]
        for p in range(indptr[i], indptr[i + 1]):
            j = indices[p]
            if j != i and agg[j] == -1 and abs(data[p]) >= thr:
                agg[j] = n_agg
        n_agg += 1

    return agg, n_agg


@nb.njit(cache=True, fastmath=True)
def _gauss_seidel_fwd_jit(
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    diag_inv: np.ndarray,
    x: np.ndarray,
    b: np.ndarray,
) -> None:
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
    n = x.shape[0]
    for i in range(n):
        s = b[i]
        for p in range(indptr[i], indptr[i + 1]):
            j = indices[p]
            if j != i:
                s -= data[p] * x[j]
        x[i] = s * diag_inv[i]


@nb.njit(cache=True, fastmath=True)
def _gauss_seidel_bwd_jit(
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    diag_inv: np.ndarray,
    x: np.ndarray,
    b: np.ndarray,
) -> None:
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
    n = x.shape[0]
    for i in range(n - 1, -1, -1):
        s = b[i]
        for p in range(indptr[i], indptr[i + 1]):
            j = indices[p]
            if j != i:
                s -= data[p] * x[j]
        x[i] = s * diag_inv[i]


_GPU_JACOBI_KERNEL: Any = None


def _get_gpu_jacobi_kernel() -> Any:
    """
    _get_gpu_jacobi_kernel
    Lazily compile and cache a fused CuPy elementwise kernel for damped Jacobi updates
    x <- x + w_dinv * (b - Ax), reducing GPU kernel-launch latency inside AMG V-cycles.

    Input:
        None

    Output:
        kernel                          Callable        Fused CuPy elementwise Jacobi update function.
    """
    global _GPU_JACOBI_KERNEL
    if _GPU_JACOBI_KERNEL is None:
        import cupy as cp

        @cp.fuse()
        def _jacobi_update(x: Any, w_dinv: Any, b: Any, Ax: Any) -> Any:
            return x + w_dinv * (b - Ax)

        _GPU_JACOBI_KERNEL = _jacobi_update
    return _GPU_JACOBI_KERNEL


class NativeAMG:
    """Zero-dependency Aggregation Algebraic Multigrid V-cycle engine (CPU and CUDA).

    Builds a multilevel Galerkin hierarchy :math:`A_{l+1} = R_l A_l P_l` via
    greedy strength-of-connection aggregation, selecting Smoothed Aggregation
    (SA-AMG) for symmetric/elliptic systems and Unsmoothed Aggregation (UA-AMG)
    for strongly non-symmetric upwind transport. Runs Numba symmetric
    Gauss-Seidel smoothing on CPU and VRAM-resident fused damped Jacobi
    smoothing on CUDA GPUs.

    Parameters
    ----------
    A : scipy.sparse.spmatrix
        Sparse system matrix (preferably positive diagonal).
    max_coarse : int, default=300
        Maximum dimension of the coarsest direct level.
    strength_theta : float, default=0.08
        Strength-of-connection threshold for aggregation.
    max_levels : int, default=15
        Maximum number of multigrid levels.
    smooth_sweeps : int, default=1
        Number of pre- and post-smoothing sweeps per V-cycle.
    smooth_prolongator : bool, optional
        Force smoothed (``True``) or unsmoothed (``False``) prolongator, or
        ``None`` for automatic asymmetry-based selection.
    device : {'cpu', 'cuda'}, default='cpu'
        Execution backend.
    """

    def __init__(
        self,
        A: sp.spmatrix,
        max_coarse: int = 300,
        strength_theta: float = 0.08,
        max_levels: int = 15,
        smooth_sweeps: int = 1,
        smooth_prolongator: Optional[bool] = None,
        device: str = "cpu",
    ) -> None:
        self.device = device.lower()
        self.smooth_sweeps = max(1, int(smooth_sweeps))
        self.levels: List[
            Tuple[
                sp.csr_matrix, np.ndarray, float, Optional[sp.csr_matrix], Optional[sp.csr_matrix]
            ]
        ] = []
        self._coarse_solve: Optional[Callable[[np.ndarray], np.ndarray]] = None
        self._gpu_levels: List[Tuple[Any, Any, Any, Any]] = []
        self._coarse_inv_gpu: Any = None
        self._gpu_jacobi_fn: Any = None

        # 1. Construct multilevel Galerkin hierarchy on CPU CSR matrices.
        # Measure scale-invariant diagonal-normalized asymmetry to pick Smoothed
        # Aggregation (SA-AMG) for elliptic systems or Unsmoothed Aggregation
        # (UA-AMG) for strongly non-symmetric upwind transport.
        A_cur = A.tocsr().astype(np.float64)
        if smooth_prolongator is None:
            d0 = np.asarray(A_cur.diagonal(), dtype=np.float64)
            d0_inv = np.where(np.abs(d0) > 1e-15, 1.0 / d0, 0.0)
            A_norm = (sp.diags(d0_inv, format="csr") @ A_cur).tocsr()
            diff_norm = A_norm - A_norm.T
            if diff_norm.nnz == 0:
                use_smoothed = True
            else:
                asym_ratio = float(spla.norm(diff_norm)) / max(float(spla.norm(A_norm)), 1e-30)
                use_smoothed = asym_ratio <= 0.50
        else:
            use_smoothed = bool(smooth_prolongator)
        self.use_smoothed_prolongator: bool = use_smoothed

        for _ in range(max(1, int(max_levels))):
            n = int(A_cur.shape[0])
            diag = np.asarray(A_cur.diagonal(), dtype=np.float64)
            diag_inv = np.where(np.abs(diag) > 1e-15, 1.0 / diag, 0.0)

            if n <= int(max_coarse):
                self.levels.append((A_cur, diag_inv, 1.0, None, None))
                break

            agg, n_agg = _greedy_aggregate_jit(
                A_cur.indptr, A_cur.indices, A_cur.data, n, float(strength_theta)
            )
            if n_agg >= int(0.85 * n) or n_agg < 2:
                self.levels.append((A_cur, diag_inv, 1.0, None, None))
                break

            T = sp.csr_matrix((np.ones(n, dtype=np.float64), (np.arange(n), agg)), shape=(n, n_agg))

            # Estimate spectral radius rho(D^{-1} A) via 8 power iterations for optimal damping
            if use_smoothed or self.device != "cpu":
                v = np.ones(n, dtype=np.float64) / np.sqrt(float(n))
                for _p in range(8):
                    w = diag_inv * (A_cur @ v)
                    nw = float(np.linalg.norm(w))
                    if nw <= 1e-15:
                        break
                    v = w / nw
                rho = max(float(np.linalg.norm(diag_inv * (A_cur @ v))), 1.0)
                omega = 4.0 / (3.0 * rho)
            else:
                omega = 1.0

            if use_smoothed:
                Dinv_A = sp.diags(diag_inv, format="csr") @ A_cur
                P = (T - omega * (Dinv_A @ T)).tocsr()
            else:
                P = T
            R = P.T.tocsr()
            self.levels.append((A_cur, diag_inv, omega, P, R))
            A_cur = (R @ A_cur @ P).tocsr()
        else:
            diag_c = np.asarray(A_cur.diagonal(), dtype=np.float64)
            diag_inv_c = np.where(np.abs(diag_c) > 1e-15, 1.0 / diag_c, 0.0)
            self.levels.append((A_cur, diag_inv_c, 1.0, None, None))

        # 2. Prepare coarsest solver and optional CUDA VRAM hierarchy transfer
        A_coarsest = self.levels[-1][0]
        if self.device == "cpu":
            try:
                self._coarse_solve = spla.factorized(A_coarsest.tocsc())
            except RuntimeError:
                A_pinv = np.linalg.pinv(A_coarsest.toarray())
                self._coarse_solve = lambda rhs: A_pinv @ rhs
        else:
            import cupy as cp
            import cupyx.scipy.sparse as cpsp

            self._gpu_jacobi_fn = _get_gpu_jacobi_kernel()
            for A_l, dinv_l, om_l, P_l, R_l in self.levels:
                if P_l is None or R_l is None:
                    A_dense = A_l.toarray()
                    try:
                        A_inv = np.linalg.inv(A_dense)
                    except np.linalg.LinAlgError:
                        A_inv = np.linalg.pinv(A_dense)
                    self._coarse_inv_gpu = cp.asarray(A_inv, dtype=cp.float64)
                    self._gpu_levels.append((cpsp.csr_matrix(A_l), None, None, None))
                else:
                    wj_l = 0.5 * om_l
                    w_dinv_gpu = cp.asarray(wj_l * dinv_l, dtype=cp.float64)
                    self._gpu_levels.append(
                        (
                            cpsp.csr_matrix(A_l),
                            w_dinv_gpu,
                            cpsp.csr_matrix(P_l),
                            cpsp.csr_matrix(R_l),
                        )
                    )

    @property
    def num_levels(self) -> int:
        """Total number of levels in the multigrid hierarchy (``>= 1``)."""
        return len(self.levels)

    @property
    def operator_complexity(self) -> float:
        """AMG operator complexity :math:`\\sum_l \\mathrm{nnz}(A_l) / \\mathrm{nnz}(A_0)`."""
        nnz0 = max(1, int(self.levels[0][0].nnz))
        return float(sum(int(lv[0].nnz) for lv in self.levels)) / float(nnz0)

    def _vcycle_cpu(self, lvl: int, b: np.ndarray) -> np.ndarray:
        """Apply one symmetric AMG V-cycle on CPU using Numba Gauss-Seidel smoothing."""
        A, diag_inv, _, P, R = self.levels[lvl]
        if P is None or R is None:
            assert self._coarse_solve is not None
            return np.asarray(self._coarse_solve(b), dtype=np.float64)

        # Pre-smooth on fine grid, restrict residual, solve coarse error recursively,
        # prolongate correction back to fine grid, and post-smooth symmetrically.
        x = np.zeros_like(b, dtype=np.float64)
        for _ in range(self.smooth_sweeps):
            _gauss_seidel_fwd_jit(A.indptr, A.indices, A.data, diag_inv, x, b)
        r = b - A @ x
        rc = R @ r
        ec = self._vcycle_cpu(lvl + 1, rc)
        x += P @ ec
        for _ in range(self.smooth_sweeps):
            _gauss_seidel_bwd_jit(A.indptr, A.indices, A.data, diag_inv, x, b)
        return x

    def _vcycle_gpu(self, lvl: int, b: Any) -> Any:
        """Apply one VRAM-resident AMG V-cycle on CUDA using fused damped Jacobi smoothing."""
        A, w_dinv, P, R = self._gpu_levels[lvl]
        if P is None or R is None:
            return self._coarse_inv_gpu @ b

        j_fn = self._gpu_jacobi_fn
        x = w_dinv * b
        for _ in range(self.smooth_sweeps):
            x = j_fn(x, w_dinv, b, A @ x)
        r = b - A @ x
        ec = self._vcycle_gpu(lvl + 1, R @ r)
        x = x + P @ ec
        for _ in range(self.smooth_sweeps + 1):
            x = j_fn(x, w_dinv, b, A @ x)
        return x

    def aspreconditioner(self) -> Any:
        """Wrap the AMG V-cycle as a SciPy or CuPy ``LinearOperator`` for Krylov solvers.

        Returns
        -------
        LinearOperator
            Preconditioner operator compatible with SciPy or CuPy Krylov solvers.
        """
        n = int(self.levels[0][0].shape[0])
        if self.device == "cpu":
            return spla.LinearOperator(
                (n, n), matvec=lambda b: self._vcycle_cpu(0, b), dtype=np.float64
            )
        import cupyx.scipy.sparse.linalg as cpspla

        return cpspla.LinearOperator(
            (n, n), matvec=lambda b: self._vcycle_gpu(0, b), dtype=np.float64
        )

    def solve(
        self, b: Any, x0: Optional[Any] = None, tol: float = 1e-10, maxiter: int = 100
    ) -> Any:
        """Solve ``A x = b`` using standalone AMG V-cycle iterations.

        Parameters
        ----------
        b : ndarray or cupy.ndarray
            Right-hand side vector.
        x0 : ndarray or cupy.ndarray, optional
            Initial guess vector.
        tol : float, default=1e-10
            Relative residual stopping tolerance.
        maxiter : int, default=100
            Maximum number of V-cycle iterations.

        Returns
        -------
        ndarray or cupy.ndarray
            Approximate solution vector matching the backend type of ``self.device``.
        """
        if self.device == "cpu":
            A0 = self.levels[0][0]
            b_arr = np.asarray(b, dtype=np.float64)
            x = np.zeros_like(b_arr) if x0 is None else np.asarray(x0, dtype=np.float64).copy()
            b_norm = max(float(np.linalg.norm(b_arr)), 1e-30)
            for _ in range(int(maxiter)):
                r = b_arr - A0 @ x
                if float(np.linalg.norm(r)) / b_norm <= tol:
                    break
                x += self._vcycle_cpu(0, r)
            return x
        import cupy as cp

        A0_gpu = self._gpu_levels[0][0]
        b_gpu = cp.asarray(b, dtype=cp.float64)
        x_gpu = cp.zeros_like(b_gpu) if x0 is None else cp.asarray(x0, dtype=cp.float64).copy()
        b_norm = max(float(cp.linalg.norm(b_gpu)), 1e-30)
        for _ in range(int(maxiter)):
            r_gpu = b_gpu - A0_gpu @ x_gpu
            if float(cp.linalg.norm(r_gpu)) / b_norm <= tol:
                break
            x_gpu = x_gpu + self._vcycle_gpu(0, r_gpu)
        return x_gpu


def _build_amg_preconditioner(
    A: sp.csr_matrix, device: str = "cpu", amg_backend: str = "auto", verbose: bool = False
) -> Tuple[Any, str]:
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
    backend_norm = _parse_amg_backend(amg_backend)

    if device == "cpu" and backend_norm in ("auto", "pyamg"):
        try:
            import pyamg  # type: ignore[import-not-found]

            ml = pyamg.smoothed_aggregation_solver(A.tocsr())
            if verbose:
                logger.info(
                    f"\tAMG preconditioner initialized via PyAMG ({len(ml.levels)} levels)."
                )
            return ml.aspreconditioner(cycle="V"), "pyamg"
        except ImportError:
            if backend_norm == "pyamg":
                raise ImportError(
                    "PyAMG is not installed. Install it with 'pip install mGFD[amg]' or use amg_backend='native'."
                )

    if device == "cuda" and backend_norm == "pyamg":
        if verbose:
            logger.info("\tPyAMG is CPU-only; using VRAM-resident NativeAMG on CUDA.")

    amg = NativeAMG(A, device=device)
    if verbose:
        logger.info(
            f"\tAMG preconditioner initialized via NativeAMG on {device.upper()} "
            f"({amg.num_levels} levels, complexity={amg.operator_complexity:.2f})."
        )
    return amg.aspreconditioner(), "native"
