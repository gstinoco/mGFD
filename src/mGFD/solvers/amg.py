"""
mGFD.solvers.amg - Algebraic Multigrid (AMG) Engine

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
    SUPPORTED_AMG_BACKENDS      Supported AMG backend selectors ('auto', 'pyamg', 'native').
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
        SIIIA MATH: Soluciones de Ingeniería. México.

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
import math
from typing import Any, Callable, List, Optional, Tuple

import numba as nb
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from mGFD.solvers._krylov import (
    csr_add_matvec_cpu,
    csr_matvec_cpu,
    csr_res_cpu,
    nrm2_cpu,
)

logger = logging.getLogger(__name__)

# Supported AMG backend names.
SUPPORTED_AMG_BACKENDS: Tuple[str, ...] = (
    "auto",
    "pyamg",
    "native",
)


def _parse_amg_backend(amg_backend: Optional[str]) -> str:
    """
    Validate and normalize the AMG backend selector ('auto', 'pyamg', 'native').

    Parameters
    ----------
    amg_backend : str, optional
        AMG backend selector or ``None``.

    Returns
    -------
    normalized : str
        Canonical AMG backend name.
    """
    if amg_backend is None:
        return "auto"
    if not isinstance(amg_backend, str):
        raise ValueError(
            f"Unsupported amg_backend '{amg_backend}'. "
            f"Supported backends: {SUPPORTED_AMG_BACKENDS}."
        )
    key = amg_backend.strip().lower()
    if key not in SUPPORTED_AMG_BACKENDS:
        raise ValueError(
            f"Unsupported amg_backend '{amg_backend}'. "
            f"Supported backends: {SUPPORTED_AMG_BACKENDS}."
        )
    return key


def _is_taussky_spd(A: sp.csr_matrix) -> bool:
    """
    Sufficient ``O(nnz)`` SPD test via Taussky's theorem (irreducibly diagonally dominant).

    Canonicalizes a private CSR copy (summing duplicates and eliminating explicit zeros),
    computes row off-diagonal sums with ``math.fsum``, and enforces zero dominance deficit
    (adding half the row asymmetry sum when ``A != A^T``). Returns ``True`` only when every
    row is weakly diagonally dominant with strictly positive diagonal and every connected
    component contains at least one strictly diagonally dominant row.
    """
    A_csr = A.tocsr().astype(np.float64, copy=True)
    A_csr.sum_duplicates()
    A_csr.eliminate_zeros()
    n = int(A_csr.shape[0])
    if n == 0:
        return True
    indptr = A_csr.indptr
    indices = A_csr.indices
    data = A_csr.data
    diag = np.asarray(A_csr.diagonal(), dtype=np.float64)
    if not np.all(diag > 1e-15):
        return False

    off_sum = np.zeros(n, dtype=np.float64)
    for i in range(n):
        off_vals: List[float] = []
        for p in range(indptr[i], indptr[i + 1]):
            if indices[p] != i:
                off_vals.append(abs(float(data[p])))
        off_sum[i] = math.fsum(off_vals)

    asym_half = np.zeros(n, dtype=np.float64)
    diff_sym = (A_csr - A_csr.T).tocsr()
    diff_sym.sum_duplicates()
    diff_sym.eliminate_zeros()
    if diff_sym.nnz > 0:
        d_ip = diff_sym.indptr
        d_val = diff_sym.data
        for i in range(n):
            row_asym = math.fsum(abs(float(d_val[p])) for p in range(d_ip[i], d_ip[i + 1]))
            asym_half[i] = 0.5 * row_asym

    req_bound = off_sum + asym_half
    if np.any(diag < req_bound):
        return False
    strict = diag > req_bound
    if not np.any(strict):
        return False

    visited = strict.copy()
    stack = [int(i) for i in np.where(strict)[0]]
    while stack:
        u = stack.pop()
        for p in range(indptr[u], indptr[u + 1]):
            v = int(indices[p])
            if v != u and (not visited[v]) and abs(float(data[p])) > 0.0:
                visited[v] = True
                stack.append(v)
    return bool(np.all(visited))


@nb.njit(cache=True, fastmath=True)
def _greedy_aggregate_jit(
    indptr: np.ndarray, indices: np.ndarray, data: np.ndarray, n: int, theta: float
) -> Tuple[np.ndarray, int]:
    """
    Perform three-pass uncoupled strength-of-connection aggregation for AMG.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointers.
    indices : ndarray of int32, shape (nnz,)
        CSR column indices.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero entries.
    n : int
        Number of rows/nodes at current level.
    theta : float
        Strength-of-connection drop threshold.

    Returns
    -------
    agg : ndarray of int64, shape (n,)
        Coarse aggregate index assigned to each fine node.
    n_agg : int
        Total number of coarse aggregates created.
    """
    # 1. Compute largest off-diagonal magnitude per row to define strong couplings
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

    # 2. Pass 1: form root aggregates from nodes whose strong neighborhood is free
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

    # 3. Pass 2: attach remaining unaggregated nodes to strongest aggregated neighbor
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

    # 4. Pass 3: group leftover unaggregated nodes into new aggregates with free neighbors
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
    Perform one in-place forward Gauss-Seidel smoothing sweep on ``A x = b``.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointers.
    indices : ndarray of int32, shape (nnz,)
        CSR column indices.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero entries.
    diag_inv : ndarray of float64, shape (n,)
        Reciprocal main diagonal ``1 / A_ii``.
    x : ndarray of float64, shape (n,)
        Current iterate updated in place.
    b : ndarray of float64, shape (n,)
        Right-hand side vector.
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
    Perform one in-place backward Gauss-Seidel smoothing sweep on ``A x = b``.

    Paired with ``_gauss_seidel_fwd_jit`` as pre/post-smoother, this keeps the
    V-cycle preconditioner symmetric whenever ``A`` is symmetric positive definite.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointers.
    indices : ndarray of int32, shape (nnz,)
        CSR column indices.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero entries.
    diag_inv : ndarray of float64, shape (n,)
        Reciprocal main diagonal ``1 / A_ii``.
    x : ndarray of float64, shape (n,)
        Current iterate updated in place.
    b : ndarray of float64, shape (n,)
        Right-hand side vector.
    """
    n = x.shape[0]
    for i in range(n - 1, -1, -1):
        s = b[i]
        for p in range(indptr[i], indptr[i + 1]):
            j = indices[p]
            if j != i:
                s -= data[p] * x[j]
        x[i] = s * diag_inv[i]


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _dense_lu_factor_jit(A: np.ndarray) -> Tuple[np.ndarray, np.ndarray, bool]:
    """
    Compute partial-pivoted Doolittle LU factorization for small dense AMG matrices.

    Parameters
    ----------
    A : ndarray of float64, shape (n, n)
        Dense coarsest-level system matrix.

    Returns
    -------
    LU : ndarray of float64, shape (n, n)
        Packed unit-lower and upper triangular factors.
    piv : ndarray of int64, shape (n,)
        Row permutation indices produced by partial pivoting.
    ok : bool
        ``True`` when all pivots exceed ``1e-14``, otherwise ``False``.
    """
    # 1. Copy input matrix and initialize row pivot permutation
    n = A.shape[0]
    LU = A.copy()
    piv = np.arange(n, dtype=np.int64)

    # 2. Factor column by column with partial pivoting
    for k in range(n):
        max_val = abs(LU[k, k])
        max_row = k
        for i in range(k + 1, n):
            av = abs(LU[i, k])
            if av > max_val:
                max_val = av
                max_row = i
        if max_val < 1e-14:
            return LU, piv, False
        if max_row != k:
            tmp_p = piv[k]
            piv[k] = piv[max_row]
            piv[max_row] = tmp_p
            for j in range(n):
                tmp_v = LU[k, j]
                LU[k, j] = LU[max_row, j]
                LU[max_row, j] = tmp_v

        # 3. Eliminate subdiagonal entries in column k
        inv_diag = 1.0 / LU[k, k]
        for i in range(k + 1, n):
            fac = LU[i, k] * inv_diag
            LU[i, k] = fac
            for j in range(k + 1, n):
                LU[i, j] -= fac * LU[k, j]
    return LU, piv, True


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _dense_lu_solve_jit(LU: np.ndarray, piv: np.ndarray, b: np.ndarray, out: np.ndarray) -> None:
    """
    Solve ``A x = b`` from precomputed ``_dense_lu_factor_jit`` factors.

    Parameters
    ----------
    LU : ndarray of float64, shape (n, n)
        Packed Doolittle LU factors returned by ``_dense_lu_factor_jit``.
    piv : ndarray of int64, shape (n,)
        Row permutation indices from partial pivoting.
    b : ndarray of float64, shape (n,)
        Right-hand side vector.
    out : ndarray of float64, shape (n,)
        Output buffer overwritten in place with the solution vector.
    """
    n = b.shape[0]
    for i in range(n):
        s = b[piv[i]]
        for j in range(i):
            s -= LU[i, j] * out[j]
        out[i] = s
    for i in range(n - 1, -1, -1):
        s = out[i]
        for j in range(i + 1, n):
            s -= LU[i, j] * out[j]
        out[i] = s / LU[i, i]


# Hybrid block-parallel Gauss-Seidel activates on very large clouds (>=450k nnz)
# where multi-core smoothing outperforms serial GS without degrading convergence.
_HYBRID_GS_NNZ_THRESHOLD: int = 450_000


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _block_locality_jit(indptr: np.ndarray, indices: np.ndarray, n: int, n_blocks: int) -> float:
    """
    Return the fraction of CSR off-diagonal entries inside contiguous row blocks.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    n : int
        Number of matrix rows.
    n_blocks : int
        Number of contiguous row blocks.

    Returns
    -------
    locality : float
        Ratio of intra-block off-diagonal entries to total off-diagonal entries.
    """
    blk = (n + n_blocks - 1) // n_blocks
    inside = 0
    total = 0
    for i in range(n):
        b_id = i // blk
        r0 = b_id * blk
        r1 = min(n, r0 + blk)
        for p in range(indptr[i], indptr[i + 1]):
            j = indices[p]
            if j != i:
                total += 1
                if r0 <= j < r1:
                    inside += 1
    return float(inside) / float(total) if total > 0 else 1.0


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _weighted_block_locality_jit(
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    n: int,
    n_blocks: int,
) -> float:
    """
    Return the magnitude-weighted fraction of CSR off-diagonal entries inside row blocks.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero entry values.
    n : int
        Number of matrix rows.
    n_blocks : int
        Number of contiguous row blocks.

    Returns
    -------
    locality : float
        Ratio of intra-block off-diagonal ``|A_ij|`` sum to total off-diagonal ``|A_ij|`` sum.
    """
    blk = (n + n_blocks - 1) // n_blocks
    inside_w = 0.0
    total_w = 0.0
    for i in range(n):
        b_id = i // blk
        r0 = b_id * blk
        r1 = min(n, r0 + blk)
        for p in range(indptr[i], indptr[i + 1]):
            j = indices[p]
            if j != i:
                w_ij = abs(data[p])
                total_w += w_ij
                if r0 <= j < r1:
                    inside_w += w_ij
    return inside_w / total_w if total_w > 0.0 else 1.0


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _hybrid_gs_spd_safe_jit(
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    n: int,
    n_blocks: int,
) -> bool:
    """
    Check Gershgorin positivity of ``D_B - A_cross`` for symmetric hybrid Gauss-Seidel.

    For symmetric ``A``, the forward-backward hybrid block Gauss-Seidel preconditioner
    is guaranteed SPD whenever ``D - A_cross`` is strictly diagonally dominant row-wise.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero entry values.
    n : int
        Number of matrix rows.
    n_blocks : int
        Number of contiguous row blocks.

    Returns
    -------
    safe : bool
        ``True`` if every row has positive diagonal strictly dominating cross-block couplings.
    """
    blk = (n + n_blocks - 1) // n_blocks
    for i in range(n):
        b_id = i // blk
        r0 = b_id * blk
        r1 = min(n, r0 + blk)
        diag_val = 0.0
        cross_sum = 0.0
        for p in range(indptr[i], indptr[i + 1]):
            j = indices[p]
            if j == i:
                diag_val = data[p]
            elif j < r0 or j >= r1:
                cross_sum += abs(data[p])
        if diag_val <= 1e-15 or cross_sum >= 0.999999 * diag_val:
            return False
    return True


@nb.njit(parallel=True, cache=True, fastmath=True, boundscheck=False)
def _hybrid_gs_fwd_jit(
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    diag_inv: np.ndarray,
    x_in: np.ndarray,
    x_out: np.ndarray,
    b: np.ndarray,
    n_blocks: int,
) -> None:
    """
    Run deterministic block-parallel forward Gauss-Seidel with Jacobi block edges.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero entry values.
    diag_inv : ndarray of float64, shape (n,)
        Reciprocal main diagonal ``1 / A_ii``.
    x_in : ndarray of float64, shape (n,)
        Input iterate vector read for cross-block and unvisited entries.
    x_out : ndarray of float64, shape (n,)
        Output iterate vector written in place per block.
    b : ndarray of float64, shape (n,)
        Right-hand side vector.
    n_blocks : int
        Number of parallel contiguous row blocks.
    """
    n = x_in.shape[0]
    blk = (n + n_blocks - 1) // n_blocks
    for blk_id in nb.prange(n_blocks):  # type: ignore
        r0 = blk_id * blk
        r1 = min(n, r0 + blk)
        for i in range(r0, r1):
            s = b[i]
            for p in range(indptr[i], indptr[i + 1]):
                j = indices[p]
                if j != i:
                    if r0 <= j < i:
                        s -= data[p] * x_out[j]
                    else:
                        s -= data[p] * x_in[j]
            x_out[i] = s * diag_inv[i]


@nb.njit(parallel=True, cache=True, fastmath=True, boundscheck=False)
def _hybrid_gs_bwd_jit(
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    diag_inv: np.ndarray,
    x_in: np.ndarray,
    x_out: np.ndarray,
    b: np.ndarray,
    n_blocks: int,
) -> None:
    """
    Run deterministic block-parallel backward Gauss-Seidel paired for SPD symmetry.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero entry values.
    diag_inv : ndarray of float64, shape (n,)
        Reciprocal main diagonal ``1 / A_ii``.
    x_in : ndarray of float64, shape (n,)
        Input iterate vector read for cross-block and unvisited entries.
    x_out : ndarray of float64, shape (n,)
        Output iterate vector written in place per block.
    b : ndarray of float64, shape (n,)
        Right-hand side vector.
    n_blocks : int
        Number of parallel contiguous row blocks.
    """
    n = x_in.shape[0]
    blk = (n + n_blocks - 1) // n_blocks
    for blk_id in nb.prange(n_blocks):  # type: ignore
        r0 = blk_id * blk
        r1 = min(n, r0 + blk)
        for i in range(r1 - 1, r0 - 1, -1):
            s = b[i]
            for p in range(indptr[i], indptr[i + 1]):
                j = indices[p]
                if j != i:
                    if i < j < r1:
                        s -= data[p] * x_out[j]
                    else:
                        s -= data[p] * x_in[j]
            x_out[i] = s * diag_inv[i]


_GPU_JACOBI_KERNEL: Any = None
_GPU_AMG_RAW_KERNELS: Any = None

_CUDA_AMG_KERNEL_SRC: str = r"""
extern "C" {
__global__ void mgfd_jacobi_first(int n, const double* __restrict__ w_dinv,
                                  const double* __restrict__ b, double* __restrict__ x_out) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) x_out[i] = w_dinv[i] * b[i];
}
__global__ void mgfd_jacobi_sweep(int n, const int* __restrict__ indptr,
                                  const int* __restrict__ indices, const double* __restrict__ data,
                                  const double* __restrict__ w_dinv, const double* __restrict__ b,
                                  const double* __restrict__ x_in, double* __restrict__ x_out) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    int p0 = indptr[i], p1 = indptr[i + 1];
    double s = 0.0;
    for (int k = p0; k < p1; ++k) s += data[k] * x_in[indices[k]];
    x_out[i] = x_in[i] + w_dinv[i] * (b[i] - s);
}
__global__ void mgfd_csr_res(int n, const int* __restrict__ indptr,
                             const int* __restrict__ indices, const double* __restrict__ data,
                             const double* __restrict__ x, const double* __restrict__ b,
                             double* __restrict__ r) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    int p0 = indptr[i], p1 = indptr[i + 1];
    double s = 0.0;
    for (int k = p0; k < p1; ++k) s += data[k] * x[indices[k]];
    r[i] = b[i] - s;
}
__global__ void mgfd_csr_spmv(int n, const int* __restrict__ indptr,
                              const int* __restrict__ indices, const double* __restrict__ data,
                              const double* __restrict__ x, double* __restrict__ y) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    int p0 = indptr[i], p1 = indptr[i + 1];
    double s = 0.0;
    for (int k = p0; k < p1; ++k) s += data[k] * x[indices[k]];
    y[i] = s;
}
__global__ void mgfd_csr_add_spmv(int n, const int* __restrict__ indptr,
                                  const int* __restrict__ indices, const double* __restrict__ data,
                                  const double* __restrict__ x, double* __restrict__ y) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    int p0 = indptr[i], p1 = indptr[i + 1];
    double s = 0.0;
    for (int k = p0; k < p1; ++k) s += data[k] * x[indices[k]];
    y[i] += s;
}
__global__ void mgfd_dense_mv(int n, const double* __restrict__ A,
                              const double* __restrict__ b, double* __restrict__ x) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const double* row = A + (size_t)i * n;
    double s = 0.0;
    for (int j = 0; j < n; ++j) s += row[j] * b[j];
    x[i] = s;
}
}
"""


def _get_gpu_amg_kernels() -> Tuple[Any, ...]:
    """
    Lazily compile native CUDA C kernels for graph-capturable GPU AMG V-cycles.

    Returns
    -------
    kernels : tuple of any
        Six compiled CuPy ``RawKernel`` functions: ``mgfd_jacobi_first``,
        ``mgfd_jacobi_sweep``, ``mgfd_csr_res``, ``mgfd_csr_spmv``,
        ``mgfd_csr_add_spmv``, and ``mgfd_dense_mv``.
    """
    global _GPU_AMG_RAW_KERNELS
    if _GPU_AMG_RAW_KERNELS is None:
        import cupy as cp

        mod = cp.RawModule(code=_CUDA_AMG_KERNEL_SRC)
        _GPU_AMG_RAW_KERNELS = (
            mod.get_function("mgfd_jacobi_first"),
            mod.get_function("mgfd_jacobi_sweep"),
            mod.get_function("mgfd_csr_res"),
            mod.get_function("mgfd_csr_spmv"),
            mod.get_function("mgfd_csr_add_spmv"),
            mod.get_function("mgfd_dense_mv"),
        )
    return _GPU_AMG_RAW_KERNELS


def _get_gpu_jacobi_kernel() -> Any:
    """
    Lazily compile a fused CuPy elementwise kernel for damped Jacobi updates.

    Computes ``x + w_dinv * (b - Ax)`` in one kernel launch to lower launch
    overhead inside eager GPU AMG V-cycles.

    Returns
    -------
    kernel : callable
        Fused CuPy elementwise Jacobi update function.
    """
    global _GPU_JACOBI_KERNEL

    # 1. Compile and cache fused CuPy elementwise Jacobi update on first call
    if _GPU_JACOBI_KERNEL is None:
        import cupy as cp

        @cp.fuse()
        def _jacobi_update(x: Any, w_dinv: Any, b: Any, Ax: Any) -> Any:
            """
            Compute fused GPU damped-Jacobi update ``x + w_dinv * (b - Ax)``.

            Parameters
            ----------
            x : cupy.ndarray of float64, shape (n,)
                Current iterate vector on GPU.
            w_dinv : cupy.ndarray of float64, shape (n,)
                Damped reciprocal diagonal weights ``omega * D^{-1}``.
            b : cupy.ndarray of float64, shape (n,)
                Right-hand side vector on GPU.
            Ax : cupy.ndarray of float64, shape (n,)
                Matrix-vector product ``A @ x`` on GPU.

            Returns
            -------
            x_next : cupy.ndarray of float64, shape (n,)
                Updated iterate vector on GPU.
            """
            return x + w_dinv * (b - Ax)

        _GPU_JACOBI_KERNEL = _jacobi_update

    # 2. Return cached Jacobi update kernel
    return _GPU_JACOBI_KERNEL


class NativeAMG:
    """
    Zero-dependency Aggregation Algebraic Multigrid V-cycle engine (CPU and CUDA).

    Builds a multilevel Galerkin hierarchy $A_{l+1} = R_l A_l P_l$ via
    greedy strength-of-connection aggregation, selecting Smoothed Aggregation
    (SA-AMG) for symmetric/elliptic systems and Unsmoothed Aggregation (UA-AMG)
    for strongly non-symmetric upwind transport. Runs Numba symmetric
    Gauss-Seidel smoothing on CPU and VRAM-resident fused damped Jacobi
    smoothing on CUDA GPUs.

    Parameters
    ----------
    A : scipy.sparse.spmatrix of float64, shape (n, n)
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
    allow_hybrid_gs : bool, default=True
        Permit hybrid block-parallel symmetric Gauss-Seidel on large CPU levels
        when weighted locality and SPD safety checks pass.
    require_spd : bool, default=False
        Disable hybrid block-parallel smoothing so CPU V-cycles stay strictly SPD
        for PCG.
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
        allow_hybrid_gs: bool = True,
        require_spd: bool = False,
        gpu_vcycle_mode: str = "graph",
    ) -> None:
        """
        Construct the multilevel aggregation hierarchy and smoother buffers.

        ``is_spd_compatible`` checks smoother and coarse-level compatibility
        under the assumption of an SPD input matrix ``A`` (not an arbitrary
        eigenvalue proof). ``is_certified_spd`` additionally requires a
        sufficient test (Taussky dominance or dense Cholesky for single-level
        systems with ``n <= 400``).
        """
        # 1. Initialize solver configuration and level containers
        self.device = device.lower()
        self.gpu_vcycle_mode = str(gpu_vcycle_mode).strip().lower()
        if self.gpu_vcycle_mode not in ("graph", "raw_eager", "cupy_eager"):
            raise ValueError(
                f"Unsupported gpu_vcycle_mode '{gpu_vcycle_mode}'. "
                "Expected 'graph', 'raw_eager', or 'cupy_eager'."
            )
        self.smooth_sweeps = max(1, int(smooth_sweeps))
        self.levels: List[
            Tuple[
                sp.csr_matrix, np.ndarray, float, Optional[sp.csr_matrix], Optional[sp.csr_matrix]
            ]
        ] = []
        self._level_rho_gersh: List[float] = []
        self._coarse_solve: Optional[Callable[[np.ndarray], np.ndarray]] = None
        self._cpu_level_arrays: List[
            Tuple[
                np.ndarray,
                np.ndarray,
                np.ndarray,
                np.ndarray,
                Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
                Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]],
                np.ndarray,
                np.ndarray,
                np.ndarray,
                bool,
                int,
            ]
        ] = []
        self._gpu_levels: List[Tuple[Any, Any, Any, Any]] = []
        self._gpu_raw_levels: List[Tuple[Any, ...]] = []
        self._gpu_raw_kernels: Any = None
        self._coarse_inv_gpu: Any = None
        self._gpu_jacobi_fn: Any = None
        self._gpu_vcycle_graph: Any = None
        self._gpu_graph_b: Any = None
        self._gpu_graph_x: Any = None
        self.cuda_graph_captured: bool = False
        self.cuda_graph_replays: int = 0
        self.is_spd_compatible: bool = False
        self.is_certified_spd: bool = False
        self.max_coarse_size: int = 0

        # 2. Construct multilevel Galerkin hierarchy on CPU CSR matrices
        # Measure scale-invariant diagonal-normalized asymmetry to pick Smoothed
        # Aggregation (SA-AMG) for elliptic systems or Unsmoothed Aggregation
        # (UA-AMG) for strongly non-symmetric upwind transport.
        A_cur = A.tocsr().astype(np.float64)
        A_input = A_cur
        self._input_pos_diag: bool = bool(np.all(np.asarray(A_cur.diagonal(), dtype=np.float64) > 1e-15))
        diff_sym = A_cur - A_cur.T
        if diff_sym.nnz == 0:
            is_sym = True
        else:
            is_sym = float(spla.norm(diff_sym)) <= 1e-10 * max(float(spla.norm(A_cur)), 1e-30)
        self.is_symmetric: bool = is_sym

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
                self._level_rho_gersh.append(1.0)
                break

            agg, n_agg = _greedy_aggregate_jit(
                A_cur.indptr, A_cur.indices, A_cur.data, n, float(strength_theta)
            )
            if n_agg >= int(0.85 * n) or n_agg < 2:
                self.levels.append((A_cur, diag_inv, 1.0, None, None))
                self._level_rho_gersh.append(1.0)
                break

            T = sp.csr_matrix((np.ones(n, dtype=np.float64), (np.arange(n), agg)), shape=(n, n_agg))

            # Estimate spectral radius rho(D^{-1} A) using a non-constant deterministic
            # start vector and safeguard with Gershgorin bound so damping stays stable.
            row_abs_sum = np.asarray(np.abs(A_cur).sum(axis=1), dtype=np.float64).ravel()
            rho_gersh = max(float(np.max(np.abs(diag_inv) * row_abs_sum)), 1.0)
            if use_smoothed or self.device != "cpu":
                rng_p = np.random.default_rng(12345)
                v = rng_p.standard_normal(n)
                v /= max(nrm2_cpu(v), 1e-30)
                for _p in range(16):
                    w = diag_inv * (A_cur @ v)
                    nw = nrm2_cpu(w)
                    if nw <= 1e-15:
                        break
                    v = w / nw
                rho_pow = nrm2_cpu(diag_inv * (A_cur @ v))
                if is_sym or require_spd:
                    rho = max(rho_pow, 0.5 * rho_gersh, 1.0)
                else:
                    rho = max(rho_pow, 1.0)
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
            self._level_rho_gersh.append(rho_gersh)
            A_cur = (R @ A_cur @ P).tocsr()
        else:
            diag_c = np.asarray(A_cur.diagonal(), dtype=np.float64)
            diag_inv_c = np.where(np.abs(diag_c) > 1e-15, 1.0 / diag_c, 0.0)
            self.levels.append((A_cur, diag_inv_c, 1.0, None, None))
            self._level_rho_gersh.append(1.0)

        # 3. Prepare coarsest solver and pack CPU buffers or transfer hierarchy to CUDA
        A_coarsest = self.levels[-1][0]
        self.max_coarse_size = int(A_coarsest.shape[0])
        coarse_spd = True
        if is_sym and self._input_pos_diag and int(A_coarsest.shape[0]) <= 400:
            A_c_chk = A_coarsest.toarray()
            try:
                np.linalg.cholesky(0.5 * (A_c_chk + A_c_chk.T))
            except np.linalg.LinAlgError:
                coarse_spd = False
        input_taussky_spd = bool(is_sym and self._input_pos_diag and _is_taussky_spd(A_input))
        if self.device == "cpu":
            n_c = int(A_coarsest.shape[0])
            if n_c <= 400:
                A_dense = np.ascontiguousarray(A_coarsest.toarray(), dtype=np.float64)
                lu_mat, piv_arr, lu_ok = _dense_lu_factor_jit(A_dense)
                if lu_ok:
                    c_out = np.zeros(n_c, dtype=np.float64)

                    def _dense_coarse_solve(rhs: np.ndarray) -> np.ndarray:
                        """
                        Solve the coarsest AMG level via pre-factored Numba dense LU.

                        Parameters
                        ----------
                        rhs : ndarray of float64, shape (n_c,)
                            Coarsest-level right-hand side vector.

                        Returns
                        -------
                        x : ndarray of float64, shape (n_c,)
                            Coarsest-level solution buffer overwritten in place.
                        """
                        _dense_lu_solve_jit(lu_mat, piv_arr, rhs, c_out)
                        return c_out

                    self._coarse_solve = _dense_coarse_solve
                else:
                    A_pinv = np.linalg.pinv(A_dense)
                    self._coarse_solve = lambda rhs: A_pinv @ rhs
            else:
                try:
                    self._coarse_solve = spla.factorized(A_coarsest.tocsc())
                except RuntimeError:
                    A_pinv = np.linalg.pinv(A_coarsest.toarray())
                    self._coarse_solve = lambda rhs: A_pinv @ rhs

            # Pre-pack contiguous int32/float64 CSR views and reusable level work buffers.
            # Enable Hybrid Block-Parallel Symmetric Gauss-Seidel only when allowed,
            # weighted intra-block locality >= 80%, and (for symmetric A) Gershgorin
            # dominance guarantees D - A_cross is SPD.
            n_blk_cap = min(max(1, int(nb.get_num_threads())), 8)
            all_hyb_safe = True
            for A_l, dinv_l, _, P_l, R_l in self.levels:
                n_l = int(A_l.shape[0])
                a_ip = np.ascontiguousarray(A_l.indptr, dtype=np.int32)
                a_ix = np.ascontiguousarray(A_l.indices, dtype=np.int32)
                a_dt = np.ascontiguousarray(A_l.data, dtype=np.float64)
                d_inv = np.ascontiguousarray(dinv_l, dtype=np.float64)
                use_hyb = False
                if (
                    allow_hybrid_gs
                    and (not require_spd)
                    and P_l is not None
                    and R_l is not None
                    and a_dt.shape[0] >= _HYBRID_GS_NNZ_THRESHOLD
                    and n_blk_cap > 1
                ):
                    loc_ok = _weighted_block_locality_jit(a_ip, a_ix, a_dt, n_l, n_blk_cap) >= 0.80
                    spd_ok = (
                        _hybrid_gs_spd_safe_jit(a_ip, a_ix, a_dt, n_l, n_blk_cap)
                        if is_sym
                        else True
                    )
                    use_hyb = bool(loc_ok and spd_ok)
                    if use_hyb and is_sym and not spd_ok:
                        all_hyb_safe = False
                if P_l is not None and R_l is not None:
                    p_tup: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]] = (
                        np.ascontiguousarray(P_l.indptr, dtype=np.int32),
                        np.ascontiguousarray(P_l.indices, dtype=np.int32),
                        np.ascontiguousarray(P_l.data, dtype=np.float64),
                    )
                    r_tup: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]] = (
                        np.ascontiguousarray(R_l.indptr, dtype=np.int32),
                        np.ascontiguousarray(R_l.indices, dtype=np.int32),
                        np.ascontiguousarray(R_l.data, dtype=np.float64),
                    )
                    rc_buf = np.zeros(int(R_l.shape[0]), dtype=np.float64)
                else:
                    p_tup = None
                    r_tup = None
                    rc_buf = np.empty(0, dtype=np.float64)
                self._cpu_level_arrays.append(
                    (
                        a_ip,
                        a_ix,
                        a_dt,
                        d_inv,
                        p_tup,
                        r_tup,
                        np.zeros(n_l, dtype=np.float64),
                        np.zeros(n_l, dtype=np.float64),
                        rc_buf,
                        use_hyb,
                        n_blk_cap,
                    )
                )
            self.is_spd_compatible = bool(
                is_sym and self._input_pos_diag and all_hyb_safe and coarse_spd
            )
            self.is_certified_spd = bool(
                self.is_spd_compatible
                and (input_taussky_spd or (int(A_input.shape[0]) <= 400 and coarse_spd and len(self.levels) == 1))
            )
        else:
            import cupy as cp
            import cupyx.scipy.sparse as cpsp

            self._gpu_jacobi_fn = _get_gpu_jacobi_kernel()
            for (A_l, dinv_l, om_l, P_l, R_l), rho_g_l in zip(self.levels, self._level_rho_gersh):
                if P_l is None or R_l is None:
                    A_dense = A_l.toarray()
                    try:
                        A_inv = np.linalg.inv(A_dense)
                    except np.linalg.LinAlgError:
                        A_inv = np.linalg.pinv(A_dense)
                    self._coarse_inv_gpu = cp.ascontiguousarray(cp.asarray(A_inv, dtype=cp.float64))
                    self._gpu_levels.append((cpsp.csr_matrix(A_l), None, None, None))
                else:
                    wj_l = min(0.5 * om_l, 1.5 / max(rho_g_l, 1.0))
                    w_dinv_gpu = cp.ascontiguousarray(cp.asarray(wj_l * dinv_l, dtype=cp.float64))
                    self._gpu_levels.append(
                        (
                            cpsp.csr_matrix(A_l),
                            w_dinv_gpu,
                            cpsp.csr_matrix(P_l),
                            cpsp.csr_matrix(R_l),
                        )
                    )
            self.is_spd_compatible = bool(is_sym and self._input_pos_diag and coarse_spd)
            self.is_certified_spd = bool(
                self.is_spd_compatible
                and (input_taussky_spd or (int(A_input.shape[0]) <= 400 and coarse_spd and len(self.levels) == 1))
            )

            # Build fused native CUDA C RawKernel levels (for both graph replay and
            # matched raw_eager baselines), skipping only when cupy_eager is forced.
            if self.gpu_vcycle_mode != "cupy_eager":
                try:
                    self._gpu_raw_kernels = _get_gpu_amg_kernels()
                    for A_g, w_dinv_g, P_g, R_g in self._gpu_levels:
                        n_g = int(A_g.shape[0])
                        a_ip_g = cp.ascontiguousarray(A_g.indptr, dtype=cp.int32)
                        a_ix_g = cp.ascontiguousarray(A_g.indices, dtype=cp.int32)
                        a_dt_g = cp.ascontiguousarray(A_g.data, dtype=cp.float64)
                        b_buf = cp.zeros(n_g, dtype=cp.float64)
                        xa = cp.zeros(n_g, dtype=cp.float64)
                        xb = cp.zeros(n_g, dtype=cp.float64)
                        r_buf = cp.zeros(n_g, dtype=cp.float64)
                        if P_g is not None and R_g is not None:
                            p_ip_g = cp.ascontiguousarray(P_g.indptr, dtype=cp.int32)
                            p_ix_g = cp.ascontiguousarray(P_g.indices, dtype=cp.int32)
                            p_dt_g = cp.ascontiguousarray(P_g.data, dtype=cp.float64)
                            r_ip_g = cp.ascontiguousarray(R_g.indptr, dtype=cp.int32)
                            r_ix_g = cp.ascontiguousarray(R_g.indices, dtype=cp.int32)
                            r_dt_g = cp.ascontiguousarray(R_g.data, dtype=cp.float64)
                            nc_g = int(R_g.shape[0])
                        else:
                            p_ip_g = p_ix_g = p_dt_g = None
                            r_ip_g = r_ix_g = r_dt_g = None
                            nc_g = 0
                        self._gpu_raw_levels.append(
                            (
                                n_g,
                                a_ip_g,
                                a_ix_g,
                                a_dt_g,
                                w_dinv_g,
                                p_ip_g,
                                p_ix_g,
                                p_dt_g,
                                r_ip_g,
                                r_ix_g,
                                r_dt_g,
                                nc_g,
                                b_buf,
                                xa,
                                xb,
                                r_buf,
                            )
                        )
                    self._gpu_graph_b = self._gpu_raw_levels[0][12]
                    if self.gpu_vcycle_mode == "graph":
                        cap_stream = cp.cuda.Stream(non_blocking=True)
                        with cap_stream:
                            _ = self._run_gpu_raw_vcycle(0)
                            cap_stream.synchronize()
                            cap_stream.begin_capture()
                            x_out_g = self._run_gpu_raw_vcycle(0)
                            graph = cap_stream.end_capture()
                        cap_stream.synchronize()
                        self._gpu_graph_x = x_out_g
                        self._gpu_vcycle_graph = graph
                        self.cuda_graph_captured = True
                        logger.debug(
                            f"\tNativeAMG CUDA Graph captured ({self.num_levels} levels, "
                            f"coarse={self.max_coarse_size})."
                        )
                except Exception as exc:
                    self._gpu_vcycle_graph = None
                    self._gpu_raw_levels = []
                    self.cuda_graph_captured = False
                    logger.debug(f"\tNativeAMG CUDA Graph capture fell back to eager mode: {exc}")

    @property
    def num_levels(self) -> int:
        """
        Total number of levels in the multigrid hierarchy (``>= 1``).

        Returns
        -------
        n_levels : int
            Count of fine-to-coarse hierarchy levels.
        """
        return len(self.levels)

    @property
    def operator_complexity(self) -> float:
        """
        Compute AMG operator complexity $\\sum_l \\mathrm{nnz}(A_l) / \\mathrm{nnz}(A_0)$.

        Returns
        -------
        complexity : float
            Ratio of total hierarchy non-zeros to finest-level non-zeros.
        """
        nnz0 = max(1, int(self.levels[0][0].nnz))
        return float(sum(int(lv[0].nnz) for lv in self.levels)) / float(nnz0)

    def _vcycle_cpu(self, lvl: int, b: np.ndarray) -> np.ndarray:
        """
        Apply one symmetric AMG V-cycle on CPU using Numba Gauss-Seidel and CSR SpMV.

        Parameters
        ----------
        lvl : int
            Zero-based hierarchy level index.
        b : ndarray of float64, shape (n_l,)
            Right-hand side vector at level ``lvl``.

        Returns
        -------
        x : ndarray of float64, shape (n_l,)
            Approximate V-cycle correction vector at level ``lvl``.
        """
        # 1. Unpack level arrays and handle coarsest direct solve
        (
            a_ip,
            a_ix,
            a_dt,
            diag_inv,
            p_tup,
            r_tup,
            x_buf,
            r_buf,
            rc_buf,
            use_hyb,
            n_blk,
        ) = self._cpu_level_arrays[lvl]
        if p_tup is None or r_tup is None:
            assert self._coarse_solve is not None
            return np.asarray(self._coarse_solve(b), dtype=np.float64)

        # 2. Run block-parallel hybrid symmetric Gauss-Seidel V-cycle when enabled
        x_buf.fill(0.0)
        if use_hyb:
            cur, nxt = x_buf, r_buf
            for _ in range(self.smooth_sweeps):
                _hybrid_gs_fwd_jit(a_ip, a_ix, a_dt, diag_inv, cur, nxt, b, n_blk)
                cur, nxt = nxt, cur
            csr_res_cpu(a_ip, a_ix, a_dt, cur, b, nxt)
            csr_matvec_cpu(r_tup[0], r_tup[1], r_tup[2], nxt, rc_buf)
            ec = self._vcycle_cpu(lvl + 1, rc_buf)
            csr_add_matvec_cpu(p_tup[0], p_tup[1], p_tup[2], ec, cur)
            for _ in range(self.smooth_sweeps):
                _hybrid_gs_bwd_jit(a_ip, a_ix, a_dt, diag_inv, cur, nxt, b, n_blk)
                cur, nxt = nxt, cur
            return cur.copy() if lvl == 0 else cur

        # 3. Run serial symmetric Gauss-Seidel V-cycle
        for _ in range(self.smooth_sweeps):
            _gauss_seidel_fwd_jit(a_ip, a_ix, a_dt, diag_inv, x_buf, b)
        csr_res_cpu(a_ip, a_ix, a_dt, x_buf, b, r_buf)
        csr_matvec_cpu(r_tup[0], r_tup[1], r_tup[2], r_buf, rc_buf)
        ec = self._vcycle_cpu(lvl + 1, rc_buf)
        csr_add_matvec_cpu(p_tup[0], p_tup[1], p_tup[2], ec, x_buf)
        for _ in range(self.smooth_sweeps):
            _gauss_seidel_bwd_jit(a_ip, a_ix, a_dt, diag_inv, x_buf, b)
        return x_buf.copy() if lvl == 0 else x_buf

    def _run_gpu_raw_vcycle(self, lvl: int) -> Any:
        """
        Execute one RawKernel GPU V-cycle on pre-allocated buffers for CUDA Graph capture.

        Parameters
        ----------
        lvl : int
            Zero-based hierarchy level index.

        Returns
        -------
        x : cupy.ndarray of float64, shape (n_l,)
            Device output buffer containing the level ``lvl`` V-cycle result.
        """
        # 1. Unpack raw CUDA kernels and level buffers; solve coarsest grid directly
        k_j0, k_js, k_res, k_mv, k_add, k_dmv = self._gpu_raw_kernels
        (
            n,
            a_ip,
            a_ix,
            a_dt,
            w_dinv,
            p_ip,
            p_ix,
            p_dt,
            r_ip,
            r_ix,
            r_dt,
            nc,
            b_buf,
            xa,
            xb,
            r_buf,
        ) = self._gpu_raw_levels[lvl]
        blk = (128,)
        grd = ((n + 127) // 128,)
        if p_ip is None:
            k_dmv(grd, blk, (n, self._coarse_inv_gpu, b_buf, xa))
            return xa

        # 2. Run damped-Jacobi pre-smoothing and restrict residual to the coarse level
        k_j0(grd, blk, (n, w_dinv, b_buf, xa))
        cur, nxt = xa, xb
        for _ in range(self.smooth_sweeps):
            k_js(grd, blk, (n, a_ip, a_ix, a_dt, w_dinv, b_buf, cur, nxt))
            cur, nxt = nxt, cur
        k_res(grd, blk, (n, a_ip, a_ix, a_dt, cur, b_buf, r_buf))
        b_coarse = self._gpu_raw_levels[lvl + 1][12]
        k_mv(((nc + 127) // 128,), blk, (nc, r_ip, r_ix, r_dt, r_buf, b_coarse))

        # 3. Solve coarse level, prolongate correction, and run post-smoothing
        ec = self._run_gpu_raw_vcycle(lvl + 1)
        k_add(grd, blk, (n, p_ip, p_ix, p_dt, ec, cur))
        for _ in range(self.smooth_sweeps + 1):
            k_js(grd, blk, (n, a_ip, a_ix, a_dt, w_dinv, b_buf, cur, nxt))
            cur, nxt = nxt, cur
        return cur

    def _vcycle_gpu_eager(self, lvl: int, b: Any) -> Any:
        """
        Apply one eager VRAM-resident AMG V-cycle on CUDA with damped Jacobi smoothing.

        Parameters
        ----------
        lvl : int
            Zero-based hierarchy level index.
        b : cupy.ndarray of float64, shape (n_l,)
            Device right-hand side vector at level ``lvl``.

        Returns
        -------
        x : cupy.ndarray of float64, shape (n_l,)
            Device correction vector at level ``lvl``.
        """
        A, w_dinv, P, R = self._gpu_levels[lvl]
        if P is None or R is None:
            return self._coarse_inv_gpu @ b

        j_fn = self._gpu_jacobi_fn
        x = w_dinv * b
        for _ in range(self.smooth_sweeps):
            x = j_fn(x, w_dinv, b, A @ x)
        r = b - A @ x
        ec = self._vcycle_gpu_eager(lvl + 1, R @ r)
        x = x + P @ ec
        for _ in range(self.smooth_sweeps + 1):
            x = j_fn(x, w_dinv, b, A @ x)
        return x

    def _vcycle_gpu_raw_eager(self, b: Any) -> Any:
        """
        Execute one RawKernel GPU V-cycle eagerly on the same buffers used by CUDA Graphs.
        """
        self._gpu_raw_levels[0][12][:] = b
        x_out = self._run_gpu_raw_vcycle(0)
        return x_out.copy()

    def _vcycle_gpu(self, lvl: int, b: Any) -> Any:
        """
        Apply one VRAM-resident AMG V-cycle and replay the captured CUDA Graph at level 0.

        Parameters
        ----------
        lvl : int
            Zero-based hierarchy level index.
        b : cupy.ndarray of float64, shape (n_l,)
            Device right-hand side vector at level ``lvl``.

        Returns
        -------
        x : cupy.ndarray of float64, shape (n_l,)
            Device correction vector at level ``lvl``.
        """
        if lvl == 0:
            if self.gpu_vcycle_mode == "graph" and self._gpu_vcycle_graph is not None:
                self._gpu_graph_b[:] = b
                self._gpu_vcycle_graph.launch()
                self.cuda_graph_replays += 1
                return self._gpu_graph_x.copy()
            if self.gpu_vcycle_mode == "raw_eager" and self._gpu_raw_levels:
                return self._vcycle_gpu_raw_eager(b)
        return self._vcycle_gpu_eager(lvl, b)

    def aspreconditioner(self) -> Any:
        """
        Wrap the AMG V-cycle as a SciPy or CuPy ``LinearOperator`` for Krylov solvers.

        Returns
        -------
        M : LinearOperator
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
        """
        Solve ``A x = b`` using standalone AMG V-cycle iterations.

        Parameters
        ----------
        b : ndarray or cupy.ndarray of float64, shape (n,)
            Right-hand side vector.
        x0 : ndarray or cupy.ndarray of float64, shape (n,), optional
            Initial guess vector.
        tol : float, default=1e-10
            Relative residual stopping tolerance.
        maxiter : int, default=100
            Maximum number of V-cycle iterations.

        Returns
        -------
        x : ndarray or cupy.ndarray of float64, shape (n,)
            Approximate solution vector matching the backend type of ``self.device``.
        """
        # 1. Execute standalone CPU V-cycle iterations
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

        # 2. Execute standalone CUDA V-cycle iterations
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
    A: sp.csr_matrix,
    device: str = "cpu",
    amg_backend: str = "auto",
    verbose: bool = False,
    require_spd: bool = False,
    gpu_vcycle_mode: str = "graph",
) -> Tuple[Any, str]:
    """
    Build an Algebraic Multigrid V-cycle preconditioner on CPU or CUDA.

    Uses PyAMG when requested or installed on CPU, and otherwise builds the
    built-in zero-dependency ``NativeAMG`` engine on CPU or CUDA GPU.

    Parameters
    ----------
    A : scipy.sparse.csr_matrix of float64, shape (n, n)
        Positive-diagonal sparse system matrix.
    device : str, default='cpu'
        Target hardware backend (``'cpu'`` or ``'cuda'``).
    amg_backend : str, default='auto'
        AMG backend selector (``'auto'``, ``'pyamg'``, or ``'native'``).
    verbose : bool, default=False
        Enable structured logging of selected AMG engine.
    require_spd : bool, default=False
        Force strictly SPD-compatible smoothing inside ``NativeAMG`` for PCG.

    Returns
    -------
    M : LinearOperator
        AMG V-cycle preconditioner operator.
    backend_used : str
        Actual backend used (``'pyamg'`` or ``'native'``).
    """
    # 1. Normalize backend selector and try PyAMG on CPU when eligible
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
                    "PyAMG is not installed. Install it with 'pip install mGFD[amg]' "
                    "or use amg_backend='native'."
                )

    # 2. Log fallback when PyAMG is requested on CUDA
    if device == "cuda" and backend_norm == "pyamg":
        if verbose:
            logger.info("\tPyAMG is CPU-only; using VRAM-resident NativeAMG on CUDA.")

    # 3. Build NativeAMG hierarchy and wrap as LinearOperator
    amg = NativeAMG(
        A, device=device, require_spd=require_spd, gpu_vcycle_mode=gpu_vcycle_mode
    )
    if verbose:
        logger.info(
            f"\tAMG preconditioner initialized via NativeAMG on {device.upper()} "
            f"({amg.num_levels} levels, complexity={amg.operator_complexity:.2f})."
        )
    op = amg.aspreconditioner()
    op._native_amg = amg
    return op, "native"
