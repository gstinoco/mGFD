"""
mGFD.solvers._krylov - Fused CPU and CUDA Krylov Solvers and Parallel CSR SpMV

Overview:
    Provides low-overhead, multi-threaded CPU CSR matrix-vector multiplication and
    zero-allocation Preconditioned Conjugate Gradient (PCG) and BiCGSTAB solvers
    designed for repeated transient PDE time-stepping:
      - 4-way unrolled parallel Numba CSR SpMV (`csr_matvec_cpu`) using `prange`
        for large matrices (`nnz >= 250_000`), zero-allocation C++ SciPy `csr_matvec`
        for medium matrices, and fast serial kernels otherwise.
      - Serial AVX2-vectorized Numba fused vector kernels (`dot`, `norm`, `axpy`,
        `s_norm`, `xr_norm`) avoiding multi-thread barrier overhead on L2-resident
        vectors.
      - Pre-allocated CPU Krylov workspaces (`CPUKrylovWorkspace`) eliminating
        SciPy's per-step allocations and Python loop overhead.
      - Fused-kernel CUDA PCG and BiCGSTAB workspaces (`CUDAKrylovWorkspace`)
        keeping scalar arithmetic on GPU device arrays and batching host-device
        convergence checks to remove `.item()` synchronization stalls.

Public API:
    csr_matvec_cpu              Parallel/serial 4-way unrolled Numba CSR SpMV y = A @ x.
    csr_res_cpu                 Parallel/serial fused residual r = b - A @ x.
    csr_add_matvec_cpu          Parallel/serial fused y += A @ x.
    nrm2_cpu                    Serial SIMD Euclidean norm (avoids OpenBLAS thread wakeup).
    CPUKrylovWorkspace          Reusable pre-allocated CPU Krylov solver (CG & BiCGSTAB).
    CUDAKrylovWorkspace         Reusable VRAM-resident CUDA Krylov solver (CG & BiCGSTAB).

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
from typing import Any, Callable, Optional, Tuple

import numba as nb
import numpy as np
import scipy.sparse as sp

logger = logging.getLogger(__name__)

try:
    from scipy.sparse._sparsetools import csr_matvec as _scipy_csr_matvec
except ImportError:  # pragma: no cover
    _scipy_csr_matvec = None

# Parallel CSR SpMV pays off over OpenMP thread barriers once nnz exceeds ~250k non-zeros;
# medium matrices (30k..250k) run fastest via zero-allocation C++ SciPy csr_matvec.
_PAR_NNZ_THRESHOLD: int = 250_000
_SMALL_SER_NNZ_THRESHOLD: int = 30_000


# Numba 4-way unrolled CSR SpMV kernels (serial and parallel).


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _csr_matvec_ser_jit(
    indptr: np.ndarray, indices: np.ndarray, data: np.ndarray, x: np.ndarray, out: np.ndarray
) -> None:
    """
    Compute serial 4-way unrolled CSR matrix-vector product ``out = A @ x``.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero entry values.
    x : ndarray of float64, shape (m,)
        Input vector.
    out : ndarray of float64, shape (n,)
        Output buffer overwritten in place.
    """
    n = indptr.shape[0] - 1
    for i in range(n):
        p0 = indptr[i]
        p1 = indptr[i + 1]
        s0 = 0.0
        s1 = 0.0
        s2 = 0.0
        s3 = 0.0
        k = p0
        while k + 3 < p1:
            s0 += data[k] * x[indices[k]]
            s1 += data[k + 1] * x[indices[k + 1]]
            s2 += data[k + 2] * x[indices[k + 2]]
            s3 += data[k + 3] * x[indices[k + 3]]
            k += 4
        s = (s0 + s1) + (s2 + s3)
        while k < p1:
            s += data[k] * x[indices[k]]
            k += 1
        out[i] = s


@nb.njit(parallel=True, cache=True, fastmath=True, boundscheck=False)
def _csr_matvec_par_jit(
    indptr: np.ndarray, indices: np.ndarray, data: np.ndarray, x: np.ndarray, out: np.ndarray
) -> None:
    """
    Compute parallel 4-way unrolled CSR matrix-vector product ``out = A @ x``.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero entry values.
    x : ndarray of float64, shape (m,)
        Input vector.
    out : ndarray of float64, shape (n,)
        Output buffer overwritten in place.
    """
    n = indptr.shape[0] - 1
    for i in nb.prange(n):  # type: ignore
        p0 = indptr[i]
        p1 = indptr[i + 1]
        s0 = 0.0
        s1 = 0.0
        s2 = 0.0
        s3 = 0.0
        k = p0
        while k + 3 < p1:
            s0 += data[k] * x[indices[k]]
            s1 += data[k + 1] * x[indices[k + 1]]
            s2 += data[k + 2] * x[indices[k + 2]]
            s3 += data[k + 3] * x[indices[k + 3]]
            k += 4
        s = (s0 + s1) + (s2 + s3)
        while k < p1:
            s += data[k] * x[indices[k]]
            k += 1
        out[i] = s


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _csr_res_ser_jit(
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    x: np.ndarray,
    b: np.ndarray,
    out: np.ndarray,
) -> None:
    """
    Compute serial fused CSR residual ``out = b - A @ x``.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero entry values.
    x : ndarray of float64, shape (n,)
        Current solution iterate.
    b : ndarray of float64, shape (n,)
        Right-hand side vector.
    out : ndarray of float64, shape (n,)
        Residual buffer overwritten in place.
    """
    n = indptr.shape[0] - 1
    for i in range(n):
        p0 = indptr[i]
        p1 = indptr[i + 1]
        s0 = 0.0
        s1 = 0.0
        s2 = 0.0
        s3 = 0.0
        k = p0
        while k + 3 < p1:
            s0 += data[k] * x[indices[k]]
            s1 += data[k + 1] * x[indices[k + 1]]
            s2 += data[k + 2] * x[indices[k + 2]]
            s3 += data[k + 3] * x[indices[k + 3]]
            k += 4
        s = (s0 + s1) + (s2 + s3)
        while k < p1:
            s += data[k] * x[indices[k]]
            k += 1
        out[i] = b[i] - s


@nb.njit(parallel=True, cache=True, fastmath=True, boundscheck=False)
def _csr_res_par_jit(
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    x: np.ndarray,
    b: np.ndarray,
    out: np.ndarray,
) -> None:
    """
    Compute parallel fused CSR residual ``out = b - A @ x``.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero entry values.
    x : ndarray of float64, shape (n,)
        Current solution iterate.
    b : ndarray of float64, shape (n,)
        Right-hand side vector.
    out : ndarray of float64, shape (n,)
        Residual buffer overwritten in place.
    """
    n = indptr.shape[0] - 1
    for i in nb.prange(n):  # type: ignore
        p0 = indptr[i]
        p1 = indptr[i + 1]
        s0 = 0.0
        s1 = 0.0
        s2 = 0.0
        s3 = 0.0
        k = p0
        while k + 3 < p1:
            s0 += data[k] * x[indices[k]]
            s1 += data[k + 1] * x[indices[k + 1]]
            s2 += data[k + 2] * x[indices[k + 2]]
            s3 += data[k + 3] * x[indices[k + 3]]
            k += 4
        s = (s0 + s1) + (s2 + s3)
        while k < p1:
            s += data[k] * x[indices[k]]
            k += 1
        out[i] = b[i] - s


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _csr_add_matvec_ser_jit(
    indptr: np.ndarray, indices: np.ndarray, data: np.ndarray, x: np.ndarray, out: np.ndarray
) -> None:
    """
    Accumulate serial 4-way unrolled CSR product ``out += A @ x``.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero entry values.
    x : ndarray of float64, shape (m,)
        Input vector.
    out : ndarray of float64, shape (n,)
        Accumulator updated in place.
    """
    n = indptr.shape[0] - 1
    for i in range(n):
        p0 = indptr[i]
        p1 = indptr[i + 1]
        s0 = 0.0
        s1 = 0.0
        s2 = 0.0
        s3 = 0.0
        k = p0
        while k + 3 < p1:
            s0 += data[k] * x[indices[k]]
            s1 += data[k + 1] * x[indices[k + 1]]
            s2 += data[k + 2] * x[indices[k + 2]]
            s3 += data[k + 3] * x[indices[k + 3]]
            k += 4
        s = (s0 + s1) + (s2 + s3)
        while k < p1:
            s += data[k] * x[indices[k]]
            k += 1
        out[i] += s


@nb.njit(parallel=True, cache=True, fastmath=True, boundscheck=False)
def _csr_add_matvec_par_jit(
    indptr: np.ndarray, indices: np.ndarray, data: np.ndarray, x: np.ndarray, out: np.ndarray
) -> None:
    """
    Accumulate parallel 4-way unrolled CSR product ``out += A @ x``.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero entry values.
    x : ndarray of float64, shape (m,)
        Input vector.
    out : ndarray of float64, shape (n,)
        Accumulator updated in place.
    """
    n = indptr.shape[0] - 1
    for i in nb.prange(n):  # type: ignore
        p0 = indptr[i]
        p1 = indptr[i + 1]
        s0 = 0.0
        s1 = 0.0
        s2 = 0.0
        s3 = 0.0
        k = p0
        while k + 3 < p1:
            s0 += data[k] * x[indices[k]]
            s1 += data[k + 1] * x[indices[k + 1]]
            s2 += data[k + 2] * x[indices[k + 2]]
            s3 += data[k + 3] * x[indices[k + 3]]
            k += 4
        s = (s0 + s1) + (s2 + s3)
        while k < p1:
            s += data[k] * x[indices[k]]
            k += 1
        out[i] += s


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _sub_from_b_ser_jit(b: np.ndarray, ax_inout: np.ndarray) -> None:
    """
    Overwrite ``ax_inout`` with ``b - ax_inout`` in place.

    Parameters
    ----------
    b : ndarray of float64, shape (n,)
        Right-hand side vector.
    ax_inout : ndarray of float64, shape (n,)
        Buffer containing ``A @ x`` on entry and ``b - A @ x`` on exit.
    """
    for i in range(b.shape[0]):
        ax_inout[i] = b[i] - ax_inout[i]


def csr_matvec_cpu(
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    x: np.ndarray,
    out: np.ndarray,
    allow_parallel: bool = True,
) -> None:
    """
    Compute ``out = A @ x`` in CSR format using parallel Numba or C++ SciPy.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero values.
    x : ndarray of float64, shape (m,)
        Input vector.
    out : ndarray of float64, shape (n,)
        Pre-allocated output buffer overwritten in place.
    allow_parallel : bool, default=True
        When ``True`` and ``nnz >= 250_000``, dispatch to the parallel Numba kernel.
    """
    if allow_parallel and data.shape[0] >= _PAR_NNZ_THRESHOLD:
        _csr_matvec_par_jit(indptr, indices, data, x, out)
    elif _scipy_csr_matvec is not None:
        out.fill(0.0)
        _scipy_csr_matvec(indptr.shape[0] - 1, x.shape[0], indptr, indices, data, x, out)
    else:
        _csr_matvec_ser_jit(indptr, indices, data, x, out)


def csr_res_cpu(
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    x: np.ndarray,
    b: np.ndarray,
    out: np.ndarray,
    allow_parallel: bool = True,
) -> None:
    """
    Compute ``out = b - A @ x`` in CSR format with fused residual subtraction.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero values.
    x : ndarray of float64, shape (n,)
        Current solution vector.
    b : ndarray of float64, shape (n,)
        Right-hand side vector.
    out : ndarray of float64, shape (n,)
        Pre-allocated residual buffer overwritten in place.
    allow_parallel : bool, default=True
        When ``True`` and ``nnz >= 250_000``, dispatch to the parallel Numba kernel.
    """
    if allow_parallel and data.shape[0] >= _PAR_NNZ_THRESHOLD:
        _csr_res_par_jit(indptr, indices, data, x, b, out)
    elif _scipy_csr_matvec is not None:
        out.fill(0.0)
        _scipy_csr_matvec(indptr.shape[0] - 1, x.shape[0], indptr, indices, data, x, out)
        _sub_from_b_ser_jit(b, out)
    else:
        _csr_res_ser_jit(indptr, indices, data, x, b, out)


def csr_add_matvec_cpu(
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    x: np.ndarray,
    out: np.ndarray,
    allow_parallel: bool = True,
) -> None:
    """
    Compute ``out += A @ x`` in CSR format without allocating an intermediate vector.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero values.
    x : ndarray of float64, shape (m,)
        Input vector.
    out : ndarray of float64, shape (n,)
        Accumulator vector updated in place.
    allow_parallel : bool, default=True
        When ``True`` and ``nnz >= 250_000``, dispatch to the parallel Numba kernel.
    """
    if allow_parallel and data.shape[0] >= _PAR_NNZ_THRESHOLD:
        _csr_add_matvec_par_jit(indptr, indices, data, x, out)
    elif _scipy_csr_matvec is not None:
        _scipy_csr_matvec(indptr.shape[0] - 1, x.shape[0], indptr, indices, data, x, out)
    else:
        _csr_add_matvec_ser_jit(indptr, indices, data, x, out)


# Serial SIMD fused vector kernels without thread-barrier overhead.


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _dot_ser_jit(a: np.ndarray, b: np.ndarray) -> float:
    """
    Compute the serial Euclidean inner product ``a . b``.

    Parameters
    ----------
    a : ndarray of float64, shape (n,)
        First input vector.
    b : ndarray of float64, shape (n,)
        Second input vector.

    Returns
    -------
    dot : float
        Scalar dot product.
    """
    s = 0.0
    for i in range(a.shape[0]):
        s += a[i] * b[i]
    return s


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _nrm2_ser_jit(a: np.ndarray) -> float:
    """
    Compute the serial Euclidean 2-norm ``||a||_2``.

    Parameters
    ----------
    a : ndarray of float64, shape (n,)
        Input vector.

    Returns
    -------
    norm : float
        Euclidean norm of ``a``.
    """
    s = 0.0
    for i in range(a.shape[0]):
        s += a[i] * a[i]
    return math.sqrt(s)


def nrm2_cpu(a: np.ndarray) -> float:
    """
    Compute Euclidean 2-norm via serial SIMD Numba without waking OpenBLAS threads.

    Parameters
    ----------
    a : ndarray of float64, shape (n,)
        Input vector.

    Returns
    -------
    norm : float
        Euclidean 2-norm of ``a``.
    """
    return float(_nrm2_ser_jit(np.ascontiguousarray(a, dtype=np.float64)))


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _jacobi_mul_ser_jit(diag_inv: np.ndarray, x: np.ndarray, out: np.ndarray) -> None:
    """
    Apply diagonal Jacobi scaling ``out = diag_inv * x`` in place.

    Parameters
    ----------
    diag_inv : ndarray of float64, shape (n,)
        Inverse diagonal entries.
    x : ndarray of float64, shape (n,)
        Input vector.
    out : ndarray of float64, shape (n,)
        Output buffer overwritten in place.
    """
    for i in range(x.shape[0]):
        out[i] = diag_inv[i] * x[i]


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _bicgstab_update_p_ser_jit(
    p: np.ndarray, r: np.ndarray, v: np.ndarray, beta: float, omega: float
) -> None:
    """
    Update BiCGSTAB search direction ``p = r + beta * (p - omega * v)`` in place.

    Parameters
    ----------
    p : ndarray of float64, shape (n,)
        Search direction updated in place.
    r : ndarray of float64, shape (n,)
        Current residual vector.
    v : ndarray of float64, shape (n,)
        Matrix-vector product ``A @ y``.
    beta : float
        BiCGSTAB recurrence scalar.
    omega : float
        Previous stabilization parameter.
    """
    for i in range(p.shape[0]):
        p[i] = r[i] + beta * (p[i] - omega * v[i])


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _bicgstab_s_norm_ser_jit(
    r: np.ndarray, v: np.ndarray, alpha: float, s_out: np.ndarray
) -> float:
    """
    Compute intermediate BiCGSTAB residual ``s_out = r - alpha * v`` and its 2-norm.

    Parameters
    ----------
    r : ndarray of float64, shape (n,)
        Current residual vector.
    v : ndarray of float64, shape (n,)
        Matrix-vector product ``A @ y``.
    alpha : float
        Step length along search direction.
    s_out : ndarray of float64, shape (n,)
        Output buffer storing ``s``.

    Returns
    -------
    norm : float
        Euclidean 2-norm ``||s_out||_2``.
    """
    n2 = 0.0
    for i in range(r.shape[0]):
        si = r[i] - alpha * v[i]
        s_out[i] = si
        n2 += si * si
    return math.sqrt(n2)


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _bicgstab_omega_dots_ser_jit(t: np.ndarray, s: np.ndarray) -> Tuple[float, float]:
    """
    Compute fused dot products ``(t . s, t . t)`` for the BiCGSTAB ``omega`` step.

    Parameters
    ----------
    t : ndarray of float64, shape (n,)
        Matrix-vector product ``A @ z``.
    s : ndarray of float64, shape (n,)
        Intermediate residual vector.

    Returns
    -------
    ts : float
        Inner product ``t . s``.
    tt : float
        Squared Euclidean norm ``t . t``.
    """
    ts = 0.0
    tt = 0.0
    for i in range(t.shape[0]):
        ti = t[i]
        ts += ti * s[i]
        tt += ti * ti
    return ts, tt


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _bicgstab_xr_norm_ser_jit(
    x: np.ndarray,
    y: np.ndarray,
    z: np.ndarray,
    s: np.ndarray,
    t: np.ndarray,
    r: np.ndarray,
    alpha: float,
    omega: float,
) -> float:
    """
    Update BiCGSTAB iterate ``x`` and residual ``r`` in one pass and return ``||r||_2``.

    Parameters
    ----------
    x : ndarray of float64, shape (n,)
        Solution vector updated in place.
    y : ndarray of float64, shape (n,)
        Preconditioned search direction ``M^{-1} p``.
    z : ndarray of float64, shape (n,)
        Preconditioned intermediate residual ``M^{-1} s``.
    s : ndarray of float64, shape (n,)
        Intermediate residual vector.
    t : ndarray of float64, shape (n,)
        Matrix-vector product ``A @ z``.
    r : ndarray of float64, shape (n,)
        Residual buffer overwritten in place.
    alpha : float
        Primary step length.
    omega : float
        Stabilization step length.

    Returns
    -------
    norm : float
        Updated residual 2-norm ``||r||_2``.
    """
    n2 = 0.0
    for i in range(x.shape[0]):
        x[i] += alpha * y[i] + omega * z[i]
        ri = s[i] - omega * t[i]
        r[i] = ri
        n2 += ri * ri
    return math.sqrt(n2)


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _axpy_inplace_ser_jit(x: np.ndarray, alpha: float, y: np.ndarray) -> None:
    """
    Update ``x += alpha * y`` in place.

    Parameters
    ----------
    x : ndarray of float64, shape (n,)
        Target vector updated in place.
    alpha : float
        Scalar multiplier.
    y : ndarray of float64, shape (n,)
        Increment vector.
    """
    for i in range(x.shape[0]):
        x[i] += alpha * y[i]


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _cg_update_xr_ser_jit(
    x: np.ndarray, p: np.ndarray, r: np.ndarray, q: np.ndarray, alpha: float
) -> float:
    """
    Update CG solution ``x`` and residual ``r`` in one pass and return ``||r||_2``.

    Parameters
    ----------
    x : ndarray of float64, shape (n,)
        Solution iterate updated in place.
    p : ndarray of float64, shape (n,)
        Conjugate search direction.
    r : ndarray of float64, shape (n,)
        Residual vector updated in place.
    q : ndarray of float64, shape (n,)
        Matrix-vector product ``A @ p``.
    alpha : float
        CG step length.

    Returns
    -------
    norm : float
        Updated residual 2-norm ``||r||_2``.
    """
    n2 = 0.0
    for i in range(x.shape[0]):
        x[i] += alpha * p[i]
        ri = r[i] - alpha * q[i]
        r[i] = ri
        n2 += ri * ri
    return math.sqrt(n2)


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _cg_update_p_ser_jit(p: np.ndarray, z: np.ndarray, beta: float) -> None:
    """
    Update CG conjugate direction ``p = z + beta * p`` in place.

    Parameters
    ----------
    p : ndarray of float64, shape (n,)
        Search direction updated in place.
    z : ndarray of float64, shape (n,)
        Preconditioned residual vector.
    beta : float
        Polak-Ribiere / Fletcher-Reeves recurrence scalar.
    """
    for i in range(p.shape[0]):
        p[i] = z[i] + beta * p[i]


@nb.njit(cache=True, fastmath=True, boundscheck=False)
def _bicgstab_jacobi_ser_jit(
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    diag_inv: np.ndarray,
    use_jacobi: bool,
    b: np.ndarray,
    x: np.ndarray,
    r: np.ndarray,
    r_hat: np.ndarray,
    p: np.ndarray,
    v: np.ndarray,
    s: np.ndarray,
    t: np.ndarray,
    y: np.ndarray,
    z: np.ndarray,
    rtol: float,
    atol: float,
    max_iter: int,
) -> Tuple[int, int]:
    """
    Execute compiled serial BiCGSTAB with optional Jacobi preconditioning.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero entry values.
    diag_inv : ndarray of float64, shape (n,)
        Reciprocal diagonal entries used when ``use_jacobi`` is ``True``.
    use_jacobi : bool
        Apply diagonal Jacobi right-preconditioning when ``True``.
    b : ndarray of float64, shape (n,)
        Right-hand side vector.
    x : ndarray of float64, shape (n,)
        Initial guess on entry and solution iterate updated in place.
    r : ndarray of float64, shape (n,)
        Scratch buffer storing the active residual vector.
    r_hat : ndarray of float64, shape (n,)
        Scratch buffer storing the shadow residual vector.
    p : ndarray of float64, shape (n,)
        Scratch buffer storing the search direction.
    v : ndarray of float64, shape (n,)
        Scratch buffer storing ``A @ y``.
    s : ndarray of float64, shape (n,)
        Scratch buffer storing the intermediate residual ``r - alpha * v``.
    t : ndarray of float64, shape (n,)
        Scratch buffer storing ``A @ z``.
    y : ndarray of float64, shape (n,)
        Scratch buffer storing ``M^{-1} p``.
    z : ndarray of float64, shape (n,)
        Scratch buffer storing ``M^{-1} s``.
    rtol : float
        Relative residual stopping tolerance.
    atol : float
        Absolute residual stopping tolerance floor.
    max_iter : int
        Maximum number of BiCGSTAB iterations.

    Returns
    -------
    info : int
        Convergence status (``0`` converged, ``1`` max iterations, ``-1`` breakdown).
    iters : int
        Number of iterations performed.
    """
    # 1. Compute stopping threshold and initial residual
    n = b.shape[0]
    b_norm = _nrm2_ser_jit(b)
    stop_tol = max(rtol * b_norm, atol)
    if b_norm == 0.0:
        for i in range(n):
            x[i] = 0.0
        return 0, 0

    _csr_res_ser_jit(indptr, indices, data, x, b, r)
    if _nrm2_ser_jit(r) <= stop_tol:
        return 0, 1

    # 2. Initialize shadow residual and BiCGSTAB recurrence scalars
    for i in range(n):
        r_hat[i] = r[i]
        p[i] = 0.0
        v[i] = 0.0

    rho_prev = 1.0
    alpha = 1.0
    omega = 1.0

    # 3. Execute serial BiCGSTAB iteration loop
    for it in range(1, max_iter + 1):
        rho = _dot_ser_jit(r_hat, r)
        if abs(rho) < 1e-300:
            return -1, it

        if it == 1:
            for i in range(n):
                p[i] = r[i]
        else:
            if abs(omega) < 1e-300:
                return -1, it
            beta = (rho / rho_prev) * (alpha / omega)
            _bicgstab_update_p_ser_jit(p, r, v, beta, omega)

        if use_jacobi:
            _jacobi_mul_ser_jit(diag_inv, p, y)
            _csr_matvec_ser_jit(indptr, indices, data, y, v)
        else:
            _csr_matvec_ser_jit(indptr, indices, data, p, v)

        rv = _dot_ser_jit(r_hat, v)
        if abs(rv) < 1e-300:
            return -1, it
        alpha = rho / rv

        if _bicgstab_s_norm_ser_jit(r, v, alpha, s) <= stop_tol:
            _axpy_inplace_ser_jit(x, alpha, y if use_jacobi else p)
            return 0, it

        if use_jacobi:
            _jacobi_mul_ser_jit(diag_inv, s, z)
            _csr_matvec_ser_jit(indptr, indices, data, z, t)
        else:
            _csr_matvec_ser_jit(indptr, indices, data, s, t)

        ts, tt = _bicgstab_omega_dots_ser_jit(t, s)
        if tt <= 1e-300:
            return -1, it
        omega = ts / tt

        r_norm = _bicgstab_xr_norm_ser_jit(
            x, y if use_jacobi else p, z if use_jacobi else s, s, t, r, alpha, omega
        )
        if r_norm <= stop_tol:
            return 0, it
        if abs(omega) < 1e-300:
            return -1, it
        rho_prev = rho

    return 1, max_iter


@nb.njit(parallel=True, cache=True, fastmath=True, boundscheck=False)
def _bicgstab_jacobi_par_jit(
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    diag_inv: np.ndarray,
    use_jacobi: bool,
    b: np.ndarray,
    x: np.ndarray,
    r: np.ndarray,
    r_hat: np.ndarray,
    p: np.ndarray,
    v: np.ndarray,
    s: np.ndarray,
    t: np.ndarray,
    y: np.ndarray,
    z: np.ndarray,
    rtol: float,
    atol: float,
    max_iter: int,
) -> Tuple[int, int]:
    """
    Execute compiled BiCGSTAB with parallel CSR SpMV and serial SIMD vector updates.

    Parameters
    ----------
    indptr : ndarray of int32, shape (n + 1,)
        CSR row pointer array.
    indices : ndarray of int32, shape (nnz,)
        CSR column index array.
    data : ndarray of float64, shape (nnz,)
        CSR non-zero entry values.
    diag_inv : ndarray of float64, shape (n,)
        Reciprocal diagonal entries used when ``use_jacobi`` is ``True``.
    use_jacobi : bool
        Apply diagonal Jacobi right-preconditioning when ``True``.
    b : ndarray of float64, shape (n,)
        Right-hand side vector.
    x : ndarray of float64, shape (n,)
        Initial guess on entry and solution iterate updated in place.
    r : ndarray of float64, shape (n,)
        Scratch buffer storing the active residual vector.
    r_hat : ndarray of float64, shape (n,)
        Scratch buffer storing the shadow residual vector.
    p : ndarray of float64, shape (n,)
        Scratch buffer storing the search direction.
    v : ndarray of float64, shape (n,)
        Scratch buffer storing ``A @ y``.
    s : ndarray of float64, shape (n,)
        Scratch buffer storing the intermediate residual ``r - alpha * v``.
    t : ndarray of float64, shape (n,)
        Scratch buffer storing ``A @ z``.
    y : ndarray of float64, shape (n,)
        Scratch buffer storing ``M^{-1} p``.
    z : ndarray of float64, shape (n,)
        Scratch buffer storing ``M^{-1} s``.
    rtol : float
        Relative residual stopping tolerance.
    atol : float
        Absolute residual stopping tolerance floor.
    max_iter : int
        Maximum number of BiCGSTAB iterations.

    Returns
    -------
    info : int
        Convergence status (``0`` converged, ``1`` max iterations, ``-1`` breakdown).
    iters : int
        Number of iterations performed.
    """
    # 1. Compute stopping threshold and parallel initial residual
    n = b.shape[0]
    b_norm = _nrm2_ser_jit(b)
    stop_tol = max(rtol * b_norm, atol)
    if b_norm == 0.0:
        for i in range(n):
            x[i] = 0.0
        return 0, 0

    for i in nb.prange(n):  # type: ignore
        p0 = indptr[i]
        p1 = indptr[i + 1]
        s0 = 0.0
        s1 = 0.0
        s2 = 0.0
        s3 = 0.0
        k = p0
        while k + 3 < p1:
            s0 += data[k] * x[indices[k]]
            s1 += data[k + 1] * x[indices[k + 1]]
            s2 += data[k + 2] * x[indices[k + 2]]
            s3 += data[k + 3] * x[indices[k + 3]]
            k += 4
        acc = (s0 + s1) + (s2 + s3)
        while k < p1:
            acc += data[k] * x[indices[k]]
            k += 1
        r[i] = b[i] - acc

    if _nrm2_ser_jit(r) <= stop_tol:
        return 0, 1

    # 2. Initialize shadow residual and BiCGSTAB recurrence scalars
    for i in range(n):
        r_hat[i] = r[i]
        p[i] = 0.0
        v[i] = 0.0

    rho_prev = 1.0
    alpha = 1.0
    omega = 1.0

    # 3. Execute BiCGSTAB iteration loop with parallel CSR SpMV
    for it in range(1, max_iter + 1):
        rho = _dot_ser_jit(r_hat, r)
        if abs(rho) < 1e-300:
            return -1, it

        if it == 1:
            for i in range(n):
                p[i] = r[i]
        else:
            if abs(omega) < 1e-300:
                return -1, it
            beta = (rho / rho_prev) * (alpha / omega)
            _bicgstab_update_p_ser_jit(p, r, v, beta, omega)

        if use_jacobi:
            _jacobi_mul_ser_jit(diag_inv, p, y)
            y_src = y
        else:
            y_src = p
        for i in nb.prange(n):  # type: ignore
            p0 = indptr[i]
            p1 = indptr[i + 1]
            s0 = 0.0
            s1 = 0.0
            s2 = 0.0
            s3 = 0.0
            k = p0
            while k + 3 < p1:
                s0 += data[k] * y_src[indices[k]]
                s1 += data[k + 1] * y_src[indices[k + 1]]
                s2 += data[k + 2] * y_src[indices[k + 2]]
                s3 += data[k + 3] * y_src[indices[k + 3]]
                k += 4
            acc = (s0 + s1) + (s2 + s3)
            while k < p1:
                acc += data[k] * y_src[indices[k]]
                k += 1
            v[i] = acc

        rv = _dot_ser_jit(r_hat, v)
        if abs(rv) < 1e-300:
            return -1, it
        alpha = rho / rv

        if _bicgstab_s_norm_ser_jit(r, v, alpha, s) <= stop_tol:
            _axpy_inplace_ser_jit(x, alpha, y_src)
            return 0, it

        if use_jacobi:
            _jacobi_mul_ser_jit(diag_inv, s, z)
            z_src = z
        else:
            z_src = s
        for i in nb.prange(n):  # type: ignore
            p0 = indptr[i]
            p1 = indptr[i + 1]
            s0 = 0.0
            s1 = 0.0
            s2 = 0.0
            s3 = 0.0
            k = p0
            while k + 3 < p1:
                s0 += data[k] * z_src[indices[k]]
                s1 += data[k + 1] * z_src[indices[k + 1]]
                s2 += data[k + 2] * z_src[indices[k + 2]]
                s3 += data[k + 3] * z_src[indices[k + 3]]
                k += 4
            acc = (s0 + s1) + (s2 + s3)
            while k < p1:
                acc += data[k] * z_src[indices[k]]
                k += 1
            t[i] = acc

        ts, tt = _bicgstab_omega_dots_ser_jit(t, s)
        if tt <= 1e-300:
            return -1, it
        omega = ts / tt

        r_norm = _bicgstab_xr_norm_ser_jit(x, y_src, z_src, s, t, r, alpha, omega)
        if r_norm <= stop_tol:
            return 0, it
        if abs(omega) < 1e-300:
            return -1, it
        rho_prev = rho

    return 1, max_iter


# Reusable CPU Krylov workspace using parallel SpMV and serial SIMD vector operations.


class CPUKrylovWorkspace:
    """
    Pre-allocated CPU workspace for PCG and BiCGSTAB with parallel SpMV and SIMD updates.

    Stores contiguous CSR buffers and reusable Krylov work vectors so repeated
    transient solves avoid per-step array allocations.

    Parameters
    ----------
    A_csr : scipy.sparse.csr_matrix of float64, shape (n, n)
        Sparse system matrix in CSR format.
    precond_kind : {'none', 'jacobi', 'ilu', 'amg'}
        Preconditioner selector controlling dispatch and thread policy.
    M_fn : callable, optional
        Preconditioner application callback ``M_fn(v) -> M^{-1} v``.
    diag_inv : ndarray of float64, shape (n,), optional
        Reciprocal diagonal entries for Jacobi preconditioning.
    allow_parallel : bool, default=True
        Enable multi-threaded Numba SpMV when ``nnz >= 250_000`` and not using ILU.
    """

    def __init__(
        self,
        A_csr: sp.csr_matrix,
        precond_kind: str,
        M_fn: Optional[Callable[[np.ndarray], np.ndarray]] = None,
        diag_inv: Optional[np.ndarray] = None,
        allow_parallel: bool = True,
    ) -> None:
        """
        Allocate reusable CPU Krylov workspace buffers for the CSR system.
        """
        # 1. Store CSR arrays, preconditioner state, and parallel dispatch flag
        self.n = int(A_csr.shape[0])
        self.indptr = np.ascontiguousarray(A_csr.indptr, dtype=np.int32)
        self.indices = np.ascontiguousarray(A_csr.indices, dtype=np.int32)
        self.data = np.ascontiguousarray(A_csr.data, dtype=np.float64)
        self.precond_kind = precond_kind
        self.M_fn = M_fn
        self.diag_inv = (
            np.ascontiguousarray(diag_inv, dtype=np.float64)
            if diag_inv is not None
            else np.ones(self.n, dtype=np.float64)
        )
        # ILU or SuperLU-paired filters invoke OpenBLAS on every step; keep SpMV serial
        # when requested to avoid OpenMP-vs-OpenBLAS thread-pool contention.
        self._use_par_spmv = (
            bool(allow_parallel)
            and (self.data.shape[0] >= _PAR_NNZ_THRESHOLD)
            and (precond_kind != "ilu")
        )

        # 2. Pre-allocate Krylov work vectors for repeated solves
        self.x = np.zeros(self.n, dtype=np.float64)
        self.r = np.zeros(self.n, dtype=np.float64)
        self.r_hat = np.zeros(self.n, dtype=np.float64)
        self.p = np.zeros(self.n, dtype=np.float64)
        self.v = np.zeros(self.n, dtype=np.float64)
        self.s = np.zeros(self.n, dtype=np.float64)
        self.t = np.zeros(self.n, dtype=np.float64)
        self.y = np.zeros(self.n, dtype=np.float64)
        self.z = np.zeros(self.n, dtype=np.float64)
        self.x_best = np.zeros(self.n, dtype=np.float64)

    def solve_bicgstab(
        self, b: np.ndarray, x0: Optional[np.ndarray], tol: float, max_iter: int
    ) -> Tuple[np.ndarray, int, int]:
        """
        Solve ``A x = b`` via BiCGSTAB using pre-allocated buffers and CSR SpMV.

        Parameters
        ----------
        b : ndarray of float64, shape (n,)
            Right-hand side vector.
        x0 : ndarray of float64, shape (n,), optional
            Initial guess vector (defaults to zeros).
        tol : float
            Relative residual convergence tolerance.
        max_iter : int
            Maximum number of BiCGSTAB iterations.

        Returns
        -------
        x : ndarray of float64, shape (n,)
            Computed solution vector.
        info : int
            Convergence flag (``0`` converged, ``1`` max iterations, ``-1`` breakdown).
        iters : int
            Number of iterations executed.
        """
        # 1. Prepare contiguous right-hand side and initial guess
        b_c = np.ascontiguousarray(b, dtype=np.float64)
        if x0 is not None:
            np.copyto(self.x, x0)
        else:
            self.x.fill(0.0)
        atol = min(float(tol) * 1e-2, 1e-14)

        # 2. Dispatch compiled Numba fast path for very small (<30k) or large (>=250k) matrices
        if self.precond_kind in ("none", "jacobi") and (
            self._use_par_spmv or self.data.shape[0] < _SMALL_SER_NNZ_THRESHOLD
        ):
            fn = _bicgstab_jacobi_par_jit if self._use_par_spmv else _bicgstab_jacobi_ser_jit
            info, iters = fn(
                self.indptr,
                self.indices,
                self.data,
                self.diag_inv,
                self.precond_kind == "jacobi",
                b_c,
                self.x,
                self.r,
                self.r_hat,
                self.p,
                self.v,
                self.s,
                self.t,
                self.y,
                self.z,
                float(tol),
                atol,
                int(max_iter),
            )
            return self.x.copy(), int(info), int(iters)

        # 3. Initialize general preconditioned BiCGSTAB residual and recurrence scalars
        b_norm = float(_nrm2_ser_jit(b_c))
        stop_tol = max(float(tol) * b_norm, atol)
        if b_norm == 0.0:
            return np.zeros(self.n, dtype=np.float64), 0, 0

        allow_par = self._use_par_spmv
        csr_res_cpu(self.indptr, self.indices, self.data, self.x, b_c, self.r, allow_par)
        r0_norm = float(_nrm2_ser_jit(self.r))
        if r0_norm <= stop_tol:
            return self.x.copy(), 0, 1
        best_r_norm = r0_norm
        np.copyto(self.x_best, self.x)
        np.copyto(self.r_hat, self.r)
        self.p.fill(0.0)
        self.v.fill(0.0)

        rho_prev = 1.0
        alpha = 1.0
        omega = 1.0
        is_jac = self.precond_kind == "jacobi"
        is_none = self.precond_kind == "none"

        # 4. Execute BiCGSTAB iteration loop
        for it in range(1, int(max_iter) + 1):
            rho = float(_dot_ser_jit(self.r_hat, self.r))
            if abs(rho) < 1e-300:
                return self.x_best.copy(), -1, it

            if it == 1:
                np.copyto(self.p, self.r)
            else:
                if abs(omega) < 1e-300:
                    return self.x_best.copy(), -1, it
                beta = (rho / rho_prev) * (alpha / omega)
                _bicgstab_update_p_ser_jit(self.p, self.r, self.v, beta, omega)

            if is_none:
                y_vec = self.p
            elif is_jac:
                _jacobi_mul_ser_jit(self.diag_inv, self.p, self.y)
                y_vec = self.y
            else:
                assert self.M_fn is not None
                y_vec = self.M_fn(self.p)

            csr_matvec_cpu(self.indptr, self.indices, self.data, y_vec, self.v, allow_par)
            rv = float(_dot_ser_jit(self.r_hat, self.v))
            if abs(rv) < 1e-300:
                return self.x_best.copy(), -1, it
            alpha = rho / rv

            s_norm = float(_bicgstab_s_norm_ser_jit(self.r, self.v, alpha, self.s))
            if s_norm <= stop_tol:
                _axpy_inplace_ser_jit(self.x, alpha, y_vec)
                return self.x.copy(), 0, it

            if is_none:
                z_vec = self.s
            elif is_jac:
                _jacobi_mul_ser_jit(self.diag_inv, self.s, self.z)
                z_vec = self.z
            else:
                assert self.M_fn is not None
                z_vec = self.M_fn(self.s)

            csr_matvec_cpu(self.indptr, self.indices, self.data, z_vec, self.t, allow_par)
            ts, tt = _bicgstab_omega_dots_ser_jit(self.t, self.s)
            if tt <= 1e-300:
                return self.x_best.copy(), -1, it
            omega = ts / tt

            r_norm = float(
                _bicgstab_xr_norm_ser_jit(
                    self.x, y_vec, z_vec, self.s, self.t, self.r, alpha, omega
                )
            )
            if r_norm <= stop_tol:
                return self.x.copy(), 0, it
            if math.isfinite(r_norm) and r_norm < best_r_norm:
                best_r_norm = r_norm
                np.copyto(self.x_best, self.x)
            if abs(omega) < 1e-300 or not math.isfinite(r_norm):
                return self.x_best.copy(), -1, it
            rho_prev = rho

        return self.x_best.copy(), 1, int(max_iter)

    def solve_cg(
        self, b: np.ndarray, x0: Optional[np.ndarray], tol: float, max_iter: int
    ) -> Tuple[np.ndarray, int, int]:
        """
        Solve symmetric positive definite ``A x = b`` via PCG with pre-allocated buffers.

        Parameters
        ----------
        b : ndarray of float64, shape (n,)
            Right-hand side vector.
        x0 : ndarray of float64, shape (n,), optional
            Initial guess vector (defaults to zeros).
        tol : float
            Relative residual convergence tolerance.
        max_iter : int
            Maximum number of PCG iterations.

        Returns
        -------
        x : ndarray of float64, shape (n,)
            Computed solution vector.
        info : int
            Convergence flag (``0`` converged, ``1`` max iterations, ``-1`` breakdown).
        iters : int
            Number of iterations executed.
        """
        # 1. Prepare contiguous right-hand side and compute initial residual
        b_c = np.ascontiguousarray(b, dtype=np.float64)
        if x0 is not None:
            np.copyto(self.x, x0)
        else:
            self.x.fill(0.0)
        atol = min(float(tol) * 1e-2, 1e-14)

        b_norm = float(_nrm2_ser_jit(b_c))
        stop_tol = max(float(tol) * b_norm, atol)
        if b_norm == 0.0:
            return np.zeros(self.n, dtype=np.float64), 0, 0

        allow_par = self._use_par_spmv
        csr_res_cpu(self.indptr, self.indices, self.data, self.x, b_c, self.r, allow_par)
        if float(_nrm2_ser_jit(self.r)) <= stop_tol:
            return self.x.copy(), 0, 1

        # 2. Initialize preconditioned search direction and residual inner product
        is_jac = self.precond_kind == "jacobi"
        is_none = self.precond_kind == "none"

        if is_none:
            z_vec = self.r
        elif is_jac:
            _jacobi_mul_ser_jit(self.diag_inv, self.r, self.z)
            z_vec = self.z
        else:
            assert self.M_fn is not None
            z_vec = self.M_fn(self.r)
        np.copyto(self.p, z_vec)
        rz = float(_dot_ser_jit(self.r, z_vec))

        # 3. Execute PCG iteration loop
        for it in range(1, int(max_iter) + 1):
            csr_matvec_cpu(self.indptr, self.indices, self.data, self.p, self.v, allow_par)
            pq = float(_dot_ser_jit(self.p, self.v))
            if pq <= 1e-300:
                return self.x.copy(), -1, it
            alpha = rz / pq

            r_norm = float(_cg_update_xr_ser_jit(self.x, self.p, self.r, self.v, alpha))
            if r_norm <= stop_tol:
                return self.x.copy(), 0, it

            if is_none:
                z_vec = self.r
            elif is_jac:
                _jacobi_mul_ser_jit(self.diag_inv, self.r, self.z)
                z_vec = self.z
            else:
                assert self.M_fn is not None
                z_vec = self.M_fn(self.r)
            rz_new = float(_dot_ser_jit(self.r, z_vec))
            beta = rz_new / rz
            rz = rz_new
            _cg_update_p_ser_jit(self.p, z_vec, beta)

        return self.x.copy(), 1, int(max_iter)


# Fused-kernel, low-synchronization CUDA Krylov workspace in CuPy VRAM.

_GPU_KRYLOV_KERNELS: Any = None
_GPU_BICG_GRAPH_KERNELS: Any = None

_CUDA_BICG_GRAPH_SRC: str = r"""
extern "C" {
// sc[10]: [0]=rho, [1]=rho_prev, [2]=alpha, [3]=omega, [4]=rv,
//         [5]=ts, [6]=tt, [7]=rn2, [8]=sn2/bn2, [9]=beta

__global__ void mgfd_bicg_init_sc(double* sc) {
    sc[0] = 0.0; sc[1] = 0.0; sc[2] = 1.0; sc[3] = 1.0;
    sc[4] = 0.0; sc[5] = 0.0; sc[6] = 0.0; sc[7] = 0.0;
    sc[8] = 0.0; sc[9] = 0.0;
}

__global__ void mgfd_bicg_init_res(int n, const int* __restrict__ ip, const int* __restrict__ ix,
                                   const double* __restrict__ dt, const double* __restrict__ b,
                                   const double* __restrict__ x, int has_x0,
                                   double* __restrict__ r, double* __restrict__ r_hat,
                                   double* sc) {
    __shared__ double sh_bn2[128];
    __shared__ double sh_rn2[128];
    int tid = threadIdx.x;
    int i = blockIdx.x * blockDim.x + tid;
    double vb = 0.0, vr = 0.0;
    if (i < n) {
        double bi = b[i];
        double ri = bi;
        if (has_x0) {
            int p0 = ip[i], p1 = ip[i + 1];
            double s = 0.0;
            for (int k = p0; k < p1; ++k) s += dt[k] * x[ix[k]];
            ri = bi - s;
        }
        r[i] = ri;
        r_hat[i] = ri;
        vb = bi * bi;
        vr = ri * ri;
    }
    sh_bn2[tid] = vb;
    sh_rn2[tid] = vr;
    __syncthreads();
    for (int off = 64; off > 0; off >>= 1) {
        if (tid < off) {
            sh_bn2[tid] += sh_bn2[tid + off];
            sh_rn2[tid] += sh_rn2[tid + off];
        }
        __syncthreads();
    }
    if (tid == 0) {
        atomicAdd(&sc[8], sh_bn2[0]);
        atomicAdd(&sc[7], sh_rn2[0]);
        atomicAdd(&sc[0], sh_rn2[0]);
    }
}

__global__ void mgfd_bicg_prep_p(double* sc) {
    double rho = sc[0], rho_prev = sc[1], alpha = sc[2], omega = sc[3];
    double denom = rho_prev * omega;
    sc[9] = (fabs(denom) > 1e-300) ? ((rho * alpha) / denom) : 0.0;
    sc[4] = 0.0;
}

__global__ void mgfd_bicg_p_y(int n, const double* __restrict__ r, double* __restrict__ p,
                              const double* __restrict__ v, const double* __restrict__ dinv,
                              int use_jac, double* __restrict__ y, const double* __restrict__ sc) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    double beta = sc[9], omega = sc[3];
    double pi = (beta == 0.0) ? r[i] : (r[i] + beta * (p[i] - omega * v[i]));
    p[i] = pi;
    y[i] = use_jac ? (dinv[i] * pi) : pi;
}

__global__ void mgfd_bicg_spmv_rv(int n, const int* __restrict__ ip, const int* __restrict__ ix,
                                  const double* __restrict__ dt, const double* __restrict__ y,
                                  const double* __restrict__ r_hat, double* __restrict__ v,
                                  double* sc) {
    __shared__ double sh[128];
    int tid = threadIdx.x;
    int i = blockIdx.x * blockDim.x + tid;
    double prod = 0.0;
    if (i < n) {
        int p0 = ip[i], p1 = ip[i + 1];
        double s = 0.0;
        for (int k = p0; k < p1; ++k) s += dt[k] * y[ix[k]];
        v[i] = s;
        prod = r_hat[i] * s;
    }
    sh[tid] = prod;
    __syncthreads();
    for (int off = 64; off > 0; off >>= 1) {
        if (tid < off) sh[tid] += sh[tid + off];
        __syncthreads();
    }
    if (tid == 0) atomicAdd(&sc[4], sh[0]);
}

__global__ void mgfd_bicg_prep_s(double* sc) {
    double rho = sc[0], rv = sc[4];
    sc[2] = (fabs(rv) > 1e-300) ? (rho / rv) : 0.0;
    sc[5] = 0.0;
    sc[6] = 0.0;
}

__global__ void mgfd_bicg_s_z(int n, const double* __restrict__ r, const double* __restrict__ v,
                              const double* __restrict__ dinv, int use_jac,
                              double* __restrict__ s, double* __restrict__ z,
                              const double* __restrict__ sc) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    double alpha = sc[2];
    double si = r[i] - alpha * v[i];
    s[i] = si;
    z[i] = use_jac ? (dinv[i] * si) : si;
}

__global__ void mgfd_bicg_spmv_tstt(int n, const int* __restrict__ ip, const int* __restrict__ ix,
                                    const double* __restrict__ dt, const double* __restrict__ z,
                                    const double* __restrict__ s, double* __restrict__ t,
                                    double* sc) {
    __shared__ double sh_ts[128];
    __shared__ double sh_tt[128];
    int tid = threadIdx.x;
    int i = blockIdx.x * blockDim.x + tid;
    double v_ts = 0.0, v_tt = 0.0;
    if (i < n) {
        int p0 = ip[i], p1 = ip[i + 1];
        double sum = 0.0;
        for (int k = p0; k < p1; ++k) sum += dt[k] * z[ix[k]];
        t[i] = sum;
        v_ts = sum * s[i];
        v_tt = sum * sum;
    }
    sh_ts[tid] = v_ts;
    sh_tt[tid] = v_tt;
    __syncthreads();
    for (int off = 64; off > 0; off >>= 1) {
        if (tid < off) {
            sh_ts[tid] += sh_ts[tid + off];
            sh_tt[tid] += sh_tt[tid + off];
        }
        __syncthreads();
    }
    if (tid == 0) {
        atomicAdd(&sc[5], sh_ts[0]);
        atomicAdd(&sc[6], sh_tt[0]);
    }
}

__global__ void mgfd_bicg_prep_xr(double* sc) {
    double ts = sc[5], tt = sc[6];
    sc[3] = (tt > 1e-300) ? (ts / tt) : 0.0;
    sc[1] = sc[0];
    sc[0] = 0.0;
    sc[7] = 0.0;
    sc[8] = 0.0;
}

__global__ void mgfd_bicg_xr_norms(int n, double* __restrict__ x, const double* __restrict__ y,
                                   const double* __restrict__ z, const double* __restrict__ s,
                                   const double* __restrict__ t, double* __restrict__ r,
                                   const double* __restrict__ r_hat, double* sc) {
    __shared__ double sh_rho[128];
    __shared__ double sh_rn2[128];
    __shared__ double sh_sn2[128];
    int tid = threadIdx.x;
    int i = blockIdx.x * blockDim.x + tid;
    double v_rho = 0.0, v_rn2 = 0.0, v_sn2 = 0.0;
    if (i < n) {
        double alpha = sc[2], omega = sc[3];
        x[i] += alpha * y[i] + omega * z[i];
        double si = s[i];
        double ri = si - omega * t[i];
        r[i] = ri;
        v_rho = r_hat[i] * ri;
        v_rn2 = ri * ri;
        v_sn2 = si * si;
    }
    sh_rho[tid] = v_rho;
    sh_rn2[tid] = v_rn2;
    sh_sn2[tid] = v_sn2;
    __syncthreads();
    for (int off = 64; off > 0; off >>= 1) {
        if (tid < off) {
            sh_rho[tid] += sh_rho[tid + off];
            sh_rn2[tid] += sh_rn2[tid + off];
            sh_sn2[tid] += sh_sn2[tid + off];
        }
        __syncthreads();
    }
    if (tid == 0) {
        atomicAdd(&sc[0], sh_rho[0]);
        atomicAdd(&sc[7], sh_rn2[0]);
        atomicAdd(&sc[8], sh_sn2[0]);
    }
}
}
"""


def _get_gpu_bicg_graph_kernels() -> Tuple[Any, ...]:
    """
    Lazily compile native CUDA C kernels for multi-iteration CUDA Graph BiCGSTAB.

    Returns
    -------
    kernels : tuple of any
        Ten compiled CuPy ``RawKernel`` objects implementing initialization,
        scalar updates, fused SpMV reductions, and norm accumulation.
    """
    global _GPU_BICG_GRAPH_KERNELS
    if _GPU_BICG_GRAPH_KERNELS is None:
        import cupy as cp

        mod = cp.RawModule(code=_CUDA_BICG_GRAPH_SRC)
        _GPU_BICG_GRAPH_KERNELS = (
            mod.get_function("mgfd_bicg_init_sc"),
            mod.get_function("mgfd_bicg_init_res"),
            mod.get_function("mgfd_bicg_prep_p"),
            mod.get_function("mgfd_bicg_p_y"),
            mod.get_function("mgfd_bicg_spmv_rv"),
            mod.get_function("mgfd_bicg_prep_s"),
            mod.get_function("mgfd_bicg_s_z"),
            mod.get_function("mgfd_bicg_spmv_tstt"),
            mod.get_function("mgfd_bicg_prep_xr"),
            mod.get_function("mgfd_bicg_xr_norms"),
        )
    return _GPU_BICG_GRAPH_KERNELS


def _get_gpu_krylov_kernels() -> Tuple[Any, ...]:
    """
    Lazily compile fused CuPy elementwise kernels for CG and BiCGSTAB vector updates.

    Returns
    -------
    kernels : tuple of any
        Four fused CuPy callables ``(_k_p_update, _k_axpy, _k_bicg_x, _k_sub_mul)``.
    """
    global _GPU_KRYLOV_KERNELS

    # 1. Compile and cache fused CuPy elementwise vector updates on first call
    if _GPU_KRYLOV_KERNELS is None:
        import cupy as cp

        @cp.fuse()
        def _k_p_update(r: Any, p: Any, v: Any, beta: Any, omega: Any) -> Any:
            """
            Compute fused BiCGSTAB search direction ``r + beta * (p - omega * v)``.

            Parameters
            ----------
            r : cupy.ndarray of float64, shape (n,)
                Current residual vector.
            p : cupy.ndarray of float64, shape (n,)
                Previous search direction vector.
            v : cupy.ndarray of float64, shape (n,)
                Matrix-vector product ``A @ y``.
            beta : cupy.ndarray of float64, shape ()
                Device scalar recurrence multiplier.
            omega : cupy.ndarray of float64, shape ()
                Device scalar stabilization factor.

            Returns
            -------
            out : cupy.ndarray of float64, shape (n,)
                Updated search direction vector.
            """
            return r + beta * (p - omega * v)

        @cp.fuse()
        def _k_axpy(a: Any, alpha: Any, b: Any) -> Any:
            """
            Compute fused GPU vector update ``a + alpha * b``.

            Parameters
            ----------
            a : cupy.ndarray of float64, shape (n,)
                Base vector.
            alpha : cupy.ndarray of float64, shape ()
                Device scalar multiplier.
            b : cupy.ndarray of float64, shape (n,)
                Increment vector.

            Returns
            -------
            out : cupy.ndarray of float64, shape (n,)
                Combined vector ``a + alpha * b``.
            """
            return a + alpha * b

        @cp.fuse()
        def _k_bicg_x(x: Any, alpha: Any, y: Any, omega: Any, z: Any) -> Any:
            """
            Compute fused GPU BiCGSTAB iterate update ``x + alpha * y + omega * z``.

            Parameters
            ----------
            x : cupy.ndarray of float64, shape (n,)
                Current solution vector.
            alpha : cupy.ndarray of float64, shape ()
                Primary step length device scalar.
            y : cupy.ndarray of float64, shape (n,)
                Preconditioned search direction ``M^{-1} p``.
            omega : cupy.ndarray of float64, shape ()
                Stabilization step length device scalar.
            z : cupy.ndarray of float64, shape (n,)
                Preconditioned intermediate residual ``M^{-1} s``.

            Returns
            -------
            out : cupy.ndarray of float64, shape (n,)
                Updated solution vector.
            """
            return x + alpha * y + omega * z

        @cp.fuse()
        def _k_sub_mul(a: Any, scale: Any, b: Any) -> Any:
            """
            Compute fused GPU scaled difference ``a - scale * b``.

            Parameters
            ----------
            a : cupy.ndarray of float64, shape (n,)
                Minuend vector.
            scale : cupy.ndarray of float64, shape ()
                Device scalar multiplier.
            b : cupy.ndarray of float64, shape (n,)
                Subtrahend vector.

            Returns
            -------
            out : cupy.ndarray of float64, shape (n,)
                Resulting difference vector ``a - scale * b``.
            """
            return a - scale * b

        _GPU_KRYLOV_KERNELS = (_k_p_update, _k_axpy, _k_bicg_x, _k_sub_mul)

    # 2. Return cached elementwise kernel tuple
    return _GPU_KRYLOV_KERNELS


class CUDAKrylovWorkspace:
    """
    VRAM-resident fused-kernel CG and BiCGSTAB solver minimizing CPU-GPU sync stalls.

    Scalars stay as 0D device arrays for arithmetic (``alpha = rho / rv``,
    ``omega = ts / tt``), and host synchronization occurs every ``check_every``
    iterations for convergence checks.

    Parameters
    ----------
    A_gpu : cupyx.scipy.sparse.csr_matrix of float64, shape (n, n)
        Sparse system matrix resident in GPU VRAM.
    precond_kind : {'none', 'jacobi', 'amg'}
        Preconditioner selector controlling graph capture and device scaling.
    M_fn : callable, optional
        Device preconditioner callback ``M_fn(v) -> M^{-1} v``.
    diag_inv_gpu : cupy.ndarray of float64, shape (n,), optional
        Device reciprocal diagonal vector for Jacobi preconditioning.
    check_every : int, default=2
        Host-device convergence check interval in iterations.
    """

    def __init__(
        self,
        A_gpu: Any,
        precond_kind: str,
        M_fn: Optional[Callable[[Any], Any]] = None,
        diag_inv_gpu: Optional[Any] = None,
        check_every: int = 2,
        use_cuda_graph: bool = True,
        raw_eager: bool = False,
    ) -> None:
        """
        Allocate reusable CUDA Krylov workspace buffers and graph state in VRAM.
        """
        # 1. Store GPU matrix, preconditioner configuration, and elementwise kernels
        self.A_gpu = A_gpu
        self.n = int(A_gpu.shape[0])
        self.precond_kind = precond_kind
        self.M_fn = M_fn
        self.diag_inv_gpu = diag_inv_gpu
        self.check_every = max(1, int(check_every))
        self.use_cuda_graph = bool(use_cuda_graph)
        self.raw_eager = bool(raw_eager)
        self._kernels = _get_gpu_krylov_kernels()

        # 2. Initialize CUDA Graph state and device buffer references
        self._bicg_graph: Any = None
        self._bicg_launch_block: Optional[Callable[[], None]] = None
        self._bicg_kernels: Any = None
        self._g_ip: Any = None
        self._g_ix: Any = None
        self._g_dt: Any = None
        self._g_dinv: Any = None
        self._g_x: Any = None
        self._g_r: Any = None
        self._g_r_hat: Any = None
        self._g_p: Any = None
        self._g_v: Any = None
        self._g_s: Any = None
        self._g_t: Any = None
        self._g_y: Any = None
        self._g_z: Any = None
        self._g_sc: Any = None
        self._g_stride: int = 4
        self.cuda_graph_captured: bool = False
        self.cuda_graph_replays: int = 0

        # 3. Capture a multi-iteration Jacobi/unpreconditioned BiCGSTAB block as a CUDA Graph
        if self.precond_kind in ("none", "jacobi") and self.M_fn is None and self.n > 0:
            try:
                import cupy as cp

                ks = _get_gpu_bicg_graph_kernels()
                (
                    _,
                    _,
                    k_prep_p,
                    k_p_y,
                    k_spmv_rv,
                    k_prep_s,
                    k_s_z,
                    k_spmv_tstt,
                    k_prep_xr,
                    k_xr_norms,
                ) = ks
                self._bicg_kernels = ks
                self._g_ip = cp.ascontiguousarray(A_gpu.indptr, dtype=cp.int32)
                self._g_ix = cp.ascontiguousarray(A_gpu.indices, dtype=cp.int32)
                self._g_dt = cp.ascontiguousarray(A_gpu.data, dtype=cp.float64)
                use_jac = 1 if (self.precond_kind == "jacobi" and diag_inv_gpu is not None) else 0
                self._g_dinv = (
                    cp.ascontiguousarray(diag_inv_gpu, dtype=cp.float64)
                    if use_jac
                    else cp.ones(self.n, dtype=cp.float64)
                )
                self._g_x = cp.zeros(self.n, dtype=cp.float64)
                self._g_r = cp.zeros(self.n, dtype=cp.float64)
                self._g_r_hat = cp.zeros(self.n, dtype=cp.float64)
                self._g_p = cp.zeros(self.n, dtype=cp.float64)
                self._g_v = cp.zeros(self.n, dtype=cp.float64)
                self._g_s = cp.zeros(self.n, dtype=cp.float64)
                self._g_t = cp.zeros(self.n, dtype=cp.float64)
                self._g_y = cp.zeros(self.n, dtype=cp.float64)
                self._g_z = cp.zeros(self.n, dtype=cp.float64)
                self._g_sc = cp.zeros(10, dtype=cp.float64)
                stride = max(1, min(4, self.check_every))
                self._g_stride = stride
                blk = (128,)
                grd = ((self.n + 127) // 128,)

                def _launch_block() -> None:
                    """
                    Enqueue ``stride`` native BiCGSTAB iterations onto the active CUDA stream.
                    """
                    for _ in range(stride):
                        # 1. Update search direction p, precondition y, and compute v = A y
                        k_prep_p((1,), (1,), (self._g_sc,))
                        k_p_y(
                            grd,
                            blk,
                            (
                                self.n,
                                self._g_r,
                                self._g_p,
                                self._g_v,
                                self._g_dinv,
                                use_jac,
                                self._g_y,
                                self._g_sc,
                            ),
                        )
                        k_spmv_rv(
                            grd,
                            blk,
                            (
                                self.n,
                                self._g_ip,
                                self._g_ix,
                                self._g_dt,
                                self._g_y,
                                self._g_r_hat,
                                self._g_v,
                                self._g_sc,
                            ),
                        )

                        # 2. Compute step alpha, intermediate residual s, and t = A z
                        k_prep_s((1,), (1,), (self._g_sc,))
                        k_s_z(
                            grd,
                            blk,
                            (
                                self.n,
                                self._g_r,
                                self._g_v,
                                self._g_dinv,
                                use_jac,
                                self._g_s,
                                self._g_z,
                                self._g_sc,
                            ),
                        )
                        k_spmv_tstt(
                            grd,
                            blk,
                            (
                                self.n,
                                self._g_ip,
                                self._g_ix,
                                self._g_dt,
                                self._g_z,
                                self._g_s,
                                self._g_t,
                                self._g_sc,
                            ),
                        )

                        # 3. Compute omega, update x and r, and accumulate norms
                        k_prep_xr((1,), (1,), (self._g_sc,))
                        k_xr_norms(
                            grd,
                            blk,
                            (
                                self.n,
                                self._g_x,
                                self._g_y,
                                self._g_z,
                                self._g_s,
                                self._g_t,
                                self._g_r,
                                self._g_r_hat,
                                self._g_sc,
                            ),
                        )

                self._bicg_launch_block = _launch_block
                if self.use_cuda_graph and not self.raw_eager:
                    cap_stream = cp.cuda.Stream(non_blocking=True)
                    with cap_stream:
                        _launch_block()
                        cap_stream.synchronize()
                        cap_stream.begin_capture()
                        _launch_block()
                        graph = cap_stream.end_capture()
                    cap_stream.synchronize()
                    self._bicg_graph = graph
                    self.cuda_graph_captured = True
                    logger.debug(
                        f"\tCUDA BiCGSTAB graph captured (n={self.n}, stride={stride}, "
                        f"precond={self.precond_kind})."
                    )
            except Exception as exc:
                self._bicg_graph = None
                self._bicg_launch_block = None
                self.cuda_graph_captured = False
                logger.debug(f"\tCUDA BiCGSTAB graph capture fell back to eager mode: {exc}")

    def _apply_M(self, vec: Any) -> Any:
        """
        Apply the configured GPU preconditioner to ``vec``.

        Parameters
        ----------
        vec : cupy.ndarray of float64, shape (n,)
            Input device vector.

        Returns
        -------
        out : cupy.ndarray of float64, shape (n,)
            Preconditioned device vector.
        """
        if self.M_fn is not None:
            return self.M_fn(vec)
        if self.precond_kind == "jacobi" and self.diag_inv_gpu is not None:
            return self.diag_inv_gpu * vec
        return vec

    def solve_bicgstab(
        self, b_gpu: Any, x0_gpu: Optional[Any], tol: float, max_iter: int
    ) -> Tuple[Any, int, int]:
        """
        Solve ``A x = b`` in GPU VRAM with CUDA Graph or fused-kernel BiCGSTAB.

        Parameters
        ----------
        b_gpu : cupy.ndarray of float64, shape (n,)
            Right-hand side device vector.
        x0_gpu : cupy.ndarray of float64, shape (n,), optional
            Initial guess device vector (defaults to zeros).
        tol : float
            Relative residual convergence tolerance.
        max_iter : int
            Maximum number of BiCGSTAB iterations.

        Returns
        -------
        x : cupy.ndarray of float64, shape (n,)
            Solution device vector.
        info : int
            Convergence flag (``0`` converged, ``1`` max iterations, ``-1`` breakdown).
        iters : int
            Number of iterations executed.
        """
        import cupy as cp

        # 1. Replay captured multi-iteration CUDA Graph (or identical raw-kernel eager path)
        if self._bicg_launch_block is not None and (
            self._bicg_graph is not None or self.raw_eager
        ) and int(max_iter) >= self._g_stride:
            k_init_sc, k_init_res = self._bicg_kernels[0], self._bicg_kernels[1]
            b_c = cp.ascontiguousarray(b_gpu, dtype=cp.float64)
            has_x0 = 1 if x0_gpu is not None else 0
            if x0_gpu is not None:
                self._g_x[:] = x0_gpu
            else:
                self._g_x.fill(0.0)
            blk = (128,)
            grd = ((self.n + 127) // 128,)
            k_init_sc((1,), (1,), (self._g_sc,))
            k_init_res(
                grd,
                blk,
                (
                    self.n,
                    self._g_ip,
                    self._g_ix,
                    self._g_dt,
                    b_c,
                    self._g_x,
                    has_x0,
                    self._g_r,
                    self._g_r_hat,
                    self._g_sc,
                ),
            )
            h0 = self._g_sc.get()
            b_norm = math.sqrt(float(h0[8]))
            atol = min(float(tol) * 1e-2, 1e-14)
            stop_tol2 = max(float(tol) * b_norm, atol) ** 2
            if b_norm == 0.0:
                return cp.zeros(self.n, dtype=cp.float64), 0, 0
            if float(h0[7]) <= stop_tol2:
                return self._g_x.copy(), 0, 1

            it = 0
            max_it = int(max_iter)
            stride = self._g_stride
            track_best = max_it > stride
            best_rn2 = float(h0[7])
            x_best_g: Optional[Any] = self._g_x.copy() if track_best else None
            while it + stride <= max_it:
                if self._bicg_graph is not None:
                    self._bicg_graph.launch()
                    self.cuda_graph_replays += 1
                else:
                    self._bicg_launch_block()
                it += stride
                h = self._g_sc.get()
                rn2_host = float(h[7])
                sn2_host = float(h[8])
                if rn2_host <= stop_tol2:
                    return self._g_x.copy(), 0, it
                if sn2_host <= stop_tol2:
                    return (self._g_x - self._g_sc[3] * self._g_z), 0, it
                if (not math.isfinite(rn2_host)) or abs(float(h[0])) < 1e-300:
                    out_g = x_best_g if x_best_g is not None else self._g_x.copy()
                    return out_g, -1, it
                if track_best and rn2_host < best_rn2:
                    best_rn2 = rn2_host
                    x_best_g = self._g_x.copy()
            return (x_best_g if x_best_g is not None else self._g_x.copy()), 1, it

        # 2. Compute initial residual and stopping threshold on GPU
        k_p_upd, k_axpy, k_bicg_x, k_sub_mul = self._kernels
        if x0_gpu is not None:
            x = x0_gpu.copy()
            r = b_gpu - self.A_gpu @ x
        else:
            x = cp.zeros(self.n, dtype=cp.float64)
            r = b_gpu.copy()

        # Combine initial ||b||^2 and ||r||^2 into one host-device synchronization
        init_stats = cp.stack((cp.dot(b_gpu, b_gpu), cp.dot(r, r))).get()
        b_norm = math.sqrt(float(init_stats[0]))
        atol = min(float(tol) * 1e-2, 1e-14)
        stop_tol2 = max(float(tol) * b_norm, atol) ** 2
        if b_norm == 0.0:
            return cp.zeros(self.n, dtype=cp.float64), 0, 0
        if float(init_stats[1]) <= stop_tol2:
            return x, 0, 1

        # 3. Initialize BiCGSTAB device vectors and scalar buffers
        best_rn2 = float(init_stats[1])
        x_best = x
        r_hat = r.copy()
        p = r.copy()
        v = cp.zeros(self.n, dtype=cp.float64)

        rho_prev = cp.asarray(1.0, dtype=cp.float64)
        alpha = cp.asarray(1.0, dtype=cp.float64)
        omega = cp.asarray(1.0, dtype=cp.float64)
        eps_dev = cp.asarray(1e-300, dtype=cp.float64)
        check_stride = self.check_every

        # 4. Execute fused-kernel BiCGSTAB loop with batched host checks
        for it in range(1, int(max_iter) + 1):
            rho = cp.dot(r_hat, r)
            if it > 1:
                denom_po = rho_prev * omega
                safe_po = cp.where(cp.abs(denom_po) > eps_dev, denom_po, eps_dev)
                beta = (rho * alpha) / safe_po
                p = k_p_upd(r, p, v, beta, omega)

            y = self._apply_M(p)
            v = self.A_gpu @ y
            rv = cp.dot(r_hat, v)
            safe_rv = cp.where(cp.abs(rv) > eps_dev, rv, eps_dev)
            alpha = rho / safe_rv

            s = k_sub_mul(r, alpha, v)
            z = self._apply_M(s)
            t = self.A_gpu @ z
            ts = cp.dot(t, s)
            tt = cp.dot(t, t)
            safe_tt = cp.where(tt > eps_dev, tt, eps_dev)
            omega = cp.where(tt > eps_dev, ts / safe_tt, 0.0)

            x = k_bicg_x(x, alpha, y, omega, z)
            r = k_sub_mul(s, omega, t)
            rho_prev = rho

            if (it % check_stride == 0) or (it == int(max_iter)):
                stats = cp.stack((cp.dot(r, r), cp.dot(s, s), rho, tt)).get()
                rn2_host = float(stats[0])
                sn2_host = float(stats[1])
                if rn2_host <= stop_tol2:
                    return x, 0, it
                if sn2_host <= stop_tol2:
                    x = k_sub_mul(x, omega, z)
                    return x, 0, it
                if math.isfinite(rn2_host) and rn2_host < best_rn2:
                    best_rn2 = rn2_host
                    x_best = x
                if (not math.isfinite(rn2_host)) or abs(float(stats[2])) < 1e-300:
                    return x_best, -1, it

        return x_best, 1, int(max_iter)

    def solve_cg(
        self, b_gpu: Any, x0_gpu: Optional[Any], tol: float, max_iter: int
    ) -> Tuple[Any, int, int]:
        """
        Solve symmetric positive definite ``A x = b`` in GPU VRAM via batched-sync PCG.

        Parameters
        ----------
        b_gpu : cupy.ndarray of float64, shape (n,)
            Right-hand side device vector.
        x0_gpu : cupy.ndarray of float64, shape (n,), optional
            Initial guess device vector (defaults to zeros).
        tol : float
            Relative residual convergence tolerance.
        max_iter : int
            Maximum number of PCG iterations.

        Returns
        -------
        x : cupy.ndarray of float64, shape (n,)
            Solution device vector.
        info : int
            Convergence flag (``0`` converged, ``1`` max iterations, ``-1`` breakdown).
        iters : int
            Number of iterations executed.
        """
        import cupy as cp

        # 1. Compute initial residual and stopping threshold on GPU
        _, k_axpy, _, k_sub_mul = self._kernels
        if x0_gpu is not None:
            x = x0_gpu.copy()
            r = b_gpu - self.A_gpu @ x
        else:
            x = cp.zeros(self.n, dtype=cp.float64)
            r = b_gpu.copy()

        init_stats = cp.stack((cp.dot(b_gpu, b_gpu), cp.dot(r, r))).get()
        b_norm = math.sqrt(float(init_stats[0]))
        atol = min(float(tol) * 1e-2, 1e-14)
        stop_tol2 = max(float(tol) * b_norm, atol) ** 2
        if b_norm == 0.0:
            return cp.zeros(self.n, dtype=cp.float64), 0, 0
        if float(init_stats[1]) <= stop_tol2:
            return x, 0, 1

        # 2. Initialize preconditioned search direction and device scalars
        z = self._apply_M(r)
        p = z.copy()
        rz = cp.dot(r, z)
        eps_dev = cp.asarray(1e-300, dtype=cp.float64)
        check_stride = self.check_every

        # 3. Execute fused-kernel PCG loop with batched host checks
        for it in range(1, int(max_iter) + 1):
            q = self.A_gpu @ p
            pq = cp.dot(p, q)
            safe_pq = cp.where(pq > eps_dev, pq, eps_dev)
            alpha = rz / safe_pq

            x = k_axpy(x, alpha, p)
            r = k_sub_mul(r, alpha, q)

            if (it % check_stride == 0) or (it == int(max_iter)):
                stats = cp.stack((cp.dot(r, r), pq)).get()
                rn2_host = float(stats[0])
                if rn2_host <= stop_tol2:
                    return x, 0, it
                if (not math.isfinite(rn2_host)) or float(stats[1]) <= 1e-300:
                    return x, -1, it

            z = self._apply_M(r)
            rz_new = cp.dot(r, z)
            safe_rz = cp.where(cp.abs(rz) > eps_dev, rz, eps_dev)
            beta = rz_new / safe_rz
            p = k_axpy(z, beta, p)
            rz = rz_new

        return x, 1, int(max_iter)
