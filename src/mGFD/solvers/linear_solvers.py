"""
mGFD.solvers.linear_solvers - Preconditioned Krylov Methods and Algebraic Multigrid

Overview:
    Provides scalable linear algebra backends for large-scale meshless point clouds (>20,000 nodes)
    and repeated implicit transient time-stepping on both CPU (SciPy/Numba) and CUDA GPU (CuPy):
      - Direct sparse LU factorization (`spsolve` / `factorized`)
      - Preconditioned Krylov methods: Conjugate Gradient (`cg`/`pcg`), BiCGSTAB (`bicgstab`),
        and restarted GMRES (`gmres`)
      - Preconditioners: diagonal scaling (`jacobi`), incomplete LU (`ilu`), and Algebraic
        Multigrid (`amg`)
      - Dual AMG engine: automatic integration with `PyAMG` when installed (`pip install mGFD[amg]`)
        plus a built-in zero-dependency Smoothed Aggregation AMG V-cycle (`NativeAMG`) accelerated
        with Numba JIT symmetric Gauss-Seidel smoothing on CPU and VRAM-resident damped Jacobi
        smoothing on CUDA GPUs.

    All iterative and AMG solvers automatically eliminate trivial Dirichlet identity rows and
    normalize row signs into a consistent positive-diagonal M-matrix form so elliptic, parabolic,
    hyperbolic, mixed Neumann, and 4th-order mGFD matrices converge reliably.

Public API:
    SUPPORTED_LINEAR_SOLVERS    Tuple of supported linear solver names.
    SUPPORTED_PRECONDITIONERS   Tuple of supported preconditioner names.
    SUPPORTED_AMG_BACKENDS      Tuple of supported AMG backend selectors.
    NativeAMG                   Zero-dependency Smoothed Aggregation AMG hierarchy (CPU & CUDA).
    LinearSystemSolver          Reusable pre-factored / preconditioned solver with warm start.
    solve_linear_system         One-shot convenience wrapper to solve A x = b.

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
from typing import Any, Callable, Optional, Tuple

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from mGFD.solvers._krylov import CPUKrylovWorkspace, CUDAKrylovWorkspace, nrm2_cpu
from mGFD.solvers.amg import (  # noqa: F401
    SUPPORTED_AMG_BACKENDS,
    NativeAMG,
    _build_amg_preconditioner,
    _is_taussky_spd,
    _parse_amg_backend,
)

logger = logging.getLogger(__name__)

# Supported solver, preconditioner, and AMG backend names.
SUPPORTED_LINEAR_SOLVERS: Tuple[str, ...] = (
    "spsolve",
    "cg",
    "bicgstab",
    "gmres",
    "amg",
)

SUPPORTED_PRECONDITIONERS: Tuple[str, ...] = (
    "none",
    "jacobi",
    "ilu",
    "amg",
)


def _parse_linear_solver(linear_solver: Optional[str]) -> str:
    """
    Validate and normalize a linear solver identifier, resolving common aliases.

    Parameters
    ----------
    linear_solver : str, optional
        Solver name (``'spsolve'``, ``'cg'``, ``'bicgstab'``, ``'gmres'``, ``'amg'``) or alias.

    Returns
    -------
    normalized : str
        Canonical solver identifier.
    """
    if linear_solver is None:
        return "spsolve"
    if not isinstance(linear_solver, str):
        raise ValueError(
            f"Unsupported linear_solver '{linear_solver}'. "
            f"Supported solvers: {SUPPORTED_LINEAR_SOLVERS}."
        )
    key = linear_solver.strip().lower().replace("-", "_")
    aliases = {
        "direct": "spsolve",
        "lu": "spsolve",
        "superlu": "spsolve",
        "pcg": "cg",
        "pyamg": "amg",
    }
    key = aliases.get(key, key)
    if key not in SUPPORTED_LINEAR_SOLVERS:
        raise ValueError(
            f"Unsupported linear_solver '{linear_solver}'. "
            f"Supported solvers: {SUPPORTED_LINEAR_SOLVERS}."
        )
    return key


def _parse_preconditioner(preconditioner: Optional[str]) -> str:
    """
    Validate and normalize a preconditioner identifier, resolving common aliases.

    Parameters
    ----------
    preconditioner : str, optional
        Preconditioner name (``'none'``, ``'jacobi'``, ``'ilu'``, ``'amg'``) or ``None``.

    Returns
    -------
    normalized : str
        Canonical preconditioner identifier.
    """
    if preconditioner is None:
        return "none"
    if not isinstance(preconditioner, str):
        raise ValueError(
            f"Unsupported preconditioner '{preconditioner}'. "
            f"Supported preconditioners: {SUPPORTED_PRECONDITIONERS}."
        )
    key = preconditioner.strip().lower().replace("-", "_")
    aliases = {
        "": "none",
        "diag": "jacobi",
        "diagonal": "jacobi",
        "spilu": "ilu",
        "pyamg": "amg",
    }
    key = aliases.get(key, key)
    if key not in SUPPORTED_PRECONDITIONERS:
        raise ValueError(
            f"Unsupported preconditioner '{preconditioner}'. "
            f"Supported preconditioners: {SUPPORTED_PRECONDITIONERS}."
        )
    return key


def _call_krylov(
    solver_fn: Callable,
    A: Any,
    b: Any,
    M: Any,
    x0: Any,
    tol: float,
    max_iter: int,
    restart: Optional[int] = None,
) -> Tuple[Any, int, int]:
    """
    Invoke a SciPy or CuPy Krylov solver with version-safe tolerance arguments.

    Supports ``cg``, ``bicgstab``, and ``gmres`` while tracking exact iteration
    counts through a callback.

    Parameters
    ----------
    solver_fn : callable
        SciPy or CuPy iterative solver function.
    A : scipy.sparse.spmatrix or cupyx.scipy.sparse.spmatrix, shape (n, n)
        Sparse linear operator.
    b : ndarray of float, shape (n,) or cupy.ndarray
        Right-hand side vector.
    M : LinearOperator, optional
        Preconditioner operator, or ``None`` for unpreconditioned solves.
    x0 : ndarray of float, shape (n,) or cupy.ndarray, optional
        Optional initial guess vector.
    tol : float
        Relative residual tolerance.
    max_iter : int
        Maximum number of iterations.
    restart : int, optional
        Restart parameter for GMRES (ignored for CG and BiCGSTAB).

    Returns
    -------
    x : ndarray of float, shape (n,) or cupy.ndarray
        Computed solution iterate.
    info : int
        Convergence exit code (``0`` indicates convergence).
    iters : int
        Number of Krylov iterations executed.
    """
    # 1. Configure iteration-counting callback and shared solver arguments
    iters = [0]

    def _cb(_: Any) -> None:
        """
        Increment the Krylov iteration counter on each solver callback.

        Parameters
        ----------
        _ : any
            Residual norm or iterate passed by the SciPy/CuPy Krylov driver.
        """
        iters[0] += 1

    kwargs: dict[str, Any] = {"x0": x0, "M": M, "maxiter": int(max_iter), "callback": _cb}
    if restart is not None:
        kwargs["restart"] = int(restart)

    # 2. Dispatch solver call across SciPy and CuPy tolerance keyword conventions
    try:
        if restart is not None:
            x, info = solver_fn(
                A,
                b,
                rtol=float(tol),
                atol=min(float(tol) * 1e-2, 1e-14),
                callback_type="pr_norm",
                **kwargs,
            )
        else:
            x, info = solver_fn(A, b, rtol=float(tol), atol=min(float(tol) * 1e-2, 1e-14), **kwargs)
    except TypeError:
        try:
            x, info = solver_fn(A, b, rtol=float(tol), atol=min(float(tol) * 1e-2, 1e-14), **kwargs)
        except TypeError:
            x, info = solver_fn(A, b, tol=float(tol), **kwargs)
    return x, int(info), max(1, int(iters[0])) if info == 0 else int(iters[0])


class LinearSystemSolver:
    """
    Reusable linear system solver for CPU and CUDA GPU sparse operators.

    Supports direct sparse LU, preconditioned Krylov methods (PCG, BiCGSTAB,
    GMRES), and Algebraic Multigrid (PyAMG / NativeAMG). Factorization and
    preconditioner setup run once in ``__init__`` so repeated calls execute
    triangular solves or warm-started Krylov iterations across transient steps.
    """

    def __init__(
        self,
        A: sp.spmatrix,
        method: str = "spsolve",
        preconditioner: Optional[str] = None,
        device: str = "cpu",
        tol: float = 1e-10,
        max_iter: Optional[int] = None,
        amg_backend: str = "auto",
        gmres_restart: int = 50,
        verbose: bool = False,
        allow_parallel_spmv: bool = True,
        use_cuda_graph: bool = True,
        gpu_vcycle_mode: str = "graph",
    ) -> None:
        """
        Initialize and build the direct factorization or preconditioner for ``A``.

        PCG (``method='cg'``) requires both the reduced operator ``A_pos`` and
        its preconditioner ``M`` to be symmetric positive definite (matching
        ``scipy.sparse.linalg.cg`` assumptions). Automatic ``method='amg'``
        selects PCG only when a sufficient SPD test succeeds (Taussky diagonal
        dominance or dense Cholesky for ``n_active <= 400``), and otherwise
        dispatches to ``bicgstab``.

        Parameters
        ----------
        A : scipy.sparse.spmatrix, shape (m, m)
            Global sparse system matrix.
        method : {'spsolve', 'cg', 'pcg', 'bicgstab', 'gmres', 'amg'}, default='spsolve'
            Linear solver strategy.
        preconditioner : {'none', 'jacobi', 'ilu', 'amg'}, optional
            Preconditioner paired with Krylov iterations.
        device : {'cpu', 'cuda'}, default='cpu'
            Target hardware backend.
        tol : float, default=1e-10
            Relative residual tolerance.
        max_iter : int, optional
            Maximum Krylov iterations (auto-scaled when ``None``).
        amg_backend : {'auto', 'pyamg', 'native'}, default='auto'
            Multigrid engine selector.
        gmres_restart : int, default=50
            Restart basis size for GMRES.
        verbose : bool, default=False
            Enable structured solver logs.
        allow_parallel_spmv : bool, default=True
            Permit multithreaded CPU sparse matrix-vector products.
        """
        # 1. Validate inputs and resolve method/preconditioner defaults
        self.method = _parse_linear_solver(method)
        self.preconditioner = _parse_preconditioner(preconditioner)
        self.amg_backend = _parse_amg_backend(amg_backend)
        self.device = device.lower()
        self.tol = float(tol)
        self.gmres_restart = max(10, int(gmres_restart))
        self.verbose = bool(verbose)
        self.m = int(A.shape[0])
        self.max_iter = int(max_iter) if max_iter is not None else max(500, min(5000, 2 * self.m))
        self.amg_engine: Optional[str] = None

        if self.method == "amg":
            self.preconditioner = "amg"

        # Canonicalize a private CSR copy so Dirichlet row detection never depends
        # on explicit stored zeros or duplicate entries in the caller's matrix.
        A_csr = A.tocsr().astype(np.float64, copy=True)
        A_csr.sum_duplicates()
        A_csr.eliminate_zeros()
        self._direct_factor: Optional[Callable[[np.ndarray], np.ndarray]] = None
        self._A_gpu_direct: Any = None
        self._is_diri: Optional[np.ndarray] = None
        self._active_mask: Optional[np.ndarray] = None
        self._row_sign: Optional[np.ndarray] = None
        self._A_act_diri: Optional[sp.csr_matrix] = None
        self._A_pos_cpu: Optional[sp.csr_matrix] = None
        self._A_pos_gpu: Any = None
        self._A_act_diri_gpu: Any = None
        self._row_sign_gpu: Any = None
        self._active_idx_gpu: Any = None
        self._diri_idx_gpu: Any = None
        self._M_op: Any = None
        self._cpu_krylov: Optional[CPUKrylovWorkspace] = None
        self._cuda_krylov: Optional[CUDAKrylovWorkspace] = None
        self._effective_krylov: str = self.method
        self.effective_method: str = self.method
        self.effective_preconditioner: str = "none" if self.method == "spsolve" else self.preconditioner
        self._require_spd_amg: bool = False
        self.use_cuda_graph: bool = bool(use_cuda_graph)
        self.gpu_vcycle_mode: str = str(gpu_vcycle_mode).strip().lower()
        self.last_reduced_residual: Optional[float] = None

        # 2. Direct sparse LU path
        if self.method == "spsolve":
            if self.device == "cpu":
                self._direct_factor = spla.factorized(A_csr.tocsc())
            else:
                import cupyx.scipy.sparse as cpsp

                self._A_gpu_direct = cpsp.csr_matrix(A_csr)
            return

        # 3. Exact Dirichlet identity row elimination and row-sign normalization (M-matrix form)
        nnz_row = np.diff(A_csr.indptr)
        diag_full = np.asarray(A_csr.diagonal(), dtype=np.float64)
        is_diri = (nnz_row == 1) & (np.abs(diag_full - 1.0) < 1e-13)
        active_mask = ~is_diri

        self._is_diri = is_diri
        self._active_mask = active_mask
        n_active = int(np.sum(active_mask))
        if n_active == 0:
            return

        A_act = A_csr[active_mask][:, active_mask].tocsr()
        A_act_diri = A_csr[active_mask][:, is_diri].tocsr()
        d_act = np.asarray(A_act.diagonal(), dtype=np.float64)
        row_sign = np.where(d_act < 0.0, -1.0, 1.0)
        A_pos = (sp.diags(row_sign, format="csr") @ A_act).tocsr()

        self._row_sign = row_sign
        self._A_act_diri = A_act_diri
        self._A_pos_cpu = A_pos

        # 4. Symmetry and SPD-preconditioner admissibility checks for CG / AMG dispatch
        diff_sym = A_pos - A_pos.T
        if diff_sym.nnz == 0:
            is_sym = True
        else:
            norm_a = float(spla.norm(A_pos))
            is_sym = float(spla.norm(diff_sym)) <= 1e-10 * max(norm_a, 1e-30)
        has_pos_diag = bool(np.all(np.asarray(A_pos.diagonal(), dtype=np.float64) > 1e-15))
        small_chol_spd: Optional[bool] = None
        if is_sym and has_pos_diag and n_active <= 400:
            A_sym_chk = A_pos.toarray()
            try:
                np.linalg.cholesky(0.5 * (A_sym_chk + A_sym_chk.T))
                small_chol_spd = True
            except np.linalg.LinAlgError:
                small_chol_spd = False
        is_proven_spd = bool(
            is_sym
            and has_pos_diag
            and (_is_taussky_spd(A_pos) or (small_chol_spd is True))
        )

        if self.method == "amg":
            self._effective_krylov = "cg" if is_proven_spd else "bicgstab"
        elif self.method == "cg":
            if (
                (not is_sym)
                or (not has_pos_diag)
                or (self.preconditioner == "ilu")
                or (small_chol_spd is False)
            ):
                if self.verbose:
                    if self.preconditioner == "ilu":
                        reason = "ILU preconditioner is not guaranteed SPD"
                    elif not is_sym:
                        reason = "reduced system is non-symmetric"
                    elif small_chol_spd is False:
                        reason = "reduced system failed Cholesky positive-definiteness check"
                    else:
                        reason = "reduced system has non-positive diagonal"
                    logger.warning(
                        f"\t{reason}; delegating from CG to BiCGSTAB with the same preconditioner."
                    )
                self._effective_krylov = "bicgstab"
            else:
                self._effective_krylov = "cg"
        else:
            self._effective_krylov = self.method

        self._require_spd_amg = bool(
            self._effective_krylov == "cg" and self.preconditioner == "amg"
        )

        # 5. Build preconditioner and reusable fused Krylov workspace once on target hardware
        if self.device == "cpu":
            self._M_op = self._build_preconditioner_cpu(A_pos)
            native_amg = getattr(self._M_op, "_native_amg", None)
            if (
                self._effective_krylov == "cg"
                and native_amg is not None
                and not native_amg.is_spd_compatible
            ):
                if self.verbose:
                    logger.warning(
                        "\tNativeAMG preconditioner is not certified SPD; "
                        "delegating from CG to BiCGSTAB."
                    )
                self._effective_krylov = "bicgstab"
            if self._effective_krylov in ("cg", "bicgstab"):
                diag_p = np.asarray(A_pos.diagonal(), dtype=np.float64)
                diag_inv_p = np.where(np.abs(diag_p) > 1e-15, 1.0 / diag_p, 1.0)
                m_fn = self._M_op.matvec if self._M_op is not None else None
                self._cpu_krylov = CPUKrylovWorkspace(
                    A_pos,
                    precond_kind=self.preconditioner,
                    M_fn=m_fn,
                    diag_inv=diag_inv_p,
                    allow_parallel=allow_parallel_spmv,
                )
        else:
            import cupy as cp
            import cupyx.scipy.sparse as cpsp

            self._A_pos_gpu = cpsp.csr_matrix(A_pos)
            self._A_act_diri_gpu = cpsp.csr_matrix(A_act_diri)
            self._row_sign_gpu = cp.asarray(row_sign, dtype=cp.float64)
            self._active_idx_gpu = cp.where(cp.asarray(active_mask))[0]
            self._diri_idx_gpu = cp.where(cp.asarray(is_diri))[0]
            self._M_op = self._build_preconditioner_cuda(A_pos)
            native_amg = getattr(self._M_op, "_native_amg", None)
            if (
                self._effective_krylov == "cg"
                and native_amg is not None
                and not native_amg.is_spd_compatible
            ):
                self._effective_krylov = "bicgstab"
            if self._effective_krylov in ("cg", "bicgstab"):
                diag_p = np.asarray(A_pos.diagonal(), dtype=np.float64)
                diag_inv_gpu = cp.asarray(
                    np.where(np.abs(diag_p) > 1e-15, 1.0 / diag_p, 1.0), dtype=cp.float64
                )
                m_fn_gpu = (
                    self._M_op.matvec
                    if (self._M_op is not None and self.preconditioner not in ("none", "jacobi"))
                    else None
                )
                stride = 1 if self.preconditioner in ("amg", "ilu") else 4
                self._cuda_krylov = CUDAKrylovWorkspace(
                    self._A_pos_gpu,
                    precond_kind=self.preconditioner,
                    M_fn=m_fn_gpu,
                    diag_inv_gpu=diag_inv_gpu,
                    check_every=stride,
                    use_cuda_graph=self.use_cuda_graph,
                    raw_eager=(not self.use_cuda_graph),
                )

        self.effective_method = self._effective_krylov
        if self.preconditioner == "amg" and self.amg_engine is not None:
            self.effective_preconditioner = f"amg({self.amg_engine})"
        else:
            self.effective_preconditioner = self.preconditioner

    @property
    def cuda_graph_captured(self) -> bool:
        """
        Return ``True`` if an AMG or BiCGSTAB CUDA Graph was captured for replay.
        """
        native_amg = getattr(self._M_op, "_native_amg", None)
        amg_cap = bool(getattr(native_amg, "cuda_graph_captured", False))
        kry_cap = bool(getattr(self._cuda_krylov, "cuda_graph_captured", False))
        return amg_cap or kry_cap

    @property
    def cuda_graph_replays(self) -> int:
        """
        Return total CUDA Graph launches across ``NativeAMG`` and ``CUDAKrylovWorkspace``.
        """
        native_amg = getattr(self._M_op, "_native_amg", None)
        amg_rep = int(getattr(native_amg, "cuda_graph_replays", 0))
        kry_rep = int(getattr(self._cuda_krylov, "cuda_graph_replays", 0))
        return amg_rep + kry_rep

    @property
    def max_coarse_size(self) -> Optional[int]:
        """
        Return coarsest-level size when using ``NativeAMG``, else ``None``.
        """
        native_amg = getattr(self._M_op, "_native_amg", None)
        if native_amg is None:
            return None
        return int(getattr(native_amg, "max_coarse_size", 0))

    def _build_preconditioner_cpu(self, A_pos: sp.csr_matrix) -> Any:
        """
        Build the CPU preconditioner ``LinearOperator`` for positive-diagonal ``A_pos``.

        Parameters
        ----------
        A_pos : scipy.sparse.csr_matrix, shape (n, n)
            Reduced active sparse system matrix.

        Returns
        -------
        M : scipy.sparse.linalg.LinearOperator or None
            Constructed CPU preconditioner operator, or ``None`` if disabled.
        """
        # 1. Handle disabled and Jacobi diagonal preconditioners
        n = int(A_pos.shape[0])
        if self.preconditioner == "none":
            return None
        if self.preconditioner == "jacobi":
            diag = np.asarray(A_pos.diagonal(), dtype=np.float64)
            diag_inv = np.where(np.abs(diag) > 1e-15, 1.0 / diag, 1.0)
            return spla.LinearOperator((n, n), matvec=lambda x: diag_inv * x, dtype=np.float64)

        # 2. Build incomplete LU preconditioner with Jacobi fallback on singular pivots
        if self.preconditioner == "ilu":
            try:
                ilu = spla.spilu(A_pos.tocsc(), drop_tol=1e-4, fill_factor=10)
                return spla.LinearOperator((n, n), matvec=ilu.solve, dtype=np.float64)
            except RuntimeError:
                if self.verbose:
                    logger.warning(
                        "\tCPU spilu encountered a singular pivot; "
                        "falling back to Jacobi preconditioner."
                    )
                diag = np.asarray(A_pos.diagonal(), dtype=np.float64)
                diag_inv = np.where(np.abs(diag) > 1e-15, 1.0 / diag, 1.0)
                return spla.LinearOperator((n, n), matvec=lambda x: diag_inv * x, dtype=np.float64)

        # 3. Build Algebraic Multigrid preconditioner
        if self.preconditioner == "amg":
            M_amg, engine = _build_amg_preconditioner(
                A_pos,
                device="cpu",
                amg_backend=self.amg_backend,
                verbose=self.verbose,
                require_spd=self._require_spd_amg,
            )
            self.amg_engine = engine
            return M_amg
        return None

    def _build_preconditioner_cuda(self, A_pos: sp.csr_matrix) -> Any:
        """
        Build the CUDA VRAM-resident preconditioner ``LinearOperator`` for ``A_pos``.

        Parameters
        ----------
        A_pos : scipy.sparse.csr_matrix, shape (n, n)
            Host copy of the reduced active sparse system matrix.

        Returns
        -------
        M : cupyx.scipy.sparse.linalg.LinearOperator or None
            Constructed CUDA preconditioner operator, or ``None`` if disabled.
        """
        # 1. Import CuPy sparse modules and handle disabled or Jacobi preconditioners
        import cupy as cp
        import cupyx.scipy.sparse as cpsp
        import cupyx.scipy.sparse.linalg as cpspla

        n = int(A_pos.shape[0])
        if self.preconditioner == "none":
            return None
        if self.preconditioner == "jacobi":
            diag = np.asarray(A_pos.diagonal(), dtype=np.float64)
            diag_inv = cp.asarray(np.where(np.abs(diag) > 1e-15, 1.0 / diag, 1.0), dtype=cp.float64)
            return cpspla.LinearOperator((n, n), matvec=lambda x: diag_inv * x, dtype=np.float64)

        # 2. Build GPU incomplete LU preconditioner with Jacobi fallback on singular pivots
        if self.preconditioner == "ilu":
            try:
                ilu = cpspla.spilu(cpsp.csc_matrix(A_pos), drop_tol=1e-4, fill_factor=10)
                return cpspla.LinearOperator((n, n), matvec=ilu.solve, dtype=np.float64)
            except RuntimeError:
                if self.verbose:
                    logger.warning(
                        "\tCUDA spilu encountered a singular pivot; "
                        "falling back to GPU Jacobi preconditioner."
                    )
                diag = np.asarray(A_pos.diagonal(), dtype=np.float64)
                diag_inv = cp.asarray(
                    np.where(np.abs(diag) > 1e-15, 1.0 / diag, 1.0), dtype=cp.float64
                )
                return cpspla.LinearOperator(
                    (n, n), matvec=lambda x: diag_inv * x, dtype=np.float64
                )

        # 3. Build GPU Algebraic Multigrid preconditioner
        if self.preconditioner == "amg":
            M_amg, engine = _build_amg_preconditioner(
                A_pos,
                device="cuda",
                amg_backend=self.amg_backend,
                verbose=self.verbose,
                require_spd=self._require_spd_amg,
                gpu_vcycle_mode=self.gpu_vcycle_mode,
            )
            self.amg_engine = engine
            return M_amg
        return None

    def solve(self, b: Any, x0: Optional[Any] = None) -> Tuple[Any, bool, int]:
        """
        Solve ``A x = b`` using the pre-configured linear solver.

        Accepts NumPy arrays on CPU and CuPy arrays on CUDA, staying resident in
        GPU VRAM across transient time steps when CuPy vectors are supplied.

        Parameters
        ----------
        b : ndarray of float, shape (m,) or cupy.ndarray
            Right-hand side vector.
        x0 : ndarray of float, shape (m,) or cupy.ndarray, optional
            Initial guess for warm-started Krylov iterations.

        Returns
        -------
        x : ndarray of float, shape (m,) or cupy.ndarray
            Solution vector matching the input array backend.
        converged : bool
            ``True`` when direct factorization or Krylov iteration converged.
        iters : int
            Iteration count (``1`` for direct solves).
        """
        # 1. Direct sparse LU solve
        if self.method == "spsolve":
            if self.device == "cpu":
                assert self._direct_factor is not None
                return (
                    np.asarray(
                        self._direct_factor(np.asarray(b, dtype=np.float64)), dtype=np.float64
                    ),
                    True,
                    1,
                )
            import cupy as cp
            from cupyx.scipy.sparse.linalg import spsolve as cp_spsolve

            is_gpu_in = isinstance(b, cp.ndarray)
            b_gpu = b if is_gpu_in else cp.asarray(b, dtype=cp.float64)
            x_gpu = cp_spsolve(self._A_gpu_direct, b_gpu)
            return (x_gpu if is_gpu_in else x_gpu.get()), True, 1

        # 2. Iterative Krylov / AMG solve on CPU
        if self.device == "cpu":
            b_np = np.asarray(b, dtype=np.float64)
            assert self._is_diri is not None and self._active_mask is not None
            u_out = np.zeros(self.m, dtype=np.float64)
            u_out[self._is_diri] = b_np[self._is_diri]
            if not np.any(self._active_mask):
                return u_out, True, 0

            assert (
                self._A_act_diri is not None
                and self._row_sign is not None
                and self._A_pos_cpu is not None
            )
            b_act = b_np[self._active_mask] - self._A_act_diri @ b_np[self._is_diri]
            b_pos = self._row_sign * b_act
            x0_in = np.asarray(x0, dtype=np.float64)[self._active_mask] if x0 is not None else None

            if nrm2_cpu(b_pos) == 0.0:
                self.last_reduced_residual = 0.0
                return u_out, True, 0

            if self._cpu_krylov is not None:
                if self._effective_krylov == "cg":
                    x_act, info, iters = self._cpu_krylov.solve_cg(
                        b_pos, x0_in, self.tol, self.max_iter
                    )
                else:
                    x_act, info, iters = self._cpu_krylov.solve_bicgstab(
                        b_pos, x0_in, self.tol, self.max_iter
                    )
            else:
                solver_map: dict[str, Callable] = {
                    "cg": spla.cg,
                    "bicgstab": spla.bicgstab,
                    "gmres": spla.gmres,
                }
                solver_fn = solver_map[self._effective_krylov]
                restart = self.gmres_restart if self._effective_krylov == "gmres" else None
                x_act, info, iters = _call_krylov(
                    solver_fn,
                    self._A_pos_cpu,
                    b_pos,
                    self._M_op,
                    x0_in,
                    self.tol,
                    self.max_iter,
                    restart=restart,
                )
            x_act_np = np.asarray(x_act, dtype=np.float64)
            r_red = self._A_pos_cpu @ x_act_np - b_pos
            self.last_reduced_residual = float(
                nrm2_cpu(r_red) / max(float(nrm2_cpu(b_pos)), 1e-30)
            )
            u_out[self._active_mask] = x_act_np
            return u_out, (info == 0), iters

        # 3. Iterative Krylov / AMG solve on CUDA GPU (VRAM-resident)
        import cupy as cp
        import cupyx.scipy.sparse.linalg as cpspla

        is_gpu_in = isinstance(b, cp.ndarray)
        b_gpu = b if is_gpu_in else cp.asarray(b, dtype=cp.float64)
        u_gpu = cp.zeros(self.m, dtype=cp.float64)
        if self._diri_idx_gpu is not None and len(self._diri_idx_gpu) > 0:
            u_gpu[self._diri_idx_gpu] = b_gpu[self._diri_idx_gpu]
        if self._active_idx_gpu is None or len(self._active_idx_gpu) == 0:
            return (u_gpu if is_gpu_in else u_gpu.get()), True, 0

        b_act_gpu = b_gpu[self._active_idx_gpu]
        if self._diri_idx_gpu is not None and len(self._diri_idx_gpu) > 0:
            b_act_gpu = b_act_gpu - self._A_act_diri_gpu @ b_gpu[self._diri_idx_gpu]
        b_pos_gpu = self._row_sign_gpu * b_act_gpu

        if self._cuda_krylov is None and float(cp.linalg.norm(b_pos_gpu)) == 0.0:
            self.last_reduced_residual = 0.0
            return (u_gpu if is_gpu_in else u_gpu.get()), True, 0

        x0_gpu = None
        if x0 is not None:
            x0_full = x0 if isinstance(x0, cp.ndarray) else cp.asarray(x0, dtype=cp.float64)
            x0_gpu = x0_full[self._active_idx_gpu]

        if self._cuda_krylov is not None:
            if self._effective_krylov == "cg":
                x_act_gpu, info, iters = self._cuda_krylov.solve_cg(
                    b_pos_gpu, x0_gpu, self.tol, self.max_iter
                )
            else:
                x_act_gpu, info, iters = self._cuda_krylov.solve_bicgstab(
                    b_pos_gpu, x0_gpu, self.tol, self.max_iter
                )
        else:
            gpu_solver_map: dict[str, Callable] = {
                "cg": cpspla.cg,
                "bicgstab": cpspla.bicgstab,
                "gmres": cpspla.gmres,
            }
            solver_fn = gpu_solver_map[self._effective_krylov]
            restart = self.gmres_restart if self._effective_krylov == "gmres" else None
            x_act_gpu, info, iters = _call_krylov(
                solver_fn,
                self._A_pos_gpu,
                b_pos_gpu,
                self._M_op,
                x0_gpu,
                self.tol,
                self.max_iter,
                restart=restart,
            )
        b_pos_norm = float(cp.linalg.norm(b_pos_gpu))
        if b_pos_norm == 0.0:
            self.last_reduced_residual = 0.0
        else:
            self.last_reduced_residual = float(
                cp.linalg.norm(self._A_pos_gpu @ x_act_gpu - b_pos_gpu) / max(b_pos_norm, 1e-30)
            )
        u_gpu[self._active_idx_gpu] = x_act_gpu
        return (u_gpu if is_gpu_in else u_gpu.get()), (info == 0), iters


def solve_linear_system(
    A: sp.spmatrix,
    b: np.ndarray,
    method: str = "spsolve",
    preconditioner: Optional[str] = None,
    device: str = "cpu",
    tol: float = 1e-10,
    max_iter: Optional[int] = None,
    x0: Optional[np.ndarray] = None,
    amg_backend: str = "auto",
    verbose: bool = False,
) -> Tuple[np.ndarray, bool, int]:
    """
    Solve a single sparse linear system ``A x = b`` on CPU or CUDA GPU.

    Parameters
    ----------
    A : scipy.sparse.spmatrix, shape (m, m)
        Sparse system matrix.
    b : ndarray of float, shape (m,)
        Right-hand side vector.
    method : {'spsolve', 'cg', 'pcg', 'bicgstab', 'gmres', 'amg'}, default='spsolve'
        Linear solver method.
    preconditioner : {'none', 'jacobi', 'ilu', 'amg'}, optional
        Preconditioner paired with Krylov solvers.
    device : {'cpu', 'cuda'}, default='cpu'
        Execution backend.
    tol : float, default=1e-10
        Relative residual tolerance.
    max_iter : int, optional
        Maximum Krylov iterations.
    x0 : ndarray of float, shape (m,), optional
        Initial guess vector.
    amg_backend : {'auto', 'pyamg', 'native'}, default='auto'
        Multigrid backend selector.
    verbose : bool, default=False
        Enable structured solver logs.

    Returns
    -------
    x : ndarray of float, shape (m,)
        Computed solution vector.
    converged : bool
        ``True`` if the linear solve converged cleanly.
    iters : int
        Iterations executed.
    """
    solver = LinearSystemSolver(
        A,
        method=method,
        preconditioner=preconditioner,
        device=device,
        tol=tol,
        max_iter=max_iter,
        amg_backend=amg_backend,
        verbose=verbose,
    )
    x, converged, iters = solver.solve(b, x0=x0)
    return np.asarray(x, dtype=np.float64), converged, iters
