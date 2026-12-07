"""
Linear Solvers - Preconditioned Krylov Methods and Algebraic Multigrid (AMG)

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
    LinearSystemSolver          Reusable pre-factored / preconditioned linear solver with warm start.
    solve_linear_system         One-shot convenience wrapper to solve A x = b.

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
import scipy.sparse as sp                                                                                                               # Sparse matrix containers.
import scipy.sparse.linalg as spla                                                                                                      # SciPy direct and Krylov solvers.

from typing import Any, Callable, Optional, Tuple                                                                                       # Type hinting interfaces.
from mGFD.solvers.amg import (                                                                                                          # Re-exported AMG engine and selector helpers.
    SUPPORTED_AMG_BACKENDS,                                                                                                             # Supported AMG backend selectors.
    NativeAMG,                                                                                                                          # Zero-dependency Aggregation AMG engine.
    _build_amg_preconditioner,                                                                                                          # PyAMG / NativeAMG preconditioner factory.
    _parse_amg_backend,                                                                                                                 # AMG backend validator.
)                                                                                                                                       # End AMG imports.

logger = logging.getLogger(__name__)                                                                                                    # Module level logger.

## Supported solver, preconditioner, and AMG backend names.
SUPPORTED_LINEAR_SOLVERS: Tuple[str, ...] = (                                                                                           # Canonical linear solver names.
    "spsolve",                                                                                                                          # Direct sparse LU factorization.
    "cg",                                                                                                                               # Preconditioned Conjugate Gradient (SPD).
    "bicgstab",                                                                                                                         # Bi-Conjugate Gradient Stabilized.
    "gmres",                                                                                                                            # Restarted Generalized Minimal Residual.
    "amg",                                                                                                                              # Krylov-accelerated Algebraic Multigrid.
)                                                                                                                                       # End supported linear solvers.

SUPPORTED_PRECONDITIONERS: Tuple[str, ...] = (                                                                                          # Canonical preconditioner names.
    "none",                                                                                                                             # Unpreconditioned solver.
    "jacobi",                                                                                                                           # Diagonal (Jacobi) scaling preconditioner.
    "ilu",                                                                                                                              # Incomplete LU factorization (spilu).
    "amg",                                                                                                                              # Algebraic Multigrid V-cycle preconditioner.
)                                                                                                                                       # End supported preconditioners.

def _parse_linear_solver(linear_solver: Optional[str]) -> str:                                                                          # Validate and normalize linear solver name.
    """
    _parse_linear_solver
    Validate and normalize a linear solver identifier, resolving common aliases.

    Input:
        linear_solver   Optional[str]   Solver name ('spsolve', 'cg', 'bicgstab', 'gmres', 'amg') or alias.

    Output:
        normalized      str             Canonical solver identifier.
    """
    if linear_solver is None:                                                                                                           # Default None to direct sparse LU.
        return "spsolve"                                                                                                                # Return canonical direct solver.
    if not isinstance(linear_solver, str):                                                                                              # Enforce string type.
        raise ValueError(                                                                                                               # Raise descriptive validation error.
            f"Unsupported linear_solver '{linear_solver}'. Supported solvers: {SUPPORTED_LINEAR_SOLVERS}."                              # Error detail.
        )                                                                                                                               # End ValueError.
    key = linear_solver.strip().lower().replace("-", "_")                                                                               # Normalize whitespace and casing.
    aliases = {                                                                                                                         # Common solver aliases.
        "direct": "spsolve",                                                                                                            # Alias for direct LU.
        "lu": "spsolve",                                                                                                                # Alias for SuperLU/cuSOLVER.
        "superlu": "spsolve",                                                                                                           # Alias for SuperLU.
        "pcg": "cg",                                                                                                                    # Alias for Preconditioned CG.
        "pyamg": "amg",                                                                                                                 # Alias for AMG solver.
    }                                                                                                                                   # End aliases dictionary.
    key = aliases.get(key, key)                                                                                                         # Resolve alias if present.
    if key not in SUPPORTED_LINEAR_SOLVERS:                                                                                             # Reject unknown solver names.
        raise ValueError(                                                                                                               # Raise descriptive error.
            f"Unsupported linear_solver '{linear_solver}'. Supported solvers: {SUPPORTED_LINEAR_SOLVERS}."                              # Error detail.
        )                                                                                                                               # End ValueError.
    return key                                                                                                                          # Return canonical solver name.

def _parse_preconditioner(preconditioner: Optional[str]) -> str:                                                                        # Validate and normalize preconditioner name.
    """
    _parse_preconditioner
    Validate and normalize a preconditioner identifier, resolving common aliases.

    Input:
        preconditioner  Optional[str]   Preconditioner name ('none', 'jacobi', 'ilu', 'amg') or None.

    Output:
        normalized      str             Canonical preconditioner identifier.
    """
    if preconditioner is None:                                                                                                          # Default None to no preconditioner.
        return "none"                                                                                                                   # Return canonical 'none'.
    if not isinstance(preconditioner, str):                                                                                             # Enforce string type.
        raise ValueError(                                                                                                               # Raise descriptive validation error.
            f"Unsupported preconditioner '{preconditioner}'. Supported preconditioners: {SUPPORTED_PRECONDITIONERS}."                   # Error detail.
        )                                                                                                                               # End ValueError.
    key = preconditioner.strip().lower().replace("-", "_")                                                                              # Normalize whitespace and casing.
    aliases = {                                                                                                                         # Common preconditioner aliases.
        "": "none",                                                                                                                     # Empty string -> none.
        "diag": "jacobi",                                                                                                               # Alias for diagonal Jacobi.
        "diagonal": "jacobi",                                                                                                           # Alias for diagonal Jacobi.
        "spilu": "ilu",                                                                                                                 # Alias for SciPy/CuPy spilu.
        "pyamg": "amg",                                                                                                                 # Alias for AMG preconditioner.
    }                                                                                                                                   # End aliases dictionary.
    key = aliases.get(key, key)                                                                                                         # Resolve alias if present.
    if key not in SUPPORTED_PRECONDITIONERS:                                                                                            # Reject unknown preconditioner names.
        raise ValueError(                                                                                                               # Raise descriptive error.
            f"Unsupported preconditioner '{preconditioner}'. Supported preconditioners: {SUPPORTED_PRECONDITIONERS}."                   # Error detail.
        )                                                                                                                               # End ValueError.
    return key                                                                                                                          # Return canonical preconditioner name.

def _call_krylov(solver_fn: Callable, A: Any, b: Any, M: Any, x0: Any,                                                                  # Version-safe Krylov invocation helper.
                 tol: float, max_iter: int, restart: Optional[int] = None) -> Tuple[Any, int, int]:                                     # Return (x, info, iter_count).
    """
    _call_krylov
    Invoke a SciPy or CuPy Krylov solver (cg, bicgstab, gmres) with version-safe rtol/tol arguments
    and exact iteration counting via callback.

    Input:
        solver_fn                       Callable        SciPy or CuPy iterative solver function.
        A               n x n           spmatrix        Sparse linear operator.
        b               n               ndarray         Right-hand side vector.
        M                               Optional        Preconditioner LinearOperator or None.
        x0                              Optional        Optional initial guess vector.
        tol                             float           Relative residual tolerance.
        max_iter                        int             Maximum number of iterations.
        restart                         Optional[int]   Restart parameter for GMRES (ignored for cg/bicgstab).

    Output:
        x               n               ndarray         Computed solution iterate.
        info                            int             Convergence exit code (0 = converged).
        iters                           int             Number of Krylov iterations executed.
    """
    iters = [0]                                                                                                                         # Mutable iteration counter.

    def _cb(_: Any) -> None:                                                                                                            # Iteration callback closure.
        iters[0] += 1                                                                                                                   # Increment iteration counter.

    kwargs: dict[str, Any] = {"x0": x0, "M": M, "maxiter": int(max_iter), "callback": _cb}                                              # Common keyword arguments.
    if restart is not None:                                                                                                             # GMRES restart parameter.
        kwargs["restart"] = int(restart)                                                                                                # Set Krylov subspace restart size.

    try:                                                                                                                                # SciPy >= 1.12 / CuPy >= 13 rtol API.
        if restart is not None:                                                                                                         # Avoid SciPy GMRES callback_type warning.
            x, info = solver_fn(A, b, rtol=float(tol), atol=min(float(tol) * 1e-2, 1e-14), callback_type="pr_norm", **kwargs)           # Call GMRES with explicit callback_type.
        else:                                                                                                                           # CG / BiCGSTAB call.
            x, info = solver_fn(A, b, rtol=float(tol), atol=min(float(tol) * 1e-2, 1e-14), **kwargs)                                    # Call Krylov solver with rtol/atol.
    except TypeError:                                                                                                                   # Fallback for CuPy or legacy SciPy < 1.12.
        try:                                                                                                                            # Retry without callback_type (CuPy GMRES).
            x, info = solver_fn(A, b, rtol=float(tol), atol=min(float(tol) * 1e-2, 1e-14), **kwargs)                                    # Call solver with rtol/atol only.
        except TypeError:                                                                                                               # Legacy SciPy < 1.12 tol API fallback.
            x, info = solver_fn(A, b, tol=float(tol), **kwargs)                                                                         # Call Krylov solver with legacy tol.
    return x, int(info), max(1, int(iters[0])) if info == 0 else int(iters[0])                                                          # Return iterate, exit flag, and iteration count.

class LinearSystemSolver:                                                                                                               # Reusable pre-factored / preconditioned solver.
    """
    LinearSystemSolver
    Reusable linear system solver supporting direct LU, preconditioned Krylov (PCG, BiCGSTAB, GMRES),
    and Algebraic Multigrid (PyAMG / NativeAMG) on CPU and CUDA GPU backends.

    Factorization and preconditioner setup execute once in __init__ so later calls run O(1) triangular
    solves or warm-started preconditioned Krylov solves across hundreds of transient time steps.
    """
    def __init__(self,                                                                                                                  # Setup linear system solver.
                 A: sp.spmatrix,                                                                                                        # Global sparse system matrix.
                 method: str = "spsolve",                                                                                               # Solver method name.
                 preconditioner: Optional[str] = None,                                                                                  # Preconditioner name or None.
                 device: str = "cpu",                                                                                                   # Execution hardware ('cpu' or 'cuda').
                 tol: float = 1e-10,                                                                                                    # Relative residual stopping tolerance.
                 max_iter: Optional[int] = None,                                                                                        # Maximum Krylov iterations.
                 amg_backend: str = "auto",                                                                                             # AMG backend ('auto', 'pyamg', 'native').
                 gmres_restart: int = 50,                                                                                               # GMRES restart subspace dimension.
                 verbose: bool = False) -> None:                                                                                        # Enable structured diagnostic logging.
        """
        __init__
        Initialize and pre-factorize / build preconditioner for sparse matrix A.

        Input:
            A               m x m           spmatrix        Global sparse system matrix.
            method                          str             'spsolve', 'cg', 'bicgstab', 'gmres', or 'amg'.
            preconditioner                  Optional[str]   'none', 'jacobi', 'ilu', or 'amg' (default: None).
            device                          str             'cpu' or 'cuda' (default: 'cpu').
            tol                             float           Relative convergence tolerance (default: 1e-10).
            max_iter                        Optional[int]   Maximum Krylov iterations (default: auto-scaled).
            amg_backend                     str             'auto', 'pyamg', or 'native' (default: 'auto').
            gmres_restart                   int             Restart parameter for GMRES (default: 50).
            verbose                         bool            Enable logging messages (default: False).
        """
        # 1. Validate inputs and resolve method/preconditioner defaults
        self.method         = _parse_linear_solver(method)                                                                              # Validate linear solver name.
        self.preconditioner = _parse_preconditioner(preconditioner)                                                                     # Validate preconditioner name.
        self.amg_backend    = _parse_amg_backend(amg_backend)                                                                           # Validate AMG backend selector.
        self.device         = device.lower()                                                                                            # Normalize hardware device.
        self.tol            = float(tol)                                                                                                # Relative convergence tolerance.
        self.gmres_restart  = max(10, int(gmres_restart))                                                                               # GMRES restart dimension.
        self.verbose        = bool(verbose)                                                                                             # Verbosity flag.
        self.m              = int(A.shape[0])                                                                                           # Global system dimension.
        self.max_iter       = int(max_iter) if max_iter is not None else max(500, min(5000, 2 * self.m))                                # Sensible default iteration cap.
        self.amg_engine: Optional[str] = None                                                                                           # Actual AMG engine used (if any).

        if self.method == "amg":                                                                                                        # Standalone AMG selects AMG preconditioner.
            self.preconditioner = "amg"                                                                                                 # Force AMG preconditioner.

        A_csr = A.tocsr().astype(np.float64)                                                                                            # Normalize input matrix to float64 CSR.
        self._direct_factor: Optional[Callable[[np.ndarray], np.ndarray]] = None                                                        # CPU direct LU handle.
        self._A_gpu_direct: Any = None                                                                                                  # CUDA direct matrix handle.
        self._is_diri: Optional[np.ndarray] = None                                                                                      # Boolean mask of identity Dirichlet rows.
        self._active_mask: Optional[np.ndarray] = None                                                                                  # Boolean mask of active interior/Neumann rows.
        self._row_sign: Optional[np.ndarray] = None                                                                                     # Sign flip vector ensuring positive diagonals.
        self._A_act_diri: Optional[sp.csr_matrix] = None                                                                                # Coupling block from active to Dirichlet rows.
        self._A_pos_cpu: Optional[sp.csr_matrix] = None                                                                                 # Reduced positive-diagonal active CPU matrix.
        self._A_pos_gpu: Any = None                                                                                                     # Reduced positive-diagonal active GPU matrix.
        self._A_act_diri_gpu: Any = None                                                                                                # GPU coupling block active -> Dirichlet.
        self._row_sign_gpu: Any = None                                                                                                  # GPU sign flip vector.
        self._active_idx_gpu: Any = None                                                                                                # GPU integer indices of active rows.
        self._diri_idx_gpu: Any = None                                                                                                  # GPU integer indices of Dirichlet rows.
        self._M_op: Any = None                                                                                                          # Preconditioner LinearOperator (CPU or GPU).
        self._effective_krylov: str = self.method                                                                                       # Effective Krylov method after symmetry check.

        # 2. Direct sparse LU path
        if self.method == "spsolve":                                                                                                    # Direct solver setup.
            if self.device == "cpu":                                                                                                    # CPU pre-factorized SuperLU.
                self._direct_factor = spla.factorized(A_csr.tocsc())                                                                    # Factorize once for O(1) solves.
            else:                                                                                                                       # CUDA direct cuSOLVER CSR transfer.
                import cupyx.scipy.sparse as cpsp                                                                                       # CuPy sparse CSR matrix.
                self._A_gpu_direct = cpsp.csr_matrix(A_csr)                                                                             # Transfer matrix to GPU VRAM.
            return                                                                                                                      # Direct setup complete.

        # 3. Exact Dirichlet identity row elimination and row-sign normalization (M-matrix form)
        nnz_row     = np.diff(A_csr.indptr)                                                                                             # Non-zeros per row.
        diag_full   = np.asarray(A_csr.diagonal(), dtype=np.float64)                                                                    # Full main diagonal.
        is_diri     = (nnz_row == 1) & (np.abs(diag_full - 1.0) < 1e-13)                                                                # Identify trivial u_b = g_b Dirichlet rows.
        active_mask = ~is_diri                                                                                                          # Active unknowns (interior + Neumann).

        self._is_diri     = is_diri                                                                                                     # Store Dirichlet mask.
        self._active_mask = active_mask                                                                                                 # Store active mask.
        n_active          = int(np.sum(active_mask))                                                                                    # Number of active unknowns.
        if n_active == 0:                                                                                                               # Trivial all-Dirichlet system guard.
            return                                                                                                                      # Nothing to solve iteratively.

        A_act       = A_csr[active_mask][:, active_mask].tocsr()                                                                        # Active-to-active submatrix.
        A_act_diri  = A_csr[active_mask][:, is_diri].tocsr()                                                                            # Active-to-Dirichlet coupling block.
        d_act       = np.asarray(A_act.diagonal(), dtype=np.float64)                                                                    # Active main diagonal.
        row_sign    = np.where(d_act < 0.0, -1.0, 1.0)                                                                                  # Flip negative rows to positive M-matrix sign.
        A_pos       = (sp.diags(row_sign, format="csr") @ A_act).tocsr()                                                                # Positive-diagonal active system matrix.

        self._row_sign   = row_sign                                                                                                     # Store row sign vector.
        self._A_act_diri = A_act_diri                                                                                                   # Store Dirichlet coupling block.
        self._A_pos_cpu  = A_pos                                                                                                        # Store positive-diagonal CPU matrix.

        # 4. Symmetry detection for CG / AMG Krylov dispatch
        diff_sym = A_pos - A_pos.T                                                                                                      # Skew-symmetric part of reduced matrix.
        if diff_sym.nnz == 0:                                                                                                           # Exactly symmetric sparse pattern and values.
            is_sym = True                                                                                                               # SPD-eligible for CG.
        else:                                                                                                                           # Measure relative Frobenius asymmetry.
            norm_a = float(spla.norm(A_pos))                                                                                            # Matrix Frobenius norm.
            is_sym = (float(spla.norm(diff_sym)) <= 1e-10 * max(norm_a, 1e-30))                                                         # Tolerance check for symmetry.

        if self.method == "amg":                                                                                                        # AMG Krylov accelerator selection.
            self._effective_krylov = "cg" if is_sym else "bicgstab"                                                                     # PCG on SPD systems, BiCGSTAB otherwise.
        elif self.method == "cg" and not is_sym:                                                                                        # Non-symmetric guard for CG.
            if self.verbose:                                                                                                            # Inform caller of automatic BiCGSTAB fallback.
                logger.warning(                                                                                                         # Structured warning.
                    "\tReduced system is non-symmetric; delegating from CG to BiCGSTAB with the same preconditioner."                   # Explanation.
                )                                                                                                                       # End warning.
            self._effective_krylov = "bicgstab"                                                                                         # Safe Krylov fallback.
        else:                                                                                                                           # Keep requested Krylov solver.
            self._effective_krylov = self.method                                                                                        # Use exact method requested.

        # 5. Build preconditioner once on target hardware
        if self.device == "cpu":                                                                                                        # CPU preconditioner setup.
            self._M_op = self._build_preconditioner_cpu(A_pos)                                                                          # Build CPU LinearOperator M.
        else:                                                                                                                           # CUDA GPU transfer and preconditioner setup.
            import cupy as cp                                                                                                           # CuPy arrays.
            import cupyx.scipy.sparse as cpsp                                                                                           # CuPy sparse CSR matrices.

            self._A_pos_gpu      = cpsp.csr_matrix(A_pos)                                                                               # Upload active matrix to VRAM.
            self._A_act_diri_gpu = cpsp.csr_matrix(A_act_diri)                                                                          # Upload Dirichlet coupling block to VRAM.
            self._row_sign_gpu   = cp.asarray(row_sign, dtype=cp.float64)                                                               # Upload sign vector to VRAM.
            self._active_idx_gpu = cp.where(cp.asarray(active_mask))[0]                                                                 # Active indices on GPU.
            self._diri_idx_gpu   = cp.where(cp.asarray(is_diri))[0]                                                                     # Dirichlet indices on GPU.
            self._M_op           = self._build_preconditioner_cuda(A_pos)                                                               # Build VRAM-resident preconditioner M.

    def _build_preconditioner_cpu(self, A_pos: sp.csr_matrix) -> Any:                                                                   # Construct CPU preconditioner.
        """
        _build_preconditioner_cpu
        Build the requested CPU preconditioner LinearOperator for positive-diagonal matrix A_pos.

        Input:
            A_pos           n x n           csr_matrix      Reduced active sparse system matrix.

        Output:
            M                               Optional        SciPy LinearOperator or None.
        """
        n = int(A_pos.shape[0])                                                                                                         # Active dimension.
        if self.preconditioner == "none":                                                                                               # No preconditioner.
            return None                                                                                                                 # Return None.
        if self.preconditioner == "jacobi":                                                                                             # Diagonal Jacobi preconditioner.
            diag     = np.asarray(A_pos.diagonal(), dtype=np.float64)                                                                   # Main diagonal entries.
            diag_inv = np.where(np.abs(diag) > 1e-15, 1.0 / diag, 1.0)                                                                  # Safe reciprocal diagonal.
            return spla.LinearOperator((n, n), matvec=lambda x: diag_inv * x, dtype=np.float64)                                         # Return diagonal scaling operator.
        if self.preconditioner == "ilu":                                                                                                # Incomplete LU preconditioner.
            try:                                                                                                                        # Primary ILU factorization.
                ilu = spla.spilu(A_pos.tocsc(), drop_tol=1e-4, fill_factor=10)                                                          # Sparse ILU(drop_tol=1e-4).
                return spla.LinearOperator((n, n), matvec=ilu.solve, dtype=np.float64)                                                  # Return ILU triangular solve operator.
            except RuntimeError:                                                                                                        # Fallback if zero pivot encountered.
                if self.verbose:                                                                                                        # Log fallback when verbose.
                    logger.warning("\tCPU spilu encountered a singular pivot; falling back to Jacobi preconditioner.")                  # Warning message.
                diag     = np.asarray(A_pos.diagonal(), dtype=np.float64)                                                               # Diagonal fallback.
                diag_inv = np.where(np.abs(diag) > 1e-15, 1.0 / diag, 1.0)                                                              # Safe reciprocal diagonal.
                return spla.LinearOperator((n, n), matvec=lambda x: diag_inv * x, dtype=np.float64)                                     # Return Jacobi fallback.
        if self.preconditioner == "amg":                                                                                                # Algebraic Multigrid preconditioner.
            M_amg, engine   = _build_amg_preconditioner(A_pos, device="cpu", amg_backend=self.amg_backend, verbose=self.verbose)        # Build PyAMG or NativeAMG.
            self.amg_engine = engine                                                                                                    # Record active AMG engine.
            return M_amg                                                                                                                # Return AMG V-cycle operator.
        return None                                                                                                                     # Fallback unreachable guard.

    def _build_preconditioner_cuda(self, A_pos: sp.csr_matrix) -> Any:                                                                  # Construct GPU VRAM preconditioner.
        """
        _build_preconditioner_cuda
        Build the requested CUDA VRAM-resident preconditioner LinearOperator for A_pos.

        Input:
            A_pos           n x n           csr_matrix      CPU copy of reduced active sparse matrix.

        Output:
            M                               Optional        CuPy LinearOperator or None.
        """
        import cupy as cp                                                                                                               # CuPy arrays.
        import cupyx.scipy.sparse as cpsp                                                                                               # CuPy sparse matrices.
        import cupyx.scipy.sparse.linalg as cpspla                                                                                      # CuPy sparse linear algebra.

        n = int(A_pos.shape[0])                                                                                                         # Active dimension.
        if self.preconditioner == "none":                                                                                               # No preconditioner.
            return None                                                                                                                 # Return None.
        if self.preconditioner == "jacobi":                                                                                             # GPU diagonal Jacobi scaling.
            diag     = np.asarray(A_pos.diagonal(), dtype=np.float64)                                                                   # Main diagonal.
            diag_inv = cp.asarray(np.where(np.abs(diag) > 1e-15, 1.0 / diag, 1.0), dtype=cp.float64)                                    # Upload inverse diagonal to VRAM.
            return cpspla.LinearOperator((n, n), matvec=lambda x: diag_inv * x, dtype=np.float64)                                       # Return VRAM Jacobi operator.
        if self.preconditioner == "ilu":                                                                                                # GPU spilu preconditioner.
            try:                                                                                                                        # Primary GPU SuperLU-ILU factorization.
                ilu = cpspla.spilu(cpsp.csc_matrix(A_pos), drop_tol=1e-4, fill_factor=10)                                               # Factorize sparse ILU.
                return cpspla.LinearOperator((n, n), matvec=ilu.solve, dtype=np.float64)                                                # Return GPU ILU solve operator.
            except RuntimeError:                                                                                                        # Singular pivot fallback.
                if self.verbose:                                                                                                        # Log fallback when verbose.
                    logger.warning("\tCUDA spilu encountered a singular pivot; falling back to GPU Jacobi preconditioner.")             # Warning message.
                diag     = np.asarray(A_pos.diagonal(), dtype=np.float64)                                                               # Diagonal fallback.
                diag_inv = cp.asarray(np.where(np.abs(diag) > 1e-15, 1.0 / diag, 1.0), dtype=cp.float64)                                # Upload inverse diagonal to VRAM.
                return cpspla.LinearOperator((n, n), matvec=lambda x: diag_inv * x, dtype=np.float64)                                   # Return GPU Jacobi fallback.
        if self.preconditioner == "amg":                                                                                                # VRAM-resident NativeAMG preconditioner.
            M_amg, engine   = _build_amg_preconditioner(A_pos, device="cuda", amg_backend=self.amg_backend, verbose=self.verbose)       # Build GPU NativeAMG hierarchy.
            self.amg_engine = engine                                                                                                    # Record active AMG engine.
            return M_amg                                                                                                                # Return VRAM V-cycle operator.
        return None                                                                                                                     # Fallback unreachable guard.

    def solve(self, b: Any, x0: Optional[Any] = None) -> Tuple[Any, bool, int]:                                                         # Solve A x = b with optional warm start.
        """
        solve
        Solve A x = b using the pre-configured direct, Krylov, or AMG linear solver.

        Supports both CPU NumPy arrays (when device='cpu') and GPU CuPy arrays (when device='cuda'),
        staying resident in GPU VRAM during transient time loops when CuPy inputs are supplied.

        Input:
            b               m               ndarray         Right-hand side vector (NumPy or CuPy).
            x0              m               Optional        Optional initial guess for iterative warm start.

        Output:
            x               m               ndarray         Solution vector (matching input backend type).
            converged                       bool            True if direct solve succeeded or Krylov converged.
            iters                           int             Number of iterations executed (1 for direct solve).
        """
        # 1. Direct sparse LU solve
        if self.method == "spsolve":                                                                                                    # Direct solve branch.
            if self.device == "cpu":                                                                                                    # CPU pre-factorized SuperLU solve.
                assert self._direct_factor is not None                                                                                  # Guaranteed during __init__.
                return np.asarray(self._direct_factor(np.asarray(b, dtype=np.float64)), dtype=np.float64), True, 1                      # O(1) triangular solve.
            import cupy as cp                                                                                                           # CUDA direct solve branch.
            from cupyx.scipy.sparse.linalg import spsolve as cp_spsolve                                                                 # cuSOLVER sparse LU.
            is_gpu_in = isinstance(b, cp.ndarray)                                                                                       # Preserve input array type.
            b_gpu     = b if is_gpu_in else cp.asarray(b, dtype=cp.float64)                                                             # Ensure VRAM vector.
            x_gpu     = cp_spsolve(self._A_gpu_direct, b_gpu)                                                                           # Execute cuSOLVER solve.
            return (x_gpu if is_gpu_in else x_gpu.get()), True, 1                                                                       # Return solution matching caller backend.

        # 2. Iterative Krylov / AMG solve on CPU
        if self.device == "cpu":                                                                                                        # CPU iterative branch.
            b_np = np.asarray(b, dtype=np.float64)                                                                                      # Normalize RHS array.
            assert self._is_diri is not None and self._active_mask is not None                                                          # Guaranteed during __init__.
            u_out = np.zeros(self.m, dtype=np.float64)                                                                                  # Allocate global solution vector.
            u_out[self._is_diri] = b_np[self._is_diri]                                                                                  # Inject exact Dirichlet boundary values.
            if not np.any(self._active_mask):                                                                                           # Trivial all-Dirichlet guard.
                return u_out, True, 0                                                                                                   # Return boundary values directly.

            assert self._A_act_diri is not None and self._row_sign is not None and self._A_pos_cpu is not None                          # Guaranteed when active nodes exist.
            b_act = b_np[self._active_mask] - self._A_act_diri @ b_np[self._is_diri]                                                    # Eliminate Dirichlet coupling into RHS.
            b_pos = self._row_sign * b_act                                                                                              # Apply positive-diagonal row signs.
            x0_in = np.asarray(x0, dtype=np.float64)[self._active_mask] if x0 is not None else None                                     # Slice warm start to active unknowns.

            if float(np.linalg.norm(b_pos)) == 0.0:                                                                                     # Zero RHS exact trivial solution guard.
                return u_out, True, 0                                                                                                   # Return zero interior solution.

            solver_map: dict[str, Callable] = {                                                                                         # Map effective method to SciPy routine.
                "cg": spla.cg,                                                                                                          # Preconditioned Conjugate Gradient.
                "bicgstab": spla.bicgstab,                                                                                              # BiCGSTAB.
                "gmres": spla.gmres,                                                                                                    # Restarted GMRES.
            }                                                                                                                           # End solver map.
            solver_fn = solver_map[self._effective_krylov]                                                                              # Fetch Krylov solver callable.
            restart   = self.gmres_restart if self._effective_krylov == "gmres" else None                                               # Pass restart only to GMRES.
            x_act, info, iters = _call_krylov(                                                                                          # Execute Krylov iteration.
                solver_fn, self._A_pos_cpu, b_pos, self._M_op, x0_in, self.tol, self.max_iter, restart=restart                          # Pass operator, RHS, M, warm start, tolerances.
            )                                                                                                                           # Retrieve iterate, exit code, and iteration count.
            u_out[self._active_mask] = np.asarray(x_act, dtype=np.float64)                                                              # Scatter active solution back to global vector.
            return u_out, (info == 0), iters                                                                                            # Return solution, convergence flag, and iters.

        # 3. Iterative Krylov / AMG solve on CUDA GPU (VRAM-resident)
        import cupy as cp                                                                                                               # CuPy GPU arrays.
        import cupyx.scipy.sparse.linalg as cpspla                                                                                      # CuPy Krylov solvers.

        is_gpu_in = isinstance(b, cp.ndarray)                                                                                           # Track caller array type.
        b_gpu     = b if is_gpu_in else cp.asarray(b, dtype=cp.float64)                                                                 # Ensure VRAM RHS vector.
        u_gpu     = cp.zeros(self.m, dtype=cp.float64)                                                                                  # Allocate VRAM global solution vector.
        if self._diri_idx_gpu is not None and len(self._diri_idx_gpu) > 0:                                                              # Inject exact Dirichlet boundary values.
            u_gpu[self._diri_idx_gpu] = b_gpu[self._diri_idx_gpu]                                                                       # Copy boundary values in VRAM.
        if self._active_idx_gpu is None or len(self._active_idx_gpu) == 0:                                                              # All-Dirichlet guard.
            return (u_gpu if is_gpu_in else u_gpu.get()), True, 0                                                                       # Return boundary values directly.

        b_act_gpu = b_gpu[self._active_idx_gpu]                                                                                         # Slice active RHS in VRAM.
        if self._diri_idx_gpu is not None and len(self._diri_idx_gpu) > 0:                                                              # Eliminate Dirichlet coupling in VRAM.
            b_act_gpu = b_act_gpu - self._A_act_diri_gpu @ b_gpu[self._diri_idx_gpu]                                                    # Subtract boundary coupling.
        b_pos_gpu = self._row_sign_gpu * b_act_gpu                                                                                      # Apply row-sign scaling in VRAM.

        if float(cp.linalg.norm(b_pos_gpu)) == 0.0:                                                                                     # Zero RHS exact trivial guard.
            return (u_gpu if is_gpu_in else u_gpu.get()), True, 0                                                                       # Return trivial solution.

        x0_gpu = None                                                                                                                   # Optional GPU warm start.
        if x0 is not None:                                                                                                              # Slice warm start to active unknowns in VRAM.
            x0_full = x0 if isinstance(x0, cp.ndarray) else cp.asarray(x0, dtype=cp.float64)                                            # Ensure VRAM vector.
            x0_gpu  = x0_full[self._active_idx_gpu]                                                                                     # Slice active entries.

        gpu_solver_map: dict[str, Callable] = {                                                                                         # Map effective method to CuPy routine.
            "cg": cpspla.cg,                                                                                                            # GPU Conjugate Gradient.
            "bicgstab": cpspla.bicgstab,                                                                                                # GPU BiCGSTAB.
            "gmres": cpspla.gmres,                                                                                                      # GPU Restarted GMRES.
        }                                                                                                                               # End GPU solver map.
        solver_fn = gpu_solver_map[self._effective_krylov]                                                                              # Fetch GPU Krylov callable.
        restart   = self.gmres_restart if self._effective_krylov == "gmres" else None                                                   # Pass restart only to GMRES.
        x_act_gpu, info, iters = _call_krylov(                                                                                          # Execute GPU Krylov solver in VRAM.
            solver_fn, self._A_pos_gpu, b_pos_gpu, self._M_op, x0_gpu, self.tol, self.max_iter, restart=restart                         # Pass VRAM operator, RHS, M, warm start.
        )                                                                                                                               # Retrieve VRAM iterate, exit code, and iters.
        u_gpu[self._active_idx_gpu] = x_act_gpu                                                                                         # Scatter active solution in VRAM.
        return (u_gpu if is_gpu_in else u_gpu.get()), (info == 0), iters                                                                # Return solution matching caller backend.

def solve_linear_system(A: sp.spmatrix,                                                                                                 # One-shot sparse linear solve helper.
                        b: np.ndarray,                                                                                                  # Right-hand side vector.
                        method: str = "spsolve",                                                                                        # Solver name ('spsolve', 'cg', 'bicgstab', 'gmres', 'amg').
                        preconditioner: Optional[str] = None,                                                                           # Preconditioner ('none', 'jacobi', 'ilu', 'amg').
                        device: str = "cpu",                                                                                            # Hardware backend ('cpu' or 'cuda').
                        tol: float = 1e-10,                                                                                             # Relative residual tolerance.
                        max_iter: Optional[int] = None,                                                                                 # Maximum Krylov iterations.
                        x0: Optional[np.ndarray] = None,                                                                                # Optional initial guess vector.
                        amg_backend: str = "auto",                                                                                      # AMG backend ('auto', 'pyamg', 'native').
                        verbose: bool = False) -> Tuple[np.ndarray, bool, int]:                                                         # Return (x, converged, iters).
    """
    solve_linear_system
    Convenience wrapper to solve a single sparse linear system A x = b on CPU or CUDA GPU.

    Input:
        A               m x m           spmatrix        Sparse system matrix.
        b               m               ndarray         Right-hand side vector.
        method                          str             'spsolve', 'cg', 'bicgstab', 'gmres', or 'amg'.
        preconditioner                  Optional[str]   'none', 'jacobi', 'ilu', or 'amg' (default: None).
        device                          str             'cpu' or 'cuda' (default: 'cpu').
        tol                             float           Relative residual tolerance (default: 1e-10).
        max_iter                        Optional[int]   Maximum Krylov iterations (default: auto).
        x0                              Optional        Optional initial guess vector.
        amg_backend                     str             'auto', 'pyamg', or 'native' (default: 'auto').
        verbose                         bool            Enable logging messages (default: False).

    Output:
        x               m               ndarray         Computed solution vector.
        converged                       bool            True if the solver converged cleanly.
        iters                           int             Number of iterations executed.
    """
    solver = LinearSystemSolver(                                                                                                        # Instantiate solver and build preconditioner.
        A, method=method, preconditioner=preconditioner, device=device,                                                                 # Forward solver, preconditioner, hardware.
        tol=tol, max_iter=max_iter, amg_backend=amg_backend, verbose=verbose,                                                           # Forward tolerances and AMG backend.
    )                                                                                                                                   # Configured LinearSystemSolver.
    x, converged, iters = solver.solve(b, x0=x0)                                                                                        # Execute linear solve.
    return np.asarray(x, dtype=np.float64), converged, iters                                                                            # Return NumPy solution, convergence, iters.
