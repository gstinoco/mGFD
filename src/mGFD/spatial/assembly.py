"""
Sparse & Matrix-Free Operator Assembly - mGFD Spatial

Overview:
    Provides the high-level operator assembly routines built on top of `mGFD.spatial.kernels`
    and `mGFD.spatial.stencils`:
      - `Cloud`: dense stencil matrix assembly (O(m^2), primarily for small diagnostics)
      - `RHS`: right-hand-side vector assembly for Dirichlet and mixed Neumann problems
      - `CloudStencil`, `ApplyCloudStencil`, `compute_K_matvec`: matrix-free stencil application
      - `compute_sparse_matrix`: sparse CSR operator with optional conservative symmetrization
      - `assemble_operator_matrix`: unified operator-split upwind + balanced assembly for O(h^2)/O(h^4)

Public API:
    Cloud                       Build a full dense stencil matrix K.
    RHS                         Build RHS vector with Dirichlet/Neumann values and interior forcing.
    CloudStencil                Build stencil in compact (diag, w) representation.
    ApplyCloudStencil           Apply a CloudStencil (diag, w) to a vector u.
    compute_K_matvec            Build a matrix-free callable K @ x operator.
    compute_sparse_matrix       Assemble sparse CSR stencil matrix with optional symmetrization.
    assemble_operator_matrix    Assemble sparse operator with operator-split upwind for mixed PDEs.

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
import numpy as np                                                                                                                      # Core numerical operations.

from scipy.sparse import csr_matrix, diags                                                                                              # Sparse CSR matrix and diagonal constructors.
from typing import Callable, Optional, Tuple, Union                                                                                     # Type hinting interfaces.
from mGFD.spatial.kernels import _parse_spatial_order, _parse_weight_kernel                                                             # Spatial order and radial kernel validators.
from mGFD.spatial.stencils import (                                                                                                     # Compiled JIT stencil kernels.
    _compute_K_matvec_numba,                                                                                                            # Parallel matrix-free stencil matvec.
    _compute_cloud_dense_jit,                                                                                                           # Dense matrix stencil builder.
    _compute_cloud_stencil_jit,                                                                                                         # Compact (diag, w) stencil builder.
)                                                                                                                                       # End stencil imports.

def _prepare_bc_and_normals(m: int,                                                                                                     # Total cloud node count.
                            bc_types: Optional[np.ndarray],                                                                             # Optional boundary classification flags.
                            normals: Optional[np.ndarray]) -> Tuple[np.ndarray, np.ndarray, bool]:                                      # Return (bc_arr, normals_arr, has_neumann).
    """
    _prepare_bc_and_normals
    Normalize optional bc_types and normals arrays for Numba stencil routines.

    Input:
        m                               int                 Total number of nodes in point cloud.
        bc_types        m               Optional[ndarray]   Boundary classification flags (0=in, 1=Diri, 2=Neu).
        normals         m x 2           Optional[ndarray]   Unit outward boundary normal vectors.

    Output:
        bc_types_np     m               ndarray[int32]      Normalized int32 classification array.
        normals_np      m x 2           ndarray[float64]    Normalized float64 normals array.
        has_neumann                     bool                True if any node has bc_types == 2.
    """
    if bc_types is not None:                                                                                                            # Boundary classification supplied.
        bc_types_np = np.asarray(bc_types, dtype=np.int32)                                                                              # Ensure int32 array.
        has_neumann = bool(np.any(bc_types_np == 2))                                                                                    # Detect Neumann nodes.
    else:                                                                                                                               # Default pure Dirichlet/interior.
        bc_types_np = np.zeros(m, dtype=np.int32)                                                                                       # Zero fallback array.
        has_neumann = False                                                                                                             # No Neumann condition.

    normals_np = np.asarray(normals, dtype=np.float64) if normals is not None else np.zeros((m, 2), dtype=np.float64)                   # Normalize normals array.
    return bc_types_np, normals_np, has_neumann                                                                                         # Return normalized arrays and flag.

def Cloud(p: np.ndarray, vec: np.ndarray, L: np.ndarray,                                                                                # Assemble dense stencil matrix.
          bc_types: Optional[np.ndarray] = None, normals: Optional[np.ndarray] = None,                                                  # Support bc_types and normals.
          weight_kernel: str = "unweighted",                                                                                            # Optional radial weight kernel.
          spatial_order: int = 2) -> np.ndarray:                                                                                        # Optional Taylor spatial order (2 or 4).
    """
    Cloud
    Assemble a full dense stencil matrix K for a 2D point cloud (O(m^2) memory; prefer
    compute_sparse_matrix or CloudStencil for production simulations).

    Input:
        p               m x 3           array-like          Point cloud [x, y, flag].
        vec             m x nvec        array-like[int]     Neighbor indices per node (padded with -1).
        L               5, 6, 14 or 15  array-like          Operator coefficients [D, E, A, B, C(, F)] or 14/15-term.
        bc_types        m               ndarray[int32]      Optional node classification (0=inner, 1=Dirichlet, 2=Neumann).
        normals         m x 2           ndarray[float]      Optional unit outward normal vectors.
        weight_kernel                   str                 Radial weight kernel name.
        spatial_order                   int                 Spatial Taylor reconstruction order (2 or 4, default: 2).

    Output:
        K               m x m           ndarray             Dense matrix with stencil weights.
    """
    p_np        = np.asarray(p, dtype=np.float64)                                                                                       # Enforce float64 points.
    vec_np      = np.asarray(vec, dtype=np.int64)                                                                                       # Enforce int64 neighbors.
    L_np        = np.asarray(L, dtype=np.float64).flatten()                                                                             # Enforce flat float64 operator.
    kernel_code = _parse_weight_kernel(weight_kernel)                                                                                   # Validate weight kernel.
    order_val   = _parse_spatial_order(spatial_order)                                                                                   # Validate spatial order.
    bc_arr, norm_arr, has_neu = _prepare_bc_and_normals(p_np.shape[0], bc_types, normals)                                               # Normalize BC and normal arrays.
    return _compute_cloud_dense_jit(p_np, vec_np, L_np, bc_arr, norm_arr, has_neu, kernel_code, order_val)                              # Delegate to JIT dense builder.

def _assign_rhs_segment(R: np.ndarray, mask: np.ndarray, p: np.ndarray,                                                                 # Assign scalar/array/callable to RHS slice.
                        val: Optional[Union[Callable, np.ndarray, float, int]]) -> None:                                                # Field specification.
    """
    _assign_rhs_segment
    Evaluate and assign a callable, array, or scalar field into RHS entries selected by mask.

    Input:
        R               m               ndarray             Target right-hand side vector (modified in-place).
        mask            m               ndarray[bool]       Boolean mask selecting target entries.
        p               m x 3           ndarray             Point cloud coordinates [x, y, flag].
        val                             Optional[Union]     Callable f(x, y), nodal array, or scalar constant.

    Output:
        None
    """
    if val is None or not np.any(mask):                                                                                                 # Skip empty mask or None value.
        return                                                                                                                          # Nothing to assign.
    if callable(val):                                                                                                                   # Callable f(x, y).
        R[mask] = val(p[mask, 0], p[mask, 1])                                                                                           # Evaluate function on masked nodes.
    elif isinstance(val, np.ndarray):                                                                                                   # Pre-evaluated nodal array.
        R[mask] = val[mask]                                                                                                             # Copy masked slice.
    elif isinstance(val, (int, float, np.number)):                                                                                      # Scalar constant.
        R[mask] = float(val)                                                                                                            # Broadcast constant.

def RHS(p: np.ndarray, boun_n: np.ndarray, inne_n: np.ndarray,                                                                          # Function signature part 1.
        phi: Union[Callable, np.ndarray, float, int],                                                                                   # Boundary condition / Dirichlet.
        f: Union[Callable, np.ndarray, float, int],                                                                                     # Forcing term.
        bc_types: Optional[np.ndarray] = None,                                                                                          # Boundary condition classification.
        neumann_val: Optional[Union[Callable, np.ndarray, float, int]] = None) -> np.ndarray:                                           # Neumann flux condition.
    """
    RHS
    Build the right-hand-side vector for a boundary-value problem on a point cloud.

    Input:
        p           m x 3           ndarray             Point cloud [x, y, flag].
        boun_n      m               ndarray             Boundary mask (True on boundary nodes).
        inne_n      m               ndarray             Interior mask (True on interior nodes).
        phi                         Union               Boundary condition phi(x, y) or constant/array data.
        f                           Union               Forcing function f(x, y) or constant/array data.
        bc_types    m               ndarray[int32]      Optional node classification (0=inner, 1=Dirichlet, 2=Neumann).
        neumann_val                 Union               Optional Neumann boundary flux function or constant/array.

    Output:
        R           m               ndarray             RHS vector consistent with boundary condition enforcement.
    """
    R = np.zeros(p.shape[0], dtype=np.float64)                                                                                          # Allocate RHS vector.
    if bc_types is not None and np.any(bc_types == 2):                                                                                  # Mixed Dirichlet-Neumann path.
        _assign_rhs_segment(R, bc_types == 0, p, f)                                                                                     # Interior forcing values.
        _assign_rhs_segment(R, bc_types == 1, p, phi)                                                                                   # Dirichlet boundary values.
        _assign_rhs_segment(R, bc_types == 2, p, neumann_val)                                                                           # Neumann boundary flux values.
        return R                                                                                                                        # Return mixed RHS.

    _assign_rhs_segment(R, inne_n, p, f)                                                                                                # Pure Dirichlet: interior forcing.
    _assign_rhs_segment(R, boun_n, p, phi)                                                                                              # Pure Dirichlet: boundary values.
    return R                                                                                                                            # Return assembled RHS.

def CloudStencil(p: np.ndarray, vec: np.ndarray, L: np.ndarray, reg_factor: float = 1e-8,                                               # Compute stencil weights without dense matrix.
                 bc_types: Optional[np.ndarray] = None, normals: Optional[np.ndarray] = None,                                           # Optional bc_types and normals.
                 weight_kernel: str = "unweighted",                                                                                     # Optional radial weight kernel.
                 spatial_order: int = 2,                                                                                                # Optional Taylor spatial order (2 or 4).
                 diag_sign_guard: int = 0) -> Tuple[np.ndarray, np.ndarray]:                                                            # Optional O4 diagonal sign guard.
    """
    CloudStencil
    Compute a compact stencil representation (diag, w) for a 2D point cloud without dense allocation.

    Input:
        p               m x 3           ndarray             Point cloud [x, y, flag].
        vec             m x nvec        ndarray             Neighbor indices per node (padded with -1).
        L               5, 6, 14 or 15  ndarray             Operator coefficients [D, E, A, B, C(, F)] or 14/15-term.
        reg_factor                      float               Regularization factor (default: 1e-8).
        bc_types        m               ndarray[int32]      Optional node classification (0=inner, 1=Dirichlet, 2=Neumann).
        normals         m x 2           ndarray[float]      Optional unit outward normal vectors.
        weight_kernel                   str                 Radial weight kernel name.
        spatial_order                   int                 Spatial Taylor reconstruction order (2 or 4, default: 2).
        diag_sign_guard                 int                 Optional O4 diagonal sign guard (0=auto, -1/<0, +1/>0).

    Output:
        diag            m               ndarray             Central weights.
        w               m x nvec        ndarray             Neighbor weights ordered to match vec indices.
    """
    p_np        = np.asarray(p, dtype=np.float64)                                                                                       # Enforce float64 points.
    vec_np      = np.asarray(vec, dtype=np.int64)                                                                                       # Enforce int64 neighbors.
    L_np        = np.asarray(L, dtype=np.float64).flatten()                                                                             # Enforce flat float64 operator.
    kernel_code = _parse_weight_kernel(weight_kernel)                                                                                   # Validate weight kernel.
    order_val   = _parse_spatial_order(spatial_order)                                                                                   # Validate spatial order.
    bc_arr, norm_arr, has_neu = _prepare_bc_and_normals(p_np.shape[0], bc_types, normals)                                               # Normalize BC and normal arrays.
    return _compute_cloud_stencil_jit(                                                                                                  # Delegate to compiled parallel JIT kernel.
        p_np, vec_np, L_np, float(reg_factor), bc_arr, norm_arr, has_neu, kernel_code, order_val, int(diag_sign_guard)                  # Forward validated arrays and parameters.
    )                                                                                                                                   # Return (diag, w).

def ApplyCloudStencil(u: np.ndarray, vec: np.ndarray, diag: np.ndarray, w: np.ndarray) -> np.ndarray:                                   # Apply cloud stencil to vector.
    """
    ApplyCloudStencil
    Apply a precomputed cloud stencil (diag, w) to a vector u, mapping -1 padding slots to zero.

    Input:
        u           m               ndarray             Values at nodes.
        vec         m x nvec        ndarray             Neighbor indices per node (padded with -1).
        diag        m               ndarray             Central weights.
        w           m x nvec        ndarray             Neighbor weights ordered to match vec.

    Output:
        Lu          m               ndarray             Stencil application result.
    """
    m            = int(u.shape[0])                                                                                                      # Number of nodes.
    idx          = vec.copy()                                                                                                           # Copy indices to remap padding safely.
    idx[idx < 0] = m                                                                                                                    # Map -1 padding to zero sentinel slot m.
    u_pad        = np.concatenate([u, np.zeros(1, dtype=u.dtype)])                                                                      # Append zero sentinel entry.
    return diag * u + np.sum(w * u_pad[idx], axis=1)                                                                                    # Apply diagonal and neighbor sums.

def compute_K_matvec(p: np.ndarray, vec: np.ndarray, L: np.ndarray,                                                                     # Construct closure for matvec product.
                     bc_types: Optional[np.ndarray] = None, normals: Optional[np.ndarray] = None,                                       # Optional Neumann boundary metadata.
                     weight_kernel: str = "unweighted",                                                                                 # Optional radial weight kernel.
                     spatial_order: int = 2) -> Callable[[np.ndarray], np.ndarray]:                                                     # Optional Taylor spatial order (2 or 4).
    """
    compute_K_matvec
    Build a matrix-free callable matvec(x) computing K @ x without assembling a sparse matrix.

    Input:
        p               m x 3           ndarray             Point cloud [x, y, flag].
        vec             m x nvec        ndarray             Neighbor indices per node (padded with -1).
        L               5, 6, 14 or 15  ndarray             Differential operator vector.
        bc_types        m               ndarray[int32]      Optional boundary classification.
        normals         m x 2           ndarray[float]      Optional unit outward normals.
        weight_kernel                   str                 Radial weight kernel name.
        spatial_order                   int                 Spatial Taylor reconstruction order (2 or 4).

    Output:
        matvec                          Callable            Function computing K @ x for vector x.
    """
    diag, w = CloudStencil(                                                                                                             # Precompute compact stencil weights.
        p, vec, L, reg_factor=1e-8, bc_types=bc_types, normals=normals,                                                                 # Forward geometry and boundary arguments.
        weight_kernel=weight_kernel, spatial_order=spatial_order,                                                                       # Forward kernel and spatial order.
    )                                                                                                                                   # Retrieve (diag, w).
    vec_i64 = np.asarray(vec, dtype=np.int64)                                                                                           # Normalize neighbor index dtype.

    def matvec(x: np.ndarray) -> np.ndarray:                                                                                            # Matrix-free K @ x closure.
        return _compute_K_matvec_numba(np.asarray(x, dtype=np.float64), diag, w, vec_i64)                                               # Delegate to Numba JIT kernel.

    return matvec                                                                                                                       # Return callable operator.

def compute_sparse_matrix(p: np.ndarray,                                                                                                # Point cloud array.
                          vec: np.ndarray,                                                                                              # Neighbor index array.
                          L: np.ndarray,                                                                                                # Operator vector.
                          symmetric: bool = False,                                                                                      # Enforce conservative symmetrization.
                          bc_types: Optional[np.ndarray] = None,                                                                        # Boundary condition classification.
                          normals: Optional[np.ndarray] = None,                                                                         # Unit outward normal vectors.
                          weight_kernel: str = "unweighted",                                                                            # Optional radial weight kernel.
                          spatial_order: int = 2,                                                                                       # Spatial Taylor order (2 or 4).
                          diag_sign_guard: int = 0) -> csr_matrix:                                                                      # Optional O4 diagonal sign guard.
    """
    compute_sparse_matrix
    Build a sparse csr_matrix for the GFD operator K directly from CloudStencil weights,
    with optional conservative graph-Laplacian off-diagonal symmetrization.

    Input:
        p               m x 3           ndarray             Point cloud [x, y, flag].
        vec             m x nvec        ndarray             Neighbor indices per node (padded with -1).
        L               5, 6, 14 or 15  ndarray             Differential operator vector.
        symmetric                       bool                If True, enforces conservative off-diagonal symmetrization.
        bc_types        m               ndarray[int32]      Optional node classification (0=inner, 1=Dirichlet, 2=Neumann).
        normals         m x 2           ndarray[float]      Optional unit outward normal vectors.
        weight_kernel                   str                 Radial weight kernel name.
        spatial_order                   int                 Spatial Taylor reconstruction order (2 or 4, default: 2).
        diag_sign_guard                 int                 Optional O4 diagonal sign guard (0=auto, -1/<0, +1/>0).

    Output:
        K               m x m           csr_matrix          Sparse CSR operator representation.
    """
    # 1. Stencil calculation
    order_val = _parse_spatial_order(spatial_order)                                                                                     # Validate spatial Taylor order.
    diag, w   = CloudStencil(                                                                                                           # Compute compact stencil weights.
        p, vec, L, reg_factor=1e-8, bc_types=bc_types, normals=normals,                                                                 # Forward geometry and boundary args.
        weight_kernel=weight_kernel, spatial_order=order_val, diag_sign_guard=diag_sign_guard,                                          # Forward kernel, order, and sign guard.
    )                                                                                                                                   # Retrieve (diag, w).
    m = p.shape[0]                                                                                                                      # Total number of nodes.

    # 2. Sparse CSR assembly
    valid = vec != -1                                                                                                                   # Valid neighbor mask.
    rows  = np.concatenate([np.repeat(np.arange(m), vec.shape[1]).reshape(m, -1)[valid], np.arange(m)])                                 # Row indices (neighbors + diagonal).
    cols  = np.concatenate([vec[valid], np.arange(m)])                                                                                  # Column indices (neighbors + diagonal).
    data  = np.concatenate([w[valid], diag])                                                                                            # Entry values (neighbors + diagonal).
    K_mat = csr_matrix((data, (rows, cols)), shape=(m, m))                                                                              # Build initial CSR matrix.

    # 3. Conservative off-diagonal symmetrization (optional)
    has_neumann = bc_types is not None and np.any(bc_types == 2)                                                                        # Detect Neumann boundary rows.
    if symmetric:                                                                                                                       # Apply conservative symmetrization.
        L_flat  = np.asarray(L, dtype=float).flatten()                                                                                  # Flatten operator coefficients.
        F_react = L_flat[14] if L_flat.shape[0] >= 15 else (L_flat[5] if L_flat.shape[0] == 6 else 0.0)                                 # Extract reaction term if present.
        K_off   = K_mat.copy()                                                                                                          # Copy matrix for off-diagonal processing.
        K_off.setdiag(0.0)                                                                                                              # Remove diagonal entries.
        K_off.eliminate_zeros()                                                                                                         # Purge stored zeros.
        if order_val == 2:                                                                                                              # Preserve M-matrix sign for O(h^2).
            K_off.data = np.maximum(0.0, K_off.data)                                                                                    # Clamp negative off-diagonal weights.

        if not has_neumann:                                                                                                             # Pure Dirichlet / unconstrained cloud.
            W_sym    = 0.5 * (K_off + K_off.T)                                                                                          # Symmetrize off-diagonal edge weights.
            diag_sym = -np.array(W_sym.sum(axis=1)).flatten()                                                                           # Conservative negative row-sum diagonal.
            if F_react != 0.0:                                                                                                          # Restore reaction coefficient.
                diag_sym += F_react                                                                                                     # Add reaction to diagonal.
            return (W_sym + diags(diag_sym, format="csr")).tocsr()                                                                      # Return symmetric conservative CSR.

        bc_arr   = np.asarray(bc_types, dtype=np.int32)                                                                                 # Boundary classification array.
        is_inner = (bc_arr == 0)                                                                                                        # Interior node mask.
        is_diri  = (bc_arr == 1)                                                                                                        # Dirichlet node mask.
        is_neu   = (bc_arr == 2)                                                                                                        # Neumann node mask.
        Id_in    = diags(is_inner.astype(float))                                                                                        # Interior projector.
        Id_bd    = diags((~is_inner).astype(float))                                                                                     # Boundary projector.
        K_in_off = Id_in @ K_off                                                                                                        # Interior rows of off-diagonal operator.
        W_in     = 0.5 * ((K_in_off @ Id_in) + (K_in_off @ Id_in).T) + (K_in_off @ Id_bd)                                               # Symmetrize interior block, keep BC edges.
        diag_in  = -np.array(W_in.sum(axis=1)).flatten() * is_inner.astype(float)                                                       # Negative row-sum diagonal on interior.
        if F_react != 0.0:                                                                                                              # Restore reaction coefficient on interior.
            diag_in += F_react * is_inner.astype(float)                                                                                 # Add reaction to interior diagonal.
        return (W_in + diags(diag_in) + diags(is_diri.astype(float)) + diags(is_neu.astype(float)) @ K_mat).tocsr()                     # Preserve Dirichlet and Neumann rows.

    return K_mat                                                                                                                        # Return computed CSR matrix.

def assemble_operator_matrix(p: np.ndarray,                                                                                             # Point cloud array [x, y, flag].
                             L: np.ndarray,                                                                                             # Spatial operator vector.
                             nvec: int,                                                                                                 # Stencil neighbor count.
                             vec: Optional[np.ndarray] = None,                                                                          # Optional cached balanced neighbor list.
                             upwind: bool = False,                                                                                      # Enable directional upwind advection splitting.
                             vel_sign: float = -1.0,                                                                                    # Velocity sign convention (-1 transient, +1 stat).
                             symmetric: bool = False,                                                                                   # Enforce conservative symmetrization on diffusion.
                             bc_types: Optional[np.ndarray] = None,                                                                     # Boundary classification (0=in, 1=Diri, 2=Neu).
                             normals: Optional[np.ndarray] = None,                                                                      # Outward boundary normals.
                             weight_kernel: str = "unweighted",                                                                         # Radial weight kernel name.
                             spatial_order: int = 2) -> Tuple[csr_matrix, np.ndarray]:                                                  # Return (K_csr, vec_used).
    """
    assemble_operator_matrix
    Assemble the global sparse GFD operator matrix K with physically consistent operator-split
    upwinding for mixed advection-diffusion-reaction PDEs at both 2nd and 4th spatial order.

    Input:
        p               m x 3           ndarray             Point cloud coordinates and boundary flags.
        L               5, 6, 14 or 15  ndarray             Differential operator vector.
        nvec                            int                 Target neighbor count per star.
        vec             m x nvec        Optional[ndarray]   Optional precomputed balanced neighbor array.
        upwind                          bool                Use directional upwind stencils for advection.
        vel_sign                        float               +1.0 for stationary (v . grad u - D Lap u = f),
                                                            -1.0 for transient (u_t = -v . grad u + nu Lap u).
        symmetric                       bool                Apply conservative symmetrization to diffusive block.
        bc_types        m               Optional[ndarray]   Node classification (0=inner, 1=Dirichlet, 2=Neumann).
        normals         m x 2           Optional[ndarray]   Unit outward boundary normals.
        weight_kernel                   str                 Radial weight kernel name.
        spatial_order                   int                 Spatial Taylor reconstruction order (2 or 4).

    Output:
        K               m x m           csr_matrix          Assembled sparse GFD operator matrix.
        vec_out         m x nvec        ndarray             Primary neighbor list used (balanced for diffusion).
    """
    from mGFD.spatial import neighbors as Neighbors                                                                                     # Deferred import avoids circular module load.

    L_flat   = np.asarray(L, dtype=np.float64).ravel()                                                                                  # Normalize operator vector to 1D float64.
    order_v  = _parse_spatial_order(spatial_order)                                                                                      # Validate spatial order upfront.
    vel_a    = float(vel_sign) * float(L_flat[0])                                                                                       # Physical x-advection velocity component.
    vel_b    = float(vel_sign) * float(L_flat[1])                                                                                       # Physical y-advection velocity component.
    has_adv  = bool(upwind) and (vel_a != 0.0 or vel_b != 0.0)                                                                          # True when upwind advection is active.
    has_diff = bool(np.any(L_flat[2:5] != 0.0)) or (L_flat.size >= 14 and bool(np.any(L_flat[5:14] != 0.0)))                            # True when 2nd/4th-order terms exist.
    min_nb   = min(int(nvec), 20) if order_v == 4 else 9                                                                                # Minimum neighbors for balanced stars.

    # 1. Pure isotropic / non-upwind path
    if not has_adv:                                                                                                                     # Standard balanced assembly.
        vec_use = Neighbors.compute_neighbors(p, nvec, min_neighbors=min_nb) if vec is None else vec                                    # Resolve balanced neighbors.
        K_mat   = compute_sparse_matrix(                                                                                                # Assemble single balanced sparse matrix.
            p, vec_use, L_flat, symmetric=symmetric, bc_types=bc_types, normals=normals,                                                # Forward BCs and symmetry flag.
            weight_kernel=weight_kernel, spatial_order=order_v,                                                                         # Forward kernel and spatial order.
        )                                                                                                                               # Assembled operator.
        return K_mat, vec_use                                                                                                           # Return operator and neighbor list.

    adv_guard = 1 if vel_sign > 0.0 else -1                                                                                             # Physical upwind diagonal sign (+1 stat, -1 trans).

    # 2. Pure advection upwind path (no diffusive/higher-order terms)
    if not has_diff:                                                                                                                    # Pure first-order transport operator.
        vec_upw = Neighbors.compute_upwind_neighbors(p, vel_a, vel_b, nvec) if vec is None else vec                                     # Resolve upwind neighbors.
        K_adv   = compute_sparse_matrix(                                                                                                # Assemble pure upwind operator.
            p, vec_upw, L_flat, symmetric=False, bc_types=bc_types, normals=normals,                                                    # Forward BCs.
            weight_kernel=weight_kernel, spatial_order=order_v, diag_sign_guard=adv_guard,                                              # Forward kernel, order, and upwind Lebesgue guard.
        )                                                                                                                               # Assembled advection operator.
        return K_adv, vec_upw                                                                                                           # Return operator and upwind neighbors.

    # 3. Mixed advection-diffusion operator-split upwind path (balanced diffusion + upwind advection)
    vec_bal   = Neighbors.compute_neighbors(p, nvec, min_neighbors=min_nb) if vec is None else vec                                      # Balanced star for diffusion & BCs.
    vec_upw   = Neighbors.compute_upwind_neighbors(p, vel_a, vel_b, nvec)                                                               # Upwind star strictly for advection.
    L_diff    = L_flat.copy()                                                                                                           # Diffusive/reactive operator copy.
    L_diff[0] = 0.0                                                                                                                     # Zero u_x from diffusive block.
    L_diff[1] = 0.0                                                                                                                     # Zero u_y from diffusive block.
    L_adv     = np.zeros_like(L_flat)                                                                                                   # Pure advective operator vector.
    L_adv[0]  = L_flat[0]                                                                                                               # Copy u_x coefficient.
    L_adv[1]  = L_flat[1]                                                                                                               # Copy u_y coefficient.

    K_diff = compute_sparse_matrix(                                                                                                     # Assemble isotropic diffusion/reaction & BCs.
        p, vec_bal, L_diff, symmetric=symmetric, bc_types=bc_types, normals=normals,                                                    # Preserve Dirichlet & Neumann rows on balanced star.
        weight_kernel=weight_kernel, spatial_order=order_v,                                                                             # Forward kernel and spatial order.
    )                                                                                                                                   # Balanced diffusion operator.
    K_adv = compute_sparse_matrix(                                                                                                      # Assemble directional upwind advection on interior.
        p, vec_upw, L_adv, symmetric=False, bc_types=None, normals=None,                                                                # Pure advective weights.
        weight_kernel=weight_kernel, spatial_order=order_v, diag_sign_guard=adv_guard,                                                  # Forward kernel, order, and upwind Lebesgue guard.
    )                                                                                                                                   # Upwind advection operator.

    is_inner = (np.asarray(bc_types, dtype=np.int32) == 0) if bc_types is not None else (p[:, 2] == 0)                                  # Mask strictly interior rows.
    K_split  = (K_diff + diags(is_inner.astype(np.float64), format="csr") @ K_adv).tocsr()                                              # Superpose upwind advection on interior only.
    return K_split, vec_bal                                                                                                             # Return combined operator and balanced neighbors.
