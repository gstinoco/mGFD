"""
mGFD.oop.domain - Domain Abstraction for mGFD OOP Interface

Overview:
    This module provides the Domain class, combining a Cloud instance with its boundary conditions.

Public API:
    Domain      Combines point cloud topology and boundary condition specifications.

Credits:
    All the codes presented below were developed by:
        Dr. Gerardo Tinoco-Guerrero
        Dr. Francisco Javier Domínguez-Mota
        Dr. José Alberto Guzmán-Torres
        Universidad Michoacana de San Nicolás de Hidalgo
        gerardo.tinoco@umich.mx

Date:
    September, 2026.
"""

## Library importation.
import numpy as np                                                                                                                      # Core numerical operations.
from typing import Any, List, Optional, Tuple, Union                                                                                    # Typing support.
from mGFD.oop.boundary import BoundaryCondition, Dirichlet, Neumann                                                                     # Boundary condition abstractions.

class CompositeBoundary(BoundaryCondition):                                                                                             # Composite boundary condition class.
    """
    CompositeBoundary
    Aggregates multiple Dirichlet and Neumann boundary conditions with spatial predicates.
    """
    def __init__(self, conditions: List[BoundaryCondition]) -> None:                                                                    # Initialize composite condition.
        """
        __init__
        Initialize CompositeBoundary with a list of constituent boundary conditions.
        
        Input:
            conditions  List[BoundaryCondition]                 List of boundary condition objects.

        Output:
            None
        """
        self.conditions = conditions                                                                                                    # Store individual boundary conditions.
        self.is_neumann = any(c.is_neumann for c in conditions)                                                                         # True if any condition is Neumann.
        self.points     = None                                                                                                          # Cloud points holder.
        self._t_span    = (0.0, 1.0)                                                                                                    # Time span holder.

    @property                                                                                                                           # Time span property getter.
    def t_span(self) -> Tuple[float, float]:                                                                                            # Retrieve time span.
        """
        t_span
        Retrieve physical time span interval (t_0, t_end).
        
        Input:
            None

        Output:
            span        Tuple[float, float]                     Time interval tuple (t_0, t_end).
        """
        return self._t_span                                                                                                             # Return time span.

    @t_span.setter                                                                                                                      # Time span property setter.
    def t_span(self, span: Tuple[float, float]) -> None:                                                                                # Set time span across all conditions.
        """
        t_span
        Set physical time span interval across all constituent boundary conditions.
        
        Input:
            span        Tuple[float, float]                     Time interval tuple (t_0, t_end).

        Output:
            None
        """
        self._t_span = span                                                                                                             # Update local time span.
        for c in self.conditions:                                                                                                       # Iterate over child conditions.
            c.t_span = span                                                                                                             # Propagate time span.

    def __call__(self, x: np.ndarray, y: np.ndarray, t: Any = 0.0, coef: Optional[Any] = None,                                          # Signature part 1.
                 nx: Optional[np.ndarray] = None, ny: Optional[np.ndarray] = None) -> np.ndarray:                                       # Evaluate composite boundary.
        """
        __call__
        Evaluate composite boundary conditions at coordinates (x, y) at time t.
        
        Input:
            x           ndarray                                 X-coordinates of boundary points.
            y           ndarray                                 Y-coordinates of boundary points.
            t           float                                   Physical evaluation time point. Default is 0.0.
            coef        Optional                                Equation coefficients. Default is None.
            nx          Optional                                Outward unit normal x-components. Default is None.
            ny          Optional                                Outward unit normal y-components. Default is None.

        Output:
            res         ndarray                                 Evaluated composite boundary condition values.
        """
        res   = np.zeros_like(x, dtype=np.float64)                                                                                      # Result array initialization.
        x_arr = np.asarray(x, dtype=np.float64)                                                                                         # Array conversion.
        y_arr = np.asarray(y, dtype=np.float64)                                                                                         # Array conversion.

        for c in self.conditions:                                                                                                       # Iterate over child conditions.
            if c.where is not None:                                                                                                     # If spatial predicate exists.
                mask = np.asarray(c.where(x_arr, y_arr), dtype=bool)                                                                    # Evaluate predicate mask.
                if np.any(mask):                                                                                                        # If any points match predicate.
                    nx_m = nx[mask] if nx is not None else None                                                                         # Slice normal nx mask.
                    ny_m = ny[mask] if ny is not None else None                                                                         # Slice normal ny mask.
                    res[mask] = c(x_arr[mask], y_arr[mask], t, coef, nx=nx_m, ny=ny_m)                                                  # Assign matching condition values.
            else:                                                                                                                       # Fallback for unconditional rule.
                res[:] = c(x_arr, y_arr, t, coef, nx=nx, ny=ny)                                                                         # Assign condition values.

        return res                                                                                                                      # Return evaluated values.


class Domain:                                                                                                                           # Domain class definition.
    """
    mGFD Physical Domain representation.
    
    Wraps the spatial discretization (Cloud) and the mathematical
    boundary constraints (BoundaryCondition). The solver consumes a Domain object to understand 
    where points are located spatially and how the borders of that space are mathematically bounded.
    """
    def __init__(self, cloud: Any, boundary: Any = None) -> None:                                                                       # Constructor.
        """
        __init__
        Initialize Domain with a Cloud and a BoundaryCondition or list of BoundaryConditions.
        
        Input:
            cloud       Cloud                               Point cloud object.
            boundary    BoundaryCondition / List / Tuple    Boundary condition(s) (defaults to Dirichlet(0.0)).
        """
        self.cloud = cloud                                                                                                              # Store point cloud instance.
        self.boundary: BoundaryCondition                                                                                                # Declare primary boundary condition type.
        self.boundaries: List[BoundaryCondition]                                                                                        # List of all boundary conditions.

        if boundary is None:                                                                                                            # If boundary condition not provided.
            self.boundaries = [Dirichlet(0.0)]                                                                                          # Default to single Dirichlet(0.0).
            self.boundary   = self.boundaries[0]                                                                                        # Assign primary boundary.
        elif isinstance(boundary, (list, tuple)) and len(boundary) > 0 and all(isinstance(b, BoundaryCondition) for b in boundary):     # Composite boundary list.
            self.boundaries = list(boundary)                                                                                            # Store list of BoundaryConditions.
            if len(self.boundaries) == 1:                                                                                               # If single condition in list.
                self.boundary = self.boundaries[0]                                                                                      # Assign single condition directly.
            else:                                                                                                                       # If multiple conditions.
                self.boundary = CompositeBoundary(self.boundaries)                                                                      # Wrap in CompositeBoundary.
        elif isinstance(boundary, BoundaryCondition):                                                                                   # If single BoundaryCondition instance.
            self.boundaries = [boundary]                                                                                                # Wrap into list.
            self.boundary   = boundary                                                                                                  # Store directly.
        else:                                                                                                                           # Otherwise wrap in Dirichlet.
            self.boundaries = [Dirichlet(boundary)]                                                                                     # Wrap in Dirichlet list.
            self.boundary   = self.boundaries[0]                                                                                        # Store directly.

        if hasattr(self.cloud, 'p') and self.cloud.p is not None:                                                                       # Attach cloud points to boundary wrappers.
            self.boundary.points = self.cloud.p                                                                                         # Store cloud points reference.
            for c in self.boundaries:                                                                                                   # Iterate over all conditions.
                c.points = self.cloud.p                                                                                                 # Attach points reference.

    @property                                                                                                                           # Has Neumann property.
    def has_neumann(self) -> bool:                                                                                                      # Check for Neumann conditions.
        """
        has_neumann
        Returns True if any boundary condition assigned to the domain is Neumann.
        
        Input:
            None

        Output:
            has_neu     bool                                    True if at least one Neumann condition exists.
        """
        return any(c.is_neumann for c in self.boundaries)                                                                               # Check Neumann flag on all conditions.

    def classify_boundary_nodes(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:                                                     # Classify nodes and build boundary values.
        """
        classify_boundary_nodes
        Classifies all nodes in the cloud into interior (0), Dirichlet (1), or Neumann (2),
        and evaluates the corresponding Dirichlet and Neumann boundary values.

        Input:
            None

        Output:
            bc_types    m           ndarray[int32]  Classification flags: 0=interior, 1=Dirichlet, 2=Neumann.
            g_D         m           ndarray[float]  Dirichlet values at boundary nodes (0.0 elsewhere).
            g_N         m           ndarray[float]  Neumann flux values at boundary nodes (0.0 elsewhere).
        """
        # 1. Cloud coordinate and boundary index extraction
        p        = self.cloud.p                                                                                                         # Extract points array.
        m        = p.shape[0]                                                                                                           # Total number of nodes.
        bc_types = np.zeros(m, dtype=np.int32)                                                                                          # Initialize classification types as interior (0).
        boun_idx = np.where((p[:, 2] == 1) | (p[:, 2] == 2))[0]                                                                         # Identify all boundary node indices.

        g_D = np.zeros(m, dtype=np.float64)                                                                                             # Initialize Dirichlet values vector.
        g_N = np.zeros(m, dtype=np.float64)                                                                                             # Initialize Neumann values vector.

        if len(boun_idx) == 0:                                                                                                          # If no boundary nodes exist.
            return bc_types, g_D, g_N                                                                                                   # Return empty classification.

        # 2. Normal estimation and classification initialization
        if self.has_neumann and self.cloud.normals is None:                                                                             # Auto-estimate normals if needed.
            self.cloud.estimate_normals()                                                                                               # Compute outward normal vectors.

        bc_types[boun_idx] = 1                                                                                                          # Default all boundary nodes to Dirichlet (1).

        # 3. Boundary condition evaluation and classification assignment
        for bc in self.boundaries:                                                                                                      # Iterate over each boundary condition.
            if bc.where is not None:                                                                                                    # If condition has a spatial filter.
                mask = np.asarray(bc.where(p[boun_idx, 0], p[boun_idx, 1]), dtype=bool)                                                 # Evaluate predicate on boundary nodes.
                matched_idx = boun_idx[mask]                                                                                            # Extract matched boundary indices.
            else:                                                                                                                       # Unconditional condition applies to all boundary nodes.
                matched_idx = boun_idx                                                                                                  # Match all boundary nodes.

            if len(matched_idx) > 0:                                                                                                    # If matches found.
                if bc.is_neumann and self.cloud.normals is not None and callable(bc.value):                                             # If Neumann callable with normals available.
                    import inspect                                                                                                      # Signature inspection utility.
                    try:                                                                                                                # Try inspecting parameter count.
                        params = list(inspect.signature(bc.value).parameters.values())                                                  # Get parameters.
                        if len(params) == 4 or any(p_item.kind == p_item.VAR_POSITIONAL for p_item in params):                          # 4-argument signature (x, y, nx, ny).
                            nx_vals = self.cloud.normals[matched_idx, 0]                                                                # Extract nx component.
                            ny_vals = self.cloud.normals[matched_idx, 1]                                                                # Extract ny component.
                            vals    = bc.value(p[matched_idx, 0], p[matched_idx, 1], nx_vals, ny_vals)                                  # Evaluate flux with normals.
                        else:                                                                                                           # Standard 2-arg signature (x, y).
                            vals = bc(p[matched_idx, 0], p[matched_idx, 1])                                                             # Evaluate boundary condition values.
                    except (ValueError, TypeError):                                                                                     # Fallback if inspection fails.
                        vals = bc(p[matched_idx, 0], p[matched_idx, 1])                                                                 # Evaluate boundary condition values.
                else:                                                                                                                   # Standard evaluation.
                    vals = bc(p[matched_idx, 0], p[matched_idx, 1])                                                                     # Evaluate boundary condition values.

                if bc.is_neumann:                                                                                                       # If Neumann condition.
                    bc_types[matched_idx] = 2                                                                                           # Flag as Neumann node (2).
                    g_N[matched_idx]      = vals                                                                                        # Store Neumann value.
                else:                                                                                                                   # If Dirichlet condition.
                    bc_types[matched_idx] = 1                                                                                           # Flag as Dirichlet node (1).
                    g_D[matched_idx]      = vals                                                                                        # Store Dirichlet value.

        return bc_types, g_D, g_N                                                                                                       # Return classification and boundary vectors.

    def classify_transient_boundaries(self, T: np.ndarray,                                                                              # Method definition.
                                      coef: Optional[Any] = None) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:                         # Return classification and space-time matrices.
        """
        classify_transient_boundaries
        Classifies all nodes in the cloud into interior (0), Dirichlet (1), or Neumann (2),
        and evaluates space-time Dirichlet and Neumann boundary matrices over discrete time array T.

        Input:
            T           t           ndarray         Array of discrete physical time points.
            coef                    Optional        Physical equation coefficients.

        Output:
            bc_types    m           ndarray[int32]  Classification flags: 0=interior, 1=Dirichlet, 2=Neumann.
            g_D_mat     m x t       ndarray[float]  Dirichlet values at boundary nodes over time.
            g_N_mat     m x t       ndarray[float]  Neumann flux values at boundary nodes over time.
        """
        # 1. Coordinate and boundary node extraction
        p        = self.cloud.p                                                                                                         # Extract points array.
        m        = p.shape[0]                                                                                                           # Total number of nodes.
        n_steps  = len(T)                                                                                                               # Number of discrete time steps.
        bc_types = np.zeros(m, dtype=np.int32)                                                                                          # Initialize node type classifications.
        boun_idx = np.where((p[:, 2] == 1) | (p[:, 2] == 2))[0]                                                                         # Boundary node indices.

        g_D_mat = np.zeros((m, n_steps), dtype=np.float64)                                                                              # Dirichlet space-time matrix.
        g_N_mat = np.zeros((m, n_steps), dtype=np.float64)                                                                              # Neumann space-time matrix.

        if len(boun_idx) == 0:                                                                                                          # If no boundary nodes present.
            return bc_types, g_D_mat, g_N_mat                                                                                           # Return empty structures.

        # 2. Normal estimation and classification initialization
        if self.has_neumann and self.cloud.normals is None:                                                                             # Auto-estimate normals if needed.
            self.cloud.estimate_normals()                                                                                               # Compute outward normal vectors.

        bc_types[boun_idx] = 1                                                                                                          # Default all boundary nodes to Dirichlet (1).

        # 3. Space-time boundary matrix assembly across conditions
        for bc in self.boundaries:                                                                                                      # Iterate over boundary conditions.
            if bc.where is not None:                                                                                                    # If condition has a spatial filter.
                mask = np.asarray(bc.where(p[boun_idx, 0], p[boun_idx, 1]), dtype=bool)                                                 # Evaluate spatial predicate.
                matched_idx = boun_idx[mask]                                                                                            # Filter matching indices.
            else:                                                                                                                       # Unconditional condition applies to all boundary nodes.
                matched_idx = boun_idx                                                                                                  # Match all boundary nodes.

            if len(matched_idx) == 0:                                                                                                   # If no nodes matched.
                continue                                                                                                                # Skip condition.

            node_type  = 2 if bc.is_neumann else 1                                                                                      # Flag as Neumann (2) or Dirichlet (1).
            bc_types[matched_idx] = node_type                                                                                           # Assign classification flag.
            target_mat = g_N_mat if bc.is_neumann else g_D_mat                                                                          # Select destination matrix.

            if bc.is_neumann:                                                                                                           # Extract normals only for Neumann boundaries.
                nx_vals = self.cloud.normals[matched_idx, 0] if self.cloud.normals is not None else None                                # Extract nx normal components.
                ny_vals = self.cloud.normals[matched_idx, 1] if self.cloud.normals is not None else None                                # Extract ny normal components.
            else:                                                                                                                       # Dirichlet conditions do not take normals.
                nx_vals = None                                                                                                          # None for Dirichlet.
                ny_vals = None                                                                                                          # None for Dirichlet.

            if callable(bc.value):                                                                                                      # If boundary condition is a function.
                try:                                                                                                                    # Try vectorized 2D space-time evaluation.
                    res = np.asarray(bc(p[matched_idx, 0, None], p[matched_idx, 1, None],                                               # Pass spatial coordinates.
                                        T[None, :], coef,                                                                               # Pass time array.
                                        nx=nx_vals[:, None] if nx_vals is not None else None,                                           # Pass normal nx.
                                        ny=ny_vals[:, None] if ny_vals is not None else None))                                          # Pass normal ny.
                    if res.shape == (len(matched_idx), n_steps):                                                                        # Exact matrix shape match.
                        target_mat[matched_idx, :] = res                                                                                # Store full matrix slice.
                    elif res.shape == (len(matched_idx), 1):                                                                            # Static spatial column.
                        target_mat[matched_idx, :] = np.broadcast_to(res, (len(matched_idx), n_steps))                                  # Broadcast across time.
                    else:                                                                                                               # Fallback on shape mismatch.
                        raise ValueError("Shape mismatch in vectorized space-time evaluation.")                                         # Force fallback loop.
                except Exception:                                                                                                       # Fallback per time step.
                    for k_idx, t_val in enumerate(T):                                                                                   # Loop over time points.
                        target_mat[matched_idx, k_idx] = bc(p[matched_idx, 0], p[matched_idx, 1], t_val, coef,                          # Evaluate condition at t_k.
                                                            nx=nx_vals, ny=ny_vals)                                                     # Pass normal components.
            elif isinstance(bc.value, (int, float, np.number)):                                                                         # Numeric scalar.
                target_mat[matched_idx, :] = float(bc.value)                                                                            # Broadcast scalar across all time steps.
            elif isinstance(bc.value, np.ndarray):                                                                                      # NumPy array.
                if bc.value.ndim == 2 and bc.value.shape == (m, n_steps):                                                               # Full 2D space-time array match.
                    target_mat[matched_idx, :] = bc.value[matched_idx, :]                                                               # Assign slice directly.
                elif bc.value.ndim == 1 and bc.value.shape[0] == m:                                                                     # 1D spatial vector.
                    target_mat[matched_idx, :] = bc.value[matched_idx, None]                                                            # Broadcast across time.
                else:                                                                                                                   # Fallback array evaluation.
                    target_mat[matched_idx, :] = np.asarray(bc(p[matched_idx, 0], p[matched_idx, 1]))[:, None]                          # Evaluate static slice.

        return bc_types, g_D_mat, g_N_mat                                                                                               # Return classification and space-time matrices.

    @property                                                                                                                           # Points property.
    def points(self) -> Any:                                                                                                            # Points property.
        """
        points
        Returns the underlying (m, 3) points array [x, y, flag].
        
        Input:
            None

        Output:
            p           ndarray                                 Point cloud array of shape (m, 3).
        """
        return self.cloud.p                                                                                                             # Return points array.

    def __repr__(self) -> str:                                                                                                          # String representation.
        """
        __repr__
        Return string representation of Domain instance.
        
        Input:
            None

        Output:
            repr_str    str                                     Formatted summary string.
        """
        return f"Domain(cloud={self.cloud}, boundary={self.boundary})"                                                                  # Return summary string.
