"""
mGFD.oop.cloud - Point Cloud Abstraction for mGFD OOP Interface

Overview:
    This module provides the Cloud class, an object-oriented representation of 2D meshless point clouds.
    Supports loading from CSV, creating from NumPy arrays, generating via Poisson/Regular algorithms,
    computing neighbor stencils, and binding boundary conditions.

Public API:
    Cloud       OOP Point Cloud class encapsulating coordinates, flags, and neighbors.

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

Date:
    September, 2026.
"""

## Library importation.
import numpy as np                                                                                                                      # Core numerical operations.
from typing import Union, Optional, Tuple, Dict, Any, Callable, TYPE_CHECKING                                                           # Type hinting interfaces.

if TYPE_CHECKING:                                                                                                                       # Static type checker block.
    from mGFD.oop.domain import Domain                                                                                                  # Forward declaration for Domain.

from mGFD.io import load_cloud, load_points                                                                                             # Point cloud loading utilities.
from mGFD.spatial.neighbors import compute_neighbors, compute_upwind_neighbors                                                          # Neighbor computation routines.
from mGFD.cloud_generator.generator import generate_cloud_natural, generate_cloud_regular                                               # Point cloud generators.
from mGFD.utils.adapters import extract_cloud                                                                                           # Soft-dependency container adapter.
from mGFD.viz import create_visualization                                                                                               # Cloud visualization tool.
from mGFD.spatial.normals import estimate_cloud_normals                                                                                 # Boundary normal estimation routine.
from mGFD.oop.boundary import BoundaryCondition, Dirichlet                                                                              # Boundary condition abstractions.

class Cloud:                                                                                                                            # OOP Point Cloud class.
    """
    mGFD Point Cloud abstraction.
    
    Encapsulates node coordinates (x, y), node flags (0=interior, 1/2=boundary), and spatial neighbor list (vec).
    Provides factory constructors (.from_csv, .from_array, .generate_natural, .generate_regular), neighbor calculation,
    and boundary binding (.set_boundary).
    """
    def __init__(self, points: Any, neighbors: Optional[np.ndarray] = None) -> None:                                                    # Constructor.
        """
        __init__
        Initialize Cloud from an (m, 3) or (m, 2) array-like, pandas DataFrame, or xarray
        DataArray/Dataset alongside an optional precomputed neighbor matrix.
        
        Input:
            points      Any                     Point cloud [x, y, flag] (ndarray, DataFrame, or DataArray).
            neighbors   m x nvec ndarray[int]   Optional precomputed neighbor list.
        """
        from mGFD.exceptions import CloudShapeError                                                                                     # Import CloudShapeError.
        extracted = extract_cloud(points)                                                                                               # Unwrap DataFrame/DataArray/list.
        if not isinstance(extracted, np.ndarray) or extracted.ndim != 2 or extracted.shape[1] != 3:                                     # Validate (m, 3) numpy array.
            raise CloudShapeError("Point cloud 'p' must be a 2D numpy array with shape (m, 2) or (m, 3)")                               # Raise CloudShapeError.
        self.p         = np.asarray(extracted, dtype=np.float64)                                                                        # Store point coordinates array.
        self.neighbors = neighbors                                                                                                      # Store neighbor matrix if provided.
        self.normals: Optional[np.ndarray] = None                                                                                       # Unit outward normal vectors (m, 2).
        self._bc: Optional[BoundaryCondition] = None                                                                                    # Boundary condition holder.

    @classmethod                                                                                                                        # Factory constructor from file.
    def from_file(cls, filepath: str, key: Optional[str] = None, verbose: bool = False) -> "Cloud":                                     # Load from any supported format.
        """
        from_file
        Load a point cloud from CSV, TXT, DAT, NPY, NPZ, VTK/VTP/VTU/PLY/STL/OBJ,
        JSON/GeoJSON, Parquet, Excel, or NetCDF, dispatching automatically by extension.

        Input:
            filepath    str             Path to the input point cloud or mesh file.
            key         Optional[str]   Optional array key for .npz archives.
            verbose     bool            Log loaded node count when True.

        Output:
            cloud       Cloud           Instantiated Cloud object.
        """
        p = load_cloud(filepath, key=key, verbose=verbose)                                                                              # Dispatch multi-format loader.
        return cls(p)                                                                                                                   # Return instantiated Cloud object.

    @classmethod                                                                                                                        # Execute statement.
    def from_csv(cls, filepath: str) -> "Cloud":                                                                                        # Factory constructor from CSV.
        """
        from_csv
        Load point cloud from a CSV file.
        
        Input:
            filepath    str         Path to CSV file containing [x, y, flag] or [x, y, classification].
            
        Output:
            cloud       Cloud       Instantiated Cloud object.
        """
        p = load_points(filepath)                                                                                                       # Load points using mGFD.io.
        return cls(p)                                                                                                                   # Return instantiated Cloud object.

    @classmethod                                                                                                                        # Execute statement.
    def from_array(cls, array: Any) -> "Cloud":                                                                                         # Factory constructor from array.
        """
        from_array
        Instantiate Cloud from a NumPy array, pandas DataFrame, or xarray DataArray/Dataset.
        
        Input:
            array       Any         Point cloud container [x, y, flag] or [x, y].
            
        Output:
            cloud       Cloud       Instantiated Cloud object.
        """
        return cls(array)                                                                                                               # Return instantiated Cloud object.

    @classmethod                                                                                                                        # Execute statement.
    def generate_natural(cls, csv_contour: str, output_csv: str = "generated_cloud.csv",                                                # Factory constructor via Natural Poisson Disk.
                         cloud_size: Optional[float] = None, density_multiplier: float = 1.0,                                           # Spacing and density parameters.
                         preserve_boundary: bool = False, inside_regions: bool = False,                                                 # Boundary and multi-region options.
                         save: bool = False, show: bool = False) -> "Cloud":                                                            # Factory constructor via Natural Poisson Disk.
        """
        generate_natural
        Generate an irregular point cloud using Poisson Disk Sampling from a boundary contour CSV.
        
        Input:
            csv_contour         str         Path to boundary contour CSV file.
            output_csv          str         Target CSV path to write generated cloud.
            cloud_size          float       Target point spacing.
            density_multiplier  float       Density scaling multiplier.
            preserve_boundary   bool        Preserve exact input boundary coordinates without resampling. Default is False.
            inside_regions      bool        Multi-region hole processing flag.
            save                bool        Save PNG/SVG visualization to disk.
            show                bool        Show interactive Matplotlib plot window.
            
        Output:
            cloud               Cloud       Instantiated Cloud object.
        """
        generate_cloud_natural(csv_contour, output_csv, inside_regions=inside_regions,                                                  # Invoke natural generator.
                               cloud_size=cloud_size, density_multiplier=density_multiplier,                                            # Spacing and density.
                               preserve_boundary=preserve_boundary, save=save, show=show)                                               # Execute Poisson Disk generator.
        p = load_points(output_csv)                                                                                                     # Load generated points array.
        return cls(p)                                                                                                                   # Return instantiated Cloud object.

    @classmethod                                                                                                                        # Execute statement.
    def generate_regular(cls, csv_contour: str, output_csv: str = "generated_cloud.csv",                                                # Factory constructor via Regular Grid.
                         cloud_size: Optional[float] = None, density_multiplier: float = 1.0,                                           # Spacing and density parameters.
                         preserve_boundary: bool = False, inside_regions: bool = False,                                                 # Boundary and multi-region options.
                         save: bool = False, show: bool = False) -> "Cloud":                                                            # Factory constructor via Regular Grid.
        """
        generate_regular
        Generate a regular grid point cloud from a boundary contour CSV.
        
        Input:
            csv_contour         str         Path to boundary contour CSV file.
            output_csv          str         Target CSV path to write generated cloud.
            cloud_size          float       Target point spacing.
            density_multiplier  float       Density scaling multiplier.
            preserve_boundary   bool        Preserve exact input boundary coordinates without resampling. Default is False.
            inside_regions      bool        Multi-region hole processing flag.
            save                bool        Save PNG/SVG visualization to disk.
            show                bool        Show interactive Matplotlib plot window.
            
        Output:
            cloud               Cloud       Instantiated Cloud object.
        """
        generate_cloud_regular(csv_contour, output_csv, inside_regions=inside_regions,                                                  # Invoke regular generator.
                               cloud_size=cloud_size, density_multiplier=density_multiplier,                                            # Spacing and density.
                               preserve_boundary=preserve_boundary, save=save, show=show)                                               # Execute Regular Grid generator.
        p = load_points(output_csv)                                                                                                     # Load generated points array.
        return cls(p)                                                                                                                   # Return instantiated Cloud object.

    @property                                                                                                                           # Execute statement.
    def num_nodes(self) -> int:                                                                                                         # Number of nodes property.
        """
        num_nodes
        Returns total number of nodes in point cloud.
        
        Input:
            None

        Output:
            count       int             Total number of nodes.
        """
        return int(self.p.shape[0])                                                                                                     # Return node count.

    @property                                                                                                                           # Execute statement.
    def interior_mask(self) -> np.ndarray:                                                                                              # Interior mask property.
        """
        interior_mask
        Returns boolean mask array for interior nodes (flag == 0).
        
        Input:
            None

        Output:
            mask        ndarray         Boolean mask array where True indicates interior node.
        """
        return self.p[:, 2] == 0                                                                                                        # Return boolean interior array.

    @property                                                                                                                           # Execute statement.
    def boundary_mask(self) -> np.ndarray:                                                                                              # Boundary mask property.
        """
        boundary_mask
        Returns boolean mask array for boundary nodes (flag != 0).
        
        Input:
            None

        Output:
            mask        ndarray         Boolean mask array where True indicates boundary node.
        """
        return self.p[:, 2] != 0                                                                                                        # Return boolean boundary array.

    @property                                                                                                                           # Execute statement.
    def points(self) -> np.ndarray:                                                                                                     # Points property.
        """
        points
        Returns raw (m, 3) ndarray [x, y, flag].
        
        Input:
            None

        Output:
            p           ndarray         Point cloud array with shape (m, 3).
        """
        return self.p                                                                                                                   # Return points array.

    def compute_neighbors(self, nvec: int = 15, upwind: bool = False, a: float = 0.0, b: float = 0.0,                                   # Compute neighbor list.
                          min_neighbors: int = 9) -> np.ndarray:                                                                        # Minimum neighbors for balanced search.
        """
        compute_neighbors
        Computes spatial neighbor list (vec) and caches it on the instance.
        
        Input:
            nvec            int     Number of neighbors per node.
            upwind          bool    Use upwind-biased neighbor selection.
            a, b            float   Advection velocity components (if upwind=True).
            min_neighbors   int     Minimum neighbors before early stopping in balanced search (default: 9).
            
        Output:
            vec             ndarray Neighbor list array.
        """
        if upwind and (a != 0.0 or b != 0.0):                                                                                           # Check if upwind search requested.
            self.neighbors = compute_upwind_neighbors(self.p, a, b, nvec)                                                               # Compute upwind neighbors.
        else:                                                                                                                           # Isotropic search branch.
            self.neighbors = compute_neighbors(self.p, nvec=nvec, min_neighbors=min_neighbors)                                          # Compute KDTree neighbors.
        return self.neighbors                                                                                                           # Return cached neighbor matrix.

    def estimate_normals(self, n_boundary_neighbors: int = 4, n_interior_neighbors: int = 6) -> np.ndarray:                             # Estimate outward boundary normals.
        """
        estimate_normals
        Estimates unit outward normal vectors for boundary nodes and caches them on self.normals.

        Input:
            n_boundary_neighbors    int         Number of boundary neighbors for PCA tangent estimation (default 4).
            n_interior_neighbors    int         Number of interior neighbors for outward orientation (default 6).

        Output:
            normals                 ndarray     (m, 2) array of unit outward normal vectors.
        """
        self.normals = estimate_cloud_normals(self.p, n_boundary_neighbors, n_interior_neighbors)                                       # Compute and cache outward normals.
        return self.normals                                                                                                             # Return cached normals array.

    def set_boundary(self, bc_spec: Any) -> "Domain":                                                                                   # Bind boundary condition(s).
        """
        set_boundary
        Binds a single BoundaryCondition, list of BoundaryConditions, or scalar/callable/array
        Dirichlet specification to the cloud and returns a Domain object.
        
        Input:
            bc_spec     Any         BoundaryCondition, sequence of BoundaryConditions, or Dirichlet value.
            
        Output:
            domain      Domain      Constructed Domain object.
        """
        from mGFD.oop.domain import Domain                                                                                              # Lazy import to avoid circular import.
        domain   = Domain(self, bc_spec)                                                                                                # Build Domain (single or composite BC).
        self._bc = domain.boundary                                                                                                      # Cache resolved boundary wrapper.
        return domain                                                                                                                   # Return Domain object.

    def plot(self, save: bool = False, show: bool = True, filename: str = "cloud_plot") -> bool:                                        # Point cloud plot method.
        """
        plot
        Render a 2D scatter plot of the point cloud.
        
        Input:
            save        bool    Save PNG/SVG file to disk.
            show        bool    Display interactive plot window.
            filename    str     Base filename for saving.
            
        Output:
            success     bool    True if plot succeeded.
        """
        regions         = [1] * len(self.p)                                                                                             # Single region mapping list.
        classifications = ['boundary' if f != 0 else 'interior' for f in self.p[:, 2]]                                                  # Map flags to classification strings.
        return create_visualization(self.p[:, :2], regions, filename, classifications, save=save, show=show)                            # Call visualization generator.

    def __repr__(self) -> str:                                                                                                          # String representation.
        """
        __repr__
        Return string representation summarizing node counts of the Cloud instance.
        
        Input:
            None

        Output:
            repr_str    str             Formatted summary string.
        """
        return f"Cloud(nodes={self.num_nodes}, interior={np.sum(self.interior_mask)}, boundary={np.sum(self.boundary_mask)})"           # Return formatted summary string.
