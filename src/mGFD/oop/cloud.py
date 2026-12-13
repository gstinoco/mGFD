"""Point cloud abstraction for the mGFD object-oriented interface.

Public API
----------
Cloud
    Encapsulates 2D node coordinates, boundary flags, outward normals, and
    spatial neighbor stencils.

Credits
-------
Developed by Dr. Gerardo Tinoco-Guerrero, Dr. Francisco Javier Domínguez-Mota,
and Dr. José Alberto Guzmán-Torres (Universidad Michoacana de San Nicolás de
Hidalgo), funded by SECIHTI, CIC-UMSNH, Aula CIMNE-Morelia, and SIIIA MATH.
Based on Tinoco-Guerrero et al., Computers & Mathematics with Applications
195 (2025) 396-418, https://doi.org/10.1016/j.camwa.2025.07.034.
"""

from typing import TYPE_CHECKING, Any, Optional

import numpy as np

from mGFD.cloud_generator.generator import generate_cloud_natural, generate_cloud_regular
from mGFD.io import load_cloud, load_points
from mGFD.oop.boundary import BoundaryCondition
from mGFD.spatial.neighbors import compute_neighbors, compute_upwind_neighbors
from mGFD.spatial.normals import estimate_cloud_normals
from mGFD.utils.adapters import extract_cloud
from mGFD.viz import create_visualization

if TYPE_CHECKING:
    from mGFD.oop.domain import Domain


class Cloud:
    """2D unstructured point cloud with coordinates, boundary flags, and neighbors.

    Parameters
    ----------
    points : array_like, pandas.DataFrame, or xarray.DataArray
        Point cloud coordinates with shape ``(m, 3)`` as ``[x, y, flag]``
        (``0`` interior, ``1`` outer boundary, ``2`` interior island) or
        ``(m, 2)``.
    neighbors : ndarray of int, shape (m, nvec), optional
        Precomputed neighbor index matrix padded with ``-1``.

    Raises
    ------
    CloudShapeError
        If ``points`` cannot be converted to a valid 2D ``(m, 3)`` array.
    """

    def __init__(self, points: Any, neighbors: Optional[np.ndarray] = None) -> None:
        from mGFD.exceptions import CloudShapeError

        # Unwrap optional containers (DataFrame, DataArray, Python sequences) into a
        # contiguous float64 (m, 3) array [x, y, flag].
        extracted = extract_cloud(points)
        if not isinstance(extracted, np.ndarray) or extracted.ndim != 2 or extracted.shape[1] != 3:
            raise CloudShapeError(
                "Point cloud 'p' must be a 2D numpy array with shape (m, 2) or (m, 3)"
            )
        self.p: np.ndarray = np.asarray(extracted, dtype=np.float64)
        self.neighbors: Optional[np.ndarray] = neighbors
        self.normals: Optional[np.ndarray] = None
        self._bc: Optional[BoundaryCondition] = None

    @classmethod
    def from_file(
        cls,
        filepath: str,
        key: Optional[str] = None,
        verbose: bool = False,
    ) -> "Cloud":
        """Load a point cloud from any supported file format.

        Dispatches automatically by file extension across CSV, TXT, DAT, NPY,
        NPZ, VTK/VTP/VTU/PLY/STL/OBJ, JSON/GeoJSON, Parquet, Excel, and NetCDF.

        Parameters
        ----------
        filepath : str
            Path to the input point cloud or mesh file.
        key : str, optional
            Array key when loading ``.npz`` archives.
        verbose : bool, default=False
            Log loaded node counts when ``True``.

        Returns
        -------
        Cloud
            Loaded point cloud instance.
        """
        return cls(load_cloud(filepath, key=key, verbose=verbose))

    @classmethod
    def from_csv(cls, filepath: str) -> "Cloud":
        """Load a point cloud from a CSV file with columns ``[x, y, flag]``.

        Parameters
        ----------
        filepath : str
            Path to the CSV file.

        Returns
        -------
        Cloud
            Loaded point cloud instance.
        """
        return cls(load_points(filepath))

    @classmethod
    def from_array(cls, array: Any) -> "Cloud":
        """Instantiate a cloud from a NumPy array, DataFrame, or DataArray.

        Parameters
        ----------
        array : array_like
            Point coordinates ``[x, y, flag]`` or ``[x, y]``.

        Returns
        -------
        Cloud
            Point cloud instance.
        """
        return cls(array)

    @classmethod
    def generate_natural(
        cls,
        csv_contour: str,
        output_csv: str = "generated_cloud.csv",
        cloud_size: Optional[float] = None,
        density_multiplier: float = 1.0,
        preserve_boundary: bool = False,
        inside_regions: bool = False,
        save: bool = False,
        show: bool = False,
    ) -> "Cloud":
        """Generate an irregular point cloud via Poisson-disk sampling.

        Parameters
        ----------
        csv_contour : str
            Path to the boundary contour CSV or GeoJSON file.
        output_csv : str, default="generated_cloud.csv"
            Target path where the generated cloud CSV is written.
        cloud_size : float, optional
            Target node spacing ``h``. Estimated automatically when ``None``.
        density_multiplier : float, default=1.0
            Multiplier scaling the default node density.
        preserve_boundary : bool, default=False
            Keep exact input boundary vertices without resampling.
        inside_regions : bool, default=False
            Populate interior island contours as subdomains instead of holes.
        save : bool, default=False
            Save PNG/SVG preview figures to disk.
        show : bool, default=False
            Open an interactive Matplotlib preview window.

        Returns
        -------
        Cloud
            Generated point cloud instance.
        """
        generate_cloud_natural(
            csv_contour,
            output_csv,
            inside_regions=inside_regions,
            cloud_size=cloud_size,
            density_multiplier=density_multiplier,
            preserve_boundary=preserve_boundary,
            save=save,
            show=show,
        )
        return cls(load_points(output_csv))

    @classmethod
    def generate_regular(
        cls,
        csv_contour: str,
        output_csv: str = "generated_cloud.csv",
        cloud_size: Optional[float] = None,
        density_multiplier: float = 1.0,
        preserve_boundary: bool = False,
        inside_regions: bool = False,
        save: bool = False,
        show: bool = False,
    ) -> "Cloud":
        """Generate a regular grid point cloud inside a boundary contour.

        Parameters
        ----------
        csv_contour : str
            Path to the boundary contour CSV or GeoJSON file.
        output_csv : str, default="generated_cloud.csv"
            Target path where the generated cloud CSV is written.
        cloud_size : float, optional
            Target grid spacing ``h``. Estimated automatically when ``None``.
        density_multiplier : float, default=1.0
            Multiplier scaling the default node density.
        preserve_boundary : bool, default=False
            Keep exact input boundary vertices without resampling.
        inside_regions : bool, default=False
            Populate interior island contours as subdomains instead of holes.
        save : bool, default=False
            Save PNG/SVG preview figures to disk.
        show : bool, default=False
            Open an interactive Matplotlib preview window.

        Returns
        -------
        Cloud
            Generated point cloud instance.
        """
        generate_cloud_regular(
            csv_contour,
            output_csv,
            inside_regions=inside_regions,
            cloud_size=cloud_size,
            density_multiplier=density_multiplier,
            preserve_boundary=preserve_boundary,
            save=save,
            show=show,
        )
        return cls(load_points(output_csv))

    @property
    def num_nodes(self) -> int:
        """Total number of nodes in the cloud."""
        return int(self.p.shape[0])

    @property
    def points(self) -> np.ndarray:
        """Raw ``(m, 3)`` array ``[x, y, flag]``."""
        return self.p

    @property
    def x(self) -> np.ndarray:
        """1D view of node x-coordinates."""
        return self.p[:, 0]

    @property
    def y(self) -> np.ndarray:
        """1D view of node y-coordinates."""
        return self.p[:, 1]

    @property
    def flags(self) -> np.ndarray:
        """1D view of node classification flags (0 interior, 1/2 boundary)."""
        return self.p[:, 2]

    @property
    def interior_mask(self) -> np.ndarray:
        """Boolean mask that is ``True`` on interior nodes (``flag == 0``)."""
        return self.p[:, 2] == 0

    @property
    def boundary_mask(self) -> np.ndarray:
        """Boolean mask that is ``True`` on boundary nodes (``flag != 0``)."""
        return self.p[:, 2] != 0

    def __len__(self) -> int:
        """Return total node count ``self.num_nodes``."""
        return self.num_nodes

    def compute_neighbors(
        self,
        nvec: int = 15,
        upwind: bool = False,
        a: float = 0.0,
        b: float = 0.0,
        min_neighbors: int = 9,
    ) -> np.ndarray:
        """Compute and cache the spatial neighbor matrix ``self.neighbors``.

        Parameters
        ----------
        nvec : int, default=15
            Maximum number of neighbors stored per node.
        upwind : bool, default=False
            Select upstream-biased neighbors when ``True`` and velocity is non-zero.
        a, b : float, default=0.0
            Advection velocity components used when ``upwind=True``.
        min_neighbors : int, default=9
            Minimum neighbors before condition-number early stopping in balanced
            search (use ``20`` for fourth-order stencils).

        Returns
        -------
        ndarray of int, shape (m, nvec)
            Neighbor index matrix padded with ``-1``.
        """
        # Dispatch directional upwind stars only when advection velocity is non-zero;
        # otherwise fall back to quadrant-balanced isotropic neighborhoods.
        if upwind and (a != 0.0 or b != 0.0):
            self.neighbors = compute_upwind_neighbors(self.p, a, b, nvec)
        else:
            self.neighbors = compute_neighbors(self.p, nvec=nvec, min_neighbors=min_neighbors)
        return self.neighbors

    def estimate_normals(
        self,
        n_boundary_neighbors: int = 4,
        n_interior_neighbors: int = 6,
    ) -> np.ndarray:
        """Estimate and cache outward unit normal vectors on boundary nodes.

        Parameters
        ----------
        n_boundary_neighbors : int, default=4
            Boundary neighbors used for local PCA tangent estimation.
        n_interior_neighbors : int, default=6
            Interior neighbors used to orient normals outward.

        Returns
        -------
        ndarray of float, shape (m, 2)
            Unit outward normal vectors (zero on interior nodes).
        """
        self.normals = estimate_cloud_normals(self.p, n_boundary_neighbors, n_interior_neighbors)
        return self.normals

    def set_boundary(self, bc_spec: Any) -> "Domain":
        """Pair this cloud with boundary condition(s) to construct a ``Domain``.

        Parameters
        ----------
        bc_spec : BoundaryCondition, sequence of BoundaryCondition, or scalar/callable
            Single boundary condition, list of conditions for mixed boundaries,
            or raw Dirichlet value specification.

        Returns
        -------
        Domain
            Physical domain ready for ``Solver``.
        """
        from mGFD.oop.domain import Domain

        domain = Domain(self, bc_spec)
        self._bc = domain.boundary
        return domain

    def plot(
        self,
        save: bool = False,
        show: bool = True,
        filename: str = "cloud_plot",
    ) -> bool:
        """Render a 2D scatter plot distinguishing interior and boundary nodes.

        Parameters
        ----------
        save : bool, default=False
            Save PNG/SVG plot files to disk.
        show : bool, default=True
            Display the interactive Matplotlib window.
        filename : str, default="cloud_plot"
            Base filename stem when ``save=True``.

        Returns
        -------
        bool
            ``True`` when rendering succeeds.
        """
        # Map numeric boundary flags (0 interior, 1/2 boundary) into visualizer labels
        regions = [1] * len(self.p)
        classifications = ["boundary" if flag != 0 else "interior" for flag in self.p[:, 2]]
        return create_visualization(
            self.p[:, :2], regions, filename, classifications, save=save, show=show
        )

    def __repr__(self) -> str:
        n_in = int(np.sum(self.interior_mask))
        n_bd = int(np.sum(self.boundary_mask))
        return f"Cloud(nodes={self.num_nodes}, interior={n_in}, boundary={n_bd})"
