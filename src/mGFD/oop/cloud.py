"""
mGFD.oop.cloud - 2D Unstructured Point Cloud Abstraction

Overview:
    Encapsulates 2D point cloud coordinates, boundary flags, outward normal estimation,
    built-in geometric constructors (unit square, circular disk, natural/regular contour
    generators), multi-format loading, and spatial neighbor star computation.

Public API:
    Cloud                       2D node coordinates, boundary flags, normals, and neighbors.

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
    August, 2026.
Last Modification:
    December, 2026.
"""

import hashlib
from typing import TYPE_CHECKING, Any, Optional, Tuple

import numpy as np

from mGFD.cloud_generator.generator import generate_cloud_natural, generate_cloud_regular
from mGFD.io import load_cloud, load_points
from mGFD.io.io import load_cloud_regions
from mGFD.oop.boundary import BoundaryCondition
from mGFD.spatial.neighbors import compute_neighbors, compute_upwind_neighbors
from mGFD.spatial.normals import estimate_cloud_normals
from mGFD.utils.adapters import extract_cloud
from mGFD.viz import create_visualization

if TYPE_CHECKING:
    from mGFD.oop.domain import Domain


class Cloud:
    """
    2D unstructured point cloud with coordinates, boundary flags, and neighbors.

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

    def __init__(
        self,
        points: Any,
        neighbors: Optional[np.ndarray] = None,
        boundary_components: Optional[np.ndarray] = None,
    ) -> None:
        """
        Validate and normalize the input point cloud into an ``(m, 3)`` array.
        """
        from mGFD.exceptions import CloudShapeError

        # Unwrap optional containers (DataFrame, DataArray, Python sequences) into a
        # contiguous float64 (m, 3) array [x, y, flag].
        extracted = extract_cloud(points)
        if not isinstance(extracted, np.ndarray) or extracted.ndim != 2 or extracted.shape[1] != 3:
            raise CloudShapeError(
                "Point cloud 'p' must be a 2D numpy array with shape (m, 2) or (m, 3)"
            )
        self.p: np.ndarray = np.asarray(extracted, dtype=np.float64)
        self._neighbors: Optional[np.ndarray] = None
        self._neighbors_explicit: bool = False
        self._neighbors_cache_key: Optional[Tuple[Any, ...]] = None
        if neighbors is not None:
            self.neighbors = neighbors
        self.normals: Optional[np.ndarray] = None
        self.boundary_components: Optional[np.ndarray] = (
            np.asarray(boundary_components, dtype=np.int64)
            if boundary_components is not None
            else None
        )
        self._bc: Optional[BoundaryCondition] = None

    @property
    def neighbors(self) -> Optional[np.ndarray]:
        """
        Cached or explicitly supplied neighbor index matrix ``(m, nvec)``.

        Explicitly assigning ``cloud.neighbors = arr`` marks the array as user-supplied
        so ``Solver.solve()`` prioritizes it over automatic cache invalidation.
        """
        return self._neighbors

    @neighbors.setter
    def neighbors(self, value: Optional[np.ndarray]) -> None:
        self._neighbors = value
        self._neighbors_explicit = value is not None
        self._neighbors_cache_key = None

    def _coords_fingerprint(self) -> Tuple[int, int, bytes]:
        """
        Return a compact geometry fingerprint for automatic neighbor cache validation.
        """
        arr = np.ascontiguousarray(self.p, dtype=np.float64)
        return (int(arr.shape[0]), int(arr.shape[1]), hashlib.blake2b(arr.tobytes(), digest_size=8).digest())

    def _set_auto_neighbors(self, vec: np.ndarray, key: Tuple[Any, ...]) -> None:
        """
        Store automatically computed neighbors together with their construction key.
        """
        self._neighbors = vec
        self._neighbors_explicit = False
        self._neighbors_cache_key = key

    @classmethod
    def from_file(
        cls,
        filepath: str,
        key: Optional[str] = None,
        verbose: bool = False,
    ) -> "Cloud":
        """
        Load a point cloud from any supported file format.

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
        pts = load_cloud(filepath, key=key, verbose=verbose)
        comps = load_cloud_regions(filepath)
        if comps is not None and comps.shape[0] != pts.shape[0]:
            comps = None
        return cls(pts, boundary_components=comps)

    @classmethod
    def from_csv(cls, filepath: str) -> "Cloud":
        """
        Load a point cloud from a CSV file with columns ``[x, y, flag]``.

        Parameters
        ----------
        filepath : str
            Path to the CSV file.

        Returns
        -------
        Cloud
            Loaded point cloud instance.
        """
        pts = load_points(filepath)
        comps = load_cloud_regions(filepath)
        if comps is not None and comps.shape[0] != pts.shape[0]:
            comps = None
        return cls(pts, boundary_components=comps)

    @classmethod
    def from_array(cls, array: Any) -> "Cloud":
        """
        Instantiate a cloud from a NumPy array, DataFrame, or DataArray.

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
    def unit_square(
        cls,
        n: int = 21,
        x_bounds: Tuple[float, float] = (0.0, 1.0),
        y_bounds: Tuple[float, float] = (0.0, 1.0),
        jitter: float = 0.0,
        seed: Optional[int] = None,
    ) -> "Cloud":
        """
        Create a rectangular point cloud without external contour files.

        Parameters
        ----------
        n : int, default=21
            Number of nodes along each side (must be at least ``3``).
        x_bounds : tuple of (float, float), default=(0.0, 1.0)
            Horizontal domain extent ``(x_min, x_max)``.
        y_bounds : tuple of (float, float), default=(0.0, 1.0)
            Vertical domain extent ``(y_min, y_max)``.
        jitter : float, default=0.0
            Optional relative interior perturbation amplitude in ``[0, 0.35]``
            measured as a fraction of the grid spacing ``h``.
        seed : int, optional
            Random seed for reproducible interior perturbations.

        Returns
        -------
        Cloud
            Rectangular point cloud with ``flag = 1`` on all four edges and
            ``flag = 0`` in the interior.
        """
        # 1. Validate grid dimensions and build regular Cartesian nodes
        if n < 3:
            raise ValueError(f"Cloud.unit_square requires n >= 3, got {n}.")
        x0, x1 = float(x_bounds[0]), float(x_bounds[1])
        y0, y1 = float(y_bounds[0]), float(y_bounds[1])
        if x1 <= x0 or y1 <= y0:
            raise ValueError("x_bounds and y_bounds must satisfy min < max.")

        xs = np.linspace(x0, x1, n)
        ys = np.linspace(y0, y1, n)
        xx, yy = np.meshgrid(xs, ys)
        pts = np.column_stack([xx.ravel(), yy.ravel(), np.zeros(n * n, dtype=np.float64)])

        # 2. Flag all four perimeter edges as exterior boundary (flag = 1)
        tol_x = 1e-12 * (x1 - x0)
        tol_y = 1e-12 * (y1 - y0)
        is_bd = (
            (np.abs(pts[:, 0] - x0) <= tol_x)
            | (np.abs(pts[:, 0] - x1) <= tol_x)
            | (np.abs(pts[:, 1] - y0) <= tol_y)
            | (np.abs(pts[:, 1] - y1) <= tol_y)
        )
        pts[is_bd, 2] = 1.0

        # 3. Optionally perturb strictly interior nodes while clamping inside the box
        if jitter > 0.0:
            hx = (x1 - x0) / float(n - 1)
            hy = (y1 - y0) / float(n - 1)
            amp = min(float(jitter), 0.35)
            rng = np.random.default_rng(seed)
            inner = ~is_bd
            n_in = int(np.sum(inner))
            pts[inner, 0] = np.clip(
                pts[inner, 0] + rng.uniform(-amp * hx, amp * hx, size=n_in),
                x0 + 0.25 * hx,
                x1 - 0.25 * hx,
            )
            pts[inner, 1] = np.clip(
                pts[inner, 1] + rng.uniform(-amp * hy, amp * hy, size=n_in),
                y0 + 0.25 * hy,
                y1 - 0.25 * hy,
            )

        return cls(pts)

    @classmethod
    def disk(
        cls,
        n_radial: int = 12,
        radius: float = 1.0,
        center: Tuple[float, float] = (0.0, 0.0),
        jitter: float = 0.0,
        seed: Optional[int] = None,
    ) -> "Cloud":
        """
        Create a circular disk point cloud with concentric staggered rings.

        Parameters
        ----------
        n_radial : int, default=12
            Number of radial rings from center to perimeter (must be at least ``2``).
        radius : float, default=1.0
            Disk radius (must be strictly positive).
        center : tuple of (float, float), default=(0.0, 0.0)
            Disk center ``(cx, cy)``.
        jitter : float, default=0.0
            Optional relative interior perturbation amplitude in ``[0, 0.30]``
            measured as a fraction of the radial spacing ``dr``.
        seed : int, optional
            Random seed for reproducible interior perturbations.

        Returns
        -------
        Cloud
            Disk point cloud with ``flag = 1`` on the outer circle and
            ``flag = 0`` in the interior.
        """
        # 1. Validate disk parameters and radial spacing
        if n_radial < 2:
            raise ValueError(f"Cloud.disk requires n_radial >= 2, got {n_radial}.")
        if radius <= 0.0:
            raise ValueError(f"Cloud.disk requires radius > 0, got {radius}.")

        cx, cy = float(center[0]), float(center[1])
        dr = float(radius) / float(n_radial)

        # 2. Build center node plus staggered concentric rings for near-uniform spacing
        rows = [[cx, cy, 0.0]]
        for k in range(1, n_radial + 1):
            rk = k * dr
            n_ring = max(6 if k < n_radial else 12, int(round(2.0 * np.pi * k)))
            phase = (np.pi / n_ring) if (k % 2 == 1 and k < n_radial) else 0.0
            angles = np.linspace(0.0, 2.0 * np.pi, n_ring, endpoint=False) + phase
            flag_k = 1.0 if k == n_radial else 0.0
            for th in angles:
                rows.append([cx + rk * float(np.cos(th)), cy + rk * float(np.sin(th)), flag_k])

        pts = np.asarray(rows, dtype=np.float64)

        # 3. Optionally perturb interior nodes while keeping them strictly inside the boundary
        if jitter > 0.0:
            amp = min(float(jitter), 0.30) * dr
            rng = np.random.default_rng(seed)
            inner = pts[:, 2] == 0.0
            n_in = int(np.sum(inner))
            dx_j = rng.uniform(-amp, amp, size=n_in)
            dy_j = rng.uniform(-amp, amp, size=n_in)
            cand_x = pts[inner, 0] + dx_j
            cand_y = pts[inner, 1] + dy_j
            r_cand = np.hypot(cand_x - cx, cand_y - cy)
            r_max_in = float(radius) - 0.35 * dr
            scale = np.where(r_cand > r_max_in, r_max_in / np.maximum(r_cand, 1e-15), 1.0)
            pts[inner, 0] = cx + (cand_x - cx) * scale
            pts[inner, 1] = cy + (cand_y - cy) * scale

        return cls(pts)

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
        """
        Generate an irregular point cloud via Poisson-disk sampling.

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
        """
        Generate a regular grid point cloud inside a boundary contour.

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
        """
        Total number of nodes in the cloud.

        Returns
        -------
        int
            Total number of nodes ``m`` in ``self.p``.
        """
        return int(self.p.shape[0])

    @property
    def points(self) -> np.ndarray:
        """
        Raw point cloud coordinate and flag array.

        Returns
        -------
        ndarray of float, shape (m, 3)
            Contiguous array ``[x, y, flag]``.
        """
        return self.p

    @property
    def x(self) -> np.ndarray:
        """
        1D view of node x-coordinates.

        Returns
        -------
        ndarray of float, shape (m,)
            View of the first column ``self.p[:, 0]``.
        """
        return self.p[:, 0]

    @property
    def y(self) -> np.ndarray:
        """
        1D view of node y-coordinates.

        Returns
        -------
        ndarray of float, shape (m,)
            View of the second column ``self.p[:, 1]``.
        """
        return self.p[:, 1]

    @property
    def flags(self) -> np.ndarray:
        """
        1D view of node classification flags.

        Returns
        -------
        ndarray of float, shape (m,)
            Node flags (``0`` interior, ``1`` outer boundary, ``2`` interior island).
        """
        return self.p[:, 2]

    @property
    def interior_mask(self) -> np.ndarray:
        """
        Boolean mask selecting strictly interior nodes.

        Returns
        -------
        ndarray of bool, shape (m,)
            ``True`` on interior nodes (``flag == 0``).
        """
        return self.p[:, 2] == 0

    @property
    def boundary_mask(self) -> np.ndarray:
        """
        Boolean mask selecting boundary nodes.

        Returns
        -------
        ndarray of bool, shape (m,)
            ``True`` on boundary nodes (``flag != 0``).
        """
        return self.p[:, 2] != 0

    def __len__(self) -> int:
        """
        Return total node count ``self.num_nodes``.
        """
        return self.num_nodes

    def compute_neighbors(
        self,
        nvec: int = 15,
        upwind: bool = False,
        a: float = 0.0,
        b: float = 0.0,
        min_neighbors: int = 9,
    ) -> np.ndarray:
        """
        Compute and cache the spatial neighbor matrix ``self.neighbors``.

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
            vec_new = compute_upwind_neighbors(self.p, a, b, nvec)
        else:
            vec_new = compute_neighbors(self.p, nvec=nvec, min_neighbors=min_neighbors)
        self._neighbors = vec_new
        self._neighbors_explicit = True
        self._neighbors_cache_key = None
        return vec_new

    def estimate_normals(
        self,
        n_boundary_neighbors: int = 4,
        n_interior_neighbors: int = 6,
    ) -> np.ndarray:
        """
        Estimate and cache outward unit normal vectors on boundary nodes.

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
        self.normals = estimate_cloud_normals(
            self.p,
            n_boundary_neighbors,
            n_interior_neighbors,
            boundary_components=self.boundary_components,
        )
        return self.normals

    def set_boundary(self, bc_spec: Any) -> "Domain":
        """
        Pair this cloud with boundary condition(s) to construct a ``Domain``.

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
        """
        Render a 2D scatter plot distinguishing interior and boundary nodes.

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
        """
        Return a summary string with total, interior, and boundary node counts.
        """
        n_in = int(np.sum(self.interior_mask))
        n_bd = int(np.sum(self.boundary_mask))
        return f"Cloud(nodes={self.num_nodes}, interior={n_in}, boundary={n_bd})"
