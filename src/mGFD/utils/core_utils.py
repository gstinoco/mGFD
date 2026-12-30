"""
mGFD.utils.core_utils - Geometry and Triangulation Utilities

Overview:
    Provides helper functions for polygon area computation, boundary-aware Delaunay
    triangulation, and physical bounding-box aspect calculation across mGFD.

Public API:
    poly_area                   Compute polygon area by the shoelace formula.
    get_valid_triangulation     Compute a Delaunay triangulation respecting boundaries.
    get_aspect_and_bounds       Calculate physical bounds and aspect ratio for a point cloud.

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

import os
from collections import defaultdict
from typing import Any, Dict, List, Optional, Tuple, Union

import numpy as np
import shapely
from scipy.spatial import Delaunay, cKDTree
from shapely.geometry import Polygon
from shapely.ops import unary_union


def poly_area(x: Union[np.ndarray, Any], y: Union[np.ndarray, Any]) -> float:
    """
    Compute the area of a polygon with ordered vertices ``(x, y)`` via shoelace.

    Parameters
    ----------
    x, y : array_like of float, shape (n,)
        Ordered vertex coordinates of the polygon.

    Returns
    -------
    float
        Absolute enclosed polygon area.
    """
    x_arr = np.asarray(x, dtype=float)
    y_arr = np.asarray(y, dtype=float)
    return float(0.5 * np.abs(np.dot(x_arr, np.roll(y_arr, 1)) - np.dot(y_arr, np.roll(x_arr, 1))))


def _extract_boundary_loops_with_polys(
    xy_bnd: np.ndarray, min_loop: int = 10
) -> Tuple[np.ndarray, np.ndarray, List[Any]]:
    """
    Partition unordered boundary coordinates into closed loops and Shapely polygons.

    Chains boundary nodes with shortest-edge Delaunay edges to separate the outer
    perimeter from nested interior islands, flags which loops are islands, and
    returns the reconstructed polygon for each component.

    Parameters
    ----------
    xy_bnd : ndarray of float, shape (nb, 2)
        2D coordinates of boundary nodes.
    min_loop : int, default=10
        Minimum vertices before closing a loop in Pass 1.

    Returns
    -------
    labels : ndarray of int32, shape (nb,)
        Component index per boundary node.
    is_island : ndarray of bool, shape (n_comp,)
        Boolean mask flagging interior island components.
    comp_polys : list of shapely.geometry.Polygon or None
        Reconstructed closed polygon per component (``None`` if degenerate).
    """
    # 1. Build sorted Delaunay candidate edges and initialize union-find state
    n = len(xy_bnd)
    if n < 3:
        return np.zeros(n, dtype=np.int32), np.zeros(1, dtype=bool), [None]

    try:
        bs = Delaunay(xy_bnd).simplices
        raw = np.unique(
            np.sort(np.vstack([bs[:, [0, 1]], bs[:, [1, 2]], bs[:, [2, 0]]]), axis=1), axis=0
        )
    except Exception:
        return np.zeros(n, dtype=np.int32), np.zeros(1, dtype=bool), [None]

    lens = np.hypot(
        xy_bnd[raw[:, 0], 0] - xy_bnd[raw[:, 1], 0],
        xy_bnd[raw[:, 0], 1] - xy_bnd[raw[:, 1], 1],
    )
    raw = raw[np.argsort(lens)]
    deg = np.zeros(n, dtype=np.int32)
    parent = np.arange(n, dtype=np.int32)
    comp_sz = np.ones(n, dtype=np.int32)
    adj: Dict[int, List[int]] = defaultdict(list)

    def _find(a: int) -> int:
        """
        Return the union-find root representative of boundary vertex ``a``.

        Parameters
        ----------
        a : int
            Boundary vertex index.

        Returns
        -------
        int
            Root representative index of the component containing ``a``.
        """
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = int(parent[a])
        return a

    def _add(u: int, v: int, ru: int, rv: int) -> None:
        """
        Insert boundary edge ``(u, v)`` and merge their union-find components.

        Parameters
        ----------
        u, v : int
            Endpoint vertex indices of the boundary edge.
        ru, rv : int
            Current union-find root indices for ``u`` and ``v``.
        """
        deg[u] += 1
        deg[v] += 1
        adj[u].append(v)
        adj[v].append(u)
        if ru != rv:
            if comp_sz[ru] < comp_sz[rv]:
                ru, rv = rv, ru
            parent[rv] = ru
            comp_sz[ru] += comp_sz[rv]

    # 2. Chain boundary edges in two passes to close outer loops and smaller islands
    for row_e in raw:
        u, v = int(row_e[0]), int(row_e[1])
        if deg[u] >= 2 or deg[v] >= 2:
            continue
        ru, rv = _find(u), _find(v)
        if ru == rv and comp_sz[ru] < min_loop:
            continue
        _add(u, v, ru, rv)

    for row_e in raw:
        u, v = int(row_e[0]), int(row_e[1])
        if deg[u] >= 2 or deg[v] >= 2:
            continue
        ru, rv = _find(u), _find(v)
        if ru == rv and comp_sz[ru] >= 3:
            _add(u, v, ru, rv)

    # 3. Trace ordered polygon rings per connected component
    visited = np.zeros(n, dtype=bool)
    labels = np.full(n, -1, dtype=np.int32)
    comp_polys: List[Any] = []
    cid = 0

    for start in range(n):
        if visited[start]:
            continue
        stack = [start]
        comp_nodes = []
        visited[start] = True
        while stack:
            cur = stack.pop()
            comp_nodes.append(cur)
            for nb_v in adj[cur]:
                if not visited[nb_v]:
                    visited[nb_v] = True
                    stack.append(nb_v)
        labels[comp_nodes] = cid

        endpoints = [u for u in comp_nodes if deg[u] == 1]
        walk_start = endpoints[0] if endpoints else comp_nodes[0]
        ring = []
        seen = set()
        cur, prev = walk_start, -1
        while cur not in seen:
            seen.add(cur)
            ring.append(xy_bnd[cur])
            nxts = [nb_v for nb_v in adj[cur] if nb_v != prev]
            if not nxts:
                break
            prev, cur = cur, nxts[0]

        poly = Polygon(ring).buffer(0) if len(ring) >= 3 else None
        if poly is not None and (poly.is_empty or poly.area <= 0.0):
            poly = None
        comp_polys.append(poly)
        cid += 1

    # 4. Identify interior islands contained inside a larger loop polygon
    is_island = np.zeros(cid, dtype=bool)
    for i, pi in enumerate(comp_polys):
        if pi is None:
            continue
        rep = pi.representative_point()
        for j, pj in enumerate(comp_polys):
            if i != j and pj is not None and pj.area > pi.area and pj.contains(rep):
                is_island[i] = True
                break

    return labels, is_island, comp_polys


def _extract_boundary_loops(
    xy_bnd: np.ndarray, min_loop: int = 10
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Partition unordered boundary coordinates into closed loops and island flags.
    """
    labels, is_island, _ = _extract_boundary_loops_with_polys(xy_bnd, min_loop=min_loop)
    return labels, is_island


def get_valid_triangulation(
    p: Union[np.ndarray, Any], nom: Optional[str] = None
) -> Optional[Union[np.ndarray, Any]]:
    """
    Build a boundary-aware Delaunay triangulation preserving holes and islands.

    Filters out exterior triangles spanning concave bays or interior islands,
    and optionally caches the simplex table to ``*_triangulation.csv``.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud coordinates and boundary flags.
    nom : str, optional
        Optional path used to locate or cache ``*_triangulation.csv``.

    Returns
    -------
    ndarray of int32, shape (n_triangles, 3), or None
        Valid triangle vertex indices, or ``None`` if triangulation fails.
    """
    # 1. Variable initialization
    cache_path = None

    # 2. Cache parsing
    if nom:
        parts = nom.split(os.sep)
        dataset = None
        scale = None
        workspace_root = None

        if len(parts) >= 4:
            scale = parts[-2]
            dataset = parts[-3]

            temp = nom

            for _ in range(10):
                temp = os.path.dirname(temp)

                if os.path.exists(os.path.join(temp, "Data")):
                    workspace_root = temp
                    break

        if workspace_root and dataset and scale:
            cloud_file = f"{dataset}_cloud.csv"
            cloud_path = os.path.join(workspace_root, "Data", dataset, scale, cloud_file)

            if not os.path.exists(cloud_path):
                lake_scale_dir = os.path.join(workspace_root, "Data", dataset, scale)

                if os.path.exists(lake_scale_dir):

                    for f in os.listdir(lake_scale_dir):

                        if (
                            f.endswith(".csv")
                            and "_neighbors" not in f
                            and "_triangulation" not in f
                        ):
                            cloud_path = os.path.join(lake_scale_dir, f)
                            break

            if cloud_path and os.path.exists(cloud_path):
                cache_path = cloud_path.replace(".csv", "_triangulation.csv")

        # 3. Cache loading
        if cache_path and os.path.exists(cache_path):
            try:
                triangles = np.loadtxt(cache_path, dtype=np.int32, delimiter=",")

                if triangles.ndim == 1:
                    triangles = triangles.reshape(1, -1)

                return triangles

            except Exception:
                pass

    # 4. Coordinates extraction
    p_arr = np.asarray(p, dtype=float)
    if p_arr.ndim != 2 or p_arr.shape[0] < 3 or p_arr.shape[1] < 2:
        return None
    xy = p_arr[:, :2]
    global_triangles_arr = np.empty((0, 3), dtype=np.int32)

    # 5. Boundary-aware Delaunay triangulation preserving holes, islands, and bays
    try:
        tri = Delaunay(xy)
        simplices = tri.simplices
        pts = xy[simplices]
        l1 = np.hypot(pts[:, 0, 0] - pts[:, 1, 0], pts[:, 0, 1] - pts[:, 1, 1])
        l2 = np.hypot(pts[:, 1, 0] - pts[:, 2, 0], pts[:, 1, 1] - pts[:, 2, 1])
        l3 = np.hypot(pts[:, 2, 0] - pts[:, 0, 0], pts[:, 2, 1] - pts[:, 0, 1])
        max_e = np.maximum(np.maximum(l1, l2), l3)
        tree = cKDTree(xy)

        has_flags = (
            (p_arr.shape[1] >= 3)
            and bool(np.any(p_arr[:, 2] == 0))
            and bool(np.any(p_arr[:, 2] != 0))
        )
        if has_flags:
            int_mask = p_arr[:, 2] == 0
            d_int = tree.query(xy[int_mask], k=2)[0][:, 1]
            h_int = float(np.median(d_int))
            k_loc = min(4, len(xy))
            v_hloc = tree.query(xy, k=k_loc)[0][:, -1]
            tri_h = np.max(np.where(int_mask[simplices], v_hloc[simplices], 0.0), axis=1)

            # Triangles touching >=1 interior node avoid spanning islands or exterior bays
            has_int = int_mask[simplices].any(axis=1)
            valid_mask = has_int & (max_e < np.maximum(2.5 * h_int, 2.2 * tri_h))

            # Recover narrow water channels between distinct boundary loops
            bnd_idx = np.where(~int_mask)[0]
            b_labels, is_isl, comp_polys = _extract_boundary_loops_with_polys(xy[bnd_idx])
            if np.any(is_isl):
                g_comp = np.full(len(xy), -1, dtype=np.int32)
                g_comp[bnd_idx] = b_labels
                c_tri = g_comp[simplices]
                diff_comp = (~has_int) & (
                    (c_tri[:, 0] != c_tri[:, 1]) | (c_tri[:, 1] != c_tri[:, 2])
                )
                touches_island = np.zeros(len(simplices), dtype=bool)
                for k in range(3):
                    ck = c_tri[:, k]
                    m_k = ck >= 0
                    touches_island[m_k] |= is_isl[ck[m_k]]
                valid_mask |= diff_comp & touches_island & (max_e < 2.5 * h_int)

            # Recover convex outer corner cells (2 hull edges, 1 edge bordering interior)
            nb = tri.neighbors
            n_hull_edges = (nb == -1).sum(axis=1)
            adj_valid = np.zeros(len(simplices), dtype=bool)
            for k in range(3):
                nk = nb[:, k]
                ok_nb = nk >= 0
                adj_valid[ok_nb] |= valid_mask[nk[ok_nb]]
            valid_mask |= (~valid_mask) & (n_hull_edges == 2) & adj_valid & (max_e < 2.2 * h_int)

            # Reject exterior triangles spanning concave notches or islands using
            # reconstructed boundary polygons when they cover >= 90% of interior nodes.
            outer_polys = [
                poly for cid, poly in enumerate(comp_polys) if poly is not None and not is_isl[cid]
            ]
            if outer_polys and np.any(valid_mask):
                island_polys = [
                    poly for cid, poly in enumerate(comp_polys) if poly is not None and is_isl[cid]
                ]
                domain_poly = unary_union(outer_polys)
                if island_polys:
                    domain_poly = domain_poly.difference(unary_union(island_polys))
                domain_poly = domain_poly.buffer(0)
                if (not domain_poly.is_empty) and domain_poly.area > 0.0:
                    in_cov = float(
                        np.mean(
                            shapely.contains_xy(domain_poly, xy[int_mask, 0], xy[int_mask, 1])
                        )
                    )
                    if in_cov >= 0.90:
                        cand_idx = np.where(valid_mask)[0]
                        centroids = pts[cand_idx].mean(axis=1)
                        inside_c = shapely.contains_xy(
                            domain_poly, centroids[:, 0], centroids[:, 1]
                        )
                        valid_mask[cand_idx[~inside_c]] = False
        else:
            d1 = tree.query(xy, k=2)[0][:, 1]
            h_med = float(np.median(d1))
            valid_mask = max_e < (2.2 * h_med)

        global_triangles_arr = simplices[valid_mask].astype(np.int32)
    except Exception:
        pass

    # 6. Return and cache saving
    if len(global_triangles_arr) > 0:
        if cache_path:
            try:
                np.savetxt(cache_path, global_triangles_arr, delimiter=",", fmt="%d")
            except Exception:
                pass

        return global_triangles_arr

    return None


def get_aspect_and_bounds(
    p: Union[np.ndarray, Any],
) -> Tuple[Tuple[float, float, float], List[float], List[float]]:
    """
    Compute physical aspect proportions and XY bounding box of a point cloud.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud coordinates and boundary flags.

    Returns
    -------
    box_aspect : tuple of (float, float, float)
        3D axis aspect tuple ``(x_range, y_range, z_scale)``.
    x_bounds : list of float
        Two-element list ``[x_min, x_max]``.
    y_bounds : list of float
        Two-element list ``[y_min, y_max]``.
    """
    # Compute XY coordinate spans and proportional 3D axis aspect ratios
    x_min, x_max = p[:, 0].min(), p[:, 0].max()
    y_min, y_max = p[:, 1].min(), p[:, 1].max()
    x_range, y_range = x_max - x_min, y_max - y_min
    max_range = max(x_range, y_range) if max(x_range, y_range) > 0 else 1.0
    box_aspect = (x_range, y_range, 0.4 * max_range)

    return box_aspect, [x_min, x_max], [y_min, y_max]
