"""
Utils - General utility functions for mGFD
    
Overview:
    This module provides generic helper functions for point cloud processing,
    geometry analysis, and general utilities used across the mGFD codebase.
    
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
    August, 2026.
Last Modification:
    August, 2026.
"""

## Library importation.
from collections import defaultdict                                                                                                     # Adjacency list container.
import os                                                                                                                               # OS interfaces for file/directory paths.
import numpy as np                                                                                                                      # Core numerical operations.

from scipy.spatial import Delaunay, cKDTree                                                                                             # Delaunay triangulation and KD-tree.
from shapely.geometry import Polygon                                                                                                    # Boundary loop nesting test.
from typing import Dict, Optional, Tuple, List, Any, Union                                                                              # Type hinting.

def poly_area(x: Union[np.ndarray, Any], y: Union[np.ndarray, Any]) -> float:                                                           # Shoelace polygon area calculation.
    """
    poly_area
    Compute the area of a polygon defined by its ordered vertices (x, y).
    
    This function uses the shoelace formula and returns the absolute area.
    
    Input:
        x           (n,)            ndarray         x-coordinates of polygon vertices.
        y           (n,)            ndarray         y-coordinates of polygon vertices.
    
    Output:
        area                        float           Area of the polygon.
    
    Notes:
        The vertices must be ordered along the polygon boundary (clockwise or counterclockwise).
        If the polygon is self-intersecting or the vertex order is arbitrary, the result may be incorrect.
    """
    # 1. Area computation
    x    = np.asarray(x, dtype = float)                                                                                                 # Normalize x to ndarray.
    y    = np.asarray(y, dtype = float)                                                                                                 # Normalize y to ndarray.
    area = 0.5 * np.abs(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1)))                                                            # Shoelace formula (absolute area).
    
    return float(area)                                                                                                                  # Return scalar area.


def _extract_boundary_loops(xy_bnd: np.ndarray, min_loop: int = 10) -> Tuple[np.ndarray, np.ndarray]:                                   # Reconstruct closed boundary loops.
    """
    _extract_boundary_loops
    Partition unordered boundary coordinates into closed 2-regular loops (outer perimeter and interior
    islands) using shortest-edge Delaunay chaining, and identify which loops are nested interior islands.

    Input:
        xy_bnd      (nb, 2)         ndarray         2D coordinates of boundary nodes.
        min_loop                    int             Minimum vertices before closing a loop in Pass 1.

    Output:
        labels      (nb,)           ndarray         Component index per boundary node.
        is_island   (n_comp,)       ndarray         Boolean mask flagging interior island components.
    """
    n = len(xy_bnd)                                                                                                                     # Number of boundary nodes.
    if n < 3:                                                                                                                           # Guard degenerate boundary set.
        return np.zeros(n, dtype=np.int32), np.zeros(1, dtype=bool)                                                                     # Single trivial component.

    try:                                                                                                                                # Build Delaunay candidate edges.
        bs  = Delaunay(xy_bnd).simplices                                                                                                # Boundary-only Delaunay simplices.
        raw = np.unique(np.sort(np.vstack([bs[:, [0, 1]], bs[:, [1, 2]], bs[:, [2, 0]]]), axis=1), axis=0)                              # Unique undirected edges.
    except Exception:                                                                                                                   # Collinear or degenerate boundary.
        return np.zeros(n, dtype=np.int32), np.zeros(1, dtype=bool)                                                                     # Fallback single component.

    lens    = np.hypot(xy_bnd[raw[:, 0], 0] - xy_bnd[raw[:, 1], 0], xy_bnd[raw[:, 0], 1] - xy_bnd[raw[:, 1], 1])                        # Edge Euclidean lengths.
    raw     = raw[np.argsort(lens)]                                                                                                     # Process shortest edges first.
    deg     = np.zeros(n, dtype=np.int32)                                                                                               # Current vertex degree (max 2).
    parent  = np.arange(n, dtype=np.int32)                                                                                              # Union-Find parent array.
    comp_sz = np.ones(n, dtype=np.int32)                                                                                                # Component sizes.
    adj: Dict[int, List[int]] = defaultdict(list)                                                                                       # 2-regular loop adjacency.

    def _find(a: int) -> int:                                                                                                           # Path-compressed Union-Find root.
        while parent[a] != a:                                                                                                           # Chase root pointer.
            parent[a] = parent[parent[a]]                                                                                               # Path halving.
            a         = int(parent[a])                                                                                                  # Step upward.
        return a                                                                                                                        # Return component root.

    def _add(u: int, v: int, ru: int, rv: int) -> None:                                                                                 # Insert undirected loop edge.
        deg[u] += 1                                                                                                                     # Increment u degree.
        deg[v] += 1                                                                                                                     # Increment v degree.
        adj[u].append(v)                                                                                                                # Add v to u neighbors.
        adj[v].append(u)                                                                                                                # Add u to v neighbors.
        if ru != rv:                                                                                                                    # Merge distinct chains.
            if comp_sz[ru] < comp_sz[rv]:                                                                                               # Union by size.
                ru, rv = rv, ru                                                                                                         # Swap so ru is larger.
            parent[rv]   = ru                                                                                                           # Attach smaller tree.
            comp_sz[ru] += comp_sz[rv]                                                                                                  # Update merged size.

    # Pass 1: grow boundary chains and close genuine loops (>= min_loop vertices)
    for row_e in raw:                                                                                                                   # Iterate shortest candidate edges.
        u, v = int(row_e[0]), int(row_e[1])                                                                                             # Edge endpoints.
        if deg[u] >= 2 or deg[v] >= 2:                                                                                                  # Enforce degree <= 2.
            continue                                                                                                                    # Skip saturated vertex.
        ru, rv = _find(u), _find(v)                                                                                                     # Current component roots.
        if ru == rv and comp_sz[ru] < min_loop:                                                                                         # Defer tiny corner shortcuts.
            continue                                                                                                                    # Wait for longer chain growth.
        _add(u, v, ru, rv)                                                                                                              # Accept shoreline segment.

    # Pass 2: close any smaller genuine closed islands (>= 3 vertices) without merging distinct rings
    for row_e in raw:                                                                                                                   # Second pass over candidate edges.
        u, v = int(row_e[0]), int(row_e[1])                                                                                             # Edge endpoints.
        if deg[u] >= 2 or deg[v] >= 2:                                                                                                  # Enforce degree <= 2.
            continue                                                                                                                    # Skip saturated vertex.
        ru, rv = _find(u), _find(v)                                                                                                     # Current component roots.
        if ru == rv and comp_sz[ru] >= 3:                                                                                               # Close remaining small loop.
            _add(u, v, ru, rv)                                                                                                          # Close island loop cleanly.

    # Trace ordered polygon per connected component
    visited    = np.zeros(n, dtype=bool)                                                                                                # BFS visited flags.
    labels     = np.full(n, -1, dtype=np.int32)                                                                                         # Output component labels.
    comp_polys: List[Any] = []                                                                                                          # Shapely polygon per component.
    cid        = 0                                                                                                                      # Component counter.

    for start in range(n):                                                                                                              # Visit every boundary vertex.
        if visited[start]:                                                                                                              # Skip visited nodes.
            continue                                                                                                                    # Next node.
        stack      = [start]                                                                                                            # Component traversal stack.
        comp_nodes = []                                                                                                                 # Vertices in this component.
        visited[start] = True                                                                                                           # Mark seed visited.
        while stack:                                                                                                                    # Flood connected component.
            cur = stack.pop()                                                                                                           # Pop active node.
            comp_nodes.append(cur)                                                                                                      # Record component node.
            for nb_v in adj[cur]:                                                                                                       # Visit loop neighbors.
                if not visited[nb_v]:                                                                                                   # Unvisited neighbor.
                    visited[nb_v] = True                                                                                                # Mark visited.
                    stack.append(nb_v)                                                                                                  # Push onto stack.
        labels[comp_nodes] = cid                                                                                                        # Assign component ID.

        endpoints  = [u for u in comp_nodes if deg[u] == 1]                                                                             # Open chain endpoints if any.
        walk_start = endpoints[0] if endpoints else comp_nodes[0]                                                                       # Start vertex for ring trace.
        ring       = []                                                                                                                 # Ordered ring coordinates.
        seen       = set()                                                                                                              # Visited vertices along trace.
        cur, prev  = walk_start, -1                                                                                                     # Walk pointers.
        while cur not in seen:                                                                                                          # Trace degree <= 2 loop.
            seen.add(cur)                                                                                                               # Mark traced.
            ring.append(xy_bnd[cur])                                                                                                    # Append 2D vertex.
            nxts = [nb_v for nb_v in adj[cur] if nb_v != prev]                                                                          # Forward step candidates.
            if not nxts:                                                                                                                # Reached chain end.
                break                                                                                                                   # Stop trace.
            prev, cur = cur, nxts[0]                                                                                                    # Advance along curve.

        poly = Polygon(ring).buffer(0) if len(ring) >= 3 else None                                                                      # Build valid Shapely polygon.
        if poly is not None and (poly.is_empty or poly.area <= 0.0):                                                                    # Reject degenerate polygon.
            poly = None                                                                                                                 # Clear invalid polygon.
        comp_polys.append(poly)                                                                                                         # Store polygon for nesting check.
        cid += 1                                                                                                                        # Increment component ID.

    # Flag genuine interior islands: closed loops strictly contained inside a larger loop polygon
    is_island = np.zeros(cid, dtype=bool)                                                                                               # Interior island indicator mask.
    for i, pi in enumerate(comp_polys):                                                                                                 # Test each component polygon.
        if pi is None:                                                                                                                  # Skip non-polygonal fragments.
            continue                                                                                                                    # Next component.
        rep = pi.representative_point()                                                                                                 # Guaranteed interior sample point.
        for j, pj in enumerate(comp_polys):                                                                                             # Check enclosing polygons.
            if i != j and pj is not None and pj.area > pi.area and pj.contains(rep):                                                    # Strictly nested inside outer ring.
                is_island[i] = True                                                                                                     # Mark component as an island.
                break                                                                                                                   # Stop checking enclosing loops.

    return labels, is_island                                                                                                            # Return labels and island flags.


def get_valid_triangulation(p: Union[np.ndarray, Any], nom: Optional[str] = None) -> Optional[Union[np.ndarray, Any]]:                  # Valid boundary-aware triangulation.
    """
    get_valid_triangulation
    Compute a valid triangulation for the point cloud p by filtering out Delaunay
    triangles whose baricenters lie outside the water domain (defined in *_contours.csv).
    
    It processes regions (islands/disconnected bodies) independently to prevent triangles
    from crossing between them and caches the result on disk to skip repeated builds.
    
    Input:
        p           m x 3           ndarray         Array with the coordinates of the nodes and the boundary flag.
        nom                         str             Base filename or path to identify the dataset and scale.
    
    Output:
        global_triangles            ndarray         Array of shape (n_triangles, 3) containing valid Delaunay simplices, or None if failed.
    """
    # 1. Variable initialization
    cache_path = None                                                                                                                   # Initialize cache_path variable.
    
    # 2. Cache parsing
    if nom:                                                                                                                             # Check if a valid filename was provided to attempt caching.
        parts          = nom.split(os.sep)                                                                                              # Split path to parse dataset details.
        dataset        = None                                                                                                           # Initialize dataset variable.
        scale          = None                                                                                                           # Initialize scale variable.
        workspace_root = None                                                                                                           # Initialize workspace root variable.
    
        if len(parts) >= 4:                                                                                                             # Check if path has enough components.
            scale   = parts[-2]                                                                                                         # Extract scale name.
            dataset = parts[-3]                                                                                                         # Extract dataset name.
    
            temp    = nom                                                                                                               # Initialize temp path for workspace search.
            
            for _ in range(10):                                                                                                         # Climb up directory tree.
                temp = os.path.dirname(temp)                                                                                            # Go up one directory level.
                
                if os.path.exists(os.path.join(temp, 'Data')):                                                                          # Check if Data folder exists.
                    workspace_root = temp                                                                                               # Set workspace root.
                    break                                                                                                               # Stop climbing directory tree.
    
        if workspace_root and dataset and scale:                                                                                        # Check if path info was successfully parsed.
            cloud_file = f"{dataset}_cloud.csv"                                                                                         # Format cloud filename.
            cloud_path = os.path.join(workspace_root, 'Data', dataset, scale, cloud_file)                                               # Construct cloud path.
            
            if not os.path.exists(cloud_path):                                                                                          # Check if cloud file exists.
                lake_scale_dir = os.path.join(workspace_root, 'Data', dataset, scale)                                                   # Construct fallback directory.
                
                if os.path.exists(lake_scale_dir):                                                                                      # Check if fallback directory exists.
                    
                    for f in os.listdir(lake_scale_dir):                                                                                # Iterate over fallback directory files.
                        
                        if f.endswith('.csv') and '_neighbors' not in f and '_triangulation' not in f:                                  # Filter valid cloud files.
                            cloud_path = os.path.join(lake_scale_dir, f)                                                                # Construct cloud path.
                            break                                                                                                       # Stop climbing directory tree.
            
            if cloud_path and os.path.exists(cloud_path):                                                                               # Check if valid cloud path was found.
                cache_path = cloud_path.replace('.csv', '_triangulation.csv')                                                           # Set cache path based on cloud path.
    
        # 3. Cache loading
        if cache_path and os.path.exists(cache_path):                                                                                   # Check if cache file exists.
            try:                                                                                                                        # Attempt operation.
                triangles = np.loadtxt(cache_path, dtype = np.int32, delimiter = ',')                                                   # Load triangulation from cache.
                
                if triangles.ndim == 1:                                                                                                 # Check if triangles is 1D.
                    triangles = triangles.reshape(1, -1)                                                                                # Reshape triangles to 2D.
                
                return triangles                                                                                                        # Return cached triangulation.
            
            except Exception:                                                                                                           # Ignore exceptions.
                pass                                                                                                                    # Do nothing.

    # 4. Coordinates extraction
    p_arr                = np.asarray(p, dtype=float)                                                                                   # Normalize point cloud to float ndarray.
    if p_arr.ndim != 2 or p_arr.shape[0] < 3 or p_arr.shape[1] < 2:                                                                     # Guard degenerate clouds.
        return None                                                                                                                     # Cannot form triangles.
    xy                   = p_arr[:, :2]                                                                                                 # 2D coordinate matrix (m, 2).
    global_triangles_arr = np.empty((0, 3), dtype=np.int32)                                                                             # Initialize empty triangles array.

    # 5. Boundary-aware Delaunay triangulation (preserves arbitrary holes, islands, and concave bays)
    try:                                                                                                                                # Guard Delaunay triangulation.
        tri       = Delaunay(xy)                                                                                                        # Compute Delaunay triangulation.
        simplices = tri.simplices                                                                                                       # Extract simplex index array (T, 3).
        pts       = xy[simplices]                                                                                                       # Triangle vertex coordinates (T, 3, 2).
        l1        = np.hypot(pts[:, 0, 0] - pts[:, 1, 0], pts[:, 0, 1] - pts[:, 1, 1])                                                  # Edge 0-1 lengths.
        l2        = np.hypot(pts[:, 1, 0] - pts[:, 2, 0], pts[:, 1, 1] - pts[:, 2, 1])                                                  # Edge 1-2 lengths.
        l3        = np.hypot(pts[:, 2, 0] - pts[:, 0, 0], pts[:, 2, 1] - pts[:, 0, 1])                                                  # Edge 2-0 lengths.
        max_e     = np.maximum(np.maximum(l1, l2), l3)                                                                                  # Longest edge per triangle.
        tree      = cKDTree(xy)                                                                                                         # Spatial index for local spacing.

        has_flags = (p_arr.shape[1] >= 3) and bool(np.any(p_arr[:, 2] == 0)) and bool(np.any(p_arr[:, 2] != 0))                         # Detect interior/boundary flags.
        if has_flags:                                                                                                                   # Flag-aware hole & concavity filter.
            int_mask = (p_arr[:, 2] == 0)                                                                                               # Interior node mask.
            d_int    = tree.query(xy[int_mask], k=2)[0][:, 1]                                                                           # Nearest-neighbor interior spacing.
            h_int    = float(np.median(d_int))                                                                                          # Characteristic interior spacing.
            k_loc    = min(4, len(xy))                                                                                                  # Local spacing stencil size.
            v_hloc   = tree.query(xy, k=k_loc)[0][:, -1]                                                                                # Local spacing per vertex (adaptive-safe).
            tri_h    = np.max(np.where(int_mask[simplices], v_hloc[simplices], 0.0), axis=1)                                            # Local interior scale per triangle.

            # Triangles touching >=1 interior node never span across islands or exterior concave bays
            has_int    = int_mask[simplices].any(axis=1)                                                                                # At least one interior vertex.
            valid_mask = has_int & (max_e < np.maximum(2.5 * h_int, 2.2 * tri_h))                                                       # Local spacing consistency bound.

            # Recover narrow water channels between distinct boundary loops (e.g. closely spaced islands)
            bnd_idx            = np.where(~int_mask)[0]                                                                                 # Global indices of boundary nodes.
            b_labels, is_isl   = _extract_boundary_loops(xy[bnd_idx])                                                                   # Reconstruct outer & island rings.
            if np.any(is_isl):                                                                                                          # Only bridge when islands exist.
                g_comp          = np.full(len(xy), -1, dtype=np.int32)                                                                  # Global vertex -> loop ID map.
                g_comp[bnd_idx] = b_labels                                                                                              # Assign loop IDs to boundary.
                c_tri           = g_comp[simplices]                                                                                     # Loop IDs per triangle vertex.
                diff_comp       = (~has_int) & ((c_tri[:, 0] != c_tri[:, 1]) | (c_tri[:, 1] != c_tri[:, 2]))                            # Spans >=2 distinct boundary rings.
                touches_island  = np.zeros(len(simplices), dtype=bool)                                                                  # Mask touching >=1 island ring.
                for k in range(3):                                                                                                      # Inspect all 3 vertices.
                    ck                   = c_tri[:, k]                                                                                  # Component ID at corner k.
                    m_k                  = ck >= 0                                                                                      # Boundary vertex mask.
                    touches_island[m_k] |= is_isl[ck[m_k]]                                                                              # Propagate island membership.
                valid_mask |= diff_comp & touches_island & (max_e < 2.5 * h_int)                                                        # Keep inter-island water channels.

            # Recover strictly convex outer corner cells (2 convex-hull edges, 1 edge bordering water)
            nb           = tri.neighbors                                                                                                # Delaunay dual adjacency (T, 3).
            n_hull_edges = (nb == -1).sum(axis=1)                                                                                       # Count exterior convex-hull edges.
            adj_valid    = np.zeros(len(simplices), dtype=bool)                                                                         # Adjacency to interior-touching water.
            for k in range(3):                                                                                                          # Check all 3 triangle neighbors.
                nk           = nb[:, k]                                                                                                 # Neighbor simplex indices.
                ok_nb        = nk >= 0                                                                                                  # Non-hull neighbor mask.
                adj_valid[ok_nb] |= valid_mask[nk[ok_nb]]                                                                               # Propagate interior water adjacency.
            valid_mask |= (~valid_mask) & (n_hull_edges == 2) & adj_valid & (max_e < 2.2 * h_int)                                       # Preserve convex outer corners cleanly.
        else:                                                                                                                           # Unflagged 2D point cloud fallback.
            d1         = tree.query(xy, k=2)[0][:, 1]                                                                                   # Nearest-neighbor spacing.
            h_med      = float(np.median(d1))                                                                                           # Median spacing.
            valid_mask = max_e < (2.2 * h_med)                                                                                          # Edge-length concavity filter.

        global_triangles_arr = simplices[valid_mask].astype(np.int32)                                                                   # Keep valid triangles as int32.
    except Exception:                                                                                                                   # Handle degenerate point clouds.
        pass                                                                                                                            # Fall through to None return.

    # 6. Return and cache saving
    if len(global_triangles_arr) > 0:                                                                                                   # Check if any valid triangles were found.
        if cache_path:                                                                                                                  # Check if cache path is defined.
            try:                                                                                                                        # Guard cache write.
                np.savetxt(cache_path, global_triangles_arr, delimiter = ',', fmt = '%d')                                               # Save triangulation to cache.
            except Exception:                                                                                                           # Ignore cache write errors.
                pass                                                                                                                    # Do nothing.

        return global_triangles_arr                                                                                                     # Return computed triangulation.

    return None                                                                                                                         # Return None.


def get_aspect_and_bounds(p: Union[np.ndarray, Any]) -> Tuple[Tuple[float, float, float], List[float], List[float]]:                    # Compute aspect ratio and bounds.
    """
    get_aspect_and_bounds
    Extract physical aspect ratio and bounding box from a point cloud.
    
    This helper is used to determine isometric scaling and layout parameters
    for 3D plotting and geometry processing.
    
    Input:
        p           m x 3           ndarray         Array with the coordinates of the nodes and the boundary flag.
    
    Output:
        box_aspect                  Tuple           Tuple (x_range, y_range, z_scale) representing physical proportions.
        x_bounds                    List            List [x_min, x_max] of global X bounds.
        y_bounds                    List            List [y_min, y_max] of global Y bounds.
    """
    # 1. Variable initialization
    x_min, x_max     = p[:, 0].min(), p[:, 0].max()                                                                                     # Extract global X bounds.
    y_min, y_max     = p[:, 1].min(), p[:, 1].max()                                                                                     # Extract global Y bounds.
    x_range, y_range = x_max - x_min, y_max - y_min                                                                                     # Calculate physical X and Y ranges.
    max_range        = max(x_range, y_range) if max(x_range, y_range) > 0 else 1.0                                                      # Determine maximum range for isometric scaling.
    box_aspect       = (x_range, y_range, 0.4 * max_range)                                                                              # Set 3D box aspect ratio to preserve geometry.
    
    return box_aspect, [x_min, x_max], [y_min, y_max]                                                                                   # Return layout parameters.
