"""
CloudGenerator.core.point_generation.jit_geometry — Numba JIT Geometric Helpers

Overview:
    This module provides highly optimized, Numba JIT-compiled geometric algorithms.
    It includes a ray-casting point-in-polygon checker, bypassing Python overhead
    and the inability to compile external libraries like Shapely or matplotlib.path
    directly inside Numba routines.

Public API:
    _is_point_in_polygon_jit                    Numba JIT point-in-polygon checker for single contour.
    _is_point_in_polygon_with_holes_jit         Numba JIT point-in-polygon checker with hole contours.
    _is_point_in_multipoly_with_holes_jit       Numba JIT point-in-polygon checker for multipolygons with holes.

Credits:
    All the codes presented below were developed by:
        Dr. Gerardo Tinoco-Guerrero
        Dr. Francisco Javier Domínguez-Mota
        Dr. José Alberto Guzmán-Torres
        Universidad Michoacana de San Nicolás de Hidalgo
        gerardo.tinoco@umich.mx
    
    With the funding of:
        Secretary of Science, Humanities, Technology and Innovation, SECIHTI.
        Coordination of Scientific Research, CIC-UMSNH.
        Aula CIMNE-Morelia.
        SIIIA-MATH: Soluciones de Ingeniería.

Date:
    March, 2026.
Last Modification:
    September, 2026.
"""

## Library importation.
import numpy as np                                                                                                                      # Core numerical operations.
import numba as nb                                                                                                                      # JIT compilation.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Decorator for JIT compilation.
def _is_point_in_polygon_jit(px: float, py: float, poly: np.ndarray) -> bool:                                                           # JIT point-in-polygon ray-casting test.
    """
    _is_point_in_polygon_jit
    Numba JIT-compiled ray-casting algorithm to determine if a point is inside a polygon.
    
    Input:
        px          float           X coordinate of the point.
        py          float           Y coordinate of the point.
        poly        n x 2 ndarray   Coordinates defining the polygon boundary.
        
    Output:
        inside      bool            True if the point is strictly inside, False otherwise.
    """
    inside = False                                                                                                                      # Initialize inclusion flag.
    n      = poly.shape[0]                                                                                                              # Number of vertices.
    j      = n - 1                                                                                                                      # Start with the last vertex.

    for i in range(n):                                                                                                                  # Loop over all polygon edges.
        xi, yi = poly[i, 0], poly[i, 1]                                                                                                 # Current vertex.
        xj, yj = poly[j, 0], poly[j, 1]                                                                                                 # Previous vertex.

        intersect = ((yi > py) != (yj > py)) and (px < (xj - xi) * (py - yi) / (yj - yi) + xi)                                          # Ray-casting condition.
        if intersect:                                                                                                                   # If the ray crosses the edge.
            inside = not inside                                                                                                         # Toggle the inside flag.

        j = i                                                                                                                           # Move to the next edge.

    return inside                                                                                                                       # Return final classification.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Decorator for JIT compilation.
def _is_point_in_polygon_with_holes_jit(px: float, py: float, ext_poly: np.ndarray,                                                     # Ray-casting test with holes.
                                        flat_holes: np.ndarray, hole_offsets: np.ndarray) -> bool:                                      # Multiple closed contours test.
    """
    _is_point_in_polygon_with_holes_jit
    Numba JIT-compiled ray-casting test that ensures a point is inside the exterior contour and strictly outside all hole contours.
    
    Input:
        px              float           X coordinate of the test point.
        py              float           Y coordinate of the test point.
        ext_poly        n x 2 ndarray   Coordinates defining the exterior boundary contour.
        flat_holes      m x 2 ndarray   Flattened coordinates of all interior hole contours.
        hole_offsets    k ndarray       Offsets defining the slice of each hole in flat_holes.
        
    Output:
        inside          bool            True if inside exterior and outside all holes, False otherwise.
    """
    if not _is_point_in_polygon_jit(px, py, ext_poly):                                                                                  # Check exterior contour inclusion.
        return False                                                                                                                    # Discard if outside exterior.
        
    num_holes = len(hole_offsets) - 1                                                                                                   # Determine number of hole contours.
    for h in range(num_holes):                                                                                                          # Iterate over all hole contours.
        start = hole_offsets[h]                                                                                                         # Start index of current hole slice.
        end   = hole_offsets[h + 1]                                                                                                     # End index of current hole slice.
        if _is_point_in_polygon_jit(px, py, flat_holes[start:end]):                                                                     # Test if point falls inside hole.
            return False                                                                                                                # Discard point if inside any hole.
            
    return True                                                                                                                         # Return True if inside exterior and no holes.

@nb.njit(cache=True, fastmath=True)                                                                                                     # Decorator for JIT compilation.
def _is_point_in_multipoly_with_holes_jit(px: float, py: float,                                                                         # Multi-polygon test with holes.
                                          flat_ext: np.ndarray, ext_offsets: np.ndarray,                                                # Flattened exterior contours.
                                          flat_holes: np.ndarray, hole_offsets: np.ndarray) -> bool:                                    # Flattened hole contours.
    """
    _is_point_in_multipoly_with_holes_jit
    Numba JIT-compiled test for multipolygon domains with multiple closed exterior and interior contours.
    
    Input:
        px              float           X coordinate of the test point.
        py              float           Y coordinate of the test point.
        flat_ext        n x 2 ndarray   Flattened coordinates of all exterior boundaries.
        ext_offsets     e ndarray       Offsets defining the slice of each exterior in flat_ext.
        flat_holes      m x 2 ndarray   Flattened coordinates of all hole boundaries.
        hole_offsets    k ndarray       Offsets defining the slice of each hole in flat_holes.
        
    Output:
        inside          bool            True if inside any exterior and outside all holes, False otherwise.
    """
    in_any_ext = False                                                                                                                  # Initialize exterior inclusion flag.
    num_ext    = len(ext_offsets) - 1                                                                                                   # Determine number of exterior polygons.
    
    for e in range(num_ext):                                                                                                            # Iterate over exterior boundaries.
        start = ext_offsets[e]                                                                                                          # Start index of current exterior.
        end   = ext_offsets[e + 1]                                                                                                      # End index of current exterior.
        if _is_point_in_polygon_jit(px, py, flat_ext[start:end]):                                                                       # Test inclusion in exterior component.
            in_any_ext = True                                                                                                           # Mark as inside an exterior component.
            break                                                                                                                       # Stop checking further exteriors.
            
    if not in_any_ext:                                                                                                                  # If outside all exterior components.
        return False                                                                                                                    # Point is outside the domain.
        
    num_holes = len(hole_offsets) - 1                                                                                                   # Determine number of hole contours.
    for h in range(num_holes):                                                                                                          # Iterate over all hole contours.
        start = hole_offsets[h]                                                                                                         # Start index of current hole slice.
        end   = hole_offsets[h + 1]                                                                                                     # End index of current hole slice.
        if _is_point_in_polygon_jit(px, py, flat_holes[start:end]):                                                                     # Test if point falls inside hole.
            return False                                                                                                                # Discard point if inside any hole.
            
    return True                                                                                                                         # Valid inside multipolygon domain.
