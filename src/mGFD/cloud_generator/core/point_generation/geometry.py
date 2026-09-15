"""
CloudGenerator.core.point_generation.geometry — Geometry Utilities

Overview:
    This module provides fast geometric operations for the point generation,
    specifically a fast point-in-polygon checker.

Public API:
    extract_poly_contours       Extract exterior and interior hole contours into flattened CSR arrays.
    point_in_polygon            Check if point is strictly inside polygon domain.
    create_fast_polygon_checker Create fast point-in-polygon checker supporting holes and multipolygons.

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
    March, 2026.
Last Modification:
    September, 2026.
"""

## Library importation.
import numpy as np                                                                                                                      # Core numerical operations.
import shapely                                                                                                                          # Vectorized geometric checks.

from typing import Callable, Tuple, Any                                                                                                 # Type hinting.
from shapely.geometry import Polygon, MultiPolygon                                                                                      # Geometric objects and operations.

def extract_poly_contours(geometry: Any) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:                                      # Extract contours for JIT routines.
    """
    extract_poly_contours
    Decompose a Shapely Polygon or MultiPolygon into flattened exterior and hole coordinate arrays with CSR-like offsets.
    
    Input:
        geometry        Polygon or MultiPolygon     Target geometric object to decompose.
        
    Output:
        flat_ext        n x 2 ndarray               Flattened coordinates of all exterior boundaries.
        ext_offsets     e ndarray                   CSR offsets defining each exterior slice in flat_ext.
        flat_holes      m x 2 ndarray               Flattened coordinates of all hole boundaries.
        hole_offsets    k ndarray                   CSR offsets defining each hole slice in flat_holes.
    """
    if isinstance(geometry, Polygon):                                                                                                   # Single polygon geometry.
        ext_list  = [np.array(geometry.exterior.coords, dtype=np.float64)]                                                              # Extract single exterior contour.
        hole_list = [np.array(interior.coords, dtype=np.float64) for interior in geometry.interiors]                                    # Extract all hole contours.
    elif isinstance(geometry, MultiPolygon):                                                                                            # Multiple polygon collection.
        ext_list  = [np.array(p.exterior.coords, dtype=np.float64) for p in geometry.geoms]                                             # Extract each exterior contour.
        hole_list = [np.array(interior.coords, dtype=np.float64) for p in geometry.geoms for interior in p.interiors]                   # Extract all hole contours across parts.
    elif hasattr(geometry, 'exterior'):                                                                                                 # Polygon-like duck typing.
        ext_list  = [np.array(geometry.exterior.coords, dtype=np.float64)]                                                              # Extract exterior coordinates.
        hole_list = [np.array(interior.coords, dtype=np.float64) for interior in geometry.interiors] if hasattr(geometry, 'interiors') else [] # Extract holes if present.
    elif hasattr(geometry, 'geoms'):                                                                                                    # Collection duck typing.
        ext_list  = [np.array(p.exterior.coords, dtype=np.float64) for p in geometry.geoms if hasattr(p, 'exterior')]                   # Extract exteriors from collection.
        hole_list = [np.array(interior.coords, dtype=np.float64) for p in geometry.geoms if hasattr(p, 'interiors') for interior in p.interiors] # Extract all interior holes.
    else:                                                                                                                               # Array or raw coordinate list fallback.
        ext_list  = [np.array(geometry, dtype=np.float64)]                                                                              # Wrap raw coordinates as single exterior.
        hole_list = []                                                                                                                  # No holes in raw coordinate list.
        
    flat_ext    = np.vstack(ext_list) if len(ext_list) > 0 else np.empty((0, 2), dtype=np.float64)                                      # Concatenate exterior vertices.
    ext_offsets = np.zeros(len(ext_list) + 1, dtype=np.int32)                                                                           # Allocate exterior offsets array.
    if len(ext_list) > 0:                                                                                                               # If exterior contours exist.
        ext_offsets[1:] = np.cumsum([len(e) for e in ext_list])                                                                         # Compute cumulative slice offsets.
        
    if len(hole_list) > 0:                                                                                                              # If hole contours exist.
        flat_holes   = np.vstack(hole_list)                                                                                             # Concatenate hole vertices.
        hole_offsets = np.zeros(len(hole_list) + 1, dtype=np.int32)                                                                     # Allocate hole offsets array.
        hole_offsets[1:] = np.cumsum([len(h) for h in hole_list])                                                                       # Compute cumulative slice offsets.
    else:                                                                                                                               # When no holes are present.
        flat_holes   = np.empty((0, 2), dtype=np.float64)                                                                               # Allocate empty hole coordinates array.
        hole_offsets = np.zeros(1, dtype=np.int32)                                                                                      # Offsets array indicating zero holes.
        
    return flat_ext, ext_offsets, flat_holes, hole_offsets                                                                              # Return compiled CSR coordinate arrays.

def point_in_polygon(x: float, y: float, geometry: Any) -> bool:                                                                        # Point-in-polygon containment check.
    """
    point_in_polygon
    Evaluates whether an (x, y) coordinate is strictly inside the domain (inside exterior and outside all holes).
    
    Input:
        x               float           X coordinate of the test point.
        y               float           Y coordinate of the test point.
        geometry        Any             Shapely Polygon or MultiPolygon.
        
    Output:
        is_inside       bool            True if strictly inside, False otherwise.
    """
    try:                                                                                                                                # Try fast vectorized check.
        return bool(shapely.contains_xy(geometry, x, y))                                                                                # Return exact GEOS containment boolean.
    except Exception:                                                                                                                   # Fallback on failure.
        flat_ext, ext_offsets, flat_holes, hole_offsets = extract_poly_contours(geometry)                                               # Extract CSR coordinate structures.
        from mGFD.cloud_generator.core.point_generation.jit_geometry import _is_point_in_multipoly_with_holes_jit                       # Import JIT multi-contour checker.
        return bool(_is_point_in_multipoly_with_holes_jit(x, y, flat_ext, ext_offsets, flat_holes, hole_offsets))                       # Fallback to JIT ray casting.

def create_fast_polygon_checker(polygon: Any) -> Callable:                                                                              # Fast point-in-polygon checker generator.
    """
    create_fast_polygon_checker
    Returns a fast point-in-polygon checker function supporting holes and multipolygons.
    
    Input:
        polygon         Polygon or MultiPolygon     Shapely geometry.
    
    Output:
        contains        Callable                    Checker function (x, y) -> bool.
    """
    try:                                                                                                                                # Test shapely.contains_xy availability.
        test_val = shapely.contains_xy(polygon, 0.0, 0.0)                                                                               # Probe GEOS functionality.
        
        def contains_shapely(x: float, y: float) -> bool:                                                                               # Vectorized GEOS checker closure.
            return bool(shapely.contains_xy(polygon, x, y))                                                                             # Return strict containment.
            
        return contains_shapely                                                                                                         # Return GEOS checker.
        
    except Exception:                                                                                                                   # Fallback if GEOS fails.
        flat_ext, ext_offsets, flat_holes, hole_offsets = extract_poly_contours(polygon)                                                # Extract CSR coordinate structures.
        from mGFD.cloud_generator.core.point_generation.jit_geometry import _is_point_in_multipoly_with_holes_jit                       # Import JIT multi-contour checker.
        
        def contains_jit(x: float, y: float) -> bool:                                                                                   # Numba JIT ray-casting closure.
            return bool(_is_point_in_multipoly_with_holes_jit(x, y, flat_ext, ext_offsets, flat_holes, hole_offsets))                   # Execute JIT ray-casting test.
            
        return contains_jit                                                                                                             # Return JIT checker.
