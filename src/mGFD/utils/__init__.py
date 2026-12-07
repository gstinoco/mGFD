"""
mGFD.utils - Geometric Utilities and Data Adapters

Overview:
    Provides general-purpose geometry utilities (polygon area, Delaunay triangulation
    filtering, bounding-box aspect calculation) alongside optional pandas/xarray adapters.

Public API:
    poly_area                   Compute polygon area via the shoelace formula.
    get_valid_triangulation     Compute an edge-filtered Delaunay triangulation.
    get_aspect_and_bounds       Compute isometric 3D box aspect ratio and bounds.
    extract_cloud               Extract (m, 3) float64 ndarray from NumPy, pandas, or xarray.
    repack_solution             Attach a computed solution back onto its original container.
    solution_to_dataframe       Convert (p, u_ap) into a pandas DataFrame.
    solution_to_xarray          Convert (p, u_ap) into an xarray Dataset.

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

from mGFD.utils.adapters import (                                                                                                       # Soft-dependency data adapters.
    extract_cloud,                                                                                                                      # Multi-container cloud extractor.
    repack_solution,                                                                                                                    # Solution repacker.
    solution_to_dataframe,                                                                                                              # pandas DataFrame exporter.
    solution_to_xarray,                                                                                                                 # xarray Dataset exporter.
)                                                                                                                                       # End adapter imports.
from mGFD.utils.core_utils import get_aspect_and_bounds, get_valid_triangulation, poly_area                                             # Geometry and plotting helpers.

__all__ = [                                                                                                                             # Public utility symbols.
    "poly_area",                                                                                                                        # Shoelace polygon area.
    "get_valid_triangulation",                                                                                                          # Edge-filtered triangulation.
    "get_aspect_and_bounds",                                                                                                            # Isometric plotting bounds.
    "extract_cloud",                                                                                                                    # Multi-container cloud extractor.
    "repack_solution",                                                                                                                  # Solution repacker.
    "solution_to_dataframe",                                                                                                            # pandas DataFrame exporter.
    "solution_to_xarray",                                                                                                               # xarray Dataset exporter.
]                                                                                                                                       # End public exports.
