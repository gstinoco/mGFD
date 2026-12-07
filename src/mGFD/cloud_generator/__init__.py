"""
mGFD.cloud_generator - Point Cloud Generation Package for mGFD

Overview:
    Flat, modular package for generating unstructured (Poisson-disk + Lloyd relaxation)
    and structured (regular grid) 2D point clouds from multi-region boundary contours,
    reducing point cloud density, and visualizing generated clouds.

Public API:
    generate_cloud_natural      Generate a natural (Poisson-disk) point cloud.
    generate_cloud_regular      Generate a regular (grid-based) point cloud.
    reduce_points_by_region     Thin region 1 density while preserving subregions.
    create_visualization        Render PNG and SVG figures of a point cloud.
    calculate_cloud_size        Estimate adaptive inter-node spacing from a contour.
    generate_boundary_points    Interpolate perimeter nodes along a contour.
    extract_preserved_boundary  Extract exact input boundary coordinates without resampling.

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
    March, 2026.
Last Modification:
    December, 2026.
"""

from mGFD.cloud_generator.boundary import extract_preserved_boundary, generate_boundary_points                                          # Boundary discretization routines.
from mGFD.cloud_generator.generator import generate_cloud_natural, generate_cloud_regular                                               # High-level generation pipelines.
from mGFD.cloud_generator.geometry import calculate_cloud_size                                                                          # Adaptive spacing helper.
from mGFD.cloud_generator.reduction import reduce_points_by_region                                                                      # Regional point reduction.
from mGFD.cloud_generator.visualization import create_visualization                                                                     # Cloud figure renderer.

__all__ = [                                                                                                                             # Public package symbols.
    "generate_cloud_natural",                                                                                                           # Natural Poisson-disk generator.
    "generate_cloud_regular",                                                                                                           # Regular grid generator.
    "reduce_points_by_region",                                                                                                          # Regional point reduction.
    "create_visualization",                                                                                                             # Point cloud visualization.
    "calculate_cloud_size",                                                                                                             # Adaptive cloud spacing helper.
    "generate_boundary_points",                                                                                                         # Perimeter node interpolation.
    "extract_preserved_boundary",                                                                                                       # Raw boundary extraction.
]                                                                                                                                       # End public exports.
