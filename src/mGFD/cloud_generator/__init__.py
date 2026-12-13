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

from mGFD.cloud_generator.boundary import extract_preserved_boundary, generate_boundary_points
from mGFD.cloud_generator.generator import generate_cloud_natural, generate_cloud_regular
from mGFD.cloud_generator.geometry import calculate_cloud_size
from mGFD.cloud_generator.reduction import reduce_points_by_region
from mGFD.cloud_generator.visualization import create_visualization

__all__ = [
    "generate_cloud_natural",
    "generate_cloud_regular",
    "reduce_points_by_region",
    "create_visualization",
    "calculate_cloud_size",
    "generate_boundary_points",
    "extract_preserved_boundary",
]
