"""
mGFD.io - Data Ingestion and Export

Overview:
    Handles multi-format point cloud ingestion (CSV, TXT, DAT, NPY, NPZ, VTK/PLY/STL/OBJ,
    JSON/GeoJSON, and optional Parquet/Excel/NetCDF) and solution export (VTK/ParaView,
    NPY, NPZ, CSV, Parquet, NetCDF).

Public API:
    SUPPORTED_CLOUD_FORMATS     Tuple of supported input point cloud extensions.
    load_points                 Load a point cloud from CSV/TXT/DAT into (m, 3) [x, y, flag].
    load_cloud                  Unified multi-format point cloud loader.
    save_solution               Unified multi-format solution saver.
    export_stationary_vtk       Export a stationary solution field to .vtp.
    export_transient_vtk        Export a transient solution history to a .pvd/.vtp series.
    export_vtk                  Unified VTK exporter dispatching stationary or transient output.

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

from mGFD.io.export_vtk import export_stationary_vtk, export_transient_vtk, export_vtk                                                  # VTK/ParaView exporters.
from mGFD.io.io import SUPPORTED_CLOUD_FORMATS, load_cloud, load_points, save_solution                                                  # Multi-format loaders and savers.

__all__ = [                                                                                                                             # Public I/O symbols.
    "SUPPORTED_CLOUD_FORMATS",                                                                                                          # Supported input file extensions.
    "load_points",                                                                                                                      # Text point cloud loader.
    "load_cloud",                                                                                                                       # Unified multi-format cloud loader.
    "save_solution",                                                                                                                    # Unified multi-format saver.
    "export_stationary_vtk",                                                                                                            # Stationary VTK exporter.
    "export_transient_vtk",                                                                                                             # Transient VTK series exporter.
    "export_vtk",                                                                                                                       # Unified VTK exporter.
]                                                                                                                                       # End public exports.
