"""
ExportVTK - VTK export utilities for mGFD

Overview:
    This module provides functions to export point cloud simulation results into VTK formats (.vtp, .pvd)
    for high-performance, interactive 3D visualization in ParaView.
    It replaces the slow and disk-heavy CSV saving method.

Data conventions:
    p       (m, 3) ndarray
            Point cloud with columns [x, y, flag]. flag = 0 for interior; flag = 1/2 for boundary.
    u_ap    (m,) or (m, t) ndarray
            Approximate numerical solution.
    u_ap    (m,) or (m, t) ndarray
            Approximate numerical solution.

Public API:
    export_stationary_vtk     Export a single-step (stationary) result to a .vtp file.
    export_transient_vtk      Export a multi-step (transient) result to a .pvd series of .vtp files.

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
    August, 2026.
"""

import logging
import os
from typing import Optional, Tuple

import numpy as np
import pyvista as pv

from mGFD.utils.core_utils import get_valid_triangulation

logger = logging.getLogger(__name__)


def _create_polydata(p: np.ndarray, cloud_path: Optional[str] = None) -> pv.PolyData:
    """
    _create_polydata
    Helper function to construct a PyVista PolyData surface from point coordinates and triangles.

    Input:
        p           m x 3           ndarray         Point cloud coordinates and boundary flags.
        cloud_path                  str             (Optional) Path to external triangulation source.

    Output:
        poly                        pv.PolyData     The constructed PyVista PolyData with bound point data.
    """
    # 1. 3D point creation
    points = np.column_stack([p[:, 0], p[:, 1], np.zeros(p.shape[0])])

    # 2. Triangulation generation
    triangles = get_valid_triangulation(p, cloud_path)

    # 3. PolyData surface construction
    if triangles is not None:
        faces = np.empty((triangles.shape[0], 4), dtype=np.int32)
        faces[:, 0] = 3
        faces[:, 1:] = triangles
        poly = pv.PolyData(points, faces)  # type: ignore
    else:
        poly = pv.PolyData(points)

    poly.point_data["Flag"] = p[:, 2]

    return poly


def export_stationary_vtk(
    p: np.ndarray,
    u_ap: np.ndarray,
    out_dir: str,
    basename: str = "Stationary_Solution",
    cloud_path: Optional[str] = None,
    verbose: bool = True,
) -> None:
    """Export a stationary PDE solution to a ParaView ``.vtp`` file.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud coordinates and boundary flags.
    u_ap : ndarray of float, shape (m,)
        Computed nodal solution values.
    out_dir : str
        Directory where the ``.vtp`` file is saved.
    basename : str, default="Stationary_Solution"
        Output filename stem.
    cloud_path : str, optional
        Optional path used to load cached boundary-aware triangulations.
    verbose : bool, default=True
        Log the output path when ``True``.
    """
    # 1. Initialization and PolyData creation
    os.makedirs(out_dir, exist_ok=True)
    poly = _create_polydata(p, cloud_path=cloud_path)

    # 2. Data attachment
    poly.point_data["U_ap"] = u_ap

    # 3. VTK saving
    clean_basename, _ = os.path.splitext(basename)
    filepath = os.path.join(out_dir, f"{clean_basename}.vtp")
    poly.save(filepath)

    if verbose:
        logger.info(f"\tSaved VTK to {filepath}")


def export_transient_vtk(
    p: np.ndarray,
    u_ap: np.ndarray,
    out_dir: str,
    basename: str = "Transient_Solution",
    t: Optional[int] = None,
    T: Optional[np.ndarray] = None,
    t_span: Tuple[float, float] = (0.0, 1.0),
    cloud_path: Optional[str] = None,
    verbose: bool = True,
) -> None:
    """Export a transient PDE solution as a ParaView ``.pvd`` + ``.vtp`` time series.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud coordinates and boundary flags.
    u_ap : ndarray of float, shape (m, t)
        Computed solution values over time.
    out_dir : str
        Parent directory (creates a ``VTK/`` subdirectory inside).
    basename : str, default="Transient_Solution"
        Base filename for the ``.pvd`` manifest and ``.vtp`` frames.
    t : int, optional
        Number of discrete time steps (inferred from ``u_ap`` when ``None``).
    T : ndarray of float, optional
        Explicit physical time vector.
    t_span : tuple of (float, float), default=(0.0, 1.0)
        Physical time interval used when ``T`` is ``None``.
    cloud_path : str, optional
        Optional path used to load cached boundary-aware triangulations.
    verbose : bool, default=True
        Log the saved series path when ``True``.
    """
    # 1. Initialization and time vector calculation
    total_steps = u_ap.shape[1] if u_ap.ndim == 2 else 1
    t_use = t if t is not None else total_steps
    T_use = T if T is not None else np.linspace(t_span[0], t_span[1], t_use)

    out_dir = os.path.join(out_dir, "VTK")
    os.makedirs(out_dir, exist_ok=True)
    poly = _create_polydata(p, cloud_path=cloud_path)

    # 2. PVD Initialization
    pvd_content = [
        '<?xml version="1.0"?>',
        '<VTKFile type="Collection" version="0.1" byte_order="LittleEndian">',
        "  <Collection>",
    ]

    step = max(1, t_use // 500)
    frames_saved = 0

    # 3. Frame iteration
    for k in range(0, t_use, step):
        time_val = float(T_use[k])

        poly.point_data["U_ap"] = u_ap[:, k]

        filename = f"{basename}_{k:05d}.vtp"
        filepath = os.path.join(out_dir, filename)
        poly.save(filepath)

        pvd_content.append(
            f'    <DataSet timestep="{time_val}" group="" part="0" file="{filename}"/>'
        )
        frames_saved += 1

    # 4. PVD finalization
    pvd_content.append("  </Collection>")
    pvd_content.append("</VTKFile>")

    # 5. PVD saving
    pvd_filepath = os.path.join(out_dir, f"{basename}.pvd")

    with open(pvd_filepath, "w") as f:
        f.write("\n".join(pvd_content))

    if verbose:
        logger.info(f"\tSaved VTK series ({frames_saved} frames) to {pvd_filepath}")


def export_vtk(p: np.ndarray, u_ap: np.ndarray, filepath: str, verbose: bool = True) -> bool:
    """Export a stationary (``.vtp``) or transient (``.pvd``) solution to VTK.

    Parameters
    ----------
    p : ndarray of float, shape (m, 3)
        Point cloud array ``[x, y, flag]``.
    u_ap : ndarray of float
        Stationary ``(m,)`` or transient ``(m, t)`` solution array.
    filepath : str
        Target VTK output path.
    verbose : bool, default=True
        Enable status logging.

    Returns
    -------
    bool
        ``True`` when export succeeds.
    """
    out_dir, filename = os.path.split(filepath)
    if not out_dir:
        out_dir = "."
    if not filename:
        filename = "Solution"

    u = np.squeeze(u_ap)
    if u.ndim == 1 or (u.ndim == 2 and u.shape[1] == 1):
        export_stationary_vtk(p, u, out_dir, basename=filename, verbose=verbose)
    else:
        basename, _ = os.path.splitext(filename)
        export_transient_vtk(p, u, out_dir, basename=basename, verbose=verbose)
    return True
