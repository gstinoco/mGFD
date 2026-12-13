"""
mGFD.cloud_generator.generator - High-Level Point Cloud Generation Pipelines

Overview:
    Orchestrates CSV contour ingestion, multi-region boundary/interior sampling
    (Natural Poisson-disk or Regular grid), node classification, CSV export, and
    optional PNG/SVG visualization.

Public API:
    generate_cloud_natural      Generate a natural (Poisson-disk + Lloyd) point cloud.
    generate_cloud_regular      Generate a regular (grid-based) point cloud.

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

import os
from typing import Any, Dict, List, Optional

import numpy as np
import shapely

from mGFD.cloud_generator.classification import classify_nodes
from mGFD.cloud_generator.geometry import (
    calculate_cloud_size,
    create_closed_contour,
    filter_points_outside_holes,
    make_valid_polygon,
)
from mGFD.cloud_generator.io import export_to_csv, load_regions
from mGFD.cloud_generator.sampling import (
    generate_interior_regions_clouds,
    generate_region_cloud_with_holes,
)
from mGFD.cloud_generator.visualization import create_visualization


def _append_region_nodes(
    all_points: List[Any],
    all_regions: List[int],
    all_classifications: List[str],
    coords: Any,
    region_id: int,
    label: str,
) -> None:
    """Append coordinates, region identifiers, and labels to parallel output buffers."""
    for point in coords:
        all_points.append(point)
        all_regions.append(region_id)
        all_classifications.append(label)


def _generate_cloud_core(
    csv_file: str,
    output_file: str,
    method: str,
    inside_regions: bool = False,
    cloud_size: Optional[float] = None,
    density_multiplier: float = 1.0,
    preserve_boundary: bool = False,
    save: bool = True,
    show: bool = False,
) -> Dict[str, Any]:
    """
    _generate_cloud_core
    Shared multi-region generation pipeline for both 'natural' (Poisson-disk) and
    'regular' (grid-based) cloud distributions.
    """
    method_label = "Natural" if method == "poisson" else "Regular"
    try:
        # 1. Load outer shoreline (region 0) and any interior island contours (regions 1..)
        regions = load_regions(csv_file)
        if not regions:
            return {"success": False, "error": "Failed to load regions from CSV"}

        main_region = regions[0]
        hole_regions = regions[1:] if len(regions) > 1 else []

        if cloud_size is None:
            cloud_size = calculate_cloud_size(main_region) / density_multiplier

        # 2. Sample boundary and interior nodes for the main domain excluding holes
        main_boundary, main_interior, actual_cloud_size = generate_region_cloud_with_holes(
            main_region,
            hole_regions,
            cloud_size=cloud_size,
            inside_regions=inside_regions,
            preserve_boundary=preserve_boundary,
            method=method,
        )
        if main_boundary is None or main_interior is None:
            return {"success": False, "error": "Failed to generate cloud for main region"}

        all_points: List[Any] = []
        all_regions: List[int] = []
        all_classifications: List[str] = []

        # 3. Collect main region boundary and interior nodes strictly outside island polygons
        hole_polys = [make_valid_polygon(create_closed_contour(hr)) for hr in hole_regions]
        _append_region_nodes(
            all_points, all_regions, all_classifications, main_boundary, 1, "boundary"
        )

        if len(main_interior) > 0:
            main_int_arr = filter_points_outside_holes(np.asarray(main_interior), hole_polys)
            _append_region_nodes(
                all_points, all_regions, all_classifications, main_int_arr, 1, "interior"
            )

        # 4. Optionally populate interior islands as separate subdomains (region_id >= 2)
        if inside_regions and len(regions) > 1:
            interior_clouds = generate_interior_regions_clouds(
                regions,
                actual_cloud_size,
                preserve_boundary=preserve_boundary,
                method=method,
            )
            for boundary_points, interior_points, region_id in interior_clouds:
                _append_region_nodes(
                    all_points,
                    all_regions,
                    all_classifications,
                    boundary_points,
                    region_id,
                    "boundary",
                )
                if len(interior_points) > 0:
                    int_arr = np.asarray(interior_points)
                    curr_poly = make_valid_polygon(create_closed_contour(regions[region_id - 1]))
                    in_mask = shapely.contains_xy(curr_poly, int_arr[:, 0], int_arr[:, 1])
                    _append_region_nodes(
                        all_points,
                        all_regions,
                        all_classifications,
                        int_arr[in_mask],
                        region_id,
                        "interior",
                    )

        # 5. Finalize boundary/interior labels, write CSV output, and render previews
        all_points_arr = np.asarray(all_points)
        if preserve_boundary:
            classifications = all_classifications
        else:
            classifications = classify_nodes(
                all_points_arr,
                all_regions,
                regions,
                actual_cloud_size,
                inside_regions=inside_regions,
            )

        if not export_to_csv(all_points_arr, classifications, all_regions, output_file):
            return {"success": False, "error": "Failed to export CSV"}

        output_base = os.path.splitext(output_file)[0]
        create_visualization(
            all_points_arr, all_regions, output_base, classifications, save=save, show=show
        )

        return {
            "success": True,
            "output_file": output_file,
            "visualization_file": f"{output_base}.png",
            "visualization_svg_file": f"{output_base}.svg",
            "total_nodes": len(all_points),
            "regions_generated": len(set(all_regions)),
            "main_region_nodes": sum(1 for r in all_regions if r == 1),
            "interior_regions_generated": inside_regions and len(regions) > 1,
            "cloud_size": actual_cloud_size,
        }

    except Exception as exc:
        return {
            "success": False,
            "error": f"Error in cloud generation with {method_label} Distribution: {exc}",
        }


def generate_cloud_natural(
    csv_file: str,
    output_file: str,
    inside_regions: bool = False,
    cloud_size: Optional[float] = None,
    density_multiplier: float = 1.0,
    preserve_boundary: bool = False,
    save: bool = True,
    show: bool = False,
) -> Dict[str, Any]:
    """Generate an unstructured point cloud via Poisson-disk sampling and Lloyd relaxation.

    Parameters
    ----------
    csv_file : str
        Path to the boundary contour CSV or GeoJSON file.
    output_file : str
        Destination CSV path for the generated point cloud.
    inside_regions : bool, default=False
        Populate interior island regions instead of leaving them as holes.
    cloud_size : float, optional
        Target node spacing ``h``. Estimated automatically when ``None``.
    density_multiplier : float, default=1.0
        Density scaling factor applied when ``cloud_size`` is ``None``.
    preserve_boundary : bool, default=False
        Keep exact input contour vertices without resampling.
    save : bool, default=True
        Save PNG/SVG preview figures alongside the CSV output.
    show : bool, default=False
        Open an interactive Matplotlib preview window.

    Returns
    -------
    dict
        Generation summary dictionary including ``'success'`` and node statistics.
    """
    return _generate_cloud_core(
        csv_file,
        output_file,
        method="poisson",
        inside_regions=inside_regions,
        cloud_size=cloud_size,
        density_multiplier=density_multiplier,
        preserve_boundary=preserve_boundary,
        save=save,
        show=show,
    )


def generate_cloud_regular(
    csv_file: str,
    output_file: str,
    inside_regions: bool = False,
    cloud_size: Optional[float] = None,
    density_multiplier: float = 1.0,
    preserve_boundary: bool = False,
    save: bool = True,
    show: bool = False,
) -> Dict[str, Any]:
    """Generate a structured point cloud using a regular Cartesian interior grid.

    Parameters
    ----------
    csv_file : str
        Path to the boundary contour CSV or GeoJSON file.
    output_file : str
        Destination CSV path for the generated point cloud.
    inside_regions : bool, default=False
        Populate interior island regions instead of leaving them as holes.
    cloud_size : float, optional
        Target grid spacing ``h``. Estimated automatically when ``None``.
    density_multiplier : float, default=1.0
        Density scaling factor applied when ``cloud_size`` is ``None``.
    preserve_boundary : bool, default=False
        Keep exact input contour vertices without resampling.
    save : bool, default=True
        Save PNG/SVG preview figures alongside the CSV output.
    show : bool, default=False
        Open an interactive Matplotlib preview window.

    Returns
    -------
    dict
        Generation summary dictionary including ``'success'`` and node statistics.
    """
    return _generate_cloud_core(
        csv_file,
        output_file,
        method="regular",
        inside_regions=inside_regions,
        cloud_size=cloud_size,
        density_multiplier=density_multiplier,
        preserve_boundary=preserve_boundary,
        save=save,
        show=show,
    )
