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

## Library importation.
import os                                                                                                                               # Operating system interfaces.
import numpy as np                                                                                                                      # Core numerical operations.
import shapely                                                                                                                          # Vectorized containment predicates.

from typing import Any, Dict, List, Optional                                                                                            # Type hinting.

from mGFD.cloud_generator.classification import classify_nodes                                                                          # Boundary/interior classifier.
from mGFD.cloud_generator.geometry import (                                                                                             # Geometric helpers.
    calculate_cloud_size,                                                                                                               # Adaptive spacing estimator.
    create_closed_contour,                                                                                                              # Closed contour normalizer.
    filter_points_outside_holes,                                                                                                        # Strict hole exclusion filter.
    make_valid_polygon,                                                                                                                 # Valid polygon constructor.
)                                                                                                                                       # End geometry imports.
from mGFD.cloud_generator.io import export_to_csv, load_regions                                                                         # CSV ingestion and export.
from mGFD.cloud_generator.sampling import (                                                                                             # Sampling engines.
    generate_interior_regions_clouds,                                                                                                   # Multi-subregion cloud builder.
    generate_region_cloud_with_holes,                                                                                                   # Main-region cloud builder.
)                                                                                                                                       # End sampling imports.
from mGFD.cloud_generator.visualization import create_visualization                                                                     # Cloud figure renderer.

def _append_region_nodes(all_points: List[Any], all_regions: List[int],                                                                 # Accumulate nodes for a region.
                         all_classifications: List[str], coords: Any,                                                                   # Destination lists and coords.
                         region_id: int, label: str) -> None:                                                                           # Region ID and node label.
    """Append coordinates, region identifiers, and labels to parallel output buffers."""
    for point in coords:                                                                                                                # Iterate over node rows.
        all_points.append(point)                                                                                                        # Append [x, y] coordinate.
        all_regions.append(region_id)                                                                                                   # Append region identifier.
        all_classifications.append(label)                                                                                               # Append boundary/interior tag.

def _generate_cloud_core(csv_file: str, output_file: str, method: str,                                                                  # Core cloud generation pipeline.
                         inside_regions: bool = False, cloud_size: Optional[float] = None,                                              # Multi-region and spacing options.
                         density_multiplier: float = 1.0, preserve_boundary: bool = False,                                              # Density and boundary options.
                         save: bool = True, show: bool = False) -> Dict[str, Any]:                                                      # Output visualization options.
    """
    _generate_cloud_core
    Shared multi-region generation pipeline for both 'natural' (Poisson-disk) and
    'regular' (grid-based) cloud distributions.
    """
    method_label = "Natural" if method == "poisson" else "Regular"                                                                      # Human-readable method name.
    try:                                                                                                                                # Guard full generation pipeline.
        regions = load_regions(csv_file)                                                                                                # Load boundary contours from CSV.
        if not regions:                                                                                                                 # Validate loaded contour list.
            return {"success": False, "error": "Failed to load regions from CSV"}                                                       # Report empty input failure.

        main_region  = regions[0]                                                                                                       # Exterior domain contour.
        hole_regions = regions[1:] if len(regions) > 1 else []                                                                          # Interior hole/subregion contours.

        if cloud_size is None:                                                                                                          # Auto-calculate target spacing.
            cloud_size = calculate_cloud_size(main_region) / density_multiplier                                                         # Scale spacing by density factor.

        main_boundary, main_interior, actual_cloud_size = generate_region_cloud_with_holes(                                             # Generate main region cloud.
            main_region, hole_regions, cloud_size=cloud_size,                                                                           # Domain contours and spacing.
            inside_regions=inside_regions, preserve_boundary=preserve_boundary, method=method,                                          # Region, boundary, and method.
        )                                                                                                                               # Unpack main region result.
        if main_boundary is None or main_interior is None:                                                                              # Validate main region generation.
            return {"success": False, "error": "Failed to generate cloud for main region"}                                              # Report main-region failure.

        all_points: List[Any]          = []                                                                                             # Accumulated node coordinates.
        all_regions: List[int]         = []                                                                                             # Accumulated region IDs.
        all_classifications: List[str] = []                                                                                             # Accumulated node labels.

        hole_polys = [make_valid_polygon(create_closed_contour(hr)) for hr in hole_regions]                                             # Build hole polygons once.
        _append_region_nodes(all_points, all_regions, all_classifications, main_boundary, 1, "boundary")                                # Add main boundary nodes.

        if len(main_interior) > 0:                                                                                                      # Filter and append main interior.
            main_int_arr = filter_points_outside_holes(np.asarray(main_interior), hole_polys)                                           # Guarantee zero hole leakage.
            _append_region_nodes(all_points, all_regions, all_classifications, main_int_arr, 1, "interior")                             # Add main interior nodes.

        if inside_regions and len(regions) > 1:                                                                                         # Populate interior subregions.
            interior_clouds = generate_interior_regions_clouds(                                                                         # Generate subregion clouds.
                regions, actual_cloud_size, preserve_boundary=preserve_boundary, method=method,                                         # Forward spacing & sampling mode.
            )                                                                                                                           # End subregion generation.
            for boundary_points, interior_points, region_id in interior_clouds:                                                         # Merge each subregion cloud.
                _append_region_nodes(all_points, all_regions, all_classifications, boundary_points, region_id, "boundary")              # Add subregion boundary nodes.
                if len(interior_points) > 0:                                                                                            # Enforce subregion containment.
                    int_arr   = np.asarray(interior_points)                                                                             # Interior coordinate array.
                    curr_poly = make_valid_polygon(create_closed_contour(regions[region_id - 1]))                                       # Valid subregion polygon.
                    in_mask   = shapely.contains_xy(curr_poly, int_arr[:, 0], int_arr[:, 1])                                            # Strict containment mask.
                    _append_region_nodes(all_points, all_regions, all_classifications, int_arr[in_mask], region_id, "interior")         # Add verified subregion interior.

        all_points_arr = np.asarray(all_points)                                                                                         # Consolidate global node array.
        if preserve_boundary:                                                                                                           # Keep explicit boundary labels.
            classifications = all_classifications                                                                                       # Exact preserved classification.
        else:                                                                                                                           # Run geometric classifier.
            classifications = classify_nodes(                                                                                           # Classify generated nodes.
                all_points_arr, all_regions, regions, actual_cloud_size, inside_regions=inside_regions,                                 # Pass contours and tolerances.
            )                                                                                                                           # End classification.

        if not export_to_csv(all_points_arr, classifications, all_regions, output_file):                                                # Persist cloud CSV.
            return {"success": False, "error": "Failed to export CSV"}                                                                  # Report export failure.

        output_base = os.path.splitext(output_file)[0]                                                                                  # Prefix for visualization files.
        create_visualization(all_points_arr, all_regions, output_base, classifications, save=save, show=show)                           # Render optional PNG/SVG plots.

        return {                                                                                                                        # Return generation summary dict.
            "success": True,                                                                                                            # Pipeline status flag.
            "output_file": output_file,                                                                                                 # Generated CSV path.
            "visualization_file": f"{output_base}.png",                                                                                 # PNG plot path.
            "visualization_svg_file": f"{output_base}.svg",                                                                             # SVG plot path.
            "total_nodes": len(all_points),                                                                                             # Total generated node count.
            "regions_generated": len(set(all_regions)),                                                                                 # Count of unique regions.
            "main_region_nodes": sum(1 for r in all_regions if r == 1),                                                                 # Node count in region 1.
            "interior_regions_generated": inside_regions and len(regions) > 1,                                                          # Subregions generation flag.
            "cloud_size": actual_cloud_size,                                                                                            # Final effective node spacing.
        }                                                                                                                               # End summary dictionary.

    except Exception as exc:                                                                                                            # Catch unexpected pipeline errors.
        return {"success": False, "error": f"Error in cloud generation with {method_label} Distribution: {exc}"}                        # Return error payload.

def generate_cloud_natural(csv_file: str, output_file: str, inside_regions: bool = False,                                               # Natural Poisson-disk generator.
                           cloud_size: Optional[float] = None, density_multiplier: float = 1.0,                                         # Spacing and density options.
                           preserve_boundary: bool = False,                                                                             # Preserve input contour vertices.
                           save: bool = True, show: bool = False) -> Dict[str, Any]:                                                    # Visualization switches.
    """
    generate_cloud_natural
    Generate an unstructured point cloud using Poisson-disk sampling and Lloyd relaxation.
    """
    return _generate_cloud_core(                                                                                                        # Delegate to unified pipeline.
        csv_file, output_file, method="poisson", inside_regions=inside_regions,                                                         # Select Poisson-disk engine.
        cloud_size=cloud_size, density_multiplier=density_multiplier,                                                                   # Forward spacing parameters.
        preserve_boundary=preserve_boundary, save=save, show=show,                                                                      # Forward boundary & plot flags.
    )                                                                                                                                   # Return generation summary.

def generate_cloud_regular(csv_file: str, output_file: str, inside_regions: bool = False,                                               # Regular grid cloud generator.
                           cloud_size: Optional[float] = None, density_multiplier: float = 1.0,                                         # Spacing and density options.
                           preserve_boundary: bool = False,                                                                             # Preserve input contour vertices.
                           save: bool = True, show: bool = False) -> Dict[str, Any]:                                                    # Visualization switches.
    """
    generate_cloud_regular
    Generate a structured point cloud using a regular Cartesian interior grid.
    """
    return _generate_cloud_core(                                                                                                        # Delegate to unified pipeline.
        csv_file, output_file, method="regular", inside_regions=inside_regions,                                                         # Select regular grid engine.
        cloud_size=cloud_size, density_multiplier=density_multiplier,                                                                   # Forward spacing parameters.
        preserve_boundary=preserve_boundary, save=save, show=show,                                                                      # Forward boundary & plot flags.
    )                                                                                                                                   # Return generation summary.
