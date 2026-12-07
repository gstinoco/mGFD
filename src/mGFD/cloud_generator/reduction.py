"""
mGFD.cloud_generator.reduction - Regional Point Cloud Decimation

Overview:
    Provides single-pass and multi-pass uniform point reduction for multi-region cloud
    CSV files, thinning region 1 while preserving subregions and boundary geometry.

Public API:
    reduce_points_by_region_single              Single-pass uniform reduction on region 1.
    reduce_points_by_region_multiple            Multi-pass iterative uniform reduction.
    filter_main_region_points_in_subregions     Remove main-region nodes inside subregions.
    reduce_points_by_region                     Main entry point for point reduction.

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
import csv                                                                                                                              # Standard CSV parsing and writing.
import tempfile                                                                                                                         # Temporary files for multi-pass I/O.
import numpy as np                                                                                                                      # Core numerical operations.

from typing import Any, Dict, List, Optional                                                                                            # Type hinting.
from shapely.geometry import MultiPoint, Point, Polygon                                                                                 # Planar geometry helpers.

def reduce_points_by_region_single(input_csv: str, output_csv: str) -> Optional[List[Dict[str, Any]]]:                                  # Single-pass regional reduction.
    """
    reduce_points_by_region_single
    Reduce region 1 nodes in a single pass (~25% boundary thinning, ~50% interior thinning)
    while leaving all other regions unchanged.
    """
    try:                                                                                                                                # Guard file I/O and parsing.
        rows: List[Dict[str, Any]] = []                                                                                                 # Parsed CSV rows.
        with open(input_csv, "r", newline="", encoding="utf-8") as f:                                                                   # Open source cloud CSV.
            reader = csv.DictReader(f)                                                                                                  # Initialize CSV reader.
            if not reader.fieldnames:                                                                                                   # Reject empty CSV file.
                raise ValueError("Empty CSV file")                                                                                      # Raise schema error.

            fieldnames       = [col.strip() for col in reader.fieldnames]                                                               # Normalize header names.
            required_columns = ["x", "y", "region"]                                                                                     # Mandatory columns.
            if not all(col in fieldnames for col in required_columns):                                                                  # Validate required headers.
                raise ValueError(f"CSV file missing required columns. Expected: {required_columns}, Found: {fieldnames}")               # Raise schema error.

            for row in reader:                                                                                                          # Parse every coordinate row.
                try:                                                                                                                    # Guard numeric parsing.
                    row["x"] = float(row["x"])                                                                                          # Cast X to float.
                    row["y"] = float(row["y"])                                                                                          # Cast Y to float.
                    try:                                                                                                                # Prefer integer region IDs.
                        row["region"] = int(float(row["region"]))                                                                       # Cast numeric region ID.
                    except (ValueError, TypeError):                                                                                     # Keep string region IDs.
                        pass                                                                                                            # Preserve raw region value.
                    rows.append(row)                                                                                                    # Accumulate valid row.
                except ValueError:                                                                                                      # Skip malformed coordinate rows.
                    continue                                                                                                            # Continue reading.

        regions_data: Dict[Any, List[Dict[str, Any]]] = {}                                                                              # Rows grouped by region ID.
        for row in rows:                                                                                                                # Group rows per region.
            regions_data.setdefault(row["region"], []).append(row)                                                                      # Append to region bucket.

        try:                                                                                                                            # Sort regions numerically.
            sorted_regions = sorted(regions_data.keys())                                                                                # Numeric region order.
        except TypeError:                                                                                                               # Mixed region key types.
            sorted_regions = sorted(regions_data.keys(), key=str)                                                                       # Lexicographic fallback.

        reduced_rows: List[Dict[str, Any]] = []                                                                                         # Output reduced rows.
        for region_id in sorted_regions:                                                                                                # Process each region bucket.
            region_rows = regions_data[region_id]                                                                                       # Current region rows.
            if region_id == 1 or str(region_id) == "1":                                                                                 # Thin main region only.
                boundaries = [r for r in region_rows if r.get("classification") == "boundary"]                                          # Boundary rows.
                interiors  = [r for r in region_rows if r.get("classification") != "boundary"]                                          # Interior rows.
                reduced_rows.extend([p for i, p in enumerate(boundaries) if (i % 4) != 3])                                              # Keep 3 of every 4 boundary nodes.
                reduced_rows.extend(interiors[::2])                                                                                     # Keep 50% of interior nodes.
            else:                                                                                                                       # Preserve subregions verbatim.
                reduced_rows.extend(region_rows)                                                                                        # Keep all subregion nodes.

        with open(output_csv, "w", newline="", encoding="utf-8") as f:                                                                  # Write reduced CSV file.
            out_fields = list(reduced_rows[0].keys()) if reduced_rows else ["x", "y", "region"]                                         # Preserve original columns.
            writer     = csv.DictWriter(f, fieldnames=out_fields)                                                                       # Initialize CSV writer.
            writer.writeheader()                                                                                                        # Write header line.
            writer.writerows(reduced_rows)                                                                                              # Write reduced rows.

        return reduced_rows                                                                                                             # Return reduced row records.

    except Exception:                                                                                                                   # Handle I/O or format failure.
        return None                                                                                                                     # Indicate failure.

def reduce_points_by_region_multiple(input_csv: str, output_csv: str, multiplier: int = 2) -> Optional[List[Dict[str, Any]]]:           # Multi-pass regional reduction.
    """
    reduce_points_by_region_multiple
    Apply single-pass regional reduction sequentially `multiplier` times.
    """
    temp_files: List[str] = []                                                                                                          # Intermediate temp file paths.
    try:                                                                                                                                # Guard multi-pass execution.
        current_input = input_csv                                                                                                       # Initial source path.
        result: Optional[List[Dict[str, Any]]] = None                                                                                   # Latest pass output.

        for i in range(multiplier):                                                                                                     # Execute sequential passes.
            if i == multiplier - 1:                                                                                                     # Final pass writes target file.
                current_output = output_csv                                                                                             # Target destination path.
            else:                                                                                                                       # Intermediate pass uses temp CSV.
                temp_fd, current_output = tempfile.mkstemp(suffix=".csv")                                                               # Allocate temporary CSV path.
                os.close(temp_fd)                                                                                                       # Close OS file descriptor.
                temp_files.append(current_output)                                                                                       # Track for guaranteed cleanup.

            result = reduce_points_by_region_single(current_input, current_output)                                                      # Run single reduction pass.
            if result is None:                                                                                                          # Abort on pass failure.
                return None                                                                                                             # Cleanup handled in finally.
            current_input = current_output                                                                                              # Chain pass output to next input.

        return result                                                                                                                   # Return final reduced records.

    except Exception:                                                                                                                   # Handle unexpected errors.
        return None                                                                                                                     # Indicate failure.
    finally:                                                                                                                            # Always clean temporary files.
        for temp_file in temp_files:                                                                                                    # Remove intermediate CSV files.
            try:                                                                                                                        # Guard file deletion.
                os.remove(temp_file)                                                                                                    # Delete temporary file.
            except OSError:                                                                                                             # Ignore missing/locked files.
                pass                                                                                                                    # Continue cleanup.

def filter_main_region_points_in_subregions(rows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:                                        # Remove overlapping main nodes.
    """
    filter_main_region_points_in_subregions
    Remove region 1 points that fall inside the convex hull of any subregion (regions 2..k).
    """
    try:                                                                                                                                # Guard geometric filtering.
        regions_data: Dict[Any, List[Dict[str, Any]]] = {}                                                                              # Group rows by region ID.
        for row in rows:                                                                                                                # Populate region buckets.
            regions_data.setdefault(row["region"], []).append(row)                                                                      # Append row to its region.

        regions = sorted(regions_data.keys(), key=str)                                                                                  # Ordered region keys.
        if len(regions) <= 1:                                                                                                           # Single region needs no filter.
            return rows                                                                                                                 # Return input unchanged.

        subregion_polygons: List[Polygon] = []                                                                                          # Subregion convex hulls.
        for region_id in regions:                                                                                                       # Build hull for each subregion.
            if str(region_id) == "1":                                                                                                   # Skip main region.
                continue                                                                                                                # Advance to next region.
            coords = np.array([[r["x"], r["y"]] for r in regions_data[region_id]])                                                      # Subregion coordinate array.
            if len(coords) >= 3:                                                                                                        # Need 3+ points for hull.
                try:                                                                                                                    # Guard convex hull build.
                    poly = MultiPoint(coords).convex_hull                                                                               # Compute convex hull geometry.
                    if poly.is_valid and isinstance(poly, Polygon):                                                                     # Keep valid polygon hulls.
                        subregion_polygons.append(poly)                                                                                 # Store hull polygon.
                except Exception:                                                                                                       # Skip degenerate subregions.
                    continue                                                                                                            # Continue loop.

        if not subregion_polygons:                                                                                                      # No valid hulls constructed.
            return rows                                                                                                                 # Return input unchanged.

        filtered_rows: List[Dict[str, Any]] = []                                                                                        # Surviving rows list.
        for row in rows:                                                                                                                # Filter main-region overlaps.
            if row["region"] == 1 or str(row["region"]) == "1":                                                                         # Test main-region points only.
                point_obj = Point(row["x"], row["y"])                                                                                   # Point geometry.
                if not any(poly.contains(point_obj) for poly in subregion_polygons):                                                    # Keep if outside all hulls.
                    filtered_rows.append(row)                                                                                           # Retain main-region row.
            else:                                                                                                                       # Keep all subregion rows.
                filtered_rows.append(row)                                                                                               # Retain subregion row.

        return filtered_rows                                                                                                            # Return filtered rows.

    except Exception:                                                                                                                   # Fallback on geometry error.
        return rows                                                                                                                     # Return original rows.

def reduce_points_by_region(input_csv: str, output_csv: str, multiplier: int = 2) -> Optional[List[Dict[str, Any]]]:                    # Main point reduction entry point.
    """
    reduce_points_by_region
    Reduce point cloud density in region 1 using `multiplier` sequential thinning passes.
    """
    if multiplier <= 1:                                                                                                                 # Single-pass reduction.
        return reduce_points_by_region_single(input_csv, output_csv)                                                                    # Run one pass.
    return reduce_points_by_region_multiple(input_csv, output_csv, multiplier)                                                          # Run multiple passes.
