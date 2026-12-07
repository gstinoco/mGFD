"""
mGFD.cloud_generator.io - Contour CSV Ingestion and Cloud CSV Export

Overview:
    Handles loading multi-region boundary contours from CSV or GeoJSON/JSON files and
    exporting generated point clouds to verified CSV files.

Public API:
    load_regions        Load boundary region contours from a CSV or GeoJSON/JSON file.
    export_to_csv       Write generated point cloud coordinates and metadata to CSV.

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
import json                                                                                                                             # Standard JSON / GeoJSON parsing.
import numpy as np                                                                                                                      # Numerical arrays.

from typing import Any, Dict, List, Tuple                                                                                               # Type hinting.

def _load_regions_geojson(json_file: str) -> List[List[Tuple[float, float]]]:                                                           # Load polygon rings from GeoJSON.
    """Extract ordered exterior and interior hole rings from a GeoJSON Polygon/MultiPolygon file."""
    with open(json_file, "r", encoding="utf-8") as f:                                                                                   # Open GeoJSON contour file.
        payload = json.load(f)                                                                                                          # Decode JSON structure.

    regions: List[List[Tuple[float, float]]] = []                                                                                       # Collected polygon rings.

    def _collect(obj: Any) -> None:                                                                                                     # Recursively unpack geometries.
        if not isinstance(obj, dict):                                                                                                   # Ignore non-dict items.
            return                                                                                                                      # Stop recursion.
        gtype = obj.get("type")                                                                                                         # GeoJSON type tag.
        if gtype == "FeatureCollection":                                                                                                # Unpack features list.
            for feat in obj.get("features", []):                                                                                        # Visit each feature.
                _collect(feat)                                                                                                          # Recurse into feature.
        elif gtype == "Feature":                                                                                                        # Unpack feature geometry.
            _collect(obj.get("geometry"))                                                                                               # Recurse into geometry.
        elif gtype == "GeometryCollection":                                                                                             # Unpack geometry collection.
            for geom in obj.get("geometries", []):                                                                                      # Visit each geometry.
                _collect(geom)                                                                                                          # Recurse into geometry.
        elif gtype in ("Polygon", "MultiPolygon"):                                                                                      # Extract exterior and hole rings.
            coords = obj.get("coordinates", [])                                                                                         # Ring coordinate arrays.
            polys  = [coords] if gtype == "Polygon" else coords                                                                         # Normalize to list of polygons.
            for poly in polys:                                                                                                          # Visit each polygon part.
                for ring in poly:                                                                                                       # Exterior first, then holes.
                    pts = [(float(pt[0]), float(pt[1])) for pt in ring if len(pt) >= 2]                                                 # Extract (x, y) tuples.
                    if len(pts) >= 3:                                                                                                   # Keep valid polygon rings.
                        regions.append(pts)                                                                                             # Append region contour.

    _collect(payload)                                                                                                                   # Populate region rings list.
    return regions                                                                                                                      # Return ordered contour list.

def load_regions(csv_file: str) -> List[List[Tuple[float, float]]]:                                                                     # Load boundary regions from file.
    """
    load_regions
    Parse boundary contours from a CSV ('x', 'y', optional 'region') or GeoJSON/JSON
    polygon file, returning contours ordered by region (exterior first, holes following).

    Input:
        csv_file    str                                 Path to the input CSV or GeoJSON file.

    Output:
        regions     List[List[Tuple[float, float]]]     Ordered list of region contours.
    """
    if os.path.splitext(csv_file)[1].lower() in (".geojson", ".json"):                                                                  # GeoJSON / JSON contour branch.
        return _load_regions_geojson(csv_file)                                                                                          # Extract polygon/hole contours.

    regions_dict: Dict[Any, List[Tuple[float, float]]] = {}                                                                             # Points grouped by region ID.
    single_region_points: List[Tuple[float, float]]    = []                                                                             # Fallback single-region list.
    has_region_column                                  = False                                                                          # Flag for optional region column.

    with open(csv_file, "r", newline="", encoding="utf-8-sig") as f:                                                                    # Open contour CSV file.
        reader = csv.DictReader(f)                                                                                                      # Initialize dictionary reader.
        if not reader.fieldnames:                                                                                                       # Guard empty CSV file.
            return []                                                                                                                   # Return empty region list.

        fieldnames = [col.strip() for col in reader.fieldnames]                                                                         # Normalize header names.
        if "x" not in fieldnames or "y" not in fieldnames:                                                                              # Validate coordinate columns.
            return []                                                                                                                   # Reject missing x/y headers.

        has_region_column = "region" in fieldnames                                                                                      # Detect multi-region column.

        for row in reader:                                                                                                              # Parse coordinate rows.
            try:                                                                                                                        # Guard row parsing.
                x_str = row["x"].strip() if row.get("x") else ""                                                                        # Extract x string.
                y_str = row["y"].strip() if row.get("y") else ""                                                                        # Extract y string.
                if not x_str or not y_str:                                                                                              # Skip blank coordinates.
                    continue                                                                                                            # Advance to next row.

                x = float(x_str)                                                                                                        # Parse x float.
                y = float(y_str)                                                                                                        # Parse y float.

                if has_region_column and row.get("region"):                                                                             # Group by region column.
                    region_val_str = str(row["region"]).strip()                                                                         # Normalize region token.
                    try:                                                                                                                # Prefer integer region IDs.
                        region_id: Any = int(float(region_val_str))                                                                     # Cast numeric region token.
                    except (ValueError, TypeError):                                                                                     # Keep string region IDs.
                        region_id = region_val_str                                                                                      # Store string token.

                    regions_dict.setdefault(region_id, []).append((x, y))                                                               # Append vertex to region.
                else:                                                                                                                   # Single-region CSV format.
                    single_region_points.append((x, y))                                                                                 # Append vertex to default list.

            except ValueError:                                                                                                          # Skip malformed numeric rows.
                continue                                                                                                                # Continue parsing.

    regions: List[List[Tuple[float, float]]] = []                                                                                       # Final ordered contour list.
    if has_region_column and regions_dict:                                                                                              # Multi-region consolidation.
        try:                                                                                                                            # Sort numerically when possible.
            sorted_keys = sorted(regions_dict.keys())                                                                                   # Numeric key order.
        except TypeError:                                                                                                               # Mixed string/numeric keys.
            sorted_keys = sorted(regions_dict.keys(), key=str)                                                                          # Lexicographic fallback.
        for key in sorted_keys:                                                                                                         # Collect ordered contours.
            regions.append(regions_dict[key])                                                                                           # Append region contour.
    elif single_region_points:                                                                                                          # Single-region consolidation.
        regions.append(single_region_points)                                                                                            # Append single contour.

    return regions                                                                                                                      # Return loaded region contours.

def export_to_csv(points: np.ndarray, classifications: List[str], regions_list: List[int], output_file: str) -> bool:                   # Export point cloud to CSV.
    """
    export_to_csv
    Write generated point cloud coordinates, region IDs, and classifications to CSV,
    then verify that the written row count matches the input array.

    Input:
        points              m x 2 ndarray   Node coordinates [x, y].
        classifications     List[str]       Node labels ('boundary' or 'interior').
        regions_list        List[int]       Region identifier per node.
        output_file         str             Target CSV file path.

    Output:
        success             bool            True if written and verified, False otherwise.
    """
    try:                                                                                                                                # Guard filesystem I/O.
        if not output_file.lower().endswith(".csv"):                                                                                    # Ensure .csv extension.
            output_file += ".csv"                                                                                                       # Append missing extension.

        os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)                                                       # Ensure output directory exists.

        if len(points) != len(classifications) or len(points) != len(regions_list):                                                     # Validate parallel array lengths.
            return False                                                                                                                # Reject inconsistent inputs.

        with open(output_file, "w", newline="", encoding="utf-8") as f:                                                                 # Write cloud CSV.
            writer = csv.DictWriter(f, fieldnames=["x", "y", "region", "classification"])                                               # Configure CSV headers.
            writer.writeheader()                                                                                                        # Write header line.
            for i in range(len(points)):                                                                                                # Emit every node row.
                writer.writerow({                                                                                                       # Write node dictionary.
                    "x": points[i, 0],                                                                                                  # X coordinate.
                    "y": points[i, 1],                                                                                                  # Y coordinate.
                    "region": regions_list[i],                                                                                          # Region identifier.
                    "classification": classifications[i],                                                                               # Boundary or interior tag.
                })                                                                                                                      # End row dict.

        with open(output_file, "r", newline="", encoding="utf-8") as f:                                                                 # Verify written row count.
            written_rows = sum(1 for _ in csv.DictReader(f))                                                                            # Count persisted rows.

        return written_rows == len(points)                                                                                              # Confirm complete write.

    except Exception:                                                                                                                   # Catch I/O or verification errors.
        return False                                                                                                                    # Indicate export failure.
