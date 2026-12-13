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
        SIIIA MATH: Soluciones de Ingeniería. México.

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

import csv
import json
import os
from typing import Any, Dict, List, Tuple

import numpy as np


def _load_regions_geojson(json_file: str) -> List[List[Tuple[float, float]]]:
    """Extract ordered exterior and interior hole rings from a GeoJSON Polygon/MultiPolygon file."""
    with open(json_file, "r", encoding="utf-8") as f:
        payload = json.load(f)

    regions: List[List[Tuple[float, float]]] = []

    # Recursively walk GeoJSON containers and collect every Polygon/MultiPolygon ring
    def _collect(obj: Any) -> None:
        if not isinstance(obj, dict):
            return
        gtype = obj.get("type")
        if gtype == "FeatureCollection":
            for feat in obj.get("features", []):
                _collect(feat)
        elif gtype == "Feature":
            _collect(obj.get("geometry"))
        elif gtype == "GeometryCollection":
            for geom in obj.get("geometries", []):
                _collect(geom)
        elif gtype in ("Polygon", "MultiPolygon"):
            coords = obj.get("coordinates", [])
            polys = [coords] if gtype == "Polygon" else coords
            for poly in polys:
                for ring in poly:
                    pts = [(float(pt[0]), float(pt[1])) for pt in ring if len(pt) >= 2]
                    if len(pts) >= 3:
                        regions.append(pts)

    _collect(payload)
    return regions


def load_regions(csv_file: str) -> List[List[Tuple[float, float]]]:
    """
    load_regions
    Parse boundary contours from a CSV ('x', 'y', optional 'region') or GeoJSON/JSON
    polygon file, returning contours ordered by region (exterior first, holes following).

    Input:
        csv_file    str                                 Path to the input CSV or GeoJSON file.

    Output:
        regions     List[List[Tuple[float, float]]]     Ordered list of region contours.
    """
    # Dispatch GeoJSON files directly; otherwise parse CSV rows grouped by 'region'
    if os.path.splitext(csv_file)[1].lower() in (".geojson", ".json"):
        return _load_regions_geojson(csv_file)

    regions_dict: Dict[Any, List[Tuple[float, float]]] = {}
    single_region_points: List[Tuple[float, float]] = []
    has_region_column = False

    with open(csv_file, "r", newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames:
            return []

        fieldnames = [col.strip() for col in reader.fieldnames]
        if "x" not in fieldnames or "y" not in fieldnames:
            return []

        has_region_column = "region" in fieldnames

        for row in reader:
            try:
                x_str = row["x"].strip() if row.get("x") else ""
                y_str = row["y"].strip() if row.get("y") else ""
                if not x_str or not y_str:
                    continue

                x = float(x_str)
                y = float(y_str)

                if has_region_column and row.get("region"):
                    region_val_str = str(row["region"]).strip()
                    try:
                        region_id: Any = int(float(region_val_str))
                    except (ValueError, TypeError):
                        region_id = region_val_str

                    regions_dict.setdefault(region_id, []).append((x, y))
                else:
                    single_region_points.append((x, y))

            except ValueError:
                continue

    regions: List[List[Tuple[float, float]]] = []
    if has_region_column and regions_dict:
        try:
            sorted_keys = sorted(regions_dict.keys())
        except TypeError:
            sorted_keys = sorted(regions_dict.keys(), key=str)
        for key in sorted_keys:
            regions.append(regions_dict[key])
    elif single_region_points:
        regions.append(single_region_points)

    return regions


def export_to_csv(
    points: np.ndarray, classifications: List[str], regions_list: List[int], output_file: str
) -> bool:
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
    try:
        if not output_file.lower().endswith(".csv"):
            output_file += ".csv"

        os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)

        if len(points) != len(classifications) or len(points) != len(regions_list):
            return False

        # Write standardized columns and re-count rows to confirm intact disk output
        with open(output_file, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=["x", "y", "region", "classification"])
            writer.writeheader()
            for i in range(len(points)):
                writer.writerow(
                    {
                        "x": points[i, 0],
                        "y": points[i, 1],
                        "region": regions_list[i],
                        "classification": classifications[i],
                    }
                )

        with open(output_file, "r", newline="", encoding="utf-8") as f:
            written_rows = sum(1 for _ in csv.DictReader(f))

        return written_rows == len(points)

    except Exception:
        return False
