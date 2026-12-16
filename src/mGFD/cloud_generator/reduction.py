"""
mGFD.cloud_generator.reduction - Regional Point Cloud Decimation

Overview:
    Provides single-pass and multi-pass uniform point reduction for multi-region cloud
    CSV files, thinning region 1 while preserving subregions and boundary geometry.

Public API:
    reduce_points_by_region_single              Single-pass uniform reduction on region 1.
    reduce_points_by_region_multiple            Multi-pass iterative uniform reduction.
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
import os
import tempfile
from typing import Any, Dict, List, Optional


def reduce_points_by_region_single(
    input_csv: str, output_csv: str
) -> Optional[List[Dict[str, Any]]]:
    """
    Reduce region 1 nodes in a single pass while leaving all other regions unchanged.

    Thins region 1 by approximately 25% on boundary nodes and 50% on interior nodes.

    Parameters
    ----------
    input_csv : str
        Path to the source point cloud CSV.
    output_csv : str
        Destination path for the thinned point cloud CSV.

    Returns
    -------
    list of dict or None
        Remaining point records, or ``None`` if reading or writing fails.
    """
    try:
        # 1. Read CSV rows and validate required coordinates and region identifiers
        rows: List[Dict[str, Any]] = []
        with open(input_csv, "r", newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            if not reader.fieldnames:
                raise ValueError("Empty CSV file")

            fieldnames = [col.strip() for col in reader.fieldnames]
            required_columns = ["x", "y", "region"]
            if not all(col in fieldnames for col in required_columns):
                raise ValueError(
                    f"CSV file missing required columns. Expected: {required_columns}, "
                    f"Found: {fieldnames}"
                )

            for row in reader:
                try:
                    row["x"] = float(row["x"])
                    row["y"] = float(row["y"])
                    try:
                        row["region"] = int(float(row["region"]))
                    except (ValueError, TypeError):
                        pass
                    rows.append(row)
                except ValueError:
                    continue

        regions_data: Dict[Any, List[Dict[str, Any]]] = {}
        for row in rows:
            regions_data.setdefault(row["region"], []).append(row)

        try:
            sorted_regions = sorted(regions_data.keys())
        except TypeError:
            sorted_regions = sorted(regions_data.keys(), key=str)

        # 2. Thin region 1 (drop every 4th boundary node and every 2nd interior node)
        # while copying all other subdomains verbatim.
        reduced_rows: List[Dict[str, Any]] = []
        for region_id in sorted_regions:
            region_rows = regions_data[region_id]
            if region_id == 1 or str(region_id) == "1":
                boundaries = [r for r in region_rows if r.get("classification") == "boundary"]
                interiors = [r for r in region_rows if r.get("classification") != "boundary"]
                reduced_rows.extend([p for i, p in enumerate(boundaries) if (i % 4) != 3])
                reduced_rows.extend(interiors[::2])
            else:
                reduced_rows.extend(region_rows)

        with open(output_csv, "w", newline="", encoding="utf-8") as f:
            out_fields = list(reduced_rows[0].keys()) if reduced_rows else ["x", "y", "region"]
            writer = csv.DictWriter(f, fieldnames=out_fields)
            writer.writeheader()
            writer.writerows(reduced_rows)

        return reduced_rows

    except Exception:
        return None


def reduce_points_by_region_multiple(
    input_csv: str, output_csv: str, multiplier: int = 2
) -> Optional[List[Dict[str, Any]]]:
    """
    Apply single-pass regional reduction sequentially ``multiplier`` times.

    Parameters
    ----------
    input_csv : str
        Path to the source point cloud CSV.
    output_csv : str
        Destination path for the final thinned point cloud CSV.
    multiplier : int, default=2
        Number of sequential thinning passes to apply.

    Returns
    -------
    list of dict or None
        Remaining point records, or ``None`` if any pass fails.
    """
    temp_files: List[str] = []
    try:
        # 1. Execute sequential single-pass reductions chained via temporary CSV files.
        current_input = input_csv
        result: Optional[List[Dict[str, Any]]] = None

        for i in range(multiplier):
            if i == multiplier - 1:
                current_output = output_csv
            else:
                temp_fd, current_output = tempfile.mkstemp(suffix=".csv")
                os.close(temp_fd)
                temp_files.append(current_output)

            result = reduce_points_by_region_single(current_input, current_output)
            if result is None:
                return None
            current_input = current_output

        return result

    except Exception:
        return None
    finally:
        # 2. Remove intermediate temporary CSV files on exit.
        for temp_file in temp_files:
            try:
                os.remove(temp_file)
            except OSError:
                pass


def reduce_points_by_region(
    input_csv: str, output_csv: str, multiplier: int = 2
) -> Optional[List[Dict[str, Any]]]:
    """
    Reduce point cloud density in region 1 using ``multiplier`` thinning passes.

    Parameters
    ----------
    input_csv : str
        Path to the source point cloud CSV.
    output_csv : str
        Target path for the thinned cloud CSV.
    multiplier : int, default=2
        Number of sequential thinning passes.

    Returns
    -------
    list of dict or None
        Remaining point records, or ``None`` if reduction fails.
    """
    if multiplier <= 1:
        return reduce_points_by_region_single(input_csv, output_csv)
    return reduce_points_by_region_multiple(input_csv, output_csv, multiplier)
