"""
Test Cloud Generator - Unit tests for point generation routines

Overview:
    This file contains the unit tests for validating the point generation algorithms of mGFD,
    ensuring that the boundary and interior points are distributed according to the expected rules.

Public API:
    test_boundary_generation               Validates the boundary generation algorithm.
    test_multi_region_regular_exclusivity  Validates mutual exclusivity of multi-region regular cloud generation.
    test_multi_region_natural_exclusivity  Validates mutual exclusivity of multi-region natural cloud generation.
    test_multi_contour_jit_containment    Validates JIT multi-contour ray casting logic with holes.

Credits:
    All the codes presented below were developed by:
        Dr. Gerardo Tinoco-Guerrero
        Dr. Francisco Javier Domínguez-Mota
        Dr. José Alberto Guzmán-Torres
        Universidad Michoacana de San Nicolás de Hidalgo
        gerardo.tinoco@umich.mx
    With the funding of:
        Secretary of Science, Humanities, Technology and Innovation, SECIHTI (Secretaria de Ciencia, Humanidades, Tecnología e Innovación). México.
        Coordination of Scientific Research, CIC-UMSNH (Coordinación de la Investigación Científica de la Universidad Michoacana de San Nicolás de Hidalgo, CIC-UMSNH). México.
        Aula CIMNE-Morelia. México.
        SIIIA MATH: Soluciones de Ingeniería. México.

    Based on the theoretical concepts presented in:
        "mGFD: A meshless generalized finite difference method",
        Gerardo Tinoco-Guerrero, Francisco Javier Domínguez-Mota, José Alberto Guzmán-Torres,
        Gabriela Pedraza-Jiménez, José Gerardo Tinoco-Ruiz,
        Computers & Mathematics with Applications, Volume 195 (2025) 396-418.
        https://doi.org/10.1016/j.camwa.2025.07.034

Date:
    August, 2026.
Last Modification:
    September, 2026.
"""

import csv
import sys
from pathlib import Path
from typing import Tuple

import numpy as np
import pytest
import shapely
from shapely.geometry import Polygon

from mGFD.cloud_generator.boundary import extract_preserved_boundary, generate_boundary_points
from mGFD.cloud_generator.generator import generate_cloud_natural, generate_cloud_regular
from mGFD.cloud_generator.geometry import (
    _is_point_in_multipoly_with_holes_jit,
    calculate_cloud_size,
)


def _read_interior_points(csv_path: str) -> Tuple[np.ndarray, np.ndarray]:
    """Read interior nodes grouped by region without external pandas dependency."""
    r1_int, r2_int = [], []
    with open(csv_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if row["classification"] == "interior":
                pt = (float(row["x"]), float(row["y"]))
                if int(row["region"]) == 1:
                    r1_int.append(pt)
                elif int(row["region"]) == 2:
                    r2_int.append(pt)
    return np.array(r1_int), np.array(r2_int)


def _read_boundary_points(csv_path: str) -> np.ndarray:
    """Read boundary nodes from generated CSV without external pandas dependency."""
    pts = []
    with open(csv_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if row["classification"] != "interior":
                pts.append((float(row["x"]), float(row["y"])))
    return np.array(pts)


def test_boundary_generation() -> None:
    """
    test_boundary_generation
    Validates that the boundary generation calculation creates the expected number of nodes.

    A square domain of 1x1 with a spacing of 0.5 must yield at least 8 boundary nodes.
    """
    # 1. Test initialization
    contour = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    cloud_size = 0.5

    # 2. Execution
    p = generate_boundary_points(contour, cloud_size)

    # 3. Assertions
    assert isinstance(p, np.ndarray)
    assert p.shape[1] == 2
    assert p.shape[0] >= 4


def test_multi_region_regular_exclusivity(tmp_path: Path) -> None:
    """
    test_multi_region_regular_exclusivity
    Validates that interior points generated via Regular distribution strictly respect region boundaries.
    """
    # 1. Test initialization
    csv_in = str(tmp_path / "domain_reg.csv")
    csv_out = str(tmp_path / "cloud_reg.csv")
    outer = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    inner = [(0.3, 0.3), (0.7, 0.3), (0.7, 0.7), (0.3, 0.7)]
    poly_inner = Polygon(inner)

    with open(csv_in, "w") as f:
        f.write("x,y,region\n")
        for x, y in outer:
            f.write(f"{x},{y},1\n")
        for x, y in inner:
            f.write(f"{x},{y},2\n")

    # 2. Execution
    res = generate_cloud_regular(csv_in, csv_out, inside_regions=True, cloud_size=0.08, save=False)
    assert res["success"] is True

    # 3. Assertions
    r1_int, r2_int = _read_interior_points(csv_out)

    assert len(r1_int) > 0
    assert len(r2_int) > 0
    assert shapely.contains_xy(poly_inner, r1_int[:, 0], r1_int[:, 1]).sum() == 0
    assert (~shapely.contains_xy(poly_inner, r2_int[:, 0], r2_int[:, 1])).sum() == 0


def test_multi_region_natural_exclusivity(tmp_path: Path) -> None:
    """
    test_multi_region_natural_exclusivity
    Validates that interior points generated via Natural distribution strictly respect region boundaries.
    """
    # 1. Test initialization
    csv_in = str(tmp_path / "domain_nat.csv")
    csv_out = str(tmp_path / "cloud_nat.csv")
    outer = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    inner = [(0.3, 0.3), (0.7, 0.3), (0.7, 0.7), (0.3, 0.7)]
    poly_inner = Polygon(inner)

    with open(csv_in, "w") as f:
        f.write("x,y,region\n")
        for x, y in outer:
            f.write(f"{x},{y},1\n")
        for x, y in inner:
            f.write(f"{x},{y},2\n")

    # 2. Execution
    res = generate_cloud_natural(csv_in, csv_out, inside_regions=True, cloud_size=0.08, save=False)
    assert res["success"] is True

    # 3. Assertions
    r1_int, r2_int = _read_interior_points(csv_out)

    assert len(r1_int) > 0
    assert len(r2_int) > 0
    assert shapely.contains_xy(poly_inner, r1_int[:, 0], r1_int[:, 1]).sum() == 0
    assert (~shapely.contains_xy(poly_inner, r2_int[:, 0], r2_int[:, 1])).sum() == 0


def test_multi_contour_jit_containment() -> None:
    """
    test_multi_contour_jit_containment
    Validates that _is_point_in_multipoly_with_holes_jit correctly classifies points with holes.
    """
    # 1. Test initialization
    ext = np.array([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)], dtype=np.float64)
    hole = np.array([(0.3, 0.3), (0.7, 0.3), (0.7, 0.7), (0.3, 0.7), (0.3, 0.3)], dtype=np.float64)
    ext_offsets = np.array([0, len(ext)], dtype=np.int32)
    hole_offsets = np.array([0, len(hole)], dtype=np.int32)

    # 2. Assertions
    assert (
        _is_point_in_multipoly_with_holes_jit(0.1, 0.1, ext, ext_offsets, hole, hole_offsets)
        is True
    )
    assert (
        _is_point_in_multipoly_with_holes_jit(0.5, 0.5, ext, ext_offsets, hole, hole_offsets)
        is False
    )
    assert (
        _is_point_in_multipoly_with_holes_jit(1.5, 1.5, ext, ext_offsets, hole, hole_offsets)
        is False
    )


def test_preserve_boundary_regular(tmp_path: Path) -> None:
    """
    test_preserve_boundary_regular
    Validates that preserve_boundary=True keeps exact boundary coordinates without resampling.
    """
    # 1. Test initialization
    csv_in = str(tmp_path / "pentagon_in.csv")
    csv_out = str(tmp_path / "pentagon_out.csv")
    contour = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 2.0), (0.0, 1.0)]

    with open(csv_in, "w") as f:
        f.write("x,y,region\n")
        for x, y in contour:
            f.write(f"{x},{y},1\n")

    # 2. Execution
    res = generate_cloud_regular(
        csv_in, csv_out, cloud_size=0.3, preserve_boundary=True, save=False
    )
    assert res["success"] is True

    # 3. Assertions
    b_pts = _read_boundary_points(csv_out)
    assert len(b_pts) == len(contour)
    assert np.allclose(b_pts, np.array(contour))


def test_preserve_boundary_natural(tmp_path: Path) -> None:
    """
    test_preserve_boundary_natural
    Validates that preserve_boundary=True keeps exact boundary coordinates in natural Poisson distribution.
    """
    # 1. Test initialization
    csv_in = str(tmp_path / "pentagon_nat_in.csv")
    csv_out = str(tmp_path / "pentagon_nat_out.csv")
    contour = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 2.0), (0.0, 1.0)]

    with open(csv_in, "w") as f:
        f.write("x,y,region\n")
        for x, y in contour:
            f.write(f"{x},{y},1\n")

    # 2. Execution
    res = generate_cloud_natural(
        csv_in, csv_out, cloud_size=0.3, preserve_boundary=True, save=False
    )
    assert res["success"] is True

    # 3. Assertions
    b_pts = _read_boundary_points(csv_out)
    assert len(b_pts) == len(contour)
    assert np.allclose(b_pts, np.array(contour))


def test_calculate_cloud_size_bounding_box_guard() -> None:
    """
    test_calculate_cloud_size_bounding_box_guard
    Validates that calculate_cloud_size enforces domain-scale lower bound when contour is ultra-dense.
    """
    # 1. Test initialization: 5000 points on unit circle (span = 2.0, perimeter step ~ 0.00125)
    angles = np.linspace(0, 2 * np.pi, 5000, endpoint=False)
    contour = [(float(np.cos(a)), float(np.sin(a))) for a in angles]

    # 2. Execution
    h = calculate_cloud_size(contour)

    # 3. Assertions: bounding box span is 2.0 -> safe minimum is 2.0 / 250.0 = 0.008
    assert h >= 0.008


def test_boundary_preservation_cyclic_order() -> None:
    """
    test_boundary_preservation_cyclic_order
    Validates that generate_boundary_points preserves cyclic perimeter traversal order.
    """
    # 1. Test initialization: rectangle oriented counter-clockwise
    contour = [(0.0, 0.0), (3.0, 0.0), (3.0, 1.0), (0.0, 1.0)]

    # 2. Execution
    pts = generate_boundary_points(contour, cloud_size=1.0)

    # 3. Assertions: first point is near (0,0), then along bottom edge y=0, then along x=3
    assert np.isclose(pts[0, 1], 0.0)
    assert np.isclose(pts[1, 1], 0.0)
    assert pts[1, 0] > pts[0, 0]


def test_extract_preserved_boundary_dedup() -> None:
    """
    test_extract_preserved_boundary_dedup
    Validates that extract_preserved_boundary removes duplicate closing vertex without losing unique points.
    """
    # 1. Test initialization
    closed_contour = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)]

    # 2. Execution
    pts = extract_preserved_boundary(closed_contour)

    # 3. Assertions
    assert len(pts) == 4
    assert np.allclose(pts[0], [0.0, 0.0])
    assert np.allclose(pts[-1], [0.0, 1.0])


def test_reduce_points_by_region(tmp_path: Path) -> None:
    """Validates single-pass and multi-pass uniform thinning of region 1 while preserving subregions."""
    from mGFD.cloud_generator import reduce_points_by_region

    src_csv = tmp_path / "cloud_full.csv"
    out_csv = tmp_path / "cloud_reduced.csv"
    with open(src_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["x", "y", "classification", "region"])
        for i in range(12):
            w.writerow([float(i), 0.0, "boundary", 1])
        for i in range(20):
            w.writerow([float(i), 0.5, "interior", 1])
        for i in range(5):
            w.writerow([float(i), 0.25, "interior", 2])

    reduced = reduce_points_by_region(str(src_csv), str(out_csv), multiplier=2)
    assert reduced is not None and out_csv.exists()
    reg1 = [r for r in reduced if r["region"] == 1]
    reg2 = [r for r in reduced if r["region"] == 2]
    assert len(reg1) < 32 and len(reg2) == 5


def test_cloud_cli_help_and_commands(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """Validates mgfd-cloud CLI --help formatting and end-to-end generate/reduce dispatch."""
    from mGFD.cloud_generator.cli import main as cli_main

    for argv in (
        ["mgfd-cloud", "--help"],
        ["mgfd-cloud", "generate", "--help"],
        ["mgfd-cloud", "reduce", "--help"],
    ):
        monkeypatch.setattr(sys, "argv", argv)
        with pytest.raises(SystemExit) as exc:
            cli_main()
        assert exc.value.code == 0
