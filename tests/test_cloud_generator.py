"""
tests.test_cloud_generator - Unit Tests for Point Cloud Generation

Overview:
    Unit tests for the mGFD 2D point cloud generation routines, covering boundary helpers,
    spacing guards, multi-region exclusivity, JIT polygon containment with holes, boundary
    preservation, region thinning, CLI command dispatch, and Bridson Poisson-disk parity.

Public API:
    test_boundary_helpers_and_spacing                                  Validate boundary helpers and spacing guard.
    test_multi_region_exclusivity                                      Validate multi-region cloud exclusivity.
    test_multi_contour_jit_containment                                 Validate JIT multi-contour containment.
    test_preserve_boundary                                             Validate boundary vertex preservation.
    test_reduce_points_by_region                                       Validate uniform region thinning.
    test_cloud_cli_help_and_commands                                   Validate mgfd-cloud CLI help dispatch.
    test_bridson_poisson_minimum_separation_and_classification_parity  Validate Bridson spacing and Numba parity.
    test_hole_identity_reload_and_notch_triangulation                  Validate hole flag reload, normals, and notch trim.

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
    August, 2026.
Last Modification:
    December, 2026.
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
    """
    Read interior nodes grouped by region from a generated CSV file.

    Parameters
    ----------
    csv_path : str
        Path to the generated cloud CSV file.

    Returns
    -------
    r1_int : ndarray of float, shape (n1, 2)
        Interior node coordinates belonging to region 1.
    r2_int : ndarray of float, shape (n2, 2)
        Interior node coordinates belonging to region 2.
    """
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
    """
    Read boundary nodes from a generated CSV file.

    Parameters
    ----------
    csv_path : str
        Path to the generated cloud CSV file.

    Returns
    -------
    pts : ndarray of float, shape (nb, 2)
        Boundary node coordinates ``[x, y]``.
    """
    pts = []
    with open(csv_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if row["classification"] != "interior":
                pts.append((float(row["x"]), float(row["y"])))
    return np.array(pts)


def test_boundary_helpers_and_spacing() -> None:
    """
    Validate boundary sampling, cyclic traversal order, vertex deduplication, and spacing guard.
    """
    # 1. Basic boundary sampling on a unit square
    square = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    p = generate_boundary_points(square, 0.5)
    assert isinstance(p, np.ndarray) and p.shape[1] == 2 and p.shape[0] >= 4

    # 2. Cyclic perimeter traversal order on a counter-clockwise rectangle
    rect = [(0.0, 0.0), (3.0, 0.0), (3.0, 1.0), (0.0, 1.0)]
    pts = generate_boundary_points(rect, cloud_size=1.0)
    assert np.isclose(pts[0, 1], 0.0) and np.isclose(pts[1, 1], 0.0) and pts[1, 0] > pts[0, 0]

    # 3. Duplicate closing vertex removal
    dedup = extract_preserved_boundary(square + [square[0]])
    assert len(dedup) == 4
    assert np.allclose(dedup[0], [0.0, 0.0]) and np.allclose(dedup[-1], [0.0, 1.0])

    # 4. Domain-scale lower bound on dense contours (span 2.0 -> safe minimum 2.0 / 250 = 0.008)
    angles = np.linspace(0.0, 2.0 * np.pi, 5000, endpoint=False)
    circle = [(float(np.cos(a)), float(np.sin(a))) for a in angles]
    assert calculate_cloud_size(circle) >= 0.008


@pytest.mark.parametrize("method", ["regular", "natural"])
def test_multi_region_exclusivity(tmp_path: Path, method: str) -> None:
    """
    Validate that regular and natural interior generation respects nested region boundaries.
    """
    # 1. Build nested two-region contour input
    csv_in = str(tmp_path / f"domain_{method}.csv")
    csv_out = str(tmp_path / f"cloud_{method}.csv")
    outer = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    inner = [(0.3, 0.3), (0.7, 0.3), (0.7, 0.7), (0.3, 0.7)]
    poly_inner = Polygon(inner)

    with open(csv_in, "w", encoding="utf-8") as f:
        f.write("x,y,region\n")
        for x, y in outer:
            f.write(f"{x},{y},1\n")
        for x, y in inner:
            f.write(f"{x},{y},2\n")

    # 2. Generate cloud and verify region exclusivity
    gen = generate_cloud_regular if method == "regular" else generate_cloud_natural
    res = gen(csv_in, csv_out, inside_regions=True, cloud_size=0.08, save=False)
    assert res["success"] is True

    r1_int, r2_int = _read_interior_points(csv_out)
    assert len(r1_int) > 0 and len(r2_int) > 0
    assert shapely.contains_xy(poly_inner, r1_int[:, 0], r1_int[:, 1]).sum() == 0
    assert (~shapely.contains_xy(poly_inner, r2_int[:, 0], r2_int[:, 1])).sum() == 0


def test_multi_contour_jit_containment() -> None:
    """
    Validate that ``_is_point_in_multipoly_with_holes_jit`` classifies points with holes.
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


@pytest.mark.parametrize("method", ["regular", "natural"])
def test_preserve_boundary(tmp_path: Path, method: str) -> None:
    """
    Validate that ``preserve_boundary=True`` keeps exact boundary vertices in generated clouds.
    """
    # 1. Write pentagon contour input
    csv_in = str(tmp_path / f"pentagon_{method}_in.csv")
    csv_out = str(tmp_path / f"pentagon_{method}_out.csv")
    contour = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 2.0), (0.0, 1.0)]

    with open(csv_in, "w", encoding="utf-8") as f:
        f.write("x,y,region\n")
        for x, y in contour:
            f.write(f"{x},{y},1\n")

    # 2. Generate cloud and verify preserved boundary coordinates
    gen = generate_cloud_regular if method == "regular" else generate_cloud_natural
    res = gen(csv_in, csv_out, cloud_size=0.3, preserve_boundary=True, save=False)
    assert res["success"] is True

    b_pts = _read_boundary_points(csv_out)
    assert len(b_pts) == len(contour)
    assert np.allclose(b_pts, np.array(contour))


def test_reduce_points_by_region(tmp_path: Path) -> None:
    """
    Validate uniform thinning of region 1 while preserving all nodes in subregions.
    """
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


def test_cloud_cli_help_and_commands(monkeypatch: pytest.MonkeyPatch) -> None:
    """
    Validate ``mgfd-cloud`` CLI ``--help`` output for top-level and subcommand entry points.
    """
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


def test_bridson_poisson_minimum_separation_and_classification_parity() -> None:
    """
    Validate Bridson 2D Poisson-disk minimum separation and Numba/Shapely classification parity.
    """
    from scipy.spatial import cKDTree
    from shapely.geometry import LineString

    from mGFD.cloud_generator.classification import classify_nodes
    from mGFD.cloud_generator.sampling import poisson_disk_sampling

    outer = [(0.0, 0.0), (2.0, 0.0), (2.0, 0.4), (0.0, 0.4)]
    hole = [(0.8, 0.1), (1.2, 0.1), (1.2, 0.3), (0.8, 0.3)]
    poly = Polygon(outer).difference(Polygon(hole))
    radius = 0.05

    pts = poisson_disk_sampling(poly, radius=radius)
    assert len(pts) > 50
    arr = np.asarray(pts, dtype=np.float64)
    dists, _ = cKDTree(arr).query(arr, k=2)
    assert float(np.min(dists[:, 1])) >= radius * (1.0 - 1e-12)
    assert bool(np.all(shapely.contains_xy(poly, arr[:, 0], arr[:, 1])))

    # Verify Numba exact point-to-segment classification matches Shapely distance identically
    probe = np.vstack([np.asarray(outer), np.asarray(hole), arr[:40]])
    regs = [1] * len(probe)
    h = 0.05
    labels_numba = classify_nodes(probe, regs, [outer, hole], cloud_size=h, inside_regions=False)

    tol = h * 0.05
    geoms = shapely.points(probe[:, 0], probe[:, 1])
    outer_ls = LineString(outer + [outer[0]])
    hole_ls = LineString(hole + [hole[0]])
    expected_outer = shapely.distance(geoms, outer_ls) <= tol
    expected_hole = shapely.distance(geoms, hole_ls) <= tol
    labels_shapely = np.full(len(probe), "interior", dtype=object)
    labels_shapely[expected_hole] = "hole"
    labels_shapely[expected_outer] = "boundary"
    assert labels_numba == labels_shapely.tolist()


def test_hole_identity_reload_and_notch_triangulation(tmp_path: Path) -> None:
    """
    Validate that holes reload with ``flag == 2`` and distinct component IDs,
    close-boundary normals stay outward on each loop, and concave notch
    triangulation rejects exterior centroids.
    """
    from mGFD import Cloud
    from mGFD.utils.core_utils import get_valid_triangulation

    # 1. Generate outer + hole contour with inside_regions=False and reload via Cloud.from_file
    csv_in = str(tmp_path / "annulus_in.csv")
    csv_out = str(tmp_path / "annulus_out.csv")
    outer = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    inner = [(0.35, 0.35), (0.65, 0.35), (0.65, 0.65), (0.35, 0.65)]
    with open(csv_in, "w", encoding="utf-8") as f:
        f.write("x,y,region\n")
        for x, y in outer:
            f.write(f"{x},{y},1\n")
        for x, y in inner:
            f.write(f"{x},{y},2\n")

    res = generate_cloud_regular(csv_in, csv_out, inside_regions=False, cloud_size=0.05, save=False)
    assert res["success"] is True

    cloud = Cloud.from_file(csv_out)
    assert int(np.sum(cloud.p[:, 2] == 1.0)) > 0
    assert int(np.sum(cloud.p[:, 2] == 2.0)) > 0
    assert cloud.boundary_components is not None
    assert set(np.unique(cloud.boundary_components[cloud.p[:, 2] == 2.0]).tolist()) == {2}

    # Hole normals must point inward toward hole center (0.5, 0.5), i.e., outward from fluid
    norms = cloud.estimate_normals()
    hole_mask = cloud.p[:, 2] == 2.0
    to_center = np.array([0.5, 0.5]) - cloud.p[hole_mask, :2]
    assert bool(np.all(np.sum(norms[hole_mask] * to_center, axis=1) > 0.0))

    # 2. Synthetic concave notch polygon: zero retained triangle centroids outside domain
    notch_poly = Polygon(
        [
            (0.0, 0.0),
            (1.0, 0.0),
            (1.0, 1.0),
            (0.62, 1.0),
            (0.62, 0.45),
            (0.38, 0.45),
            (0.38, 1.0),
            (0.0, 1.0),
        ]
    )
    notch_in = str(tmp_path / "notch_in.csv")
    notch_out = str(tmp_path / "notch_out.csv")
    with open(notch_in, "w", encoding="utf-8") as f:
        f.write("x,y,region\n")
        for x, y in list(notch_poly.exterior.coords)[:-1]:
            f.write(f"{x},{y},1\n")
    res_n = generate_cloud_regular(notch_in, notch_out, cloud_size=0.04, save=False)
    assert res_n["success"] is True
    p_n = Cloud.from_file(notch_out).p
    tris = get_valid_triangulation(p_n)
    assert tris is not None and len(tris) > 0
    centroids = p_n[tris, :2].mean(axis=1)
    outside = int(np.sum(~shapely.contains_xy(notch_poly, centroids[:, 0], centroids[:, 1])))
    assert outside == 0, f"Retained {outside} triangles with centroids outside notch polygon"


def test_patzcuaro_regular_island_component_ids(tmp_path: Path) -> None:
    """
    Validate that every ``flag == 2`` island node on a regular 4-island basin
    carries an island component identifier in ``{2, 3, 4, 5}`` (never ``1``).
    Uses a self-contained synthetic contour by default; also checks Lake Patzcuaro
    when ``MGFD_RESEARCH_DATA_DIR`` points to the dataset directory.
    """
    import os

    from mGFD import Cloud

    # 1. Self-contained synthetic outer square with 4 interior square islands
    contour_syn = tmp_path / "synthetic_4islands.csv"
    rows = ["x,y,region"]
    outer = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    for x, y in outer:
        rows.append(f"{x},{y},1")
    islands = [
        (0.18, 0.18, 0.34, 0.34),
        (0.62, 0.18, 0.80, 0.34),
        (0.18, 0.62, 0.36, 0.80),
        (0.62, 0.62, 0.82, 0.80),
    ]
    for reg_id, (x0, y0, x1, y1) in enumerate(islands, start=2):
        for x, y in [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]:
            rows.append(f"{x},{y},{reg_id}")
    contour_syn.write_text("\n".join(rows) + "\n", encoding="utf-8")

    csv_syn_out = str(tmp_path / "synthetic_4islands_reg.csv")
    res_syn = generate_cloud_regular(
        str(contour_syn),
        csv_syn_out,
        cloud_size=0.04,
        inside_regions=False,
        preserve_boundary=False,
        save=False,
        show=False,
    )
    assert res_syn["success"] is True
    cloud_syn = Cloud.from_file(csv_syn_out)
    assert cloud_syn.boundary_components is not None
    syn_ids = set(np.unique(cloud_syn.boundary_components[cloud_syn.p[:, 2] == 2.0]).tolist())
    assert syn_ids == {2, 3, 4, 5}, f"Unexpected synthetic island IDs: {syn_ids}"

    # 2. Optional Lake Patzcuaro check when MGFD_RESEARCH_DATA_DIR is configured
    data_root = os.environ.get("MGFD_RESEARCH_DATA_DIR")
    if data_root:
        contour = Path(data_root) / "Patzcuaro" / "Patzcuaro_contours.csv"
        if contour.exists():
            csv_out = str(tmp_path / "patzcuaro_reg.csv")
            res = generate_cloud_regular(
                str(contour),
                csv_out,
                cloud_size=0.005,
                inside_regions=False,
                preserve_boundary=False,
                save=False,
                show=False,
            )
            assert res["success"] is True
            cloud = Cloud.from_file(csv_out)
            assert cloud.boundary_components is not None
            hole_ids = set(np.unique(cloud.boundary_components[cloud.p[:, 2] == 2.0]).tolist())
            assert hole_ids == {2, 3, 4, 5}, f"Unexpected island component IDs: {hole_ids}"
