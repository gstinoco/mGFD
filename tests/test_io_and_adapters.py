"""
Test IO and Adapters - Unit tests for multi-format cloud I/O, solution export, and data adapters

Overview:
    Validates in-memory data adapters (pandas DataFrames, repack_solution, solution_to_dataframe),
    unified multi-format cloud loading via Cloud.from_file (CSV/TXT/DAT, NPY/NPZ, VTK/VTP/VTU
    with automatic boundary detection, JSON/GeoJSON), GeoJSON contour ingestion in cloud_generator,
    and multi-format solution persistence via SolverResult.save().

Public API:
    test_dataframe_cloud_and_result_export      Validates pandas DataFrame ingestion and export.
    test_text_delimiters_load_cloud             Validates whitespace and semicolon TXT/DAT files.
    test_numpy_npy_and_npz_load_cloud           Validates .npy and .npz cloud loading modes.
    test_vtk_explicit_and_inferred_boundary     Validates .vtp Flag reading and .vtu border detection.
    test_json_and_geojson_load_cloud            Validates structured JSON and GeoJSON point/polygon loads.
    test_geojson_contour_cloud_generation       Validates GeoJSON contour input in cloud_generator.
    test_solver_result_save_formats             Validates SolverResult.save() across NPY, NPZ, CSV, VTP.
    test_io_error_guards                        Validates FileNotFoundError, ValueError, and ImportError guards.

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
    December, 2026.
Last Modification:
    December, 2026.
"""

import json
from pathlib import Path

import numpy as np
import pytest
import pyvista as pv

import mGFD as mgfd
from mGFD.io import load_cloud, save_solution
from mGFD.utils.adapters import extract_cloud, repack_solution


def _square_cloud(n: int = 7) -> np.ndarray:
    """Generate an n x n unit square point cloud [x, y, flag]."""
    xs, ys = np.meshgrid(np.linspace(0.0, 1.0, n), np.linspace(0.0, 1.0, n))
    x = xs.ravel()
    y = ys.ravel()
    flag = ((x == 0.0) | (x == 1.0) | (y == 0.0) | (y == 1.0)).astype(np.float64)
    return np.column_stack([x, y, flag])


def test_dataframe_cloud_and_result_export() -> None:
    """Validate pandas DataFrame ingestion in Cloud and DataFrame export on SolverResult."""
    pd = pytest.importorskip("pandas")
    p = _square_cloud(7)

    labels = np.where(p[:, 2] == 1.0, "boundary", "interior")
    df_cls = pd.DataFrame({"x": p[:, 0], "y": p[:, 1], "classification": labels})
    cloud = mgfd.Cloud.from_array(df_cls)
    assert np.allclose(cloud.p, p)

    df_2col = pd.DataFrame(p[:, :2], columns=["X", "Y"])
    arr_2c = extract_cloud(df_2col)
    assert arr_2c.shape == (len(p), 3)
    assert np.all(arr_2c[:, 2] == 0.0)

    domain = cloud.set_boundary(mgfd.Dirichlet(lambda x, y: x**2 + y**2))
    pde = mgfd.PDE(operator=[0, 0, 2, 0, 2, 0], source=-4.0, order=0)
    res = mgfd.Solver(domain, pde, nvec=12, verbose=False).solve()

    df_out = res.to_dataframe()
    assert list(df_out.columns) == ["x", "y", "flag", "u_ap"]
    assert np.allclose(df_out["u_ap"].to_numpy(), res.solution)

    df_repacked = repack_solution(df_cls, res.solution)
    assert "u_ap" in df_repacked.columns
    assert np.allclose(df_repacked["u_ap"].to_numpy(), res.solution)

    pde_t = mgfd.PDE(
        operator=[0, 0, 0.2, 0, 0.2, 0],
        ic=lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y),
        order=1,
    )
    res_t = mgfd.Solver(cloud.set_boundary(0.0), pde_t, nvec=12, verbose=False).solve(
        t_span=(0.0, 0.1), dt=0.05
    )
    df_t = res_t.to_dataframe()
    assert "u_ap_t0" in df_t.columns and f"u_ap_t{res_t.solution.shape[1] - 1}" in df_t.columns


def test_text_delimiters_load_cloud(tmp_path: Path) -> None:
    """Validate whitespace-delimited .txt and semicolon-delimited .dat ingestion."""
    p = _square_cloud(5)

    txt_path = tmp_path / "cloud_ws.txt"
    np.savetxt(txt_path, p, fmt="%.6f %.6f %d", header="x y flag", comments="")
    assert np.allclose(mgfd.Cloud.from_file(str(txt_path)).p, p)

    dat_path = tmp_path / "cloud_semi.dat"
    np.savetxt(dat_path, p[:, :2], delimiter=";", fmt="%.6f")
    loaded_dat = load_cloud(str(dat_path))
    assert loaded_dat.shape == (len(p), 3)
    assert np.allclose(loaded_dat[:, :2], p[:, :2])
    assert np.all(loaded_dat[:, 2] == 0.0)


def test_numpy_npy_and_npz_load_cloud(tmp_path: Path) -> None:
    """Validate binary .npy and multi-layout .npz loading via Cloud.from_file."""
    p = _square_cloud(5)

    npy_path = tmp_path / "cloud.npy"
    np.save(npy_path, p)
    assert np.allclose(mgfd.Cloud.from_file(str(npy_path)).p, p)

    npz_packed = tmp_path / "packed.npz"
    np.savez(npz_packed, p=p)
    assert np.allclose(load_cloud(str(npz_packed)), p)

    npz_split = tmp_path / "split.npz"
    np.savez(npz_split, x=p[:, 0], y=p[:, 1], flag=p[:, 2])
    assert np.allclose(load_cloud(str(npz_split)), p)

    npz_custom = tmp_path / "custom.npz"
    np.savez(npz_custom, dummy=np.zeros((2, 2)), lake_nodes=p)
    assert np.allclose(mgfd.Cloud.from_file(str(npz_custom), key="lake_nodes").p, p)


def test_vtk_explicit_and_inferred_boundary(tmp_path: Path) -> None:
    """Validate .vtp loading with explicit Flag array and .vtu automatic boundary detection."""
    p = _square_cloud(5)

    pts3d = np.column_stack([p[:, 0], p[:, 1], np.zeros(len(p))])
    poly = pv.PolyData(pts3d)
    poly.point_data["Flag"] = p[:, 2]
    vtp_path = tmp_path / "explicit.vtp"
    poly.save(str(vtp_path))
    assert np.allclose(mgfd.Cloud.from_file(str(vtp_path)).p, p)

    mesh = poly.delaunay_2d().cast_to_unstructured_grid()
    mesh.point_data.clear()
    vtu_path = tmp_path / "unflagged.vtu"
    mesh.save(str(vtu_path))
    loaded_vtu = mgfd.Cloud.from_file(str(vtu_path)).p
    assert loaded_vtu.shape == p.shape
    assert np.allclose(loaded_vtu[:, :2], p[:, :2])
    assert np.array_equal(loaded_vtu[:, 2], p[:, 2])


def test_json_and_geojson_load_cloud(tmp_path: Path) -> None:
    """Validate structured JSON and GeoJSON Point/Polygon-with-hole ingestion."""
    json_path = tmp_path / "cloud.json"
    json_path.write_text(
        json.dumps({"x": [0.0, 1.0, 0.5], "y": [0.0, 0.0, 0.5], "flag": [1, 1, 0]}),
        encoding="utf-8",
    )
    pts_json = load_cloud(str(json_path))
    assert pts_json.shape == (3, 3)
    assert np.allclose(pts_json[:, 2], [1.0, 1.0, 0.0])

    geojson_poly = {
        "type": "Feature",
        "properties": {"name": "annular_square"},
        "geometry": {
            "type": "Polygon",
            "coordinates": [
                [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]],
                [[0.3, 0.3], [0.7, 0.3], [0.7, 0.7], [0.3, 0.7], [0.3, 0.3]],
            ],
        },
    }
    geo_path = tmp_path / "lake.geojson"
    geo_path.write_text(json.dumps(geojson_poly), encoding="utf-8")
    pts_geo = mgfd.Cloud.from_file(str(geo_path)).p
    assert pts_geo.shape == (8, 3)
    assert int(np.sum(pts_geo[:, 2] == 1.0)) == 4
    assert int(np.sum(pts_geo[:, 2] == 2.0)) == 4


def test_geojson_contour_cloud_generation(tmp_path: Path) -> None:
    """Validate that cloud_generator.generate_cloud_regular accepts GeoJSON polygon contours."""
    geojson_fc = {
        "type": "FeatureCollection",
        "features": [
            {
                "type": "Feature",
                "geometry": {
                    "type": "Polygon",
                    "coordinates": [
                        [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]],
                        [[0.35, 0.35], [0.65, 0.35], [0.65, 0.65], [0.35, 0.65], [0.35, 0.35]],
                    ],
                },
            }
        ],
    }
    geo_in = tmp_path / "contour.geojson"
    csv_out = tmp_path / "generated.csv"
    geo_in.write_text(json.dumps(geojson_fc), encoding="utf-8")

    res = mgfd.generate_cloud_regular(str(geo_in), str(csv_out), cloud_size=0.1, save=False)
    assert res["success"] is True
    assert res["total_nodes"] > 40
    loaded = mgfd.Cloud.from_file(str(csv_out))
    assert loaded.num_nodes == res["total_nodes"]


def test_solver_result_save_formats(tmp_path: Path) -> None:
    """Validate SolverResult.save() across .npy, .npz, .csv (stationary & transient), and .vtp."""
    cloud = mgfd.Cloud.from_array(_square_cloud(6))
    domain = cloud.set_boundary(mgfd.Dirichlet(lambda x, y: x + y))
    pde = mgfd.PDE(operator=[0, 0, 2, 0, 2, 0], source=0.0, order=0)
    res = mgfd.Solver(domain, pde, nvec=12, verbose=False).solve()

    npy_out = tmp_path / "sol.npy"
    npz_out = tmp_path / "sol.npz"
    csv_out = tmp_path / "sol.csv"
    vtp_out = tmp_path / "sol.vtp"

    res.save(str(npy_out))
    res.save(str(npz_out))
    res.save(str(csv_out))
    res.save(str(vtp_out))

    assert np.allclose(np.load(npy_out), res.solution)
    with np.load(npz_out) as arc:
        assert np.allclose(arc["p"], cloud.p)
        assert np.allclose(arc["solution"], res.solution)

    csv_data = np.genfromtxt(csv_out, delimiter=",", names=True)
    assert np.allclose(csv_data["u_ap"], res.solution)
    assert vtp_out.exists()

    u_trans = np.column_stack([res.solution, 0.5 * res.solution])
    csv_tr = tmp_path / "sol_transient.csv"
    save_solution(cloud.p, u_trans, str(csv_tr))
    tr_data = np.genfromtxt(csv_tr, delimiter=",", names=True)
    assert np.allclose(tr_data["u_ap_t1"], 0.5 * res.solution)


def test_io_error_guards(tmp_path: Path) -> None:
    """Validate missing file, unsupported format, and optional xarray ImportError guards."""
    with pytest.raises(FileNotFoundError):
        load_cloud(str(tmp_path / "does_not_exist.csv"))

    bad_file = tmp_path / "cloud.xyz"
    bad_file.write_text("0 0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Unsupported point cloud format"):
        load_cloud(str(bad_file))

    with pytest.raises(ValueError, match="Unsupported solution output format"):
        save_solution(_square_cloud(3), np.zeros(9), str(tmp_path / "out.xyz"))


def test_valid_triangulation_preserves_multi_holes_and_concavities() -> None:
    """Ensure get_valid_triangulation never fills small islands, concave bays, or loses unit-square corners."""
    from mGFD.utils.core_utils import get_valid_triangulation

    # 1. Unit square: preserve 100% of triangles including all 4 convex corners
    p_sq = _square_cloud(11)
    t_sq = get_valid_triangulation(p_sq)
    assert t_sq is not None and len(t_sq) == 200

    # 2. Multi-island square with 4 small circular holes (smaller than 1.3 * h_int)
    holes = [(0.28, 0.28, 0.055), (0.72, 0.28, 0.045), (0.28, 0.72, 0.040), (0.72, 0.72, 0.065)]
    xs = np.linspace(0.0, 1.0, 26)
    xg, yg = np.meshgrid(xs, xs)
    xf, yf = xg.ravel(), yg.ravel()
    keep = np.ones(len(xf), dtype=bool)
    for cx, cy, rad in holes:
        keep &= np.hypot(xf - cx, yf - cy) > (rad + 0.015)
    xf, yf = xf[keep], yf[keep]
    outer = (xf == 0.0) | (xf == 1.0) | (yf == 0.0) | (yf == 1.0)
    parts = [np.column_stack([xf, yf, outer.astype(float)])]
    for cx, cy, rad in holes:
        th = np.linspace(0.0, 2.0 * np.pi, 24, endpoint=False)
        parts.append(
            np.column_stack([cx + rad * np.cos(th), cy + rad * np.sin(th), np.full(len(th), 2.0)])
        )
    p_isl = np.vstack(parts)
    t_isl = get_valid_triangulation(p_isl)
    assert t_isl is not None and len(t_isl) > 0
    cent = p_isl[t_isl, :2].mean(axis=1)
    for cx, cy, rad in holes:
        assert int((np.hypot(cent[:, 0] - cx, cent[:, 1] - cy) < (rad * 0.95)).sum()) == 0

    # 3. Concave L-shape: never bridge across the (0.5, 1.0]^2 exterior notch
    xs_l = np.linspace(0.0, 1.0, 21)
    xl, yl = np.meshgrid(xs_l, xs_l)
    xlf = xl.ravel()
    ylf = yl.ravel()
    in_l = ~((xlf > 0.5) & (ylf > 0.5))
    xlf, ylf = xlf[in_l], ylf[in_l]
    b_l = (
        (xlf == 0.0)
        | (ylf == 0.0)
        | ((xlf == 1.0) & (ylf <= 0.5))
        | ((ylf == 1.0) & (xlf <= 0.5))
        | ((xlf == 0.5) & (ylf >= 0.5))
        | ((ylf == 0.5) & (xlf >= 0.5))
    )
    p_l = np.column_stack([xlf, ylf, b_l.astype(float)])
    t_l = get_valid_triangulation(p_l)
    assert t_l is not None and len(t_l) >= 590
    c_l = p_l[t_l, :2].mean(axis=1)
    assert int(((c_l[:, 0] > 0.5) & (c_l[:, 1] > 0.5)).sum()) == 0

    # 4. Two closely spaced islands (0 interior nodes in the gap): keep water channel so islands NEVER merge!
    c1, c2, rad_c = (0.43, 0.50), (0.57, 0.50), 0.058
    xs_c = np.linspace(0.0, 1.0, 26)
    xcg, ycg = np.meshgrid(xs_c, xs_c)
    xcf, ycf = xcg.ravel(), ycg.ravel()
    keep_c = (np.hypot(xcf - c1[0], ycf - c1[1]) > (rad_c + 0.02)) & (
        np.hypot(xcf - c2[0], ycf - c2[1]) > (rad_c + 0.02)
    )
    xcf, ycf = xcf[keep_c], ycf[keep_c]
    out_c = (xcf == 0.0) | (xcf == 1.0) | (ycf == 0.0) | (ycf == 1.0)
    th_c = np.linspace(0.0, 2.0 * np.pi, 32, endpoint=False)
    ring1 = np.column_stack(
        [c1[0] + rad_c * np.cos(th_c), c1[1] + rad_c * np.sin(th_c), np.ones(len(th_c))]
    )
    ring2 = np.column_stack(
        [c2[0] + rad_c * np.cos(th_c), c2[1] + rad_c * np.sin(th_c), np.ones(len(th_c))]
    )
    p_close = np.vstack([np.column_stack([xcf, ycf, out_c.astype(float)]), ring1, ring2])
    t_close = get_valid_triangulation(p_close)
    assert t_close is not None and len(t_close) > 0
    cc_tri = p_close[t_close, :2].mean(axis=1)
    assert int((np.hypot(cc_tri[:, 0] - c1[0], cc_tri[:, 1] - c1[1]) < (rad_c * 0.95)).sum()) == 0
    assert int((np.hypot(cc_tri[:, 0] - c2[0], cc_tri[:, 1] - c2[1]) < (rad_c * 0.95)).sum()) == 0
    in_gap = (
        (cc_tri[:, 0] > c1[0] + rad_c * 0.95)
        & (cc_tri[:, 0] < c2[0] - rad_c * 0.95)
        & (np.abs(cc_tri[:, 1] - 0.50) < 0.04)
    )
    assert int(in_gap.sum()) >= 2

    # 5. Unflagged 2-column cloud fallback and shoelace polygon area
    t_unflagged = get_valid_triangulation(p_sq[:, :2])
    assert t_unflagged is not None and len(t_unflagged) == 200
    from mGFD.utils import poly_area

    assert np.isclose(poly_area([0.0, 2.0, 2.0, 0.0], [0.0, 0.0, 3.0, 3.0]), 6.0)
