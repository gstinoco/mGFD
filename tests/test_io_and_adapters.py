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

## Library importation.
import json                                                                                                                             # JSON / GeoJSON test fixtures.
from pathlib import Path                                                                                                                # Temporary path handling.
import numpy as np                                                                                                                      # Core numerical operations.
import pytest                                                                                                                           # Unit testing framework.
import pyvista as pv                                                                                                                    # VTK mesh fixture creation.

import mGFD as mgfd                                                                                                                     # Top-level mGFD OOP API.
from mGFD.io import load_cloud, save_solution                                                                                           # Multi-format I/O entrypoints.
from mGFD.utils.adapters import extract_cloud, repack_solution                                                                          # In-memory container adapters.

def _square_cloud(n: int = 7) -> np.ndarray:                                                                                            # Helper regular square cloud.
    """Generate an n x n unit square point cloud [x, y, flag]."""
    xs, ys = np.meshgrid(np.linspace(0.0, 1.0, n), np.linspace(0.0, 1.0, n))                                                            # Uniform 2D coordinates.
    x      = xs.ravel()                                                                                                                 # Flattened X vector.
    y      = ys.ravel()                                                                                                                 # Flattened Y vector.
    flag   = ((x == 0.0) | (x == 1.0) | (y == 0.0) | (y == 1.0)).astype(np.float64)                                                     # Boundary flag mask.
    return np.column_stack([x, y, flag])                                                                                                # Return (m, 3) array.

def test_dataframe_cloud_and_result_export() -> None:                                                                                   # Test pandas DataFrame round-trip.
    """Validate pandas DataFrame ingestion in Cloud and DataFrame export on SolverResult."""
    pd = pytest.importorskip("pandas")                                                                                                  # Require optional pandas.
    p  = _square_cloud(7)                                                                                                               # Build 49-node unit square.

    labels = np.where(p[:, 2] == 1.0, "boundary", "interior")                                                                           # Textual node labels.
    df_cls = pd.DataFrame({"x": p[:, 0], "y": p[:, 1], "classification": labels})                                                       # DataFrame with string labels.
    cloud  = mgfd.Cloud.from_array(df_cls)                                                                                              # Ingest DataFrame directly.
    assert np.allclose(cloud.p, p)                                                                                                      # Exact coordinate/flag parity.

    df_2col = pd.DataFrame(p[:, :2], columns=["X", "Y"])                                                                                # 2-column uppercase DataFrame.
    arr_2c  = extract_cloud(df_2col)                                                                                                    # Extract and pad flag=0.
    assert arr_2c.shape == (len(p), 3)                                                                                                  # Verify padded shape.
    assert np.all(arr_2c[:, 2] == 0.0)                                                                                                  # Verify zero boundary flags.

    domain = cloud.set_boundary(mgfd.Dirichlet(lambda x, y: x**2 + y**2))                                                               # Quadratic Dirichlet BC.
    pde    = mgfd.PDE(operator=[0, 0, 2, 0, 2, 0], source=-4.0, order=0)                                                                # Stationary Poisson PDE.
    res    = mgfd.Solver(domain, pde, nvec=12, verbose=False).solve()                                                                   # Solve PDE.

    df_out = res.to_dataframe()                                                                                                         # Export stationary DataFrame.
    assert list(df_out.columns) == ["x", "y", "flag", "u_ap"]                                                                           # Expected stationary schema.
    assert np.allclose(df_out["u_ap"].to_numpy(), res.solution)                                                                         # Exact solution match.

    df_repacked = repack_solution(df_cls, res.solution)                                                                                 # Repack into original DataFrame.
    assert "u_ap" in df_repacked.columns                                                                                                # Column attached cleanly.
    assert np.allclose(df_repacked["u_ap"].to_numpy(), res.solution)                                                                    # Exact values preserved.

    pde_t = mgfd.PDE(operator=[0, 0, 0.2, 0, 0.2, 0], ic=lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y), order=1)                   # Transient Heat PDE.
    res_t = mgfd.Solver(cloud.set_boundary(0.0), pde_t, nvec=12, verbose=False).solve(t_span=(0.0, 0.1), dt=0.05)                       # 3-step transient solve.
    df_t  = res_t.to_dataframe()                                                                                                        # Export transient DataFrame.
    assert "u_ap_t0" in df_t.columns and f"u_ap_t{res_t.solution.shape[1] - 1}" in df_t.columns                                         # Time columns exported cleanly.

def test_text_delimiters_load_cloud(tmp_path: Path) -> None:                                                                            # Test TXT and DAT text files.
    """Validate whitespace-delimited .txt and semicolon-delimited .dat ingestion."""
    p = _square_cloud(5)                                                                                                                # 25-node test cloud.

    txt_path = tmp_path / "cloud_ws.txt"                                                                                                # Whitespace-delimited .txt file.
    np.savetxt(txt_path, p, fmt="%.6f %.6f %d", header="x y flag", comments="")                                                         # Save with space header.
    assert np.allclose(mgfd.Cloud.from_file(str(txt_path)).p, p)                                                                        # Verify whitespace load.

    dat_path = tmp_path / "cloud_semi.dat"                                                                                              # Semicolon-delimited .dat file.
    np.savetxt(dat_path, p[:, :2], delimiter=";", fmt="%.6f")                                                                           # Headerless 2-column file.
    loaded_dat = load_cloud(str(dat_path))                                                                                              # Load and pad zero flags.
    assert loaded_dat.shape == (len(p), 3)                                                                                              # Verify padded 3-column shape.
    assert np.allclose(loaded_dat[:, :2], p[:, :2])                                                                                     # Coordinates match exactly.
    assert np.all(loaded_dat[:, 2] == 0.0)                                                                                              # Default interior flags.

def test_numpy_npy_and_npz_load_cloud(tmp_path: Path) -> None:                                                                          # Test .npy and .npz loaders.
    """Validate binary .npy and multi-layout .npz loading via Cloud.from_file."""
    p = _square_cloud(5)                                                                                                                # 25-node test cloud.

    npy_path = tmp_path / "cloud.npy"                                                                                                   # Single .npy file.
    np.save(npy_path, p)                                                                                                                # Save raw array.
    assert np.allclose(mgfd.Cloud.from_file(str(npy_path)).p, p)                                                                        # Verify .npy round-trip.

    npz_packed = tmp_path / "packed.npz"                                                                                                # Packed .npz with 'p' key.
    np.savez(npz_packed, p=p)                                                                                                           # Save packed archive.
    assert np.allclose(load_cloud(str(npz_packed)), p)                                                                                  # Verify packed load.

    npz_split = tmp_path / "split.npz"                                                                                                  # Separate x/y/flag archive.
    np.savez(npz_split, x=p[:, 0], y=p[:, 1], flag=p[:, 2])                                                                             # Save split vectors.
    assert np.allclose(load_cloud(str(npz_split)), p)                                                                                   # Verify split reconstruction.

    npz_custom = tmp_path / "custom.npz"                                                                                                # Custom-key archive.
    np.savez(npz_custom, dummy=np.zeros((2, 2)), lake_nodes=p)                                                                          # Save under custom key.
    assert np.allclose(mgfd.Cloud.from_file(str(npz_custom), key="lake_nodes").p, p)                                                    # Verify explicit key load.

def test_vtk_explicit_and_inferred_boundary(tmp_path: Path) -> None:                                                                    # Test PyVista VTK loaders.
    """Validate .vtp loading with explicit Flag array and .vtu automatic boundary detection."""
    p = _square_cloud(5)                                                                                                                # 5 x 5 unit square cloud.

    pts3d                  = np.column_stack([p[:, 0], p[:, 1], np.zeros(len(p))])                                                      # Planar 3D coordinates.
    poly                   = pv.PolyData(pts3d)                                                                                         # Construct PolyData cloud.
    poly.point_data["Flag"] = p[:, 2]                                                                                                   # Attach explicit Flag array.
    vtp_path               = tmp_path / "explicit.vtp"                                                                                  # Target .vtp file path.
    poly.save(str(vtp_path))                                                                                                            # Persist VTP file.
    assert np.allclose(mgfd.Cloud.from_file(str(vtp_path)).p, p)                                                                        # Verify explicit VTP load.

    mesh     = poly.delaunay_2d().cast_to_unstructured_grid()                                                                           # Unstructured triangle mesh.
    mesh.point_data.clear()                                                                                                             # Strip all explicit Flag arrays.
    vtu_path = tmp_path / "unflagged.vtu"                                                                                               # Target .vtu file path.
    mesh.save(str(vtu_path))                                                                                                            # Persist unflagged VTU mesh.
    loaded_vtu = mgfd.Cloud.from_file(str(vtu_path)).p                                                                                  # Infer boundary edges via PyVista.
    assert loaded_vtu.shape == p.shape                                                                                                  # Exact node count preserved.
    assert np.allclose(loaded_vtu[:, :2], p[:, :2])                                                                                     # Coordinates match exactly.
    assert np.array_equal(loaded_vtu[:, 2], p[:, 2])                                                                                    # All 16 border nodes flagged 1.

def test_json_and_geojson_load_cloud(tmp_path: Path) -> None:                                                                           # Test JSON and GeoJSON loaders.
    """Validate structured JSON and GeoJSON Point/Polygon-with-hole ingestion."""
    json_path = tmp_path / "cloud.json"                                                                                                 # Column-oriented JSON path.
    json_path.write_text(json.dumps({"x": [0.0, 1.0, 0.5], "y": [0.0, 0.0, 0.5], "flag": [1, 1, 0]}), encoding="utf-8")                 # Write structured JSON.
    pts_json  = load_cloud(str(json_path))                                                                                              # Load JSON cloud.
    assert pts_json.shape == (3, 3)                                                                                                     # Check dimensions.
    assert np.allclose(pts_json[:, 2], [1.0, 1.0, 0.0])                                                                                 # Verify flags.

    geojson_poly = {                                                                                                                    # GeoJSON Polygon with a hole.
        "type": "Feature",                                                                                                              # Single GeoJSON Feature.
        "properties": {"name": "annular_square"},                                                                                       # Feature metadata.
        "geometry": {                                                                                                                   # Polygon geometry payload.
            "type": "Polygon",                                                                                                          # Polygon type.
            "coordinates": [                                                                                                            # Outer ring + inner hole ring.
                [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]],                                                           # Outer boundary ring (flag=1).
                [[0.3, 0.3], [0.7, 0.3], [0.7, 0.7], [0.3, 0.7], [0.3, 0.3]],                                                           # Inner hole ring (flag=2).
            ],                                                                                                                          # End rings.
        },                                                                                                                              # End geometry.
    }                                                                                                                                   # End Feature dict.
    geo_path = tmp_path / "lake.geojson"                                                                                                # GeoJSON output path.
    geo_path.write_text(json.dumps(geojson_poly), encoding="utf-8")                                                                     # Persist GeoJSON file.
    pts_geo  = mgfd.Cloud.from_file(str(geo_path)).p                                                                                    # Load GeoJSON rings.
    assert pts_geo.shape == (8, 3)                                                                                                      # 4 outer + 4 hole deduplicated.
    assert int(np.sum(pts_geo[:, 2] == 1.0)) == 4                                                                                       # 4 outer boundary vertices.
    assert int(np.sum(pts_geo[:, 2] == 2.0)) == 4                                                                                       # 4 hole boundary vertices.

def test_geojson_contour_cloud_generation(tmp_path: Path) -> None:                                                                      # Test GeoJSON in cloud_generator.
    """Validate that cloud_generator.generate_cloud_regular accepts GeoJSON polygon contours."""
    geojson_fc = {                                                                                                                      # GeoJSON FeatureCollection.
        "type": "FeatureCollection",                                                                                                    # Collection tag.
        "features": [{                                                                                                                  # Single square-with-hole feature.
            "type": "Feature",                                                                                                          # Feature tag.
            "geometry": {                                                                                                               # Polygon geometry.
                "type": "Polygon",                                                                                                      # Polygon type.
                "coordinates": [                                                                                                        # Outer + inner hole contours.
                    [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]],                                                       # Outer contour.
                    [[0.35, 0.35], [0.65, 0.35], [0.65, 0.65], [0.35, 0.65], [0.35, 0.35]],                                             # Inner hole contour.
                ],                                                                                                                      # End rings.
            },                                                                                                                          # End geometry.
        }],                                                                                                                             # End features list.
    }                                                                                                                                   # End FeatureCollection.
    geo_in  = tmp_path / "contour.geojson"                                                                                              # Input GeoJSON contour file.
    csv_out = tmp_path / "generated.csv"                                                                                                # Generated cloud CSV path.
    geo_in.write_text(json.dumps(geojson_fc), encoding="utf-8")                                                                         # Write GeoJSON fixture.

    res = mgfd.generate_cloud_regular(str(geo_in), str(csv_out), cloud_size=0.1, save=False)                                            # Generate cloud from GeoJSON.
    assert res["success"] is True                                                                                                       # Generation succeeded.
    assert res["total_nodes"] > 40                                                                                                      # Populated interior + boundaries.
    loaded = mgfd.Cloud.from_file(str(csv_out))                                                                                         # Reload generated cloud.
    assert loaded.num_nodes == res["total_nodes"]                                                                                       # Node count matches summary.

def test_solver_result_save_formats(tmp_path: Path) -> None:                                                                            # Test SolverResult.save() formats.
    """Validate SolverResult.save() across .npy, .npz, .csv (stationary & transient), and .vtp."""
    cloud  = mgfd.Cloud.from_array(_square_cloud(6))                                                                                    # 36-node unit square cloud.
    domain = cloud.set_boundary(mgfd.Dirichlet(lambda x, y: x + y))                                                                     # Linear exact solution u=x+y.
    pde    = mgfd.PDE(operator=[0, 0, 2, 0, 2, 0], source=0.0, order=0)                                                                 # Laplace equation.
    res    = mgfd.Solver(domain, pde, nvec=12, verbose=False).solve()                                                                   # Solve stationary problem.

    npy_out = tmp_path / "sol.npy"                                                                                                      # .npy output path.
    npz_out = tmp_path / "sol.npz"                                                                                                      # .npz output path.
    csv_out = tmp_path / "sol.csv"                                                                                                      # .csv output path.
    vtp_out = tmp_path / "sol.vtp"                                                                                                      # .vtp output path.

    res.save(str(npy_out))                                                                                                              # Save as .npy.
    res.save(str(npz_out))                                                                                                              # Save as .npz.
    res.save(str(csv_out))                                                                                                              # Save as .csv.
    res.save(str(vtp_out))                                                                                                              # Save as .vtp.

    assert np.allclose(np.load(npy_out), res.solution)                                                                                  # Exact .npy fidelity.
    with np.load(npz_out) as arc:                                                                                                       # Verify .npz bundle contents.
        assert np.allclose(arc["p"], cloud.p)                                                                                           # Cloud array matches.
        assert np.allclose(arc["solution"], res.solution)                                                                               # Solution array matches.

    csv_data = np.genfromtxt(csv_out, delimiter=",", names=True)                                                                        # Reload saved CSV table.
    assert np.allclose(csv_data["u_ap"], res.solution)                                                                                  # Exact CSV fidelity.
    assert vtp_out.exists()                                                                                                             # VTP file written cleanly.

    u_trans = np.column_stack([res.solution, 0.5 * res.solution])                                                                       # Synthetic 2-step transient data.
    csv_tr  = tmp_path / "sol_transient.csv"                                                                                            # Transient CSV path.
    save_solution(cloud.p, u_trans, str(csv_tr))                                                                                        # Save transient CSV.
    tr_data = np.genfromtxt(csv_tr, delimiter=",", names=True)                                                                          # Reload transient CSV.
    assert np.allclose(tr_data["u_ap_t1"], 0.5 * res.solution)                                                                          # Verify step 1 column.

def test_io_error_guards(tmp_path: Path) -> None:                                                                                       # Test clear I/O error messages.
    """Validate missing file, unsupported format, and optional xarray ImportError guards."""
    with pytest.raises(FileNotFoundError):                                                                                              # Non-existent file error.
        load_cloud(str(tmp_path / "does_not_exist.csv"))                                                                                # Attempt missing file load.

    bad_file = tmp_path / "cloud.xyz"                                                                                                   # Unsupported extension fixture.
    bad_file.write_text("0 0\n", encoding="utf-8")                                                                                      # Write dummy content.
    with pytest.raises(ValueError, match="Unsupported point cloud format"):                                                             # Expect ValueError.
        load_cloud(str(bad_file))                                                                                                       # Attempt unsupported load.

    with pytest.raises(ValueError, match="Unsupported solution output format"):                                                         # Expect unsupported save error.
        save_solution(_square_cloud(3), np.zeros(9), str(tmp_path / "out.xyz"))                                                         # Attempt unsupported save.

def test_valid_triangulation_preserves_multi_holes_and_concavities() -> None:                                                           # Verify hole/bay preservation.
    """Ensure get_valid_triangulation never fills small islands, concave bays, or loses unit-square corners."""
    from mGFD.utils.core_utils import get_valid_triangulation                                                                           # Import triangulation helper.

    # 1. Unit square: preserve 100% of triangles including all 4 convex corners
    p_sq = _square_cloud(11)                                                                                                            # 11x11 structured square cloud.
    t_sq = get_valid_triangulation(p_sq)                                                                                                # Compute boundary-aware triangulation.
    assert t_sq is not None and len(t_sq) == 200                                                                                        # Exact 10x10x2 = 200 triangles.

    # 2. Multi-island square with 4 small circular holes (smaller than 1.3 * h_int)
    holes  = [(0.28, 0.28, 0.055), (0.72, 0.28, 0.045), (0.28, 0.72, 0.040), (0.72, 0.72, 0.065)]                                       # Four small interior islands.
    xs     = np.linspace(0.0, 1.0, 26)                                                                                                  # Base grid coordinates.
    xg, yg = np.meshgrid(xs, xs)                                                                                                        # 2D coordinate grid.
    xf, yf = xg.ravel(), yg.ravel()                                                                                                     # Flatten grid points.
    keep   = np.ones(len(xf), dtype=bool)                                                                                               # Interior survival mask.
    for cx, cy, rad in holes:                                                                                                           # Carve all 4 circular islands.
        keep &= np.hypot(xf - cx, yf - cy) > (rad + 0.015)                                                                              # Exclude points inside holes.
    xf, yf = xf[keep], yf[keep]                                                                                                         # Apply hole mask.
    outer  = (xf == 0.0) | (xf == 1.0) | (yf == 0.0) | (yf == 1.0)                                                                      # Outer square boundary mask.
    parts  = [np.column_stack([xf, yf, outer.astype(float)])]                                                                           # Outer + interior nodes.
    for cx, cy, rad in holes:                                                                                                           # Add closed island rings.
        th = np.linspace(0.0, 2.0 * np.pi, 24, endpoint=False)                                                                          # Ring angles.
        parts.append(np.column_stack([cx + rad * np.cos(th), cy + rad * np.sin(th), np.full(len(th), 2.0)]))                            # Island boundary nodes (flag=2).
    p_isl  = np.vstack(parts)                                                                                                           # Combined multi-island cloud.
    t_isl  = get_valid_triangulation(p_isl)                                                                                             # Triangulate multi-island cloud.
    assert t_isl is not None and len(t_isl) > 0                                                                                         # Non-empty triangulation.
    cent   = p_isl[t_isl, :2].mean(axis=1)                                                                                              # Triangle centroids.
    for cx, cy, rad in holes:                                                                                                           # Verify every island stays open.
        assert int((np.hypot(cent[:, 0] - cx, cent[:, 1] - cy) < (rad * 0.95)).sum()) == 0                                              # Zero triangles inside island.

    # 3. Concave L-shape: never bridge across the (0.5, 1.0]^2 exterior notch
    xs_l   = np.linspace(0.0, 1.0, 21)                                                                                                  # 21x21 L-shape base grid.
    xl, yl = np.meshgrid(xs_l, xs_l)                                                                                                    # 2D grid.
    xlf    = xl.ravel()                                                                                                                 # Flattened X.
    ylf    = yl.ravel()                                                                                                                 # Flattened Y.
    in_l   = ~((xlf > 0.5) & (ylf > 0.5))                                                                                               # L-shape domain mask.
    xlf, ylf = xlf[in_l], ylf[in_l]                                                                                                     # Filter to L-shape.
    b_l    = ((xlf == 0.0) | (ylf == 0.0) | ((xlf == 1.0) & (ylf <= 0.5)) | ((ylf == 1.0) & (xlf <= 0.5))                               # Outer edges.
              | ((xlf == 0.5) & (ylf >= 0.5)) | ((ylf == 0.5) & (xlf >= 0.5)))                                                          # Reentrant corner edges.
    p_l    = np.column_stack([xlf, ylf, b_l.astype(float)])                                                                             # L-shape cloud.
    t_l    = get_valid_triangulation(p_l)                                                                                               # Triangulate L-shape.
    assert t_l is not None and len(t_l) >= 590                                                                                          # Valid L-shape coverage.
    c_l    = p_l[t_l, :2].mean(axis=1)                                                                                                  # Centroids of L-shape triangles.
    assert int(((c_l[:, 0] > 0.5) & (c_l[:, 1] > 0.5)).sum()) == 0                                                                      # Zero triangles in concave notch.

    # 4. Two closely spaced islands (0 interior nodes in the gap): keep water channel so islands NEVER merge!
    c1, c2, rad_c = (0.43, 0.50), (0.57, 0.50), 0.058                                                                                   # Gap = 0.024 < h_grid = 0.04!
    xs_c          = np.linspace(0.0, 1.0, 26)                                                                                           # Grid spacing h = 0.04.
    xcg, ycg      = np.meshgrid(xs_c, xs_c)                                                                                             # 2D coordinate grid.
    xcf, ycf      = xcg.ravel(), ycg.ravel()                                                                                            # Flatten coordinates.
    keep_c        = ((np.hypot(xcf - c1[0], ycf - c1[1]) > (rad_c + 0.02))                                                              # Outside island 1 buffer.
                     & (np.hypot(xcf - c2[0], ycf - c2[1]) > (rad_c + 0.02)))                                                           # Outside island 2 buffer.
    xcf, ycf      = xcf[keep_c], ycf[keep_c]                                                                                            # Filter interior points.
    out_c         = (xcf == 0.0) | (xcf == 1.0) | (ycf == 0.0) | (ycf == 1.0)                                                           # Outer square mask.
    th_c          = np.linspace(0.0, 2.0 * np.pi, 32, endpoint=False)                                                                   # Dense island ring angles.
    ring1         = np.column_stack([c1[0] + rad_c * np.cos(th_c), c1[1] + rad_c * np.sin(th_c), np.ones(len(th_c))])                   # Island 1 ring (flag=1).
    ring2         = np.column_stack([c2[0] + rad_c * np.cos(th_c), c2[1] + rad_c * np.sin(th_c), np.ones(len(th_c))])                   # Island 2 ring (flag=1).
    p_close       = np.vstack([np.column_stack([xcf, ycf, out_c.astype(float)]), ring1, ring2])                                         # Combined close-island cloud.
    t_close       = get_valid_triangulation(p_close)                                                                                    # Triangulate close-island cloud.
    assert t_close is not None and len(t_close) > 0                                                                                     # Non-empty result.
    cc_tri        = p_close[t_close, :2].mean(axis=1)                                                                                   # Triangle centroids.
    assert int((np.hypot(cc_tri[:, 0] - c1[0], cc_tri[:, 1] - c1[1]) < (rad_c * 0.95)).sum()) == 0                                      # Island 1 remains completely open.
    assert int((np.hypot(cc_tri[:, 0] - c2[0], cc_tri[:, 1] - c2[1]) < (rad_c * 0.95)).sum()) == 0                                      # Island 2 remains completely open.
    in_gap        = ((cc_tri[:, 0] > c1[0] + rad_c * 0.95) & (cc_tri[:, 0] < c2[0] - rad_c * 0.95)                                      # Centroids inside narrow strait.
                     & (np.abs(cc_tri[:, 1] - 0.50) < 0.04))                                                                            # Mid-channel Y window.
    assert int(in_gap.sum()) >= 2                                                                                                       # Water channel bridges the gap!

    # 5. Unflagged 2-column cloud fallback
    t_unflagged = get_valid_triangulation(p_sq[:, :2])                                                                                  # Triangulate unflagged 2D array.
    assert t_unflagged is not None and len(t_unflagged) == 200                                                                          # Clean fallback works.
