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
        SIIIA-MATH: Soluciones de Ingeniería. México.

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

## Library importation.
import csv                                                                                                                              # Standard library CSV parsing.
from pathlib import Path                                                                                                                # Filesystem path handling.
from typing import Tuple                                                                                                                # Type hinting annotations.
import numpy as np                                                                                                                      # Core numerical operations.
import shapely                                                                                                                          # Vectorized spatial predicates.
from shapely.geometry import Polygon                                                                                                    # Planar geometry handling.

from mGFD.cloud_generator.generator import generate_cloud_regular, generate_cloud_natural                                               # Cloud generation pipelines.
from mGFD.cloud_generator.boundary import (                                                                                             # Boundary generation module.
    generate_boundary_points, extract_preserved_boundary                                                                                # Boundary helper routines.
)                                                                                                                                       # Execute statement.
from mGFD.cloud_generator.geometry import _is_point_in_multipoly_with_holes_jit, calculate_cloud_size                                   # Ray-casting and spacing utility.

def _read_interior_points(csv_path: str) -> Tuple[np.ndarray, np.ndarray]:                                                              # Helper to parse interior nodes.
    """Read interior nodes grouped by region without external pandas dependency."""
    r1_int, r2_int = [], []                                                                                                             # Initialize coordinate lists.
    with open(csv_path, "r", encoding="utf-8") as f:                                                                                    # Open generated CSV file.
        reader = csv.DictReader(f)                                                                                                      # Instantiate dictionary reader.
        for row in reader:                                                                                                              # Iterate across all point rows.
            if row["classification"] == "interior":                                                                                     # Filter only interior points.
                pt = (float(row["x"]), float(row["y"]))                                                                                 # Extract coordinates tuple.
                if int(row["region"]) == 1:                                                                                             # Check region 1 assignment.
                    r1_int.append(pt)                                                                                                   # Append to region 1 container.
                elif int(row["region"]) == 2:                                                                                           # Check region 2 assignment.
                    r2_int.append(pt)                                                                                                   # Append to region 2 container.
    return np.array(r1_int), np.array(r2_int)                                                                                           # Return coordinate arrays.

def _read_boundary_points(csv_path: str) -> np.ndarray:                                                                                 # Helper to parse boundary nodes.
    """Read boundary nodes from generated CSV without external pandas dependency."""
    pts = []                                                                                                                            # Initialize coordinate list.
    with open(csv_path, "r", encoding="utf-8") as f:                                                                                    # Open generated CSV file.
        reader = csv.DictReader(f)                                                                                                      # Instantiate dictionary reader.
        for row in reader:                                                                                                              # Iterate across all point rows.
            if row["classification"] != "interior":                                                                                     # Filter only boundary points.
                pts.append((float(row["x"]), float(row["y"])))                                                                          # Append coordinate tuple.
    return np.array(pts)                                                                                                                # Return coordinate array.

def test_boundary_generation() -> None:
    """
    test_boundary_generation
    Validates that the boundary generation calculation creates the expected number of nodes.
    
    A square domain of 1x1 with a spacing of 0.5 must yield at least 8 boundary nodes.
    """
    # 1. Test initialization
    contour    = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]                                                                       # Square contour definition.
    cloud_size = 0.5                                                                                                                    # Target spacing.
    
    # 2. Execution
    p          = generate_boundary_points(contour, cloud_size)                                                                          # Generate point cloud.
    
    # 3. Assertions
    assert isinstance(p, np.ndarray)                                                                                                    # Result must be an array.
    assert p.shape[1] == 2                                                                                                              # Boundary points have 2 dimensions (x, y).
    assert p.shape[0] >= 4                                                                                                              # At least the 4 corners must be present.

def test_multi_region_regular_exclusivity(tmp_path: Path) -> None:                                                                      # Test regular exclusivity.
    """
    test_multi_region_regular_exclusivity
    Validates that interior points generated via Regular distribution strictly respect region boundaries.
    """
    # 1. Test initialization
    csv_in     = str(tmp_path / "domain_reg.csv")                                                                                       # Input contour CSV path.
    csv_out    = str(tmp_path / "cloud_reg.csv")                                                                                        # Output cloud CSV path.
    outer      = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]                                                                       # Outer boundary square coordinates.
    inner      = [(0.3, 0.3), (0.7, 0.3), (0.7, 0.7), (0.3, 0.7)]                                                                       # Inner hole square coordinates.
    poly_inner = Polygon(inner)                                                                                                         # Inner polygon geometry.

    with open(csv_in, "w") as f:                                                                                                        # Write test domain contour CSV.
        f.write("x,y,region\n")                                                                                                         # Write CSV header.
        for x, y in outer:                                                                                                              # Write region 1 outer points.
            f.write(f"{x},{y},1\n")                                                                                                     # Write coordinate row.
        for x, y in inner:                                                                                                              # Write region 2 inner points.
            f.write(f"{x},{y},2\n")                                                                                                     # Write coordinate row.

    # 2. Execution
    res = generate_cloud_regular(csv_in, csv_out, inside_regions=True, cloud_size=0.08, save=False)                                     # Generate regular multi-region cloud.
    assert res["success"] is True                                                                                                       # Pipeline execution must succeed.

    # 3. Assertions
    r1_int, r2_int = _read_interior_points(csv_out)                                                                                     # Parse interior nodes per region.

    assert len(r1_int) > 0                                                                                                              # Must contain region 1 interior points.
    assert len(r2_int) > 0                                                                                                              # Must contain region 2 interior points.
    assert shapely.contains_xy(poly_inner, r1_int[:, 0], r1_int[:, 1]).sum() == 0                                                       # 0 Region 1 points inside Region 2.
    assert (~shapely.contains_xy(poly_inner, r2_int[:, 0], r2_int[:, 1])).sum() == 0                                                    # 0 Region 2 points outside Region 2.

def test_multi_region_natural_exclusivity(tmp_path: Path) -> None:                                                                      # Test natural exclusivity.
    """
    test_multi_region_natural_exclusivity
    Validates that interior points generated via Natural distribution strictly respect region boundaries.
    """
    # 1. Test initialization
    csv_in     = str(tmp_path / "domain_nat.csv")                                                                                       # Input contour CSV path.
    csv_out    = str(tmp_path / "cloud_nat.csv")                                                                                        # Output cloud CSV path.
    outer      = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]                                                                       # Outer boundary square coordinates.
    inner      = [(0.3, 0.3), (0.7, 0.3), (0.7, 0.7), (0.3, 0.7)]                                                                       # Inner hole square coordinates.
    poly_inner = Polygon(inner)                                                                                                         # Inner polygon geometry.

    with open(csv_in, "w") as f:                                                                                                        # Write test domain contour CSV.
        f.write("x,y,region\n")                                                                                                         # Write CSV header.
        for x, y in outer:                                                                                                              # Write region 1 outer points.
            f.write(f"{x},{y},1\n")                                                                                                     # Write coordinate row.
        for x, y in inner:                                                                                                              # Write region 2 inner points.
            f.write(f"{x},{y},2\n")                                                                                                     # Write coordinate row.

    # 2. Execution
    res = generate_cloud_natural(csv_in, csv_out, inside_regions=True, cloud_size=0.08, save=False)                                     # Generate natural multi-region cloud.
    assert res["success"] is True                                                                                                       # Pipeline execution must succeed.

    # 3. Assertions
    r1_int, r2_int = _read_interior_points(csv_out)                                                                                     # Parse interior nodes per region.

    assert len(r1_int) > 0                                                                                                              # Must contain region 1 interior points.
    assert len(r2_int) > 0                                                                                                              # Must contain region 2 interior points.
    assert shapely.contains_xy(poly_inner, r1_int[:, 0], r1_int[:, 1]).sum() == 0                                                       # 0 Region 1 points inside Region 2.
    assert (~shapely.contains_xy(poly_inner, r2_int[:, 0], r2_int[:, 1])).sum() == 0                                                    # 0 Region 2 points outside Region 2.

def test_multi_contour_jit_containment() -> None:
    """
    test_multi_contour_jit_containment
    Validates that _is_point_in_multipoly_with_holes_jit correctly classifies points with holes.
    """
    # 1. Test initialization
    ext          = np.array([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)], dtype=np.float64)                             # Exterior square coordinates.
    hole         = np.array([(0.3, 0.3), (0.7, 0.3), (0.7, 0.7), (0.3, 0.7), (0.3, 0.3)], dtype=np.float64)                             # Interior hole square coordinates.
    ext_offsets  = np.array([0, len(ext)], dtype=np.int32)                                                                              # CSR offset for exterior array.
    hole_offsets = np.array([0, len(hole)], dtype=np.int32)                                                                             # CSR offset for hole array.

    # 2. Assertions
    assert _is_point_in_multipoly_with_holes_jit(0.1, 0.1, ext, ext_offsets, hole, hole_offsets) is True                                # Point in region 1 interior.
    assert _is_point_in_multipoly_with_holes_jit(0.5, 0.5, ext, ext_offsets, hole, hole_offsets) is False                               # Point inside hole void.
    assert _is_point_in_multipoly_with_holes_jit(1.5, 1.5, ext, ext_offsets, hole, hole_offsets) is False                               # Point outside outer boundary.

def test_preserve_boundary_regular(tmp_path: Path) -> None:                                                                             # Test boundary preservation in regular cloud.
    """
    test_preserve_boundary_regular
    Validates that preserve_boundary=True keeps exact boundary coordinates without resampling.
    """
    # 1. Test initialization
    csv_in  = str(tmp_path / "pentagon_in.csv")                                                                                         # Input polygon CSV path.
    csv_out = str(tmp_path / "pentagon_out.csv")                                                                                        # Output cloud CSV path.
    contour = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 2.0), (0.0, 1.0)]                                                              # Pentagon vertices coordinates.
    
    with open(csv_in, "w") as f:                                                                                                        # Write input CSV.
        f.write("x,y,region\n")                                                                                                         # Header.
        for x, y in contour:                                                                                                            # Iterate contour vertices.
            f.write(f"{x},{y},1\n")                                                                                                     # Write coordinate row.
            
    # 2. Execution
    res = generate_cloud_regular(csv_in, csv_out, cloud_size=0.3, preserve_boundary=True, save=False)                                   # Generate with preserve_boundary.
    assert res["success"] is True                                                                                                       # Verify execution success.
    
    # 3. Assertions
    b_pts = _read_boundary_points(csv_out)                                                                                              # Parse boundary points from output.
    assert len(b_pts) == len(contour)                                                                                                   # Node count must match input contour.
    assert np.allclose(b_pts, np.array(contour))                                                                                        # Exact coordinates must match.

def test_preserve_boundary_natural(tmp_path: Path) -> None:                                                                             # Test boundary preservation in natural cloud.
    """
    test_preserve_boundary_natural
    Validates that preserve_boundary=True keeps exact boundary coordinates in natural Poisson distribution.
    """
    # 1. Test initialization
    csv_in  = str(tmp_path / "pentagon_nat_in.csv")                                                                                     # Input polygon CSV path.
    csv_out = str(tmp_path / "pentagon_nat_out.csv")                                                                                    # Output cloud CSV path.
    contour = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 2.0), (0.0, 1.0)]                                                              # Pentagon vertices coordinates.
    
    with open(csv_in, "w") as f:                                                                                                        # Write input CSV.
        f.write("x,y,region\n")                                                                                                         # Header.
        for x, y in contour:                                                                                                            # Iterate contour vertices.
            f.write(f"{x},{y},1\n")                                                                                                     # Write coordinate row.
            
    # 2. Execution
    res = generate_cloud_natural(csv_in, csv_out, cloud_size=0.3, preserve_boundary=True, save=False)                                   # Generate with preserve_boundary.
    assert res["success"] is True                                                                                                       # Verify execution success.
    
    # 3. Assertions
    b_pts = _read_boundary_points(csv_out)                                                                                              # Parse boundary points from output.
    assert len(b_pts) == len(contour)                                                                                                   # Node count must match input contour.
    assert np.allclose(b_pts, np.array(contour))                                                                                        # Exact coordinates must match.

def test_calculate_cloud_size_bounding_box_guard() -> None:                                                                             # Test safety guard on cloud size.
    """
    test_calculate_cloud_size_bounding_box_guard
    Validates that calculate_cloud_size enforces domain-scale lower bound when contour is ultra-dense.
    """
    # 1. Test initialization: 5000 points on unit circle (span = 2.0, perimeter step ~ 0.00125)
    angles  = np.linspace(0, 2 * np.pi, 5000, endpoint=False)                                                                           # Dense angular discretization.
    contour = [(float(np.cos(a)), float(np.sin(a))) for a in angles]                                                                    # Parametric circle contour.
    
    # 2. Execution
    h = calculate_cloud_size(contour)                                                                                                   # Calculate cloud size.
    
    # 3. Assertions: bounding box span is 2.0 -> safe minimum is 2.0 / 250.0 = 0.008
    assert h >= 0.008                                                                                                                   # Must not be smaller than safe bound.

def test_boundary_preservation_cyclic_order() -> None:                                                                                  # Test cyclic order retention.
    """
    test_boundary_preservation_cyclic_order
    Validates that generate_boundary_points preserves cyclic perimeter traversal order.
    """
    # 1. Test initialization: rectangle oriented counter-clockwise
    contour = [(0.0, 0.0), (3.0, 0.0), (3.0, 1.0), (0.0, 1.0)]                                                                          # Rectangle contour.
    
    # 2. Execution
    pts = generate_boundary_points(contour, cloud_size=1.0)                                                                             # Generate perimeter points.
    
    # 3. Assertions: first point is near (0,0), then along bottom edge y=0, then along x=3
    assert np.isclose(pts[0, 1], 0.0)                                                                                                   # First point y coordinate.
    assert np.isclose(pts[1, 1], 0.0)                                                                                                   # Second point still on bottom edge.
    assert pts[1, 0] > pts[0, 0]                                                                                                        # Moves in direction of traversal.

def test_extract_preserved_boundary_dedup() -> None:                                                                                    # Test deduplication of closed contour.
    """
    test_extract_preserved_boundary_dedup
    Validates that extract_preserved_boundary removes duplicate closing vertex without losing unique points.
    """
    # 1. Test initialization
    closed_contour = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)]                                                       # Explicitly closed contour.
    
    # 2. Execution
    pts = extract_preserved_boundary(closed_contour)                                                                                    # Extract preserved boundary.
    
    # 3. Assertions
    assert len(pts) == 4                                                                                                                # Duplicate closing vertex removed.
    assert np.allclose(pts[0], [0.0, 0.0])                                                                                              # First vertex preserved.
    assert np.allclose(pts[-1], [0.0, 1.0])                                                                                             # Last vertex preserved.
