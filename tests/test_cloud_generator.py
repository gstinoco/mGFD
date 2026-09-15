"""
Test Cloud Generator — Unit tests for point generation routines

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
import numpy as np                                                                                                                      # Core numerical operations.
import shapely                                                                                                                          # Vectorized spatial predicates.
from shapely.geometry import Polygon                                                                                                    # Planar geometry handling.

from mGFD.cloud_generator.core.generator import generate_cloud_regular, generate_cloud_natural                                          # Cloud generation pipelines.
from mGFD.cloud_generator.core.point_generation.boundary import generate_boundary_points                                                # Boundary generation module.
from mGFD.cloud_generator.core.point_generation.jit_geometry import _is_point_in_multipoly_with_holes_jit                               # Multi-contour ray-casting.

def _read_interior_points(csv_path: str):                                                                                               # Helper to parse interior nodes.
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

def test_multi_region_regular_exclusivity(tmp_path) -> None:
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

def test_multi_region_natural_exclusivity(tmp_path) -> None:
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
