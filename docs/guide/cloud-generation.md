# Building Point Clouds

Every simulation in `mGFD` begins with a `Cloud`: a set of 2D coordinates `(x, y)` paired with a boundary flag (`0` interior, `1` outer boundary, `2` interior island). You can create simple test shapes in one line, generate irregular clouds from polygons, or load existing files.

## Quick built-in shapes (no files required)

For prototyping, classroom exercises, or verifying convergence rates, start with `Cloud.unit_square()` or `Cloud.disk()`:

```python
from mGFD import Cloud

# Regular or lightly perturbed rectangle
square = Cloud.unit_square(n=31, x_bounds=(0.0, 2.0), y_bounds=(0.0, 1.0))
irregular_square = Cloud.unit_square(n=31, jitter=0.15, seed=42)

# Circular disk with concentric rings
disk = Cloud.disk(n_radial=14, radius=1.0, center=(0.0, 0.0), jitter=0.12, seed=42)

print(len(square), len(disk))
```

Setting `jitter` between `0.10` and `0.20` displaces interior nodes randomly while keeping all perimeter points fixed, which lets you test unstructured accuracy in seconds.

## Generating clouds from custom polygons

When your domain is a lake, airfoil, mechanical part, or basin with holes, supply closed boundary polygons in CSV or GeoJSON format and choose between two sampling styles:

=== "Natural cloud (recommended)"

    `Cloud.generate_natural()` distributes interior points using Poisson-disk sampling with Lloyd relaxation so spacing stays isotropic around curved walls and islands:

    ```python
    from mGFD import Cloud

    cloud = Cloud.generate_natural(
        csv_contour="lake_contours.csv",
        output_csv="lake_cloud.csv",
        cloud_size=0.015,
        preserve_boundary=False,
        save=True,
    )
    ```

=== "Regular interior grid"

    `Cloud.generate_regular()` places a Cartesian interior grid inside the same polygon boundaries:

    ```python
    from mGFD import Cloud

    cloud = Cloud.generate_regular(
        csv_contour="lake_contours.csv",
        output_csv="lake_regular.csv",
        cloud_size=0.015,
    )
    ```

### Tracing real shapes visually with `mGFD CloudGenerator`

You do not have to digitize coordinates by hand. Open the [mGFD CloudGenerator](https://malla.umich.mx/CloudGenerator/) web application in your browser, load a satellite map or reference image, trace the outer shoreline and any interior holes, and download a formatted CSV contour file ready for `Cloud.generate_natural()` or `mgfd-cloud generate`. See Pedraza-Jiménez et al. (2025) in *Software Impacts* ([DOI: 10.1016/j.simpa.2024.100721](https://doi.org/10.1016/j.simpa.2024.100721)).

### Accepted contour file formats

| Input format | How polygons are structured |
| :--- | :--- |
| CSV contours (`.csv`) | Columns `x, y` for one closed loop, or multiple outer/island loops separated by blank rows or a region-ID column |
| GeoJSON / JSON (`.geojson`, `.json`) | Standard `Polygon` and `MultiPolygon` features; interior rings become island holes (`flag = 2`) automatically |

## Command-line tool (`mgfd-cloud`)

Installing `mGFD` adds the `mgfd-cloud` CLI with two subcommands, `generate` and `reduce`:

```bash
# Build a natural point cloud from a CSV or GeoJSON contour
mgfd-cloud generate -i lake_contours.csv -o lake_cloud.csv -m natural -d 2

# Keep the exact input boundary vertices without resampling
mgfd-cloud generate -i basin.geojson -o basin_cloud.csv -m natural --preserve-boundary

# Coarsen an existing dense cloud by an integer spacing multiplier
mgfd-cloud reduce -i dense_cloud.csv -o coarse_cloud.csv --multiplier 2
```

## Building a cloud from your own NumPy array

If you already computed `(x, y)` coordinates in Python, stack a third column of integer flags and pass the array to `Cloud.from_array()`:

```python
import numpy as np
from mGFD import Cloud

# Suppose points has shape (N, 3): [x, y, flag]
points = np.column_stack([x_coords, y_coords, flags])
cloud = Cloud.from_array(points)
```

??? note "Under the hood: Bridson sampling, boundary preservation, and spacing guards"
    Natural clouds sample interior nodes directly over the domain bounding rectangle with a Numba-compiled 2D Bridson Poisson-disk grid, relax them with 5 Voronoi-based Lloyd steps using safe-radius boundary guards, and classify boundary vs interior nodes with parallel Numba exact point-to-segment distance checks. When `preserve_boundary=True`, `mGFD` retains the exact input boundary vertices in cyclic order, removes duplicate closing vertices, and warns if the interior-to-boundary spacing ratio exceeds `3.0`. When `cloud_size=None`, `calculate_cloud_size()` estimates a default spacing from boundary segment lengths while enforcing a safe lower bound $h_{\text{safe\_min}} = \max(\Delta x, \Delta y) / 250.0$, preventing ultra-dense GIS or CAD contours from causing out-of-memory node explosions.

Next step: assign boundary physics to your cloud in [Boundary Conditions](boundary-conditions.md).
