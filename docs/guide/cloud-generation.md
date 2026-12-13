# Point Cloud Generation

`mGFD.cloud_generator` builds structured regular grids and organic Poisson-disk point clouds inside arbitrary 2D polygons, multi-region domains, and basins with interior islands or voids. Every generated cloud uses the standard `(N, 3)` array format `[x, y, flag]` (`flag = 0` interior, `flag = 1` boundary).

## Python API (`Cloud` and functional interface)

Use `Cloud.generate_natural` for isotropic unstructured clouds (Poisson-disk sampling plus Lloyd-Voronoi relaxation) or `Cloud.generate_regular` for Cartesian interior grids clipped to irregular boundaries:

```python
from mGFD import Cloud

# Natural Poisson-disk cloud with Lloyd relaxation
cloud_nat = Cloud.generate_natural(
    csv_contour="lake_contours.csv",
    output_csv="lake_cloud.csv",
    cloud_size=0.015,
    preserve_boundary=False,
    save=True,
)

# Regular Cartesian interior grid clipped to the same polygon
cloud_reg = Cloud.generate_regular(
    csv_contour="lake_contours.csv",
    output_csv="lake_regular.csv",
    cloud_size=0.015,
)
```

## Input geometry formats

`load_regions` accepts both tabular contour CSVs and GIS GeoJSON/JSON polygons:

- **CSV contours:** columns `x, y` for a single closed boundary, or multi-region/hole polygons separated by blank rows or a region-ID column.
- **GeoJSON / JSON:** `Polygon` and `MultiPolygon` features (outer rings and interior island holes are parsed directly into Shapely polygons).

## Graphical contour editor (`mGFD CloudGenerator`)

Contours for irregular shapes, geographic basins, and multi-island domains can be created visually in the [mGFD CloudGenerator](https://malla.umich.mx/CloudGenerator/) web application. The browser interface lets you load a reference image or map, trace outer boundaries and interior holes interactively, and download formatted CSV contour files directly compatible with `Cloud.generate_natural()`, `Cloud.generate_regular()`, and `mgfd-cloud generate`. For implementation details, see Pedraza-Jiménez et al. (2025) in *Software Impacts* ([DOI: 10.1016/j.simpa.2024.100721](https://doi.org/10.1016/j.simpa.2024.100721)).

## Boundary preservation and automatic spacing guard

- `preserve_boundary=True` retains the exact input boundary vertices in cyclic order without resampling, removes duplicate closing vertices automatically, and warns when the ratio $h_{\text{interior}} / h_{\text{boundary}}$ exceeds `3.0`.
- When `cloud_size=None`, `calculate_cloud_size()` estimates spacing from the boundary vertices while enforcing a domain-scale lower bound $h_{\text{safe\_min}} = \max(\Delta x, \Delta y) / 250.0$ so ultra-dense CAD/GIS contours never trigger out-of-memory node explosions.

## Command-line interface (`mgfd-cloud`)

Installing `mGFD` exposes the `mgfd-cloud` CLI with two subcommands (`generate` and `reduce`):

```bash
# Generate a natural point cloud from a CSV or GeoJSON boundary
mgfd-cloud generate -i lake_contours.csv -o lake_cloud.csv -m natural -d 2

# Preserve exact raw boundary vertices
mgfd-cloud generate -i basin.geojson -o basin_cloud.csv -m natural --preserve-boundary

# Downsample an existing dense cloud by integer multiplier
mgfd-cloud reduce -i dense_cloud.csv -o coarse_cloud.csv --multiplier 2
```
