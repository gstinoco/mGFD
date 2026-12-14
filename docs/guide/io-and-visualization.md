# I/O and Visualization

`mGFD` reads point clouds from tabular, NumPy, mesh, and GIS files, exports solved fields to scientific formats and ParaView, and renders boundary-aware 3D plots and animations that keep concave bays and interior islands open.

## Loading point clouds (`Cloud.from_file`)

Pass any supported file path to `Cloud.from_file()`; format detection happens automatically from the extension:

```python
from mGFD import Cloud

cloud_csv = Cloud.from_file("lake_cloud.csv")
cloud_gis = Cloud.from_file("basin.geojson")
cloud_vtk = Cloud.from_file("surface.vtp")
```

| Format family | File extensions | Notes |
| :--- | :--- | :--- |
| Delimited text | `.csv`, `.txt`, `.dat` | Detects comma, semicolon, or whitespace delimiters; 2 or 3 columns |
| NumPy binary | `.npy`, `.npz` | Direct `(N, 3)` array or named key inside `.npz` (`key="points"`) |
| 3D Mesh / VTK | `.vtk`, `.vtp`, `.vtu`, `.ply`, `.stl`, `.obj` | Loaded via PyVista; extracts boundary flags automatically when none are stored |
| GIS | `.json`, `.geojson` | Reads `Point`, `MultiPoint`, `LineString`, `Polygon`, and `MultiPolygon` with holes |
| Tabular & NetCDF (`[io]`) | `.parquet`, `.xlsx`, `.xls`, `.nc` | Enabled with `pip install "mGFD[io]"` |

## Saving solutions and scientific tables

`SolverResult` writes directly to disk or converts in memory to Pandas and Xarray containers:

```python
# Save to disk (format inferred from extension)
result.save("solution.csv")
result.save("solution.npz")
result.save("solution.parquet")   # Requires pip install "mGFD[io]"
result.save("solution.nc")        # Requires pip install "mGFD[io]"

# Convert in memory for data analysis
df = result.to_dataframe()
ds = result.to_xarray()
```

## 3D plots, animations, and ParaView export

Calling `result.plot()` automatically draws a 3D surface for stationary PDEs or an animated evolution for transient PDEs. To inspect large fields interactively in ParaView, call `result.export_vtk()`:

```python
# Display or save Matplotlib 3D surfaces (.png) and animations (.mp4 / .gif)
result.plot(save=True, show=False, filename="lake_solution", title="Lake Simulation")

# Export ParaView .vtp (stationary) or time-series .pvd + .vtp (transient)
result.export_vtk("output/lake_solution.vtp")
```

<figure class="mgfd-figure" markdown="block">
<div class="mgfd-figure-grid-2" markdown="span">
![Poisson perspective view on Lake Pátzcuaro](../Patzcuaro/Poisson_Approximation.png)
![Poisson top view on Lake Pátzcuaro](../Patzcuaro/Poisson_Approximation_top.png)
</div>
<figcaption markdown="span">Perspective and top-view stationary surfaces exported by <code>result.plot(save=True)</code> on Lake Pátzcuaro, preserving all four interior island holes.</figcaption>
</figure>

??? note "Under the hood: why concave bays and islands stay open in plots"
    Standard unconstrained Delaunay triangulation fills the convex hull of a point set, bridging across bays and covering interior islands with false triangles. `mGFD.utils.get_valid_triangulation()` reads node flags (`p[:, 2]`), reconstructs nested outer and island polygons with Shapely, and removes triangles whose centroids fall outside the water or whose edges exceed local KD-tree spacing. Both Matplotlib plots and ParaView `.vtp` exports use this filtered surface.

Next step: if you want the complete equations and numerical proofs behind `mGFD`, read [Mathematical Model](mathematical-model.md).
