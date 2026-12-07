# Multi-Format I/O and Visualization

`mGFD.io`, `mGFD.utils.adapters`, and `mGFD.viz` handle cloud loading, tabular and NetCDF solution exchange, boundary-aware 3D plotting, and ParaView exports.

## Loading point clouds (`Cloud.from_file` / `load_cloud`)

`Cloud.from_file()` detects formats automatically from the file extension:

| Format | Extensions | Notes |
| :--- | :--- | :--- |
| Delimited text | `.csv`, `.txt`, `.dat` | Auto-detects comma, semicolon, or whitespace delimiters; 2 or 3 columns |
| NumPy binary | `.npy`, `.npz` | Direct `(N, 3)` array or named key inside `.npz` |
| Mesh / VTK | `.vtk`, `.vtp`, `.vtu`, `.ply`, `.stl`, `.obj` | Loaded via PyVista; extracts topological boundary flags when no `Flag` array exists |
| GIS | `.json`, `.geojson` | Supports `Point`, `MultiPoint`, `LineString`, `Polygon`, and `MultiPolygon` with holes |
| Tabular / Grid (`[io]`) | `.parquet`, `.xlsx`, `.xls`, `.nc` | Optional soft dependencies (`pandas`, `xarray`, `pyarrow`, `openpyxl`, `netCDF4`) |

```python
from mGFD.oop import Cloud

cloud = Cloud.from_file("domain.geojson")
cloud_vtk = Cloud.from_file("surface.vtp")
```

## Saving solutions and Pandas/Xarray adapters

`SolverResult` exports directly to multiple formats or in-memory scientific tables:

```python
# Multi-format disk export
result.save("solution.csv")
result.save("solution.npz")
result.save("solution.parquet")   # requires pip install "mGFD[io]"
result.save("solution.nc")        # requires pip install "mGFD[io]"

# In-memory DataFrame / Dataset conversion
df = result.to_dataframe()
ds = result.to_xarray()
```

## Boundary-aware triangulation and ParaView export

Standard Delaunay triangulations bridge across concave bays and interior islands. `mGFD.utils.get_valid_triangulation()` respects boundary flags (`p[:, 2]`), chains interior and island boundary loops via Shapely polygon nesting, and bounds interior simplices against local KD-tree spacing. Closely spaced islands (such as the four islands in Lake Pátzcuaro or three islands in Lake Huron) remain cleanly separated in both Matplotlib plots and ParaView exports.

```python
# Matplotlib 3D surface or FFmpeg-accelerated MP4/GIF animation
result.plot(save_path="solution.png")

# ParaView .vtp (stationary) or time-series .pvd + .vtp (transient)
result.export_vtk("output/solution", field_name="u")
```
