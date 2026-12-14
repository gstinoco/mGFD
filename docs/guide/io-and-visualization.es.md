# Archivos y visualización

`mGFD` lee nubes de puntos desde archivos de texto, binarios de NumPy, mallas y archivos GIS, exporta soluciones a formatos científicos o ParaView y genera gráficas y animaciones 3D que respetan bahías cóncavas e islas interiores.

## Cargar nubes de puntos (`Cloud.from_file`)

Pasa cualquier ruta compatible a `Cloud.from_file()`; el formato se detecta de manera automática a partir de la extensión:

```python
from mGFD import Cloud

cloud_csv = Cloud.from_file("lake_cloud.csv")
cloud_gis = Cloud.from_file("basin.geojson")
cloud_vtk = Cloud.from_file("surface.vtp")
```

| Familia de formato | Extensiones | Notas |
| :--- | :--- | :--- |
| Texto delimitado | `.csv`, `.txt`, `.dat` | Detecta coma, punto y coma o espacios; 2 o 3 columnas |
| Binario NumPy | `.npy`, `.npz` | Arreglo `(N, 3)` directo o clave con nombre dentro de `.npz` (`key="points"`) |
| Malla 3D / VTK | `.vtk`, `.vtp`, `.vtu`, `.ply`, `.stl`, `.obj` | Se carga con PyVista; detecta etiquetas de borde si no existen |
| GIS | `.json`, `.geojson` | Lee `Point`, `MultiPoint`, `LineString`, `Polygon` y `MultiPolygon` con huecos |
| Tablas y NetCDF (`[io]`) | `.parquet`, `.xlsx`, `.xls`, `.nc` | Disponible al instalar `pip install "mGFD[io]"` |

## Guardar soluciones y tablas científicas

`SolverResult` escribe resultados directo a disco o los convierte en memoria a Pandas y Xarray:

```python
# Guardar en disco (el formato depende de la extensión)
result.save("solution.csv")
result.save("solution.npz")
result.save("solution.parquet")   # Requiere pip install "mGFD[io]"
result.save("solution.nc")        # Requiere pip install "mGFD[io]"

# Convertir en memoria para análisis de datos
df = result.to_dataframe()
ds = result.to_xarray()
```

## Gráficas 3D, animaciones y exportación a ParaView

Al llamar `result.plot()` se dibuja una superficie 3D si la EDP es estacionaria o una animación si depende del tiempo. Para inspeccionar campos grandes de forma interactiva en ParaView, usa `result.export_vtk()`:

```python
# Mostrar o guardar superficies 3D (.png) y animaciones (.mp4 / .gif) con Matplotlib
result.plot(save=True, show=False, filename="lake_solution", title="Simulación en lago")

# Exportar .vtp (estacionario) o serie temporal .pvd + .vtp (transitorio) para ParaView
result.export_vtk("output/lake_solution.vtp")
```

<figure class="mgfd-figure" markdown="block">
<div class="mgfd-figure-grid-2" markdown="span">
![Vista en perspectiva de Poisson en el Lago de Pátzcuaro](../Patzcuaro/Poisson_Approximation.png)
![Vista superior de Poisson en el Lago de Pátzcuaro](../Patzcuaro/Poisson_Approximation_top.png)
</div>
<figcaption markdown="span">Vistas en perspectiva y superior exportadas con <code>result.plot(save=True)</code> sobre el Lago de Pátzcuaro, con las cuatro islas interiores abiertas.</figcaption>
</figure>

??? note "Detalle técnico: cómo quedan abiertas las bahías y las islas al graficar"
    Una triangulación de Delaunay común rellena la envolvente convexa de los puntos, por lo que tiende puentes sobre bahías cóncavas y tapa las islas con triángulos falsos. `mGFD.utils.get_valid_triangulation()` lee las etiquetas de frontera (`p[:, 2]`), reconstruye los polígonos exteriores e interiores con Shapely y descarta los triángulos cuyo centroide cae fuera del dominio o cuyas aristas superan el espaciamiento local del árbol KD. Tanto Matplotlib como la exportación `.vtp` de ParaView emplean esa superficie filtrada.

Siguiente paso: si quieres consultar todas las ecuaciones y formulaciones detrás de la librería, abre [Modelo matemático](mathematical-model.md).
