# Nubes de puntos

Toda simulación en `mGFD` empieza con una `Cloud`: una tabla de coordenadas 2D `(x, y)` junto con una etiqueta de frontera (`0` interior, `1` borde exterior, `2` isla interior). Puedes crear geometrías de prueba en una sola línea, generar nubes irregulares a partir de polígonos o cargar archivos ya existentes.

## Geometrías integradas (sin archivos externos)

Para prototipos, prácticas de clase o pruebas de convergencia, utiliza `Cloud.unit_square()` o `Cloud.disk()`:

```python
from mGFD import Cloud

# Rectángulo regular o perturbado en el interior
square = Cloud.unit_square(n=31, x_bounds=(0.0, 2.0), y_bounds=(0.0, 1.0))
irregular_square = Cloud.unit_square(n=31, jitter=0.15, seed=42)

# Disco circular con anillos concéntricos
disk = Cloud.disk(n_radial=14, radius=1.0, center=(0.0, 0.0), jitter=0.12, seed=42)

print(len(square), len(disk))
```

Dar a `jitter` un valor entre `0.10` y `0.20` mueve los nodos interiores al azar sin tocar el perímetro, lo que permite probar nubes desestructuradas en segundos.

## Generar nubes desde polígonos propios

Cuando trabajas con un lago, un perfil aerodinámico, una pieza mecánica o una cuenca con huecos, entrega los polígonos cerrados en formato CSV o GeoJSON y elige el tipo de muestreo:

=== "Nube natural (recomendada)"

    `Cloud.generate_natural()` reparte los puntos interiores por muestreo de discos de Poisson con relajación de Lloyd para mantener espaciamiento uniforme alrededor de curvas e islas:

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

=== "Malla interior regular"

    `Cloud.generate_regular()` coloca una cuadrícula cartesiana en el interior recortada al mismo polígono:

    ```python
    from mGFD import Cloud

    cloud = Cloud.generate_regular(
        csv_contour="lake_contours.csv",
        output_csv="lake_regular.csv",
        cloud_size=0.015,
    )
    ```

### Traza formas reales en el navegador con `mGFD CloudGenerator`

No hace falta digitalizar coordenadas a mano. Abre la aplicación web [mGFD CloudGenerator](https://malla.umich.mx/CloudGenerator/), carga una imagen satelital o un plano de referencia, traza el borde exterior y los huecos interiores y descarga el archivo CSV listo para `Cloud.generate_natural()` o `mgfd-cloud generate`. Los detalles de esa herramienta están publicados en Pedraza-Jiménez et al. (2025), *Software Impacts* ([DOI: 10.1016/j.simpa.2024.100721](https://doi.org/10.1016/j.simpa.2024.100721)).

### Formatos de contorno aceptados

| Formato | Estructura de los polígonos |
| :--- | :--- |
| Contornos CSV (`.csv`) | Columnas `x, y` para un solo lazo cerrado, o varios lazos exteriores e islas separados por filas en blanco o una columna de identificador |
| GeoJSON / JSON (`.geojson`, `.json`) | Objetos estándar `Polygon` y `MultiPolygon`; los anillos interiores se marcan como islas (`flag = 2`) de forma automática |

## Herramienta de consola (`mgfd-cloud`)

Al instalar `mGFD` queda disponible el comando `mgfd-cloud` con dos subcomandos, `generate` y `reduce`:

```bash
# Generar una nube natural desde un contorno CSV o GeoJSON
mgfd-cloud generate -i lake_contours.csv -o lake_cloud.csv -m natural -d 2

# Conservar exactamente los vértices originales de la frontera sin remuestrear
mgfd-cloud generate -i basin.geojson -o basin_cloud.csv -m natural --preserve-boundary

# Reducir la densidad de una nube existente con un multiplicador entero
mgfd-cloud reduce -i dense_cloud.csv -o coarse_cloud.csv --multiplier 2
```

## Crear una nube desde tu propio arreglo de NumPy

Si ya generaste coordenadas `(x, y)` en Python, apila una tercera columna con las etiquetas enteras y pásala a `Cloud.from_array()`:

```python
import numpy as np
from mGFD import Cloud

# Arreglo de forma (N, 3): [x, y, flag]
points = np.column_stack([x_coords, y_coords, flags])
cloud = Cloud.from_array(points)
```

??? note "Detalle técnico: muestreo de Bridson, preservación de frontera y cota de espaciamiento"
    Las nubes naturales generan los nodos interiores sobre el rectángulo exacto del dominio con el muestreador Poisson-disk 2D de Bridson compilado con Numba, aplican 5 pasos de relajación de Lloyd sobre Voronoi con verificación de radio seguro y clasifican frontera e interior mediante distancia exacta punto-a-segmento en Numba paralelo. Con `preserve_boundary=True`, `mGFD` mantiene los vértices exactos de la frontera en orden cíclico, elimina vértices duplicados al cierre y avisa si la razón entre espaciamiento interior y de borde supera `3.0`. Cuando `cloud_size=None`, `calculate_cloud_size()` estima el espaciamiento desde los segmentos del borde pero impone una cota inferior de seguridad $h_{\text{safe\_min}} = \max(\Delta x, \Delta y) / 250.0$, de modo que contornos CAD o GIS muy densos nunca provoquen desbordamientos de memoria.

Siguiente paso: define las reglas en los bordes de tu dominio en [Condiciones de frontera](boundary-conditions.md).
