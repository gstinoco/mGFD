# Dominio real: Lago de Pátzcuaro

Este recorrido muestra un caso completo sobre el **Lago de Pátzcuaro**, una cuenca volcánica no convexa con cuatro islas interiores. Verás cómo pasar de contornos geográficos a una nube de puntos, resolver ecuaciones estacionarias y transitorias y refinar una zona puntual de forma adaptativa.

## 1. Traza los contornos y genera la nube de puntos

Para llevar cualquier forma real (un mapa satelital, una imagen de microscopía o una silueta CAD) a `mGFD`, necesitas el polígono cerrado del borde exterior y los polígonos de sus islas interiores en formato CSV o GeoJSON.

!!! tip "Traza formas gráficamente con mGFD CloudGenerator"
    Puedes dibujar contornos exteriores y huecos directamente sobre imágenes satelitales o bocetos en la aplicación web [mGFD CloudGenerator](https://malla.umich.mx/CloudGenerator/) y descargar el archivo CSV listo para `Cloud.generate_natural()` o `mgfd-cloud generate`.

<figure class="mgfd-figure" markdown="block">
<div class="mgfd-figure-grid" markdown="span">
![Vista satelital del Lago de Pátzcuaro](../Patzcuaro/Patzcuaro.png)
![Contornos extraídos del Lago de Pátzcuaro](../Patzcuaro/Patzcuaro_contours.png)
![Nube de puntos del Lago de Pátzcuaro con cuatro islas](../Patzcuaro/Patzcuaro_cloud.png)
</div>
<figcaption markdown="span">Imagen satelital, polígonos de frontera extraídos y nube natural de puntos del Lago de Pátzcuaro con sus cuatro islas interiores.</figcaption>
</figure>

Con tu archivo de contornos (puedes descargar [`Patzcuaro_contours.csv`](https://raw.githubusercontent.com/gstinoco/mGFD-research/main/data/Patzcuaro/Patzcuaro_contours.csv) directo desde [mGFD-research](https://github.com/gstinoco/mGFD-research)), genera una nube orgánica de discos de Poisson en una llamada:

```python
from mGFD import Cloud

cloud = Cloud.generate_natural(
    csv_contour="Patzcuaro_contours.csv",
    output_csv="Patzcuaro_cloud.csv",
    cloud_size=0.014,
    save=True,
)
```

Más adelante puedes volver a cargar la nube directamente desde archivo:

```python
cloud = Cloud.from_file("Patzcuaro_cloud.csv")
print(
    f"Se cargaron {len(cloud)} nodos "
    f"({int(cloud.interior_mask.sum())} interiores, {int(cloud.boundary_mask.sum())} de frontera)"
)
```

## 2. Poisson estacionario a cuarto orden con `NativeAMG`

Resuelve $\nabla^2 u = 10 e^{2x+y}$ con valores exactos $u(x, y) = 2 e^{2x+y}$ sobre la orilla exterior y las cuatro islas:

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.from_file("Patzcuaro_cloud.csv")
u_exact = lambda x, y: 2.0 * np.exp(2.0 * x + y)

domain = Domain(cloud, Dirichlet(u_exact))
pde = PDE.poisson(source=lambda x, y: 10.0 * np.exp(2.0 * x + y))

solver = Solver(
    domain,
    pde,
    spatial_order=4,
    linear_solver="amg",                                             # (1)!
    device="cpu",                                                    # (2)!
)
result = solver.solve()

print(result.error(u_exact), "| iteraciones:", result.iterations)
result.plot(save=True, filename="Poisson_Approximation")
```

1. Usa el solver multimalla `NativeAMG` integrado en `mGFD`, diseñado para escalar a decenas de miles de nodos.
2. Cambia a `device="cuda"` en una GPU NVIDIA con CuPy instalado sin modificar ninguna otra línea.

Sobre esta nube de 1,694 nodos del Lago de Pátzcuaro, `NativeAMG` converge en 14 iteraciones con `RMSE = 1.28e-07`.

## 3. Simulaciones transitorias de calor y onda

La misma `cloud` sirve tal cual para difusión dependiente del tiempo (`order=1`) o propagación de ondas (`order=2`):

=== "Ecuación de calor (`order=1`)"

    ```python
    from mGFD import Dirichlet, Domain, PDE, Solver

    domain = Domain(
        cloud,
        Dirichlet(lambda x, y, t: np.exp(-0.5 * t) * np.sin(np.pi * x) * np.sin(np.pi * y)),
    )
    pde = PDE.heat(
        nu=0.1,
        ic=lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y),
    )
    solver = Solver(
        domain,
        pde,
        spatial_order=4,     # Selecciona BDF4 de cuarto orden de forma automática
        linear_solver="amg",
        cfl=0.8,
    )
    heat_res = solver.solve(t_span=(0.0, 1.0))
    ```

=== "Ecuación de onda (`order=2`)"

    ```python
    from mGFD import Dirichlet, Domain, PDE, Solver

    domain = Domain(cloud, Dirichlet(0.0))
    pde = PDE.wave(
        c=1.0,
        ic=lambda x, y: np.exp(-60.0 * ((x - 0.45) ** 2 + (y - 0.50) ** 2)),
        g=0.0,
    )
    solver = Solver(
        domain,
        pde,
        spatial_order=4,     # Usa Newmark trapezoidal + filtro resolvente F3
        cfl=0.5,
    )
    wave_res = solver.solve(t_span=(0.0, 1.0))
    ```

<figure class="mgfd-figure" markdown="block">
<div class="mgfd-figure-grid" markdown="span">
![Solución de Poisson en el Lago de Pátzcuaro](../Patzcuaro/Poisson_Approximation.png)
![Animación de calor en el Lago de Pátzcuaro](../Patzcuaro/Heat_Approximation.gif)
![Animación de onda en el Lago de Pátzcuaro](../Patzcuaro/Wave_Approximation.gif)
</div>
<figcaption markdown="span">Visualizaciones 3D sobre el Lago de Pátzcuaro: campo estacionario de Poisson, difusión térmica y propagación de onda con las cuatro islas intactas.</figcaption>
</figure>

## 4. Concentra nodos alrededor de un pico localizado

Cuando una solución cambia de forma brusca en una sola región pequeña, llenar todo el lago con nodos densos desperdicia memoria y tiempo. `Solver.solve_adaptive()` detecta la zona de mayor cambio e inserta puntos solo ahí, sin salirse de la costa ni invadir las islas:

```python
xc, yc, alpha = 0.45, 0.50, 80.0
u_peak = lambda x, y: np.exp(-alpha * ((x - xc) ** 2 + (y - yc) ** 2))
f_peak = lambda x, y: (
    4.0 * alpha * (alpha * ((x - xc) ** 2 + (y - yc) ** 2) - 1.0) * u_peak(x, y)
)

domain = Domain(cloud, Dirichlet(u_peak))
pde = PDE.poisson(source=f_peak)
solver = Solver(domain, pde, spatial_order=4)

result = solver.solve_adaptive(
    max_levels=4,
    indicator="combined",
    dorfler_theta=0.45,
)
for step in result.adaptive_history:
    print(f"Nivel {step['level']}: N={step['num_nodes']} (+{step['added_nodes']})")
```

<figure class="mgfd-figure" markdown="block">
![Refinamiento adaptativo en el Lago de Pátzcuaro](../Patzcuaro/Patzcuaro_h_adaptivity.png)
<figcaption markdown="span">Refinamiento adaptativo de cuatro niveles alrededor de un pico gaussiano ($\alpha = 80$) en el Lago de Pátzcuaro, donde los puntos se concentran junto al pico y las cuatro islas quedan abiertas.</figcaption>
</figure>

??? note "Detalle técnico: cómo se mantienen abiertas las islas al refinar y graficar"
    1. **Lazos de frontera separados:** `mGFD` guarda la orilla exterior (`flag = 1`) y las orillas de las islas (`flag = 2`) en árboles KD independientes para calcular normales exteriores y pruebas de contención.
    2. **Inserción sin fugas:** cada punto candidato generado por `solve_adaptive()` pasa filtros de distancia a la frontera y semiplano normal exterior para impedir que caiga fuera del agua o dentro de una isla.
    3. **Triangulación de visualización:** `get_valid_triangulation()` elimina triángulos que crucen bahías cóncavas o tapen huecos interiores antes de enviar la superficie a Matplotlib o ParaView.

Siguiente paso: revisa los cinco scripts autocontenidos en [Ejemplos ejecutables](../examples/index.md) o consulta las [Guías prácticas](../guide/cloud-generation.md).
