# Refinamiento adaptativo

Cuando una solución presenta un pico agudo, un punto caliente o una capa delgada, llenar todo el dominio con nodos densos consume memoria y tiempo sin necesidad. `Solver.solve_adaptive()` detecta dónde cambia más rápido el campo e inserta puntos solo en esas regiones, sin alterar tus fronteras ni construir ninguna malla.

## Ejemplo adaptativo mínimo

Resolvemos Poisson con un pico gaussiano estrecho en $(0.5, 0.5)$ sobre una nube inicial gruesa de 441 nodos:

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.unit_square(n=21)
alpha = 80.0
u_peak = lambda x, y: np.exp(-alpha * ((x - 0.5) ** 2 + (y - 0.5) ** 2))
f_peak = lambda x, y: (
    4.0 * alpha * (alpha * ((x - 0.5) ** 2 + (y - 0.5) ** 2) - 1.0) * u_peak(x, y)
)

domain = Domain(cloud, Dirichlet(u_peak))
pde = PDE.poisson(source=f_peak)
solver = Solver(domain, pde, spatial_order=4, verbose=False)

result = solver.solve_adaptive(
    max_levels=3,                    # (1)!
    indicator="combined",            # (2)!
    dorfler_theta=0.45,              # (3)!
    tol=1e-4,                        # (4)!
)

for step in result.adaptive_history:
    print(
        f"Nivel {step['level']}: N={step['num_nodes']} "
        f"(+{step['added_nodes']} nodos) | indicador máx={step['max_indicator']:.2e}"
    )
print("Error final:", result.error(u_peak))
```

1. Número máximo de ciclos resolver-marcar-refinar adicionales al nivel inicial.
2. Indicador de error usado para decidir qué nodos necesitan más detalle.
3. Fracción del error cuadrático total que se marca en cada nivel (entre `0` y `1`).
4. Detiene el ciclo antes si el indicador máximo cae por debajo de este umbral.

## Elegir el indicador de error

| Indicador | Qué detecta | Cuándo conviene usarlo |
| :--- | :--- | :--- |
| `"combined"` (predeterminado) | Mezcla escalada de gradiente, curvatura y residuo jerárquico | Opción general cuando no sabes de antemano dónde domina el error |
| `"gradient"` | Pendientes fuertes $\|\nabla u\|$ | Frentes de choque, transiciones bruscas, capas límite |
| `"curvature"` | Segundas derivadas altas $\|\nabla^2 u\|$ | Picos, valles y fuentes concentradas |
| `"residual"` | Diferencia entre reconstrucción local $O(h^4)$ y $O(h^2)$ | Soluciones suaves donde buscas estimación polinomial estricta |

## Consejos prácticos de ajuste

- Empieza con `dorfler_theta` entre `0.4` y `0.5`. Valores mayores (como `0.7`) insertan más puntos en cada nivel y alcanzan la meta en menos ciclos; valores menores (como `0.25`) producen nubes más enfocadas alrededor de picos muy angostos.
- `result.p` almacena las coordenadas de la nube final ya refinada, así que `result.error(u_peak)`, `result.plot()` y `result.export_vtk()` usan esa nube de inmediato.
- En dominios no convexos con islas interiores, `solve_adaptive()` concentra los nuevos puntos alrededor de las zonas con mayor cambio e impide que cualquier nodo salga del contorno o entre a un hueco interior.

<figure class="mgfd-figure" markdown="block">
![Refinamiento adaptativo en el Lago de Pátzcuaro](../Patzcuaro/Patzcuaro_h_adaptivity.png)
<figcaption markdown="span">Refinamiento adaptativo de cuatro niveles alrededor de un pico gaussiano ($\alpha = 80$) en el Lago de Pátzcuaro, con nuevos puntos en la zona del pico y las cuatro islas intactas.</figcaption>
</figure>

??? note "Detalle técnico: marcado de Dörfler, gradación 2:1 e inserción sin fugas"
    En cada nivel, `Solver.solve_adaptive()` ejecuta cuatro etapas:
    1. **Estimación (`compute_error_indicator`):** calcula un indicador nodal $\eta_i$ sobre los nodos interiores.
    2. **Marcado (criterio de Dörfler):** ordena los nodos por $\eta_i$ descendente y marca el subconjunto mínimo $\mathcal{M}$ que cumple $\sum_{i \in \mathcal{M}} \eta_i^2 \ge \theta \sum_i \eta_i^2$, seguido de un cierre de gradación local 2:1 para evitar saltos bruscos de espaciamiento.
    3. **Inserción (`refine_cloud`):** alrededor de cada nodo marcado propone nuevos puntos interiores en los centroides de los sectores angulares vacíos más amplios.
    4. **Certificación interior:** filtra cada candidato contra el espaciamiento local del borde y el semiplano de la normal exterior para impedir fugas fuera de costas cóncavas o dentro de islas.

Siguiente paso: acelera nubes grandes con `NativeAMG` y GPU NVIDIA en [Solvers y GPU](solvers-and-gpu.md).
