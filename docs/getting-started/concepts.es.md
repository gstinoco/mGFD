# Conceptos básicos

Esta página explica en lenguaje sencillo las cuatro ideas detrás de `mGFD`. Se lee en cinco minutos y sirve como mapa mental antes de entrar a las guías prácticas.

## ¿Por qué resolver EDP sin malla?

Los programas tradicionales de elemento finito o volumen finito necesitan dividir la región en triángulos o cuadriláteros que no se traslapen. En un rectángulo eso toma milisegundos. En una costa natural con penínsulas, bahías angostas y cuatro islas interiores, limpiar una malla con buenos ángulos puede tomar horas, y refinar una zona obliga a remallar los elementos vecinos.

`mGFD` prescinde de la conectividad poligonal. Solo guarda una lista de coordenadas `(x, y)` y una etiqueta que indica si cada punto está en el interior o en un borde. Para aproximar derivadas en un nodo $p_i$, el programa busca sus vecinos más cercanos repartidos en los cuatro cuadrantes y construye una fórmula local de diferencias finitas sobre esa estrella. Agregar detalle en una región consiste en insertar nuevas filas `(x, y)`.

```mermaid
flowchart LR
    subgraph Malla["Flujo tradicional con malla"]
        M1["Polígono de frontera"] --> M2["Triangulación y limpieza"]
        M2 --> M3["Revisión de ángulos"]
        M3 --> M4["Ensamblaje de la EDP"]
    end
    subgraph Nube["Flujo sin malla en mGFD"]
        C1["Polígono de frontera"] --> C2["Puntos dispersos (x, y, flag)"]
        C2 --> C3["Estrellas locales de vecinos"]
        C3 --> C4["Ensamblaje de la EDP"]
    end
```

## Nubes de puntos y etiquetas de frontera

Internamente, toda nube en `mGFD` es un arreglo de NumPy con forma `(N, 3)` y columnas `[x, y, flag]`. Ese número entero indica al solver cómo tratar cada nodo:

| Etiqueta (`flag`) | Significado | Papel durante la simulación |
| :---: | :--- | :--- |
| `0` | Nodo interior | Cumple la ecuación diferencial usando su estrella local de vecinos |
| `1` | Frontera exterior | Impone un valor (`Dirichlet`) o un flujo normal (`Neumann`) |
| `2` | Frontera de isla o hueco interior | Se trata como frontera con su propio lazo separado de normales exteriores |

Puedes consultar estos grupos en cualquier momento con `cloud.x`, `cloud.y`, `cloud.flags`, `cloud.interior_mask`, `cloud.boundary_mask` y `len(cloud)`.

## Los cuatro objetos de `mGFD.oop`

Cada script separa la geometría, las condiciones de borde, la ecuación física y las opciones numéricas en cuatro objetos independientes. Gracias a esa separación puedes cambiar un cuadrado por un lago, aislar una pared o pasar de CPU a GPU editando una sola línea.

```mermaid
flowchart TD
    CL["Cloud<br/>¿Dónde están los puntos?"] --> DM["Domain<br/>¿Qué pasa en los bordes?"]
    BC["Dirichlet / Neumann<br/>Condiciones de frontera"] --> DM
    DM --> SV["Solver<br/>¿Cómo resolvemos?"]
    PD["PDE<br/>¿Qué ecuación física rige?"] --> SV
    SV --> RS["SolverResult<br/>Solución, error, gráficas, VTK"]
```

| Objeto | Pregunta que responde | Constructores habituales |
| :--- | :--- | :--- |
| `Cloud` | ¿Dónde están los nodos? | `Cloud.unit_square()`, `Cloud.disk()`, `Cloud.from_file()`, `Cloud.generate_natural()` |
| `Domain` | ¿Qué sucede en la frontera? | `Domain(cloud, Dirichlet(...))`, `Domain(cloud, [Dirichlet(...), Neumann(...)])` |
| `PDE` | ¿Qué ecuación rige el interior? | `PDE.poisson()`, `PDE.heat()`, `PDE.wave()`, `PDE.advection_diffusion()`, `PDE(operator=...)` |
| `Solver` | ¿Con qué precisión y velocidad? | `Solver(domain, pde, spatial_order=4, linear_solver="amg", device="cpu")` |

## Cuándo elegir `spatial_order=2` o `spatial_order=4`

`mGFD` ofrece dos niveles de precisión espacial sobre la misma nube. Con `spatial_order=2` (predeterminado), cada estrella toma 15 vecinos y reproduce polinomios cuadráticos (con cancelación cúbica en estrellas interiores suaves), lo que sirve para pruebas rápidas o nubes muy gruesas. Con `spatial_order=4`, cada estrella toma 25 vecinos y reproduce polinomios cuárticos: el error cae entre $10\times$ y $100{,}000\times$ sobre los mismos puntos y el esquema temporal `BDF4` se activa solo en ecuaciones parabólicas.

Para la mayoría de las simulaciones a partir de unos cientos de nodos, `spatial_order=4` entrega mucha mejor precisión por segundo de cómputo que densificar una nube de segundo orden.

## Problemas estacionarios y transitorios

El entero `pde.order` indica cómo interviene el tiempo en la ecuación:

| `pde.order` | Tipo físico | Forma de la ecuación | Cómo se ejecuta |
| :---: | :--- | :--- | :--- |
| `0` | Estacionario (estado estable) | $L u = f(x, y)$ | `solver.solve()` |
| `1` | Parabólico / transporte (calor, difusión) | $u_t = L u + f(x, y, t)$ | `solver.solve(t_span=(0.0, 1.0))` |
| `2` | Hiperbólico (ondas, vibraciones) | $u_{tt} + \eta u_t = L u + f(x, y, t)$ | `solver.solve(t_span=(0.0, 1.0))` |

Si pasas `t_span` sin indicar `dt`, `Solver` estima un paso de tiempo seguro a partir de `cfl` y del espaciamiento local entre puntos.

??? note "Detalle técnico: estrellas equilibradas, invarianza de escala y protección por fila"
    1. **Estrellas por cuadrantes:** cerca de bahías cóncavas, buscar solo los vecinos más cercanos suele concentrarlos en un solo lado. `find_neighbors_balanced` reparte la selección por turnos entre cuatro cuadrantes cartesianos hasta que el condicionamiento angular cumple $\kappa(M M^T) < 100$.
    2. **Sistemas de Taylor invariantes a la escala:** antes de calcular la pseudoinversa SVD de Moore-Penrose, los desplazamientos locales se dividen entre el radio de la estrella $r_{\max}$. Así las fórmulas funcionan igual si el dominio mide $10^{-4}\text{ m}$ o $10^{5}\text{ m}$.
    3. **Protección de Lebesgue fila por fila:** si una estrella de cuarto orden junto a una punta muy aguda genera coeficientes alternantes (razón de Lebesgue $\Lambda_i$ alta), `mGFD` degrada solo esa fila a orden 3 o a orden 2 y mantiene cuarto orden en el resto del interior.

Siguiente paso: aplica estas cuatro piezas a una cuenca real con cuatro islas en [Dominio real (Lago de Pátzcuaro)](quickstart.md).
