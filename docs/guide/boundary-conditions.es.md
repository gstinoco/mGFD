# Condiciones de frontera

Toda ecuación diferencial parcial necesita reglas en los bordes del dominio y alrededor de las islas interiores. En `mGFD` esas reglas se expresan con `Dirichlet` y `Neumann` y se enlazan con la nube dentro de un `Domain`.

## Dirichlet y Neumann en palabras sencillas

| Condición | Clase | Significado físico | Expresión matemática |
| :--- | :--- | :--- | :--- |
| Valor fijo | `Dirichlet(value)` | El campo queda fijo en el borde (temperatura conocida, membrana sujeta) | $u = g_D$ |
| Flujo prescrito | `Neumann(value)` | Se fija el flujo que cruza la pared (`0.0` = pared aislada o reflejante) | $\dfrac{\partial u}{\partial \hat{n}} = g_N$ |

Ambas clases aceptan un número constante (`0.0`), una función de Python (`lambda x, y: ...`) o un arreglo de NumPy / tabla de Pandas.

## Una sola condición en todo el borde

Pasa un único objeto `Dirichlet` o `Neumann` al crear `Domain`:

=== "Valor constante"

    ```python
    from mGFD import Cloud, Dirichlet, Domain

    cloud = Cloud.unit_square(n=25)
    domain = Domain(cloud, Dirichlet(0.0))
    ```

=== "Función espacial"

    ```python
    import numpy as np
    from mGFD import Cloud, Dirichlet, Domain

    cloud = Cloud.unit_square(n=25)
    domain = Domain(cloud, Dirichlet(lambda x, y: np.sin(np.pi * x) + y))
    ```

=== "Frontera dependiente del tiempo"

    ```python
    import numpy as np
    from mGFD import Cloud, Dirichlet, Domain

    cloud = Cloud.unit_square(n=25)
    domain = Domain(
        cloud,
        Dirichlet(lambda x, y, t: np.exp(-0.5 * t) * np.sin(np.pi * x)),
    )
    ```

## Mezclar Dirichlet y Neumann con `where=`

Muchos problemas de ingeniería combinan distintos tipos de frontera en un mismo objeto: por ejemplo, calentar un costado y aislar los bordes superior e inferior. Pasa una lista de reglas a `Domain` e indica con `where(x, y)` qué nodos cubre cada una:

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, Neumann, PDE, Solver

cloud = Cloud.unit_square(n=31)

domain = Domain(
    cloud,
    [
        Dirichlet(100.0, where=lambda x, y: x <= 1e-12),       # Pared izquierda caliente (u = 100)
        Dirichlet(20.0, where=lambda x, y: x >= 1.0 - 1e-12),  # Pared derecha fría (u = 20)
        Neumann(0.0, where=lambda x, y: (y <= 1e-12) | (y >= 1.0 - 1e-12)),  # Arriba y abajo aislados
    ],
)

result = Solver(domain, PDE.poisson(source=0.0), spatial_order=4, verbose=False).solve()
print(f"Rango de temperatura: {result.solution.min():.1f} a {result.solution.max():.1f}")
```

!!! note "Orden de prioridad en esquinas compartidas"
    `Domain` aplica las reglas en el orden en que aparecen en la lista. Si una esquina cumple dos condiciones `where=`, prevalece la que está más abajo. Coloca primero la regla general y después las excepciones locales.

## Funciones de Neumann con vector normal automático

Al verificar una solución analítica $u(x, y)$ en una frontera curva (como un disco o un lago), el flujo normal exterior es $\nabla u \cdot \hat{n} = u_x n_x + u_y n_y$. Si tu función para `Neumann` acepta **4 argumentos** `(x, y, nx, ny)` (o **5 argumentos** `(x, y, t, nx, ny)` en problemas transitorios), `mGFD` calcula las normales exteriores de forma automática y entrega `nx` y `ny` directamente a tu función:

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, Neumann, PDE, Solver

disk = Cloud.disk(n_radial=14, radius=1.0, jitter=0.10, seed=3)
u_exact = lambda x, y: np.exp(0.5 * x) * np.cos(0.5 * y)

def exact_flux(x, y, nx, ny):
    ux = 0.5 * np.exp(0.5 * x) * np.cos(0.5 * y)
    uy = -0.5 * np.exp(0.5 * x) * np.sin(0.5 * y)
    return ux * nx + uy * ny

domain = Domain(
    disk,
    [
        Dirichlet(u_exact, where=lambda x, y: x <= 0.0),
        Neumann(exact_flux, where=lambda x, y: x > 0.0),
    ],
)

res = Solver(domain, PDE.poisson(source=0.0), spatial_order=4, verbose=False).solve()
print("Error en disco curvo con Neumann:", res.error(u_exact))
```

## Problemas estacionarios con Neumann puro

Si todas las paredes de una ecuación elíptica estacionaria son de Neumann (sin ningún nodo de Dirichlet), sumar cualquier constante $C$ a $u$ deja intactos a $\nabla^2 u$ y a $\partial u / \partial \hat{n}$. `mGFD` detecta ese caso y fija un nodo de referencia ($u(p_0) = 0$) para que el sistema lineal tenga solución única sin configuración adicional.

??? note "Detalle técnico: normales exteriores y eliminación del nodo fantasma"
    1. **Normales exteriores (`estimate_cloud_normals`):** los bordes exteriores (`flag = 1`) y las islas (`flag = 2`) usan árboles KD separados. En arcos suaves, un ajuste cuadrático local produce tangentes de orden $O(h^2)$; en esquinas agudas y puntas estrechas, el código cambia a la bisectriz geométrica del ángulo y orienta el vector hacia afuera con ayuda del nodo interior más cercano.
    2. **Eliminación de nodo fantasma sin parámetros (`apply_ghost_neumann`):** en cada nodo de Neumann $p_i$ de una EDP difusiva o de onda, `mGFD` proyecta un nodo virtual exterior $p_i^* = p_i + h_i \hat{n}_i$, arma los operadores SVD de Taylor tanto para la ecuación $L u(p_i)$ como para el flujo $\partial u / \partial \hat{n}(p_i)$ y elimina $u_*$ de forma algebraica. Así la matriz conserva su tamaño $m \times m$ sin incógnitas adicionales. Si alguna punta extrema no cumple cotas de Gershgorin, únicamente esa fila pasa a un operador direccional de flujo.

Siguiente paso: aprende a declarar ecuaciones estándar y personalizadas en [Definir ecuaciones (PDE)](defining-pdes.md).
