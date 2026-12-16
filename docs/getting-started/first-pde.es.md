# Tu primera EDP en 5 minutos

Este tutorial arma una simulación completa desde cero usando geometrías incluidas en la librería. No necesitas descargar archivos, instalar generadores de mallas ni conocer todavía la teoría de diferencias finitas generalizadas.

## 1. Crea un dominio y resuelve Poisson

Supón que buscas el campo estacionario de temperatura $u(x, y)$ dentro del cuadrado $[0, 1] \times [0, 1]$ regido por la ecuación de Poisson:

$$\frac{\partial^2 u}{\partial x^2} + \frac{\partial^2 u}{\partial y^2} = -2\pi^2 \sin(\pi x)\sin(\pi y), \qquad u = 0 \text{ en la frontera.}$$

Como conocemos la solución exacta $u(x, y) = \sin(\pi x)\sin(\pi y)$, podemos medir el error numérico de inmediato.

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

# Paso 1: crear una nube de puntos en [0, 1] x [0, 1] (31 x 31 = 961 nodos)
cloud = Cloud.unit_square(n=31)                                      # (1)!

# Paso 2: fijar la temperatura en 0 a lo largo de los cuatro lados
domain = Domain(cloud, Dirichlet(0.0))                               # (2)!

# Paso 3: definir la ecuación de Poisson y su fuente de calor
u_exact = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)
f_source = lambda x, y: -2.0 * (np.pi**2) * u_exact(x, y)
pde = PDE.poisson(source=f_source)                                   # (3)!

# Paso 4: resolver y medir el error contra la solución analítica
result = Solver(domain, pde, verbose=False).solve()                  # (4)!
metrics = result.error(u_exact)
print(f"O(h^2) RMSE = {metrics['rmse']:.2e} | error máximo = {metrics['max_abs']:.2e}")
```

1. `Cloud.unit_square(n=31)` crea un arreglo `(961, 3)` donde los nodos interiores llevan `flag = 0` y los del perímetro `flag = 1`.
2. `Dirichlet(0.0)` fija $u = 0$ en cada nodo de la frontera.
3. `PDE.poisson(...)` construye de forma automática el operador laplaciano estacionario $u_{xx} + u_{yy} = f(x, y)$.
4. `Solver(...).solve()` busca vecinos, ensambla el sistema disperso y devuelve un objeto `SolverResult`.

Con 961 nodos, esta corrida de segundo orden tarda una fracción de segundo y entrega un RMSE de `1.91e-03`.

## 2. Sube a cuarto orden con un solo argumento

Agrega `spatial_order=4` al `Solver` sin cambiar la nube, la frontera ni la ecuación:

```python
result_o4 = Solver(domain, pde, spatial_order=4, verbose=False).solve()
metrics_o4 = result_o4.error(u_exact)
print(f"O(h^4) RMSE = {metrics_o4['rmse']:.2e} | error máximo = {metrics_o4['max_abs']:.2e}")
```

Sobre los mismos 961 puntos, el RMSE cae `44x` (de `1.91e-03` a `4.33e-05`). Como el error de cuarto orden decrece con $h^4$ en lugar de $h^2$, la diferencia se amplía rápido conforme aumenta la densidad de nodos.

## 3. Cambia a un disco curvo con paredes aisladas

En problemas reales pocas veces tienes un cuadrado con valores fijos en todos sus lados. Aquí resolvemos sobre un disco circular desestructurado (`Cloud.disk`) donde la mitad derecha tiene valor fijo (`Dirichlet`) y la mitad izquierda está aislada (`Neumann`, flujo normal cero $\partial u / \partial \hat{n} = 0$):

```python
from mGFD import Neumann

disk = Cloud.disk(n_radial=14, radius=1.0, jitter=0.15, seed=7)      # (1)!

mixed_domain = Domain(
    disk,
    [
        Dirichlet(lambda x, y: 1.0 + 0.5 * y, where=lambda x, y: x >= 0.0),  # (2)!
        Neumann(0.0, where=lambda x, y: x < 0.0),                            # (3)!
    ],
)

pde_disk = PDE.poisson(source=-2.0)
disk_res = Solver(mixed_domain, pde_disk, spatial_order=4, verbose=False).solve()

print(f"Resuelto en {len(disk)} nodos irregulares en {disk_res.compute_time:.3f} s")
# disk_res.plot(title="Poisson en un disco con fronteras mixtas")
```

1. `jitter=0.15` perturba los nodos interiores para generar una nube irregular.
2. Impone un valor prescrito en los nodos del borde donde $x \ge 0$.
3. Impone una pared aislada ($\partial u / \partial \hat{n} = 0$) donde $x < 0$.

## 4. Resuelve un problema que evoluciona en el tiempo

Para resolver la ecuación de calor $u_t = \nu \nabla^2 u$ en $t \in [0, 0.5]$, cambia `PDE.poisson` por `PDE.heat` y pasa `t_span` a `solve()`:

```python
heat_pde = PDE.heat(nu=0.1, ic=u_exact)
heat_res = Solver(domain, heat_pde, spatial_order=4, verbose=False).solve(t_span=(0.0, 0.5))

u_heat_exact = lambda x, y, t: np.exp(-0.2 * (np.pi**2) * t) * u_exact(x, y)
print("Error al tiempo final:", heat_res.error(u_heat_exact))
print(f"Dimensiones: {heat_res.solution.shape} ({heat_res.t_steps} pasos, dt={heat_res.dt:.4f})")
```

`Solver` calcula un paso de tiempo seguro a partir del espaciamiento de la nube y la difusividad, y cambia de forma automática a integración temporal `BDF4` cuando usas `spatial_order=4`.

??? note "Detalle técnico: qué hizo mGFD de forma automática en esos cuatro pasos"
    1. **Estrellas equilibradas:** alrededor de cada nodo, `mGFD` busca vecinos en cuatro cuadrantes (`find_neighbors_balanced`) para rodear al punto de forma uniforme incluso con `jitter=0.15` o bordes cóncavos.
    2. **Operadores de Taylor directos:** cada estrella resuelve un sistema SVD de Moore-Penrose escalado por el radio local sin ningún parámetro de ajuste manual.
    3. **Fronteras de Neumann con nodo fantasma:** en la mitad aislada del disco, `mGFD` estima normales exteriores suaves y elimina algebraicamente un nodo fantasma exterior; así conserva precisión de cuarto orden sin agrandar la matriz.
    4. **`BDF4` automático:** en la corrida de calor con `spatial_order=4`, `time_scheme="auto"` cambia Crank-Nicolson por diferenciación hacia atrás de cuarto orden para igualar el orden espacial y temporal.

## Qué sigue

- Si quieres la intuición detrás de las nubes, etiquetas y estrellas locales, continúa con [Conceptos básicos](concepts.md).
- Si ya tienes una geometría irregular con islas, pasa al caso práctico [Dominio real (Lago de Pátzcuaro)](quickstart.md).
- Si buscas fronteras personalizadas u ondas, explora las [Guías prácticas](../guide/boundary-conditions.md).
