# Problemas dependientes del tiempo

Cuando la ecuación evoluciona en el tiempo (`order=1` para calor y transporte u `order=2` para ondas), llama a `solver.solve(t_span=(t_inicio, t_fin))`. `mGFD` estima un paso de tiempo seguro de forma automática, arma una sola matriz del sistema al inicio y devuelve toda la historia en `result.solution` con forma `(num_nodos, t_steps)`.

## Problemas parabólicos (`order=1`: calor y transporte)

Para difusión y advección-difusión, las opciones por defecto ajustan la precisión temporal y la estabilidad sin intervención manual:

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.unit_square(n=25)
u_exact = lambda x, y, t: np.exp(-0.2 * (np.pi**2) * t) * np.sin(np.pi * x) * np.sin(np.pi * y)

domain = Domain(cloud, Dirichlet(u_exact))
pde = PDE.heat(nu=0.1, ic=lambda x, y: u_exact(x, y, 0.0))

solver = Solver(
    domain,
    pde,
    spatial_order=4,     # time_scheme="auto" elige BDF4 de cuarto orden
    cfl=0.8,
    verbose=False,
)
result = solver.solve(t_span=(0.0, 0.5))

print("Error al tiempo final:", result.error(u_exact))
print("Error en toda la historia:", result.error(u_exact, final_only=False))
```

### Elegir esquema temporal parabólico (`time_scheme`)

| `time_scheme` | Método | Cuándo conviene usarlo |
| :--- | :--- | :--- |
| `"auto"` (predeterminado) | Crank-Nicolson en `O(h^2)` y `BDF4` en `O(h^4)` | Recomendado para casi cualquier corrida |
| `"theta"` | Método implícito $\theta$ (controlado con `lam`, por defecto `0.5`) | Pon `lam=1.0` (Euler hacia atrás) si buscas amortiguamiento temporal fuerte |
| `"bdf2"`, `"bdf3"`, `"bdf4"` | Diferenciación hacia atrás de orden 2 a 4 | Control explícito del orden temporal |

También puedes correr Euler explícito con `implicit=False`. Cuando `dt=None`, `estimate_cfl_dt` calcula una estimación basada en el espaciamiento (con piso en $0.25\,h_{\text{avg}}$ dentro de `temporal/cfl.py`). En problemas Dirichlet homogéneos, la estabilidad real depende del espectro de $I + \Delta t K$ sobre los nodos activos, por lo que esta regla no ofrece garantía general en estrellas irregulares.

## Ondas hiperbólicas (`order=2`: ondas acústicas y elásticas)

Las ecuaciones de onda requieren tanto el desplazamiento inicial `ic` como la velocidad inicial `g` (por defecto `0.0`):

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.disk(n_radial=14, radius=1.0, jitter=0.12, seed=5)
ic = lambda x, y: np.exp(-25.0 * (x**2 + y**2))

domain = Domain(cloud, Dirichlet(0.0))
pde = PDE.wave(c=1.0, ic=ic, g=0.0, damping=0.0)

solver = Solver(
    domain,
    pde,
    spatial_order=4,     # Usa Newmark trapezoidal + filtro resolvente F3
    cfl=0.5,
    verbose=False,
)
result = solver.solve(t_span=(0.0, 1.0))
print(f"Se corrieron {result.t_steps} pasos (dt = {result.dt:.5f}) en {result.compute_time:.3f} s")
```

### Estabilidad y disipación en ondas

Por defecto (`symmetric=False`, `wave_filter=True`, `lam=0.25`), `mGFD` combina el método trapezoidal de Newmark-$\beta$ con un filtro resolvente real de tercer orden $F_3$ aplicado a la velocidad. Esto mantiene estables tanto las corridas de segundo orden como las de cuarto orden (con fronteras Dirichlet o mixtas Neumann) a lo largo de miles de pasos de tiempo sobre nubes irregulares sin recortar la precisión espacial.

| Opción | Efecto | Cuándo modificarla |
| :--- | :--- | :--- |
| `wave_filter=True` (predeterminado) | Atenúa el ruido de escala de malla y conserva precisión global $O(h^5)$ en ondas físicas | Déjalo en `True` en nubes irregulares con `O(h^2)` y `O(h^4)` |
| `symmetric=True` | Impone una matriz interior simétrica $K_{\Omega\Omega} = K_{\Omega\Omega}^T \le 0$ en `spatial_order=2` | Solo si necesitas simetría discreta estricta (`wave_filter` se desactiva solo) |
| `damping=eta` en `PDE.wave` | Agrega amortiguamiento físico $+\eta u_t$ | Modelado de fricción o medios disipativos |
| `alpha` en `PDE.wave` | Disipación numérica Hilber-Hughes-Taylor ($\alpha \in [-0.333, 0.0]$, defecto `0.0`) | Amortiguamiento leve de altas frecuencias en el integrador |

## Fijar `dt` a mano o usar `cfl` automático

Si pasas `dt` a `solver.solve(t_span=(0.0, 1.0), dt=0.01)`, `mGFD` conserva ambos extremos de `t_span` al redondear el número de intervalos con `n_intervals = max(1, round((t_end - t_start) / dt))` e integrar con el paso uniforme `(t_end - t_start) / n_intervals`. Cuando `dt` divide exactamente la duración, coincide con el valor pedido; en otro caso, `SolverResult.dt` reporta el paso real usado y `SolverResult.cfl` se reescala de forma lineal. Cuando `dt=None` (predeterminado), `estimate_cfl_dt` calcula el paso a partir de `cfl` y del espaciamiento entre nodos:

- Valores menores de `cfl` (por ejemplo `0.25` a `0.5`) dan mayor resolución temporal a cambio de más pasos.
- Valores mayores de `cfl` (por ejemplo `0.8` a `1.5`) reducen el número de pasos en problemas parabólicos implícitos. Crank-Nicolson ($\theta = 0.5$) y Euler implícito ($\theta = 1.0$) son $A$-estables para operadores disipativos, mientras que `BDF4` tiene un sector de estabilidad cercano a $73.35^\circ$ (Hairer y Wanner, Sección V.2); conviene usar pasos moderados cuando domina la advección.

??? note "Detalle técnico: arranque de BDF4 y filtro resolvente F3 en velocidad"
    1. **Arranque automático de `BDF4`:** como `BDF4` requiere cuatro niveles previos, `mGFD` calcula los tres primeros pasos mediante subpasos de Crank-Nicolson ($n_{\text{sub}} = 4$ y $8$) con datos de frontera y fuente interpolados por Lagrange, combinados por extrapolación de Richardson $(4 u_{\text{fine}} - u_{\text{coarse}}) / 3$ para obtener exactitud inicial de cuarto orden. Después avanza el resto del intervalo con una sola matriz prefactorizada $I - \frac{12}{25}\Delta t \, K$.
    2. **Por qué crecen las ondas sin filtro en grafos $k$-NN:** cerca de 20% de las aristas en nubes irregulares son unidireccionales, así que $K \ne K^T$. Aunque $\max \operatorname{Re}(\lambda) < 0$, los modos de alta frecuencia aparecen en pares complejos $\lambda = -\mu \pm i\omega$ con tasa de crecimiento $\operatorname{Re}(\sqrt{\lambda}) \approx |\omega| / (2\sqrt{\mu}) \propto c/h > 0$.
    3. **Filtro resolvente real $F_3$:** aplicar $F_3(\mathbf{v}) = 3 R \mathbf{v} - 3 R^2 \mathbf{v} + R^3 \mathbf{v}$ con $R = (I - \tau_f K)^{-1}$ y $\tau_f = h_{\text{avg}}^2 / c^2$ da respuesta modal $F_3(\lambda) = 1 + (\tau_f \lambda)^3 / (1 - \tau_f \lambda)^3 = 1 - O((k h_{\text{avg}})^6)$ por paso. El error global acumulado en ondas suaves es $O(h^5)$ (por debajo del error espacial $O(h^2)$ y $O(h^4)$), mientras los modos de malla decaen a ritmo $O(c/h)$. La matriz $I - \tau_f K$ tiene número de condición constante $O(1)$ independiente de $N$ y no requiere una segunda jerarquía AMG en GPU.

Siguiente paso: concentra nodos solo donde cambia la solución con [Refinamiento adaptativo](adaptivity.md).

## Comportamiento del solucionador lineal en corridas transitorias

En problemas estacionarios (`order=0`), `spsolve` comprueba finitud y un umbral de residuo fijado de $\max(10^3\,\text{tol}, 10^{-6})$, y calcula tanto `residual` como `reduced_residual`. En corridas transitorias en CPU (`order=1` o `2`), `spsolve` reutiliza una factorización LU por cada matriz distinta (una para $\theta$, tres para `BDF4` con su arranque de Richardson y dos en mallas pequeñas de onda con filtro directo en CPU) y verifica únicamente finitud (`reduced_residual=None`). Las rutas que pasan por `LinearSystemSolver` reportan `reduced_residual` del último paso principal; tanto `spsolve` transitorio en CPU como el respaldo `bicgstab` con Jacobi sobre el sistema completo en CUDA (seleccionado al pedir `linear_solver="spsolve"` con `preconditioner="none"` en corridas transitorias sobre GPU) dejan `reduced_residual=None`. Las corridas explícitas (`implicit=False`) no resuelven sistemas lineales (`effective_linear_solver=None`, `effective_preconditioner=None`) y devuelven `converged=True` únicamente cuando toda la historia calculada permanece finita (sin acotar el error temporal).
