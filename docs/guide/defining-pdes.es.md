# Definir ecuaciones (PDE)

La clase `PDE` indica qué ecuación diferencial rige el interior del dominio. Para las cuatro ecuaciones más usadas existen constructores directos; para cualquier otra ecuación lineal puedes pasar directamente el vector de coeficientes.

## Ecuaciones estándar en una línea

| Constructor | Ecuación física | Orden temporal | Usos frecuentes |
| :--- | :--- | :---: | :--- |
| `PDE.poisson(source=f)` | $u_{xx} + u_{yy} = f(x, y)$ | `0` | Temperatura estacionaria, electrostática, presión |
| `PDE.heat(nu=..., ic=..., source=...)` | $u_t = \nu (u_{xx} + u_{yy}) + f$ | `1` | Difusión térmica, enfriamiento, dispersión química |
| `PDE.wave(c=..., ic=..., g=..., damping=...)` | $u_{tt} + \eta u_t = c^2 (u_{xx} + u_{yy}) + f$ | `2` | Ondas acústicas, membranas vibrantes, oleaje |
| `PDE.advection_diffusion(vx=..., vy=..., nu=..., reaction=...)` | $u_t = \nu \nabla^2 u - v_x u_x - v_y u_y + \sigma u + f$ | `1` (o `0`) | Plumas de contaminantes, transporte en fluidos, capas límite |

```python
import numpy as np
from mGFD import PDE

u0 = lambda x, y: np.exp(-40.0 * ((x - 0.5) ** 2 + (y - 0.5) ** 2))

pde_poisson = PDE.poisson(source=lambda x, y: -2.0 * np.ones_like(x))
pde_heat = PDE.heat(nu=0.05, ic=u0)
pde_wave = PDE.wave(c=1.0, ic=u0, g=0.0, damping=0.0)
pde_transport = PDE.advection_diffusion(vx=1.0, vy=0.4, nu=0.02, reaction=-0.1, ic=u0)
```

Los argumentos `source`, `ic` (estado inicial $u(x, y, t_0)$) y `g` (velocidad inicial $u_t(x, y, t_0)$) aceptan un número constante, una función `(x, y)` o `(x, y, t)` o un arreglo nodal de NumPy.

## Escribir una EDP lineal personalizada

Si tu ecuación tiene difusión anisotrópica ($A \ne C$), derivada cruzada ($B u_{xy}$) o términos de reacción propios, escríbela en la forma general:

$$L u = A u_{xx} + B u_{xy} + C u_{yy} + D u_x + E u_y + F_{\text{react}} u,$$

y entrega la lista de 6 elementos **`[D, E, 2*A, B, 2*C, F_react]`** a `PDE(operator=..., order=...)`.

!!! warning "Atención al factor 2 en $u_{xx}$ y $u_{yy}$"
    En la serie de Taylor las segundas derivadas llevan un factor $1/2$ ($\frac{1}{2}\Delta x^2 u_{xx}$ y $\frac{1}{2}\Delta y^2 u_{yy}$), así que el vector del operador multiplica $A$ y $C$ por `2`, mientras que $B$ se queda multiplicado por `1`. Por ejemplo, el laplaciano clásico $u_{xx} + u_{yy}$ es `[0, 0, 2, 0, 2, 0]`.

Aquí definimos una ecuación anisotrópica de advección-reacción-difusión $u_t = 0.2 u_{xx} + 0.1 u_{xy} + 0.08 u_{yy} - 0.6 u_x - 0.3 u_y - 0.5 u$:

```python
from mGFD import PDE

A, B, C = 0.2, 0.1, 0.08
D, E, F_react = -0.6, -0.3, -0.5

custom_pde = PDE(
    operator=[D, E, 2.0 * A, B, 2.0 * C, F_react],
    ic=lambda x, y: np.exp(-30.0 * ((x - 0.4) ** 2 + (y - 0.5) ** 2)),
    order=1,
)
```

## Transporte dominado por advección (`upwind=True`)

Cuando la velocidad $(v_x, v_y)$ es mucho mayor que la difusión $\nu$ (número de Péclet alto, como `nu=1e-5` con `vx=1.0`), las estrellas centradas pueden producir oscilaciones cerca de frentes empinados. Activa `upwind=True` en `Solver`:

```python
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.unit_square(n=31)
domain = Domain(cloud, Dirichlet(0.0))
pde = PDE.advection_diffusion(vx=1.0, vy=0.5, nu=1e-4, source=1.0, order=0)

result = Solver(domain, pde, spatial_order=4, upwind=True, verbose=False).solve()
```

`mGFD` mantiene la difusión en una estrella equilibrada en todas direcciones y desplaza únicamente el gradiente advectivo hacia los vecinos aguas arriba.

??? note "Detalle técnico: separación de operadores upwind y ecuación biarmónica directa"
    1. **Separación de operadores (`assemble_operator_matrix`):** colocar todo el operador en vecinos de un solo lado empeora la difusión. En lugar de eso, `mGFD` descompone $L u = (A u_{xx} + B u_{xy} + C u_{yy} + F u) + (D u_x + E u_y)$: ensambla difusión y reacción en estrellas equilibradas, advección en el semiplano aguas arriba $\vec{v} \cdot (\Delta x, \Delta y) \le 0$ y suma ambas matrices dispersas tanto en `spatial_order=2` como en `spatial_order=4`.
    2. **Operadores directos de cuarto orden (14 o 15 coeficientes):** con `spatial_order=4`, la base de Taylor incluye derivadas cuartas ($u_{xxxx}, u_{xxxy}, u_{xxyy}, u_{xyyy}, u_{yyyy}$). Puedes pasar un vector de 14 o 15 entradas directo a `PDE(operator=..., order=0)` para ensamblar operadores como la ecuación biarmónica $\nabla^4 u + \sigma u = u_{xxxx} + 2 u_{xxyy} + u_{yyyy} + \sigma u$ sin variables auxiliares:
       ```python
       # Vector de 15 términos: [Dx, Dy, Dxx, Dxy, Dyy, Dxxx, Dxxy, Dxyy, Dyyy, Dxxxx, Dxxxy, Dxxyy, Dxyyy, Dyyyy, F_react]
       # Factores factoriales: 4! = 24 para u_xxxx y u_yyyy; 2!*2! = 4 para u_xxyy -> 2 * 4 = 8
       L_biharmonic = [0, 0, 0, 0, 0, 0, 0, 0, 0, 24.0, 0, 8.0, 0, 24.0, 3.0]
       ```

Siguiente paso: aprende a controlar pasos de tiempo, `BDF4` y propagación de ondas en [Problemas dependientes del tiempo](time-dependent.md).
