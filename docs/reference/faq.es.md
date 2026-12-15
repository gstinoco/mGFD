# Dudas frecuentes y solución de errores

Respuestas directas a las preguntas y mensajes de error más habituales al trabajar con `mGFD`.

## Preguntas frecuentes

### ¿Necesito un generador de mallas como Gmsh?

No. `mGFD` trabaja directo sobre coordenadas `(x, y, flag)`. Para pruebas en rectángulos o círculos basta con `Cloud.unit_square()` o `Cloud.disk()`. Para geometrías arbitrarias con huecos interiores, traza el contorno en la aplicación web [mGFD CloudGenerator](https://malla.umich.mx/CloudGenerator/) y llama a `Cloud.generate_natural()`.

### ¿Conviene usar `spatial_order=2` o `spatial_order=4`?

Usa `spatial_order=4` siempre que tu nube tenga al menos ~150 nodos y la solución sea suave. Sobre la misma nube, el cuarto orden suele bajar el error entre $10\times$ y $100{,}000\times$ y activa de manera automática `BDF4` en ecuaciones parabólicas. Reserva `spatial_order=2` para nubes muy gruesas (menos de ~80 nodos), prototipos rápidos o cuando requieras de forma explícita `symmetric=True` en ondas.

### ¿Cuándo conviene cambiar de `spsolve` a `NativeAMG` o GPU CUDA?

Por debajo de ~10,000 nodos, `spsolve` en CPU suele ser la opción más rápida porque SuperLU factoriza la matriz dispersa una sola vez en $t = 0$. Arriba de ~10,000 nodos, `linear_solver="amg"` reduce el uso de memoria y supera a `spsolve` en problemas elípticos estacionarios, mientras `device="cuda"` con `linear_solver="amg"` acelera nubes grandes y simulaciones transitorias largas. Las comparativas detalladas de rendimiento se publican en los [Estudios focalizados de `mGFD-research`](https://gstinoco.github.io/mGFD-research/es/results/studies/).

### ¿Cómo combino paredes con valor fijo y paredes aisladas en un mismo dominio?

Pasa una lista de reglas `Dirichlet` y `Neumann` a `Domain(cloud, [...])` usando filtros `where=lambda x, y: ...`. En [Condiciones de frontera](../guide/boundary-conditions.md) hay ejemplos completos, incluidas funciones de Neumann que reciben las normales exteriores `(x, y, nx, ny)` de forma automática.

## Errores comunes y cómo corregirlos

### `CloudShapeError: Point cloud 'p' must be a 2D numpy array with shape (m, 2) or (m, 3)`

El arreglo de entrada tiene dimensiones o columnas incorrectas. Asegúrate de entregar forma `(N, 3)` con columnas `[x, y, flag]` (o `(N, 2)` para coordenadas simples). Si tienes vectores 1D separados `x`, `y`, `flags`, únelos con `np.column_stack([x, y, flags])`.

### `OperatorFormatError: Operator must be a numpy array with at least 5 coefficients`

Al definir una ecuación propia con `PDE(operator=...)`, pasa 6 coeficientes `[D, E, 2*A, B, 2*C, F]` (o 5 si $F = 0$), o bien 14/15 coeficientes para un operador de cuarto orden como el biarmónico. Recuerda multiplicar $u_{xx}$ y $u_{yy}$ por `2`. Para ecuaciones estándar, usa `PDE.poisson()`, `PDE.heat()`, `PDE.wave()` y `PDE.advection_diffusion()`.

### `ModuleNotFoundError: No module named 'cupy'`

Pediste `device="cuda"`, lo cual requiere instalar el paquete CuPy compatible con tu versión local de NVIDIA CUDA:

```bash
pip install cupy-cuda12x   # Para CUDA 12.x
```

Si tu equipo no cuenta con GPU NVIDIA, usa `device="cpu"`.

### Matplotlib o PyVista falla en un servidor Linux sin entorno gráfico (`DISPLAY`)

En servidores remotos por SSH o contenedores sin pantalla X11, define estas dos variables antes de ejecutar Python y pasa `show=False` a `result.plot()`:

```bash
export MPLBACKEND=Agg
export PYVISTA_OFF_SCREEN=true
python mi_simulacion.py
```

### Mi simulación parabólica explícita da pasos de tiempo demasiado pequeños

Con `implicit=False` en `order=1` (Calor o Advección-Difusión), Euler explícito obedece la cota difusiva 2D $\Delta t \le C \cdot h_{\min}^2 / (4\nu)$, que disminuye de manera cuadrática con el espaciamiento. Regresa a `implicit=True` (predeterminado) para avanzar con pasos mucho mayores sin perder estabilidad.

### Un solver iterativo no alcanza precisión muy alta en una simulación larga de ondas

En corridas iterativas en GPU o CPU con miles de pasos de tiempo, los pequeños residuos de `tol=1e-10` pueden acumularse ligeramente. Ajusta una tolerancia más estricta (`tol=1e-11`) o utiliza `linear_solver="spsolve"` cuando busques precisión equivalente al solver directo.

### Aparecen oscilaciones en un problema dominado por advección (`nu << |v|`)

Activa el esquema upwind por separación de operadores en `Solver`:

```python
solver = Solver(domain, pde, spatial_order=4, upwind=True)
```

En problemas estacionarios de perturbación singular (`nu ~ 1e-5`), combinar `upwind=True` con `linear_solver="bicgstab", preconditioner="ilu"` en CPU converge alrededor de 2 iteraciones.
