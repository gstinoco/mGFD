# Ejemplos ejecutables

El repositorio incluye cinco scripts autocontenidos dentro de [`examples/`](https://github.com/gstinoco/mGFD/tree/main/examples). Cada archivo construye su propio dominio desde cero, corre la simulación completa, reporta errores numéricos y guarda gráficas o archivos para ParaView.

| Script | Problema que resuelve | Funciones que muestra |
| :--- | :--- | :--- |
| [`01_stationary_poisson.py`](https://github.com/gstinoco/mGFD/blob/main/examples/01_stationary_poisson.py) | Poisson estacionario en un dominio en estrella | `Cloud.generate_natural`, `Dirichlet`, `PDE.poisson`, `spatial_order=4`, `NativeAMG`, gráfica 3D |
| [`02_transient_heat.py`](https://github.com/gstinoco/mGFD/blob/main/examples/02_transient_heat.py) | Ecuación de calor transitoria (`order=1`) | `PDE.heat`, frontera de Dirichlet dependiente del tiempo, paso implícito, animación 3D |
| [`03_wave_equation.py`](https://github.com/gstinoco/mGFD/blob/main/examples/03_wave_equation.py) | Ecuación de onda amortiguada (`order=2`) | `PDE.wave`, simetrización opcional `symmetric=True`, amortiguamiento HHT-$\alpha$, exportación `.vtp`/`.pvd` |
| [`04_high_performance_optimizers.py`](https://github.com/gstinoco/mGFD/blob/main/examples/04_high_performance_optimizers.py) | Comparación de solvers en advección-difusión | `PDE.advection_diffusion`, CPU `spsolve` contra `NativeAMG` y CUDA, operador libre de matriz `compute_K_matvec` |
| [`05_custom_pde_operator.py`](https://github.com/gstinoco/mGFD/blob/main/examples/05_custom_pde_operator.py) | Advección-reacción-difusión anisotrópica en un hexágono | `PDE(operator=..., order=1)` con derivada cruzada $u_{xy}$, `upwind=True` por separación de operadores |

## Cómo correr los ejemplos en tu computadora

Clona el repositorio y ejecuta cualquiera de los cinco scripts:

```bash
git clone https://github.com/gstinoco/mGFD.git
cd mGFD
pip install -e .
python examples/01_stationary_poisson.py
```

En servidores sin entorno gráfico, antepón `MPLBACKEND=Agg PYVISTA_OFF_SCREEN=true`.
