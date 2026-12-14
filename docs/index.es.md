---
title: Inicio
hide:
  - navigation
  - toc
---

<div class="mgfd-hero" markdown="block">

![Logotipo de mGFD](logo/logo-light.svg){ .mgfd-wordmark .logo-light-only }
![Logotipo de mGFD](logo/logo-dark.svg){ .mgfd-wordmark .logo-dark-only }

<p class="mgfd-hero-lead">
Resuelve ecuaciones diferenciales parciales en 2D directamente sobre nubes de puntos dispersos, sin construir mallas. Modela geometrías irregulares con islas interiores, elige precisión de segundo o cuarto orden y acelera simulaciones grandes en CPU o GPU NVIDIA CUDA.
</p>

<div class="mgfd-badges">
  <a href="https://pypi.org/project/mGFD/"><img src="https://img.shields.io/pypi/v/mGFD?color=0284C7&style=flat-square" alt="PyPI"></a>
  <a href="https://www.python.org/downloads/"><img src="https://img.shields.io/badge/Python-3.10+-0F172A?style=flat-square" alt="Python 3.10+"></a>
  <a href="https://github.com/gstinoco/mGFD/actions/workflows/python-tests.yml"><img src="https://img.shields.io/github/actions/workflow/status/gstinoco/mGFD/python-tests.yml?style=flat-square&label=CI%20Tests" alt="CI Tests"></a>
  <a href="https://doi.org/10.5281/zenodo.15658571"><img src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.15658571-007ec6?style=flat-square" alt="Software DOI"></a>
  <a href="https://opensource.org/licenses/MIT"><img src="https://img.shields.io/badge/License-MIT-475569?style=flat-square" alt="Licencia MIT"></a>
</div>

<div class="mgfd-hero-actions" markdown="block">
[Tu primera EDP (5 min)](getting-started/first-pde.md){ .md-button .md-button--primary }
[Conceptos básicos](getting-started/concepts.md){ .md-button }
[Instalación](getting-started/installation.md){ .md-button }
[Referencia de la API](api/index.md){ .md-button }
</div>

</div>

<div class="mgfd-stats">
  <div class="mgfd-stat">
    <span class="mgfd-stat-value">2D sin malla</span>
    <span class="mgfd-stat-label">Nubes <code>(x, y, flag)</code> con bordes irregulares e islas</span>
  </div>
  <div class="mgfd-stat">
    <span class="mgfd-stat-value">O(h&sup2;) y O(h&sup4;)</span>
    <span class="mgfd-stat-label">Operadores SVD sin parámetros, <code>BDF4</code> y filtro de ondas</span>
  </div>
  <div class="mgfd-stat">
    <span class="mgfd-stat-value">Fronteras mixtas</span>
    <span class="mgfd-stat-label">Dirichlet, Neumann con nodo fantasma y reglas <code>where=</code></span>
  </div>
  <div class="mgfd-stat">
    <span class="mgfd-stat-value">CPU y CUDA</span>
    <span class="mgfd-stat-label">Solución directa LU, <code>NativeAMG</code> integrado y soporte GPU</span>
  </div>
</div>

## Elige por dónde empezar

Tanto si resuelves tu primera ecuación diferencial numérica como si trabajas con dominios geográficos complejos en GPU, empieza por la ruta que mejor encaje con tu objetivo.

<div class="mgfd-cards" markdown="block">

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Paso 01 · Inicio rápido</span>

### Resuelve una EDP en 5 minutos

Instala `mGFD`, crea un cuadrado o un disco en una línea y resuelve Poisson midiendo el error exacto. No necesitas archivos externos ni generadores de mallas.

[Abrir tutorial de 5 minutos &rarr;](getting-started/first-pde.md){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Paso 02 · Intuición</span>

### Entiende cómo funciona mGFD

Descubre por qué una nube de puntos sustituye a los triángulos, qué significan las etiquetas de frontera y cómo se conectan `Cloud`, `Domain`, `PDE` y `Solver`.

[Leer conceptos básicos &rarr;](getting-started/concepts.md){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Paso 03 · Dominios reales</span>

### Trabaja con contornos irregulares e islas

Traza costas y huecos interiores en la app web [mGFD CloudGenerator](https://malla.umich.mx/CloudGenerator/), carga archivos CSV o GeoJSON y sigue el caso del Lago de Pátzcuaro.

[Ver caso del Lago de Pátzcuaro &rarr;](getting-started/quickstart.md){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Paso 04 · Escala y teoría</span>

### Alta precisión, GPU y modelo matemático

Activa `spatial_order=4`, refina zonas con picos agudos, acelera nubes grandes con `NativeAMG` en CUDA o consulta la formulación matemática completa.

[Explorar solvers y GPU &rarr;](guide/solvers-and-gpu.md){ .mgfd-card-link }
</div>

</div>

## Cuatro piezas, un solo flujo de trabajo

Toda simulación en `mGFD` sigue la misma secuencia de cuatro pasos, ya sea una temperatura estacionaria en un cuadrado o una onda propagándose alrededor de cuatro islas volcánicas.

```mermaid
flowchart LR
    A["1. Cloud<br/>Puntos (x, y, flag)"] --> B["2. Domain<br/>Nube + condiciones de frontera"]
    B --> C["3. PDE<br/>Ecuación y estado inicial"]
    C --> D["4. Solver<br/>Cómputo en CPU o CUDA"]
    D --> E["5. SolverResult<br/>Gráficas, error, VTK, CSV"]
```

## Un ejemplo completo en 12 líneas

Copia y ejecuta este código justo después de correr `pip install mGFD`. Genera una nube en el cuadrado unitario, impone valores exactos en los cuatro lados, resuelve $\nabla^2 u = -2\pi^2 \sin(\pi x)\sin(\pi y)$ a cuarto orden e imprime el error numérico.

```python
import numpy as np
from mGFD import Cloud, Dirichlet, Domain, PDE, Solver

cloud = Cloud.unit_square(n=31)                                      # (1)!
u_exact = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)
f_source = lambda x, y: -2.0 * (np.pi**2) * u_exact(x, y)

domain = Domain(cloud, Dirichlet(u_exact))                           # (2)!
pde = PDE.poisson(source=f_source)                                   # (3)!
result = Solver(domain, pde, spatial_order=4, verbose=False).solve() # (4)!

print(result.error(u_exact))                                         # (5)!
```

1. Genera 961 puntos en $[0, 1]^2$ con etiquetas automáticas de interior (`flag=0`) y perímetro (`flag=1`).
2. Asocia una condición de Dirichlet ($u = u_{\text{exact}}$ en los bordes) a la nube.
3. Define la ecuación estacionaria de Poisson $u_{xx} + u_{yy} = f(x, y)$.
4. Construye estrellas locales de cuarto orden en cada nodo interior y resuelve el sistema disperso.
5. Compara el campo calculado contra `u_exact` y devuelve `rmse`, `max_abs` y `rel_l2` (RMSE de `4.33e-05` con solo 961 nodos, 44 veces menor que en segundo orden).

??? note "Detalle técnico: por qué no hace falta malla ni parámetros de ajuste"
    En lugar de triangular el dominio, `mGFD` selecciona una estrella pequeña de vecinos alrededor de cada nodo y ajusta un polinomio de Taylor local mediante la pseudoinversa SVD de Moore-Penrose escalada por el radio de la estrella. No existen parámetros de forma que calibrar a mano; la misma formulación cubre operadores de segundo y cuarto orden, fronteras de Neumann por eliminación de nodo fantasma, integración parabólica automática con `BDF4` y filtrado resolvente de tercer orden para ondas. Consulta el [Modelo matemático](guide/mathematical-model.md) para ver todas las ecuaciones.

## Respaldo institucional

`mGFD` se desarrolla en la Universidad Michoacana de San Nicolás de Hidalgo (UMSNH) junto con instituciones académicas y tecnológicas en México.

<div class="mgfd-partners" markdown="block">

<div class="mgfd-partner-card" markdown="block">
[![UMSNH](partners/umsnh.webp)](https://malla.umich.mx/)

[Universidad Michoacana de San Nicolás de Hidalgo](https://malla.umich.mx/)
</div>

<div class="mgfd-partner-card" markdown="block">
[![SECIHTI](partners/secihti.webp)](https://secihti.mx/)

[SECIHTI](https://secihti.mx/)
</div>

<div class="mgfd-partner-card" markdown="block">
[![Aula CIMNE-Morelia](partners/cimne.webp)](https://aulas.cimne.com/)

[Aula CIMNE-Morelia](https://aulas.cimne.com/)
</div>

<div class="mgfd-partner-card" markdown="block">
[![SIIIA MATH](partners/siiia.webp)](https://siiia.com.mx/)

[SIIIA MATH](https://siiia.com.mx/)
</div>

</div>
