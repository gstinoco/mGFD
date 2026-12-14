# Resumen de la API

Esta referencia se genera de forma automática desde los docstrings en estilo NumPy dentro de `src/mGFD/` mediante `mkdocstrings`. Los nombres técnicos permanecen en inglés. Si vas empezando, abre primero [Tu primera EDP (5 min)](../getting-started/first-pde.md).

## Módulos principales

<div class="mgfd-cards" markdown="block">

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Interfaz de alto nivel</span>

### `mGFD.oop`

Objetos para el trabajo diario: `Cloud`, `Dirichlet`, `Neumann`, `Domain`, `PDE` y `Solver`.

[Abrir mGFD.oop &rarr;](oop.md){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Álgebra lineal y GPU</span>

### `mGFD.solvers`

`SolverResult`, `LinearSystemSolver`, `NativeAMG` y `solve_linear_system` en CPU y CUDA.

[Abrir mGFD.solvers &rarr;](solvers.md){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Operadores y adaptatividad</span>

### `mGFD.spatial`

Ensamblaje disperso y libre de matriz en 2.º y 4.º orden, normales exteriores, nodo fantasma de Neumann y refinamiento de Dörfler.

[Abrir mGFD.spatial &rarr;](spatial.md){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Geometría y CLI</span>

### `mGFD.cloud_generator`

Generación de nubes naturales y regulares en 2D, preservación de frontera, reducción regional y herramienta `mgfd-cloud`.

[Abrir mGFD.cloud_generator &rarr;](cloud-generator.md){ .mgfd-card-link }
</div>

</div>

Las rutinas de entrada y salida, exportación VTK para ParaView, gráficas 3D, estimador CFL y excepciones propias aparecen en [Archivos, visualización y utilidades](io-viz-utils.md).
