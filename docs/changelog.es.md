# Historial de versiones

Cambios recientes en la API y los métodos numéricos de `mGFD`. El registro completo vive en [`CHANGELOG.md`](https://github.com/gstinoco/mGFD/blob/main/CHANGELOG.md), y las comparativas experimentales entre versiones se consultan en el [Historial de `mGFD-research`](https://gstinoco.github.io/mGFD-research/es/results/version-history/).

## v0.13.2 (2026-12-14)

- Se agregó el filtro resolvente real de tercer orden en velocidad (`wave_filter=True`) para ondas implícitas (`order=2`), que estabiliza simulaciones de segundo y cuarto orden en nubes irregulares. Los valores predeterminados en `Solver` para `order=2` son ahora `symmetric=False`, `wave_filter=True` y `lam=0.25` (y `symmetric=True` sigue disponible de forma opcional en segundo orden).
- Se incorporó la eliminación algebraica de nodo fantasma sin parámetros para fronteras de Neumann (`apply_ghost_neumann` y `supports_ghost_neumann` en `mGFD.spatial`), que conserva precisión de alto orden en bordes curvos e irregulares sin agrandar la matriz dispersa $m \times m$.
- Se mejoró el cálculo de normales exteriores (`mGFD.spatial.normals`) con árboles KD separados para contorno exterior e islas, tangentes cuadráticas locales en arcos suaves y bisectrices geométricas en esquinas agudas.
- Se añadió integración implícita por diferenciación hacia atrás (`time_scheme="auto"`, `"theta"`, `"bdf2"`, `"bdf3"`, `"bdf4"`) en CPU y CUDA; en EDP parabólicas con `spatial_order=4` el modo automático elige `BDF4`.
- Se activó la cancelación de error cúbico en estrellas interiores no simétricas de `spatial_order=2`.
- Se añadieron los atajos `Cloud.unit_square()`, `Cloud.disk()` y `SolverResult.error(u_exact)`.
- Se rediseñó el portal oficial de documentación en versión bilingüe (inglés y español) con tutoriales accesibles, diagramas de flujo y notas técnicas desplegables.

## v0.13.1 (2026-12-13)

- Estandarización sobre operadores SVD de Moore-Penrose escalados por fila y sin parámetros libres en `spatial_order=2` y `spatial_order=4`.
- Unificación de los backends CPU y CUDA, constructores `PDE.poisson/heat/wave/advection_diffusion`, propiedades `Cloud.x/.y/.flags` y correcciones en la cota CFL explícita parabólica y HHT-$\alpha$.
- Lanzamiento del portal Material for MkDocs, matriz de CI multiplataforma y publicación OIDC en PyPI.

## v0.13.0 (2026-12-06)

- Incorporación de `spatial_order=4` (14 monomios, cascada de Lebesgue y operador biarmónico directo), refinamiento adaptativo de Dörfler (`Solver.solve_adaptive`), `NativeAMG` en CPU y CUDA, upwind por separación de operadores, condiciones de Neumann y mixtas (`where=`) y carga/exportación multiformato (VTK, GeoJSON, Parquet, NetCDF, Pandas y Xarray).
