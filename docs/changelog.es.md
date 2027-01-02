# Historial de versiones

Cambios recientes en la API y los métodos numéricos de `mGFD`. El registro completo vive en [`CHANGELOG.md`](https://github.com/gstinoco/mGFD/blob/main/CHANGELOG.md), y las comparativas experimentales entre versiones se consultan en el [Historial de `mGFD-research`](https://gstinoco.github.io/mGFD-research/es/results/version-history/).

## v0.13.4 (2027-01-01)

- Se agregaron verificaciones completas de residuos de momentos escalados (grados 1 a 4) con ampliación selectiva de estrellas antes de lanzar `ValueError`, guardas unificadas de crecimiento de pesos en operadores matriciales y libres de matriz, reducción CSR canónica que elimina ceros y llaves de caché de vecinos en `Cloud` por geometría y configuración.
- Se actualizó el arranque de `BDF3` y `BDF4` a subpasos Crank-Nicolson con extrapolación de Richardson de cuarto orden sobre filas activas; también se centraron las actualizaciones de onda explícita amortiguada, se detectan historiales no finitos y se reportan `dt` efectivo y CFL escalado en `SolverResult`.
- Se reforzó el despacho de `NativeAMG` y solucionadores lineales con pruebas numéricas de simetría, Taussky SPD y Cholesky; verificaciones de localidad ponderada y Gershgorin en Gauss-Seidel simétrico por bloques; estimación determinista del radio espectral; delegación automática de `cg+ilu` a `bicgstab`; y despacho GPU AMG de tres rutas con telemetría de CUDA Graphs y filtros.
- Se conservaron las islas como `flag=2` con normales por componente, se añadieron pruebas de espacio nulo constante antes del anclaje de Neumann puro, se filtraron centroides exteriores en `get_valid_triangulation`, se incluyó `xlrd` en `mGFD[io]` y la suite `pytest` subió a 93 pruebas aprobadas.

## v0.13.3 (2026-12-15)

- Se agregaron espacios de trabajo Krylov preasignados en CPU y CUDA (`mGFD.solvers._krylov`) con multiplicación matriz-vector CSR paralela en Numba para matrices grandes (`nnz >= 250,000`), `csr_matvec` de SciPy sin asignaciones en matrices medianas, reducciones vectoriales SIMD sin contención con OpenBLAS y bloques Jacobi-BiCGSTAB en CUDA Graph para el filtro de velocidad en GPU.
- Se actualizó `NativeAMG` (`mGFD.solvers.amg`) con factorización LU densa en Numba para el nivel más grueso en CPU, Gauss-Seidel simétrico paralelo por bloques en nubes grandes (`nnz >= 450,000` con verificación de localidad) y ciclo V multinivel en CUDA Graph mediante kernels nativos en CUDA C (`cp.RawModule`).
- Se aceleraron `estimate_cloud_normals` y `apply_ghost_neumann` (`mGFD.spatial.normals`, `mGFD.spatial.ghost`) mediante consultas por lote en `cKDTree`, armado paralelo de filas fantasma en Numba y reemplazo directo en arreglos CSR sin pasar por `K.tolil()`.
- Se aceleró `mGFD.cloud_generator` en todo su flujo: muestreo Poisson-disk 2D de Bridson en Numba (22x a 183x más rápido en nubes naturales), aplanado de Voronoi en una sola asignación con radio seguro en la relajación de Lloyd, clasificación exacta punto-a-segmento en Numba paralelo, exportación CSV por bloques y capas de puntos rasterizadas dentro de figuras SVG de más de 10,000 nodos.
- Todos los cambios mantienen compatibilidad total con la API y conservan la precisión numérica de `v0.13.2` en las 5,770 corridas de validación de `mGFD-research` (2.10x más rápido en total y 3.12x en CUDA).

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
