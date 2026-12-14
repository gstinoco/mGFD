# Validación e investigación

`mGFD` separa el paquete de Python de los estudios experimentales. Todos los benchmarks numéricos, las órdenes de convergencia, el rendimiento en CPU y GPU, las comparativas entre versiones y los conjuntos de datos geográficos viven en el repositorio hermano **[gstinoco/mGFD-research](https://github.com/gstinoco/mGFD-research)**.

## Qué encontrarás en `mGFD-research`

<div class="mgfd-cards" markdown="block">

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Datos</span>

### Dominios geográficos reales

Contornos de frontera, nubes calibradas en múltiples resoluciones y galería visual archivada de forma permanente en Zenodo ([DOI: 10.5281/zenodo.24913186](https://doi.org/10.5281/zenodo.24913186)).

[Consultar DATASETS.md &rarr;](https://github.com/gstinoco/mGFD-research/blob/main/DATASETS.md){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Resultados</span>

### Convergencia y rendimiento en GPU

Tablas de precisión, tasas observadas de convergencia, pruebas de la ecuación biarmónica y adaptatividad, tiempos en CPU y CUDA `NativeAMG` y comparativas por versión.

[Leer RESULTS.md &rarr;](https://github.com/gstinoco/mGFD-research/blob/main/RESULTS.md){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Teoría</span>

### Metodología extendida

Derivaciones paso a paso de operadores SVD escalados por fila, eliminación de nodo fantasma para Neumann, upwind por separación de operadores, `BDF4` y filtro resolvente de tercer orden.

[Leer METHODOLOGY.md &rarr;](https://github.com/gstinoco/mGFD-research/blob/main/METHODOLOGY.md){ .mgfd-card-link }
</div>

<div class="mgfd-card" markdown="block">
<span class="mgfd-card-tag">Reproducibilidad</span>

### Flujo automatizado de pruebas

Scripts reanudables en Python, instantáneas versionadas en CSV y utilidades de graficación para reproducir cada figura publicada o evaluar nuevas versiones de `mGFD`.

[Abrir mGFD-research en GitHub &rarr;](https://github.com/gstinoco/mGFD-research){ .mgfd-card-link }
</div>

</div>

## Editor gráfico de contornos

La herramienta web **[mGFD CloudGenerator](https://malla.umich.mx/CloudGenerator/)** permite trazar fronteras irregulares e islas interiores sobre mapas o bocetos (Pedraza-Jiménez et al., 2025, *Software Impacts*, [DOI: 10.1016/j.simpa.2024.100721](https://doi.org/10.1016/j.simpa.2024.100721)). Su salida en CSV entra directo a `Cloud.generate_natural()`.
