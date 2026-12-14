# Instalación

`mGFD` funciona en Linux, Windows y macOS con **Python 3.10 o superior**. La instalación estándar incluye todo lo necesario para generar nubes de puntos, correr simulaciones en CPU y generar gráficas 3D.

## Instalación estándar

Instala la versión más reciente desde PyPI:

```bash
pip install mGFD
```

Este comando instala las dependencias base (`numpy`, `scipy`, `matplotlib`, `pyvista`, `shapely`, `numba` e `imageio-ffmpeg`) y registra la herramienta de consola `mgfd-cloud`.

## Complementos opcionales

Agrega paquetes adicionales solo si tu flujo de trabajo los requiere:

=== "GPU NVIDIA (CUDA)"

    ```bash
    # Elige el paquete compatible con tu versión instalada de CUDA:
    pip install cupy-cuda12x   # CUDA 12.x
    # pip install cupy-cuda11x # CUDA 11.x
    ```

    Activa `device="cuda"` en los solvers estacionarios, parabólicos, hiperbólicos y en `NativeAMG` sobre memoria de video (VRAM).

=== "Tablas y NetCDF"

    ```bash
    pip install "mGFD[io]"
    ```

    Agrega `pandas`, `xarray`, `pyarrow`, `openpyxl` y `netCDF4` para cargar nubes `.parquet`, `.xlsx` y `.nc`, además de exportar resultados con `to_dataframe()`, `to_xarray()` y `save()`.

=== "PyAMG en CPU"

    ```bash
    pip install "mGFD[amg]"
    ```

    Permite que `amg_backend="auto"` o `"pyamg"` utilice `pyamg.smoothed_aggregation_solver` en CPU. Sin este paquete, `mGFD` usa su propio motor `NativeAMG` compilado con Numba sin dependencias externas.

=== "Desarrollo y documentación"

    ```bash
    git clone https://github.com/gstinoco/mGFD.git
    cd mGFD
    pip install -e ".[test,docs,amg,io]"
    ```

    Instala `pytest`, `pytest-cov`, Material for MkDocs, `mkdocstrings` y `mkdocs-static-i18n` para ejecutar la suite de pruebas y compilar este sitio de forma local.

## Verifica tu instalación

Comprueba que Python importa `mGFD` y que la interfaz de línea de comandos responde:

```bash
python -c "import mGFD; print(mGFD.__version__)"
mgfd-cloud --help
```

!!! tip "Ejecución en servidores remotos sin pantalla"
    Si corres scripts por SSH o dentro de un contenedor Linux sin servidor gráfico X11, exporta `MPLBACKEND=Agg` y `PYVISTA_OFF_SCREEN=true` antes de guardar gráficas o animaciones.

Siguiente paso: corre tu primera simulación en [Tu primera EDP (5 min)](first-pde.md).
