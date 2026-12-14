# Installation

`mGFD` works on Linux, Windows, and macOS with **Python 3.10 or newer**. Standard installations include everything you need to generate clouds, run CPU simulations, and plot 3D results.

## Standard installation

Install the latest release from PyPI:

```bash
pip install mGFD
```

This pulls in the core runtime packages (`numpy`, `scipy`, `matplotlib`, `pyvista`, `shapely`, `numba`, and `imageio-ffmpeg`) and registers the `mgfd-cloud` command-line tool.

## Optional extras

Add optional packages only when your workflow needs them:

=== "NVIDIA GPU (CUDA)"

    ```bash
    # Pick the wheel matching your installed NVIDIA CUDA toolkit:
    pip install cupy-cuda12x   # CUDA 12.x
    # pip install cupy-cuda11x # CUDA 11.x
    ```

    Enables `device="cuda"` across stationary, parabolic, hyperbolic, and `NativeAMG` GPU solvers.

=== "Tabular & NetCDF I/O"

    ```bash
    pip install "mGFD[io]"
    ```

    Adds `pandas`, `xarray`, `pyarrow`, `openpyxl`, and `netCDF4` for `.parquet`, `.xlsx`, and `.nc` cloud loading and `SolverResult` export (`to_dataframe()`, `to_xarray()`, `save()`).

=== "PyAMG on CPU"

    ```bash
    pip install "mGFD[amg]"
    ```

    Allows `amg_backend="auto"` or `"pyamg"` to call `pyamg.smoothed_aggregation_solver` on CPU. Without this extra, `mGFD` runs its built-in Numba `NativeAMG` solver with zero extra dependencies.

=== "Contributors & Docs"

    ```bash
    git clone https://github.com/gstinoco/mGFD.git
    cd mGFD
    pip install -e ".[test,docs,amg,io]"
    ```

    Installs `pytest`, `pytest-cov`, Material for MkDocs, `mkdocstrings`, and `mkdocs-static-i18n` for local testing and documentation builds.

## Verify your setup

Check that Python imports `mGFD` and that the command-line tool responds:

```bash
python -c "import mGFD; print(mGFD.__version__)"
mgfd-cloud --help
```

!!! tip "Running on a remote server without a screen"
    If you run scripts over SSH or inside a container without an X11 display, set `MPLBACKEND=Agg` and `PYVISTA_OFF_SCREEN=true` in your shell before exporting plots or animations.

Next step: run your first simulation in [Your First PDE (5 min)](first-pde.md).
