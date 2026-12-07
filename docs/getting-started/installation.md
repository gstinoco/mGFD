# Installation

`mGFD` requires **Python 3.10 or newer** and runs on Linux, Windows, and macOS. Core numerical kernels run on CPU with NumPy, SciPy, and Numba JIT; NVIDIA GPUs are supported through CuPy.

## Standard installation (PyPI)

Install the latest release from PyPI:

```bash
pip install mGFD
```

Core runtime dependencies installed automatically are `numpy`, `scipy`, `matplotlib`, `pyvista`, `shapely`, `numba`, and `imageio-ffmpeg`.

## Optional dependency extras

Install optional extras depending on your workflow:

=== "PyAMG Bridge"

    ```bash
    pip install "mGFD[amg]"
    ```

    Enables `pyamg.smoothed_aggregation_solver` on CPU when `amg_backend="auto"` or `"pyamg"`. Without this extra, `mGFD` uses its built-in Numba `NativeAMG` solver with zero extra dependencies.

=== "Tabular & NetCDF I/O"

    ```bash
    pip install "mGFD[io]"
    ```

    Adds `pandas`, `xarray`, `pyarrow`, `openpyxl`, and `netCDF4` for `.parquet`, `.xlsx`, and `.nc` cloud loading and `SolverResult` export (`to_dataframe()`, `to_xarray()`, `save()`).

=== "CUDA GPU Acceleration"

    ```bash
    # Match the package to your installed NVIDIA CUDA toolkit:
    pip install cupy-cuda12x   # CUDA 12.x
    # pip install cupy-cuda11x # CUDA 11.x
    ```

    Activates `backend="cuda"` across all stationary, parabolic, hyperbolic, and `NativeAMG` VRAM solvers.

=== "Development & Docs"

    ```bash
    git clone https://github.com/gstinoco/mGFD.git
    cd mGFD
    pip install -e ".[test,docs,amg,io]"
    ```

    Installs `pytest`, `pytest-cov`, `mkdocs-material`, and `mkdocstrings[python]` for running the test suite and building this documentation site locally.

## Verify your installation

Check the installed version, CLI entry point, and runtime import:

```bash
python -c "import mGFD; print(mGFD.__version__)"
mgfd-cloud --help
```

If you plan to render headless Matplotlib or PyVista figures on a remote Linux server without an X11 display, export `MPLBACKEND=Agg` and `PYVISTA_OFF_SCREEN=true` before running scripts.
