# Contributing to mGFD

We welcome bug reports, numerical improvements, documentation updates, and pull requests from the scientific computing community. All contributors and maintainers follow the [Code of Conduct](CODE_OF_CONDUCT.md).

## Scope of this repository

This repository (`gstinoco/mGFD`) holds the installable Python library (`src/mGFD/`), its unit test suite (`tests/`), self-contained tutorial scripts (`examples/`), and core user documentation. Full multi-lake benchmark pipelines, convergence studies, and dataset scripts live in the companion research repository at [gstinoco/mGFD-research](https://github.com/gstinoco/mGFD-research).

## Development setup

`mGFD` requires Python 3.10 or newer. Fork the repository on GitHub, clone your fork locally, and install the package in editable mode with testing tools:

```bash
git clone https://github.com/<your-username>/mGFD.git
cd mGFD
pip install -e ".[test,docs]"
```

Optional extras can be installed when working on specific subsystems: `pip install -e ".[test,docs,io,amg]"` adds `pandas`, `xarray`, `pyarrow`, `openpyxl`, `netCDF4`, and `pyamg`, while GPU contributors need a CUDA-matched `cupy` build (for example, `cupy-cuda12x`).

## Code conventions

Readable code makes CPU and CUDA backends far easier to maintain. Follow these four standards before opening a pull request:

1. Follow standard PEP-8 formatting (`black` and `isort` with `line-length = 100`), clean type annotations across public functions and classes, and NumPy-style docstrings (`Parameters` / `Returns`).
2. Write concise block comments where mathematical derivations or non-obvious control flow benefit from context; avoid redundant per-line comments.
3. Never leave bare `print()` calls inside `src/mGFD/`; guard diagnostic console output behind `if verbose:` and propagate `verbose` down helper calls.
4. Keep unit tests fast and self-contained; store any small geometry fixture inside `tests/fixtures/` so tests run without external datasets.

## Validation before submitting

Run linting, static typing, and unit tests locally before pushing your branch:

```bash
flake8 src/mGFD/ --max-line-length=120 --extend-ignore=E203,W503
mypy src/mGFD/ --config-file mypy.ini
pytest tests/
mkdocs build --strict
```

If your pull request modifies public behavior, solver parameters, or I/O formats, add a concise entry under `[Unreleased]` in [CHANGELOG.md](CHANGELOG.md) and update the corresponding section of [README.md](README.md).

## Pull request workflow

Create a dedicated branch from `main` (`git checkout -b fix/neumann-corner-normal` or `git checkout -b feat/robin-bc`). Keep each commit focused on a single logical change with Conventional Commit prefixes (`fix:`, `feat:`, `docs:`, `test:`, `refactor:`). Then open a pull request against `main`, complete the checklist, and link any related issue.
