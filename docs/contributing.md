# Contributing and Citation

`mGFD` is open-source software released under the MIT License. Bug reports, numerical improvements, documentation fixes, and pull requests are welcome under the [Code of Conduct](https://github.com/gstinoco/mGFD/blob/main/CODE_OF_CONDUCT.md).

## Development workflow

Fork [`gstinoco/mGFD`](https://github.com/gstinoco/mGFD), clone your fork, and install the editable development environment:

```bash
git clone https://github.com/<your-username>/mGFD.git
cd mGFD
pip install -e ".[test,docs,amg,io]"
```

Before opening a pull request, run the project checks:

```bash
python3 -m py_compile $(find src/mGFD tests examples -name "*.py")
mypy src/mGFD/ --config-file mypy.ini
pytest tests/ --cov=mGFD
mkdocs build --strict
```

Coding conventions (PEP-8, NumPy docstrings, column-136 inline comment alignment, and `if verbose:` console guards) are detailed in [CONTRIBUTING.md](https://github.com/gstinoco/mGFD/blob/main/CONTRIBUTING.md).

## Citing `mGFD`

Software releases and benchmark datasets carry persistent Zenodo DOIs, and machine-readable metadata is stored in [CITATION.cff](https://github.com/gstinoco/mGFD/blob/main/CITATION.cff):

- **Software (all versions):** [10.5281/zenodo.15658571](https://doi.org/10.5281/zenodo.15658571)
- **Software (`v0.13.0`):** [10.5281/zenodo.24913006](https://doi.org/10.5281/zenodo.24913006)
- **Multi-lake dataset (all versions):** [10.5281/zenodo.24913186](https://doi.org/10.5281/zenodo.24913186)

If you use `mGFD` in academic work, please cite the reference journal article:

```bibtex
@article{tinoco2025mgfd,
  title={mGFD: A meshless generalized finite difference method},
  author={Tinoco-Guerrero, Gerardo and Domínguez-Mota, Francisco Javier and Guzmán-Torres, José Alberto and Pedraza-Jiménez, Gabriela and Tinoco-Ruiz, José Gerardo},
  journal={Computers & Mathematics with Applications},
  volume={195},
  pages={396--418},
  year={2025},
  publisher={Elsevier},
  doi={10.1016/j.camwa.2025.07.034}
}
```

## Authors and maintainers

- Dr. Gerardo Tinoco-Guerrero (UMSNH), [gerardo.tinoco@umich.mx](mailto:gerardo.tinoco@umich.mx) ([ORCID](https://orcid.org/0000-0003-3119-770X))
- Dr. Francisco Javier Domínguez-Mota (UMSNH), [francisco.mota@umich.mx](mailto:francisco.mota@umich.mx) ([ORCID](https://orcid.org/0000-0001-6837-172X))
- Dr. José Alberto Guzmán-Torres (UMSNH), [jose.alberto.guzman@umich.mx](mailto:jose.alberto.guzman@umich.mx) ([ORCID](https://orcid.org/0000-0002-9309-9390))
