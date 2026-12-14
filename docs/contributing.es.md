# Contribuir y citar

`mGFD` es software libre bajo la licencia MIT. Los reportes de errores, mejoras numéricas, correcciones de documentación y pull requests son bienvenidos bajo el [Código de Conducta](https://github.com/gstinoco/mGFD/blob/main/CODE_OF_CONDUCT.md).

## Flujo de desarrollo local

Haz un fork de [`gstinoco/mGFD`](https://github.com/gstinoco/mGFD), clona tu copia e instala el entorno editable de desarrollo:

```bash
git clone https://github.com/<tu-usuario>/mGFD.git
cd mGFD
pip install -e ".[test,docs,amg,io]"
```

Antes de abrir un pull request, ejecuta las comprobaciones del repositorio:

```bash
flake8 src/mGFD/ --max-line-length=120 --extend-ignore=E203,W503
mypy src/mGFD/ --config-file mypy.ini
pytest tests/ --cov=mGFD
mkdocs build --strict
```

Las reglas de estilo (`black` e `isort` a 100 columnas, docstrings en formato NumPy y mensajes controlados con `if verbose:`) se describen en [CONTRIBUTING.md](https://github.com/gstinoco/mGFD/blob/main/CONTRIBUTING.md).

## Cómo citar `mGFD`

Las versiones del software cuentan con el DOI permanente [10.5281/zenodo.15658571](https://doi.org/10.5281/zenodo.15658571), los conjuntos de datos de validación de `mGFD-research` están archivados en [10.5281/zenodo.24913186](https://doi.org/10.5281/zenodo.24913186) y los metadatos legibles por máquina viven en [CITATION.cff](https://github.com/gstinoco/mGFD/blob/main/CITATION.cff).

Si empleas `mGFD` en una publicación académica, cita el artículo de referencia:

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

## Autores y responsables

- Dr. Gerardo Tinoco-Guerrero (UMSNH), [gerardo.tinoco@umich.mx](mailto:gerardo.tinoco@umich.mx) ([ORCID](https://orcid.org/0000-0003-3119-770X))
- Dr. Francisco Javier Domínguez-Mota (UMSNH), [francisco.mota@umich.mx](mailto:francisco.mota@umich.mx) ([ORCID](https://orcid.org/0000-0001-6837-172X))
- Dr. José Alberto Guzmán-Torres (UMSNH), [jose.alberto.guzman@umich.mx](mailto:jose.alberto.guzman@umich.mx) ([ORCID](https://orcid.org/0000-0002-9309-9390))
