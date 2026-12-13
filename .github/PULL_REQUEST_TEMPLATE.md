## Summary

Describe the change, the affected module(s), and any related issue (`Closes #...`).

## Verification

- [ ] `black --check --line-length 100` and `isort --check --profile black --line-length 100` pass on modified Python files.
- [ ] `flake8 src/mGFD/ --max-line-length=120 --extend-ignore=E203,W503` reports zero warnings.
- [ ] `mypy src/mGFD/ --config-file mypy.ini` reports zero errors.
- [ ] `pytest tests/` passes without regressions (and new tests cover the change).
- [ ] `mkdocs build --strict` passes when docs or public docstrings change.
- [ ] Console logging in `src/mGFD/` is guarded by `if verbose:`, and `CHANGELOG.md` is updated when public behavior changes.
