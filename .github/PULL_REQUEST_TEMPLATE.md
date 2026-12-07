## Summary

Describe the change, the affected module(s), and any related issue (`Closes #...`).

## Verification

- [ ] `python3 -m py_compile` passes on all modified Python files.
- [ ] `mypy src/mGFD/ --config-file mypy.ini` reports zero errors.
- [ ] `pytest tests/` passes without regressions (and new tests cover the change).
- [ ] Console logging in `src/mGFD/` is guarded by `if verbose:`.
- [ ] Inline `#` comments stay aligned at column 136 and `CHANGELOG.md` is updated when public behavior changes.
