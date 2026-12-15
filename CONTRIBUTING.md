# Contributing

Start with a small reproducible issue, a focused test case or a documentation
improvement. State which upstream function and version is involved, the input
shape and model, and the behavior you expected. Do not post confidential assay
data, personal identifiers or access credentials.

Numerical contributions need a cited algorithm, provenance for any reused code,
and a real upstream comparison. Preserve license notices. Add an explicit support
boundary before exposing a partially implemented option. New algorithms need
their own validation; passing a few existing examples is not sufficient evidence.

Use Python 3.11 or newer and install `.[dev]`. Run `pytest -q`, `ruff check .`,
the synthetic example, and `python -m build`. The normal test suite reads committed
R fixtures and does not need an R installation. If reference generation changes,
record versions and update the measured report with an explanation of any changed
tolerance. Never loosen a tolerance solely to hide a regression.

Contributions are provided under GPL-3.0-or-later with any additional applicable
upstream notices. See `NOTICE.md` before importing source from another project.

## Check the installed distributions

Run these commands from the repository root with the development dependencies installed.

```bash
python -m build
python tests/check_distributions.py
# On Python 3.11, also check NumPy 1.26.0 and SciPy 1.14.0
python tests/check_distributions.py --minimum
```

The checker inspects the wheel and source archive, then installs each into
a separate temporary virtual environment. It needs access to the Python
package index for dependencies and build tools. Use a temporary directory
outside the checkout. No R installation or publication step is needed.

Each environment runs `pip check` and the synthetic quickstart in isolated
Python mode. The check verifies the import location and version, then checks
that the 32 samples yield one unit-length surrogate. The archive checks
compare packaged files with the checkout, including license texts and
attribution, verify synthetic fixture hashes against the validation report,
and reject unexpected files and common local paths. Review
the file list in `tests/check_distributions.py` when adding new inputs.
These checks cannot identify sensitive content inside an approved file.

CI runs the default checks on Python 3.11 and 3.13 and the minimum versions
on 3.11. Download the `install-logs-<python-version>` artifact from the
workflow run to inspect the installation and smoke-test output.
