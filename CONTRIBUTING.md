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

