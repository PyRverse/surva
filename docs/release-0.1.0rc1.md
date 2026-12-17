# Release evidence for 0.1.0rc1

Surva 0.1.0rc1 is a release candidate for dense IRW SVA, supervised SVA,
`svaseq`, nested-model F tests and Buja–Eyuboglu permutation dimension
estimation, compared with R 4.6.1 and sva 3.60.0. It is not tagged or
published. Publishing artifacts is a separate maintainer decision. Features
outside this scope are listed in the [support matrix](support.md#outside-the-release-scope).

## Prerequisites

| Issue | Merged PRs (merge commit) | Evidence |
| --- | --- | --- |
| #1 Automatic dimension through the final fit | #11 (`94268a9`) | [validation.md](validation.md#selection-through-the-final-fit), [automatic-results.json](automatic-results.json) |
| #2 Public cohort and protected design | #10 (`341c107`), #16 (`0b9ed0b`) | [bladder-protocol.md](bladder-protocol.md), `reference/check_bladder.R`, `reference/check_inputs.py`, `tests/test_inputs.py` |
| #3 Comparison on the public cohort | #18 (`b355a6e`) | [bladder.md](bladder.md), [bladder-results.json](bladder-results.json), `tests/test_bladder.py` |
| #4 Stress study | #13 (`1812652`), #17 (`4becc9f`) | [stress.md](stress.md), [stress.csv](stress.csv), [stress-spectrum.csv](stress-spectrum.csv) |
| #5 Installed distributions | #7 (`fddcc73`) | `tests/check_distributions.py`, `tests/installed.py`, CI distribution jobs |
| #8 Empty supervised controls at the NumPy floor | #9 (`62b6a9b`) | `tests/test_contract.py`, minimum-dependency CI job |
| #12 Low-count projector differences | #14 (`2f6e306`), #15 (`ba15282`) | [stress.md](stress.md#first-round-low-count-diagnostic-for-12), [low-trace.csv](low-trace.csv), [known limitations](support.md#known-limitations) |

All listed issues are closed. No open issue reports an unresolved correctness
problem.

## Discrepancies, failures and exclusions

- **Low-count projector gate (#12), failed and retained.** In the stress study,
  `svaseq` projectors differed from sva by 1.59e-6 (seed 75108) and 6.62e-7
  (seed 75111), above the 1e-7 gate. The gate and the failing rows are kept.
  The cause is cancellation at exactly tied first-round group tests with
  p = 1, amplified by the probit step. At 75111 the residual comes from the
  R side. Maintainer scope decision, 2026-12-17: documented limitation, no
  runtime change.
- **Nonidentifiable directions (#4).** With singular values 0.5 and
  0.5(1 − 1e-10) at the two-surrogate cutoff, Python and R chose different
  two-dimensional subspaces (difference up to 1.34e-5). Both stayed within
  1.8e-16 of the identifiable three-dimensional span. These rows are labelled
  nonidentifiable, not failures.
- **Mixed weights and rank rejection (#4).** With a weight-w block next to
  unit weights, the second direction was determined only to about ε/w. The
  tools differed by 2.2e-9 (w = 1e-12) and 2.2e-7 (w = 1e-13). Python
  rejected w = 1e-14 and 1e-16 by its rank tolerance. R returned a direction
  2.66e-5 from the construction at 1e-14 and an arbitrary one at 1e-16.
- **Deficient controls (#4).** Python rejects one nonzero control for two
  directions by its rank check. R stops with an incidental array error. Both
  stop, but not by the same rule.
- **Closest public-cohort margin (#3).** All bladderbatch gates passed. The
  one-surrogate `pprob_gam` difference was 9.67e-7 against a 1e-6 gate, on a
  group of tied posteriors near 0.0071. The primary two-surrogate fit had a
  projector difference of 9.04e-12. No first-round p-value was above 1 − 1e-7.
- **Rate diagnostics (#4).** The partial-confounding null positive rate was
  0.0791 ± 0.0113, above nominal, in both tools. This describes the
  generator, not a discrepancy.
- **Deliberate differences.** Integer-rank dimension estimation, input
  validation instead of upstream warnings, standardized zero-variable output
  and NumPy random numbers are listed in the [support matrix](support.md).

## Verification

Runtime source last changed in #11 (`94268a9`). The stress, spectrum and
bladderbatch runs used that runtime. This release change alters only the
version string, documentation, notices and the distribution file list.

Remote CI on main at `b355a6e` (workflow run 49987629999, 2026-12-17)
passed all three jobs: python (3.11), python (3.13) and
minimum-dependencies. CI for this PR's head must also pass before merging.

Local checks of this branch on Linux used Python 3.11.18, NumPy 2.4.6 and
SciPy 1.17.1 with one OpenBLAS thread:

| Command | Result |
| --- | --- |
| `python -m pytest -q` | 69 passed |
| `python -m ruff check .` | passed |
| `python -m build --no-isolation` | built `surva-0.1.0rc1.tar.gz` and the wheel |
| `python tests/check_distributions.py` | wheel 10 files, sdist 61 files verified; each installed in a fresh environment with NumPy 2.4.6 and SciPy 1.17.1; `pip check` clean; quickstart passed |
| `python tests/check_distributions.py --minimum` | same, with NumPy 1.26.0 and SciPy 1.14.0 |
| `python examples/quickstart.py` | one 32-sample surrogate |
| `python reference/measure.py` (disposable copy) | largest change from the archived metrics 5.06e-13; integer results equal |
| `git diff --check` | clean |

The distribution check imports Surva from the clean environment outside the
checkout, checks the version against the project metadata and runs the
documented quickstart. The archived `bladder-results.json` records version
0.1.0a1 because it was produced before this version change, with the same
runtime source.

## Reports

| Evidence | Human-readable | Machine-readable |
| --- | --- | --- |
| Synthetic R fixtures | [validation.md](validation.md) | [validation-results.json](validation-results.json) |
| Automatic selection | [validation.md](validation.md#selection-through-the-final-fit) | [automatic-results.json](automatic-results.json) |
| Stress study | [stress.md](stress.md) | [stress.csv](stress.csv), [stress-spectrum.csv](stress-spectrum.csv), [low-trace.csv](low-trace.csv) |
| bladderbatch | [bladder.md](bladder.md) | [bladder-results.json](bladder-results.json) |

## Review policy

The main branch ruleset requires pull requests with resolved review threads
and zero required approvals. The maintainer merges after reviewing the
change and confirming green CI. This sign-off records the maintainer's
review. It does not claim independent approval or domain review by a
second reviewer.
