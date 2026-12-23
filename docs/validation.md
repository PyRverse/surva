# Validation evidence

The committed fixtures are outputs of **R 4.6.1 / sva 3.60.0**. They were generated
by direct calls to the real R functions, not by translating expected results
from Python. The normal Python tests consume these files without running R.

The initial local run used Python 3.12.10, NumPy 2.5.4 and SciPy 1.18.1. The exact
environment, measured metrics and fixture SHA-256 values are recorded in
[`validation-results.json`](validation-results.json); consult that file if versions
or evidence change. CI runs the tests on Python 3.11 and 3.13 and at the minimum
NumPy and SciPy versions. See the [release evidence](release-0.1.0rc1.md) for the
revision and CI runs checked for 0.1.0rc1.

## Direct comparisons

| Case | Data and design | Maximum observed absolute difference | Test gate |
| --- | --- | --- | --- |
| IRW, 1 surrogate | 500 features, 30 samples, group + age; 3 iterations | Projection matrix `7.10e-11`; feature posterior `1.21e-8` | Projection `1e-7`; posterior `1e-6` |
| IRW, 2 surrogates | Same synthetic experiment; 5 iterations | Projection `1.58e-10`; posterior `1.17e-8` | Projection `1e-7`; posterior `1e-6` |
| svaseq, 2 surrogates | Separate Poisson count realization, log(count+1); 5 iterations | Projection `1.44e-10`; posterior `1.93e-8` | Projection `1e-7`; posterior `1e-6` |
| Supervised SVA | 0, 0.5 and 1 controls; 2 surrogates | Projection `4.72e-16` | Projection `1e-10` |
| Nested-model F test | Full: intercept + group + age; null: intercept + age | P-value `1.26e-12` | `1e-10` |
| Local FDR | Uniform/beta mixture, ties and endpoint p-values | `1.72e-8` | `1e-6` |
| BE dimensions | 160 features, 20 samples; 12 identical permutations | Both choose 2; permuted statistic `2.64e-16` | Statistics `2e-12`; component p-values exactly equal |

Absolute tolerances leave headroom for numerical libraries; they are not a
scientific equivalence threshold. All comparisons require finite numeric results.
Subspace angles and full measurements are retained in the JSON report. Projector
comparison removes arbitrary signs and within-subspace rotations without concealing
a change in the estimated nuisance subspace.

The tests also cover sample permutation and per-feature offset invariance,
orthonormality, the difference between IRW and residual PCA, unchanged inputs,
deterministic dimension estimation, invalid models/weights/permutations,
constant/nonfinite data, unsupported methods and zero-dimensional output.

## Reproduce the reference

Install R 4.6.1, sva 3.60.0 and its dependencies, plus jsonlite 2.0.0. The generator
checks the R and sva versions. It does not download or install anything.
From the repository root:

```bash
Rscript reference/generate.R
python reference/measure.py
pytest -q
```

If packages are in custom libraries, set `SURVA_R_LIBS` to library directories
separated by the platform path separator (`;` on Windows, `:` on Unix). The
generator records versions rather than user-specific absolute paths. It writes
only `tests/fixtures/`; the measurement script writes the JSON report.

## What this evidence does not establish

There are no power or FDR calibration studies, large-data performance claims
or complete R API parity claims. Public data sets were compared for
SVA ([bladderbatch](bladder.md), [counts](public-data.md)), ComBat and ComBat-seq; they are few. The initial IRW fixtures use one
well-conditioned design and limited synthetic signal regimes. The
[stress study](stress.md) covers partial confounding, nearly repeated singular
values, low counts, near-zero and mixed weights and deficient weighted rank in
fixed seeded constructions, including the documented low-count limitation.
Many surrogates, extreme confounding and other assays remain unstudied.
The GCV optimizer is numerically close on these cases, not guaranteed identical
on every density. R's RNG and upstream rank-rounding corner case are intentionally
not reproduced. Further validation should expand these regimes before expanding
the scientific claims.


## Selection through the final fit

Run `Rscript --vanilla reference/automatic.R` after generating the base fixtures,
then `python reference/measure_automatic.py` and
`python -m pytest -q tests/test_automatic.py`. The measurement writes
[`automatic-results.json`](automatic-results.json) with its own environment and
fixture digests. It does not modify `validation-results.json`, which keeps the
original measurements. Run it in a disposable checkout to preserve the archive.
The generator checks all 12 row-wise schedules against seed 310828 in R 4.6.1
and calls sva 3.60.0's num.sv before fitting the selected dimension. This
keeps permutation count separate from five IRW iterations. Use the same
zero-based schedule via `sva(..., permutations=schedule)` or `svaseq`.
An explicit dimension and schedule together raise an error.

The 160 by 20 input has a balanced two-group full design and intercept-only
null. The integer rank is two. The rank convention in the support matrix avoids
rounding an almost-integer hat trace upward. Require the exact selected
dimension from num.sv and exact monotonized BE probabilities (cumulative
exceedance counts divided by 12). num.sv returns only the dimension, so the
generator recomputes the exceedance counts in R from the same residuals and
schedule and requires them to reproduce num.sv's dimension. The probabilities
are therefore compared with this R recomputation, not with values returned
by sva.
IRW, log(count + 2.5) and supervised fits selected two. Controls affect
the final fit only. Maximum projector error was 7.85e-10 or less and maximum
posterior error below 8.36e-9. Existing tolerances apply. A repeated identity
matrix selected zero. R warns on the explicit zero fit. Surva returns a
20 by 0 matrix, zero latent probabilities and no biological posterior.
The supervised case returns the supplied controls and no biological posterior.
The automatic metrics and their environment are recorded separately in
`automatic-results.json`.

## Public cohort

The [bladderbatch comparison](bladder.md) follows the merged
[protocol](bladder-protocol.md) and writes its own
[metrics](bladder-results.json). It needs the public archive and R, so it is
not part of the normal test suite.

The [public data study](public-data.md) covers seven more sets, for `svaseq`, ComBat and
ComBat-seq. The [rerun with Bioconductor 3.24](bioc-3.24.md) repeats the main recorded comparisons with
newer R packages.

## Smoothing constants, speed and frozen SVA

The [rerun of 2026-12-23](speed.md) repeats the comparisons above after two smoothing constants
were corrected and the calculations became faster. The numbers above are the older ones.
[Frozen SVA](fsva.md) has its own comparison.

## False positives

The [false-positive study](false-positives.md) uses simulated data without any difference
between groups.

## ComBat

The [ComBat comparison](combat.md) follows its own [protocol](combat-protocol.md) and
writes its own [metrics](combat-results.json).
