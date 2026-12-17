# Dense SVA stress study

Use R 4.6.1, sva 3.60.0, jsonlite 2.0.0 and seeds 75101–75120. Generate
200 features by 24 independent samples with equal groups. Protect intercept
and group against an intercept-only null. Plant a group shift of 1.5 in 40
features. Use two nuisance variables, five IRW iterations and no filtering.

| Case | Construction and estimand |
| --- | --- |
| partial | One nuisance direction correlated 0.6 with group, second orthogonal. Compare IRW subspaces. |
| low | Poisson sampling of the partial model, moderated log with constant one. Retain constant-row rejections. |
| tied | Two leading singular values in ratio 1 to 0.99999999 with supervised unit controls. Compare the two-dimensional span only. |
| tiny | Partial model with all supervised control weights 1e-12. Compare the weighted subspace. |
| deficient | One nonzero control for two requested directions. Require Python rejection and record R behavior without comparing arbitrary directions. |

Compare projectors with maximum absolute tolerance 1e-7 for IRW and 1e-10
for supervised fits. Include separate checks of invalid designs. After
adding the same fitted columns to both models, score the fraction of
nominal nested F-test p-values below 0.05 among null and signal features
for partial and low only. Use replicate means and Monte Carlo standard
errors (sample SD divided by square root of successful runs), target 0.05
or less. Keep failures and warnings. The diagnostics measure sensitivity
and marginal false positives in this generator. They cannot establish
causal interpretation of the protected effect.

Run `python reference/stress.py fresh-output` with the pinned R installation
on PATH. Compare stress.csv with the [observed runs](stress.csv). The script
exits 1 for discrepancies. Use a new destination to preserve earlier runs.

All 20 partial, tied and tiny cases per scenario passed. Maximum projector
errors were 6.18e-10, 3.34e-16 and 6.11e-16 or less. Python rejected all
20 deficient inputs with its rank check. R stopped on all 20 with "'x' must
be an array of at least two dimensions", an incidental error after the single
control row drops to a vector rather than an intentional rank rejection. The
R errors are preserved in the CSV.
**Low-count projector comparisons failed** at seeds 75108 and 75111
(1.59e-6 and 6.62e-7 approximately). The original 1e-7 gate remains.
This is recorded as a [known limitation](support.md#known-limitations).

| Case | Mean null positive rate ± MCSE | Mean sensitivity ± MCSE |
| --- | --- | --- |
| Partial | 0.0791 ± 0.0113 | 0.8200 ± 0.0146 |
| Low | 0.0484 ± 0.0038 | 0.2925 ± 0.0190 |

Both tools had the same rates over all 20 fits per case, including the
two discrepancies. All standard errors met the 0.05 target. Partial confounding raised
the observed false positive rate above nominal. The low-count construction
scales the latent linear predictor by 0.4 before exponentiation. Differences
in sensitivity therefore cannot be attributed to depth alone.

## Scope of the cases

These notes qualify the prespecified design above without changing the
cases, tolerances or archived results.

- **tied** data are exactly rank two. The two-dimensional span is the whole
  row space and is separated from the remaining zero singular values, so it
  is well determined whatever the ratio of the two leading values. The case
  confirms agreement on that span but does not stress nearly repeated
  singular values at the selection boundary, where the second and third
  values would be close, or individual directions.
- **tiny** multiplies every feature by the same weight. Singular vectors and
  the relative rank tolerance are invariant to that scale, so the case tests
  uniform rescaling, not near-zero weights mixed with larger ones.
- **deficient** separates Python's intentional rejection from R's incidental
  error described above. The comparison records that both stop, not that
  both apply the same rule.
- **low** produced no constant-row rejections in any of the 20 seeds, so the
  constant-row path was not exercised.
- The 0.05 standard-error target is weak relative to rates of 0.05 to 0.08.
  Twenty replicates give the partial false positive rate a standard error of
  0.0113. The excess over 0.05 is about 2.6 standard errors, but the rate
  itself is not estimated precisely.

## First-round low-count diagnostic for #12

The first IRW group test compares nested models including the initial
surrogates, which are orthogonal to the protected design. In each failing
seed, the feature with the largest first-round p-value discrepancy has
exactly equal group means after transformation. The integer products of one
plus each count are identical between groups. The exact reduction
in residual sum of squares is therefore zero. Subtracting nearly equal
residual sums can yield a small positive reduction in either implementation.
The probit transform near p = 1 amplifies this difference during weighting.

| Seed | Feature (1-based) | Python p | R p | Original projector error | With one shared p | Projection calculation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 75108 | 104 | 0.9999999438 | 1 | 1.59e-6 | 9.53e-10 | 9.53e-10 |
| 75111 | 132 | 1 | 0.9999999530 | 6.62e-7 | 2.32e-10 | 6.62e-7 |

For each low-count seed, the [diagnostic](low-trace.csv) substitutes the
single largest first-round p-value discrepancy with the R value, then
reruns the remaining steps in Python. A separate run computes the numerator
from the squared norm of the difference of nested residual vectors. This
avoids cancellation but leaves seed 75111 outside tolerance. The production
estimator and original failures are unchanged. Neither diagnostic substitutes
for independent review. Use a new directory from the repository root.

```sh
work=$(mktemp -d)
Rscript --vanilla reference/stress.R "$work"
python reference/trace_low.py "$work" "$work/low-trace.csv"
```

The diagnostic exits 1 if the original projector gate fails.

Ties are necessary context, not a sufficient explanation. The largest
first-round discrepancy falls on an exactly tied feature in 5 of 20
low-count seeds: 75104, 75108, 75110, 75111 and 75120. Seeds 75104, 75110
and 75120 still pass the 1e-7 gate, with original errors of 6.05e-9,
3.17e-9 and 1.25e-8. Whether a tie produces a failure depends on how far
cancellation moves each implementation's p-value and on how the weighting
propagates that change.

At seed 75111 Python returns p = 1 exactly, which is the exact value for a
tied feature, while R returns 0.9999999530. The remaining discrepancy there
comes from cancellation on the R side. The projection calculation removes
cancellation only in Python, so it cannot close this gap by design. Its
result at 75111 shows that the 1e-7 projector gate is sensitive to
reference rounding for p-values near one, not that the Python estimate is
less accurate.
