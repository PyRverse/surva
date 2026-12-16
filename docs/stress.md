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
