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
errors were 6.18e-10, 3.34e-16 and 6.11e-16 or less. Both tools rejected
all 20 deficient inputs. The R errors are preserved in the CSV.
**Low-count projector comparisons failed** at seeds 75108 and 75111
(1.59e-6 and 6.62e-7 approximately). The original 1e-7 gate remains.

| Case | Mean null positive rate ± MCSE | Mean sensitivity ± MCSE |
| --- | --- | --- |
| Partial | 0.0791 ± 0.0113 | 0.8200 ± 0.0146 |
| Low | 0.0484 ± 0.0038 | 0.2925 ± 0.0190 |

Both tools had the same rates over all 20 fits per case, including the
two discrepancies. All precision targets passed. Partial confounding raised
the observed false positive rate above nominal. The low-count construction
scales the latent linear predictor by 0.4 before exponentiation. Differences
in sensitivity therefore cannot be attributed to depth alone.
