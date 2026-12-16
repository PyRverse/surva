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
