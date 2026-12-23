# Protocol: false positives of the surrogate workflow

Written and committed on 2026-12-23, before any of these simulations was run. Results will
be in false-positives.md.

## Question

If no feature differs between two groups, how often does the usual workflow report a
difference? The workflow is: estimate the number of surrogates, fit `sva`, add the
surrogates to both models, run the F test. Each feature is tested on the same data that the
surrogates were estimated from, so the tests may be too optimistic.

## Simulated data

1000 features, log-scale values with normal noise. Each feature has its own standard
deviation (square root of 0.25 times 4 divided by a chi-squared value with 4 degrees of
freedom, as is usual for expression data) and its own mean. There is **never** a group
effect. A hidden batch, if present, has two levels and shifts 40% of the features by a
normal effect with a standard deviation of 1.

| Scenario | Samples (two equal groups) | Hidden batch |
| --- | --- | --- |
| `small_none`, `moderate_none` | 12, 40 | none |
| `small_balanced`, `moderate_balanced` | 12, 40 | half of each group |
| `small_confounded`, `moderate_confounded` | 12, 40 | 4 of 6 against 2 of 6; 14 of 20 against 6 of 20 |

There are 1000 data sets per scenario. The seed of data set `i` in scenario `j` is NumPy's
`default_rng([310842, j, i])`, with `j` from 0 in the order of the table, read across.

## Analyses

1. `unadjusted`: F test of group, no surrogates.
2. `automatic`: `estimate_n_sv` with 20 permutations (seed 0), then `sva` with 5 iterations.
   This is the workflow under study. With zero surrogates it equals `unadjusted`.
3. `one`: as 2, with one surrogate fixed.
4. `known`: F test with the true batch in both models (scenarios with a batch only). This
   shows what is possible if the batch is known.

## What is reported

- The share of features with p < 0.05 and with p < 0.001, averaged over data sets, with the
  Monte Carlo standard error over data sets. Features in a data set are not independent, so
  the data set is the unit.
- The 5th and 95th percentile over data sets of the share with p < 0.05.
- The share of data sets with at least one feature below 0.05 after Benjamini-Hochberg
  adjustment. All of these are false, so this should be at most 0.05.
- The numbers of surrogates chosen, and every fit that stopped with an error. Failed fits
  are counted and left out of the averages.

A rate is called **inflated** if it is above its nominal value (0.05, 0.001, 0.05) by more
than two standard errors and also by more than 10% of that value.

## The same data in R

The first 50 data sets of every scenario are also analysed with sva 3.60.0 and R 4.6.1:
`f.pvalue`, then `sva` with the number of surrogates chosen by Surva, with one surrogate, and
with the number chosen by `num.sv` itself (20 permutations, `seed` 1). R draws other
permutations, so the last can choose another number.

With the same number of surrogates, the p-values must agree within 1e-6 and the calls after
adjustment must be the same. Every data set that breaks this is listed. For the last
analysis only the rates are compared.

## Limits of this study

Null data only, normal noise, two groups, one batch of two levels, independent features
apart from the batch, and one effect size. It says nothing about power, counts or `svaseq`,
or false discovery rates when some features do differ.
