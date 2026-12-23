# Protocol: false positives when some features do differ

Written and committed on 2026-12-23, before any of these simulations was run. Results will be in
real-effects.md.

## Question

In the [stress study](stress.md), case "partial", 7.9% of the features without an effect had
p < 0.05 after two surrogates, not 5%. That was an average of only 20 data sets. The
[study without real effects](false-positives.md) found about 5%. Three explanations are tested:

1. **An error in Surva.** Then R would not show it.
2. **Leakage.** Real group effects enter the surrogates.
3. **Small size.** 24 samples or 200 features are too few.

## Simulated data

The construction of the archived case: 200 features, two groups of 12 samples, unit normal noise,
two continuous hidden factors with standard normal loadings on every feature. The first
factor has a correlation of 0.6 with the group, the second has none. 20% of the features shift by
1.5 between groups. One thing is changed at a time:

| Scenario | Change |
| --- | --- |
| `base` | none |
| `no_effect` | no feature differs between groups |
| `random_effects` | the 20% have normal effects with a standard deviation of 1.5, not all +1.5 |
| `weak_effects` | the 20% shift by 0.5 |
| `more_features` | 2000 features |
| `more_samples` | two groups of 48 |
| `more_of_both` | 2000 features, two groups of 48 |
| `not_confounded` | the first factor has no correlation with the group |
| `neither` | no effect and no correlation |

1000 data sets per scenario. Data set `i` of scenario `j` uses NumPy's
`default_rng([310855, j, i])`, with `j` from 0 in the order of the table.

## Analyses

Each is an F test of the group with these columns added to both models:

- `none`: nothing;
- `known`: the two true factors, which is the best possible analysis;
- `sva`: two surrogates from `sva` with 5 iterations, as in the archived case;
- `sva_50`: the same with 50 iterations;
- `automatic`: the number of surrogates from `estimate_n_sv` (seed 0), then `sva`;
- `no_leak`: two surrogates fitted to the same data **after the true group effects were
  subtracted**, used to test the original data. This is only possible in a simulation. It keeps
  everything but the leakage.
- `oracle_controls`: supervised SVA, with the unaffected features as controls.

## What is reported

For the features without an effect, the share with p < 0.05, averaged over data sets, with its
standard error. A rate is **inflated** if it is above 5% by more than two standard errors and
above 5.5%, as in the earlier study. Also: the share of true effects with p < 0.05, and the share
of false calls among all calls at a false discovery rate of 0.05.

**Mechanism.** If the surrogates do not contain a hidden factor completely, a part of it that is
parallel to the group can remain. For each data set the two factors are regressed on the intercept,
the group and the surrogates. The coefficients of the group are the *leftover*. The leftover
and the remaining variance give a predicted rate of false positives with the t distribution,
because the loadings are standard normal. If prediction and observation agree, the leftover
explains the excess.

## How the question is decided

- **Error in Surva**: rejected if R agrees on the same data. The first 50 data sets of every
  scenario are analysed with sva 3.60.0 (`none`, `sva`, `sva_50`, `no_leak`, `oracle_controls`).
  P-values must agree within 1e-6 (1e-10 for `none` and `oracle_controls`). Every data set that
  breaks this is listed. The F test itself is checked by `known`, which must not be inflated.
- **Leakage**: supported if `sva` is inflated in `base` and `no_leak` is lower by more than two
  standard errors of the paired difference. It is the whole explanation only if `no_leak` is not
  inflated, and `no_effect` is not either.
- **Small size**: supported if the inflation in `base` is gone in `more_samples`,
  `more_features` or `more_of_both`. Named separately for each.
- If `no_leak` or `no_effect` is inflated, the confounded hidden factor alone is enough, and the
  scenarios `not_confounded` and `neither` show whether the confounding is needed.

More than one can hold. If none does, the report says that the cause is not found.

## Limits

Normal noise, two groups, one strength of confounding, features independent apart from the
factors, and the true number of factors given to all but one analysis.

## Addition: number of iterations

Added on 2026-12-23, before the main run. A trial of the script on a few data sets per scenario,
made to check that it runs, showed much lower rates with 50 iterations than with 5. This was not
among the three explanations, so it gets its own run,
[`reference/real_effects_iterations.py`](../reference/real_effects_iterations.py): two
surrogates with 5, 10, 20, 50, 100 and 200 iterations on 200 data sets per scenario, with other
seeds than the main run (`i` from 1000). The same is done on the null data of the earlier study
(`small_confounded` and `moderate_confounded`, one surrogate, `i` from 1000), to see if more
iterations do harm there.

The trial showed two more things. With 96 samples the rates were far above 5% in both tools, and
there Surva sometimes stops with "local-FDR density became nonpositive" where R returns a
result. Such data sets are counted and listed.

## Second addition: 96 samples without or with a weaker relation

Added on 2026-12-23, after the results of the runs above were known. A review of the report found
two gaps. The study had no case with 96 samples and a hidden factor *unrelated* to the groups, and
it did not say which test fails when Surva stops. The review tried this on some data sets of its
own: the rates were near 5%, and Surva sometimes stopped there too. The run here repeats that in the
open, so it is a check and not a blind test.

[`reference/real_effects_96.py`](../reference/real_effects_96.py), two groups of 48:

| Scenario | Features | Correlation | Effect of the 20% |
| --- | ---: | ---: | ---: |
| `unrelated` | 200 | 0 | 1.5 |
| `unrelated_no_effect` | 200 | 0 | 0 |
| `unrelated_more_features` | 2000 | 0 | 1.5 |
| `weakly_related` | 200 | 0.2 | 1.5 |
| `more_related` | 200 | 0.4 | 1.5 |
| `more_samples`, as above | 200 | 0.6 | 1.5 |

400 data sets per scenario (`i` from 0; the scenarios continue the numbering, with `j` from 9),
with 5 and with 50 iterations. The first 100 are analysed in R as before, with the same limits.
Reported:

- the rate, by the same rule for *inflated*;
- how often Surva stops, and whether the failing density belongs to the test of the group or to
  the test of the surrogates;
- the rate in R on the data sets where Surva stops;
- where both numbers of iterations give a result: how often the rate with 50 is above 30%, and in
  how many of these the two rates are within 5 percentage points. This shows whether agreement
  between the two settings is a sign that they are right.
