# False positives of the surrogate workflow

Results of 2026-12-23 under the [protocol](false-positives-protocol.md), which was committed
before the simulations were run. [`false-positives-results.json`](false-positives-results.json)
has every number of that first run; two later checks have files of their own, named
[below](#comparison-with-r). A trial of the script with 4 data sets per scenario only checked that it
ran. Python 3.14.5, NumPy 2.5.5, SciPy 1.18.1; R 4.6.1 with sva 3.60.0.

## In short

- In these simulated data without any real difference, the usual workflow (estimate the
  number of surrogates, fit, add them to the model, test) kept its error rates close to the
  nominal ones in all six scenarios.
- **Leaving out a hidden batch that is partly confounded with the groups did not.** With 40
  samples, 14.6% of features had p < 0.05 and 19% of data sets had at least one false call.
- **This is not proof that the workflow is safe.** An earlier, smaller study in this
  repository did find too many false positives with surrogates in the model: 7.9% in place of
  5% ([stress study](stress.md), "partial"). See [below](#why-an-earlier-study-was-worse).
- With one surrogate forced on data that has no hidden effect, 7 of 300 comparisons with R
  failed. After a correction 2 still fail. See [the comparison](#comparison-with-r).

## Rates

1000 data sets per scenario, each with 1000 features and no group effect. "None" uses no
surrogates, "automatic" is the workflow under study, "one" always fits one surrogate and
"known" has the true batch in the model. Bold values are inflated by the rule in the protocol:
more than two standard errors and more than 10% above nominal.

Percentage of features with p < 0.05 (nominal 5; standard errors 0.02 to 0.05):

| Samples | Hidden batch | None | Automatic | One | Known |
| ---: | --- | ---: | ---: | ---: | ---: |
| 12 | no | 5.01 | 5.02 | 5.02 | |
| 40 | no | 5.00 | 4.99 | 4.99 | |
| 12 | balanced | 3.96 | 5.00 | 4.99 | 5.00 |
| 40 | balanced | 3.95 | 4.98 | 4.96 | 4.99 |
| 12 | partly confounded | 4.76 | 4.99 | 4.98 | 4.98 |
| 40 | partly confounded | **14.58** | 5.13 | 5.21 | 5.00 |

Percentage of features with p < 0.001 (nominal 0.1; standard errors 0.003 to 0.006):

| Samples | Hidden batch | None | Automatic | One | Known |
| ---: | --- | ---: | ---: | ---: | ---: |
| 12 | no | 0.098 | 0.099 | 0.098 | |
| 40 | no | 0.102 | 0.102 | 0.099 | |
| 12 | balanced | 0.076 | 0.103 | 0.103 | 0.103 |
| 40 | balanced | 0.077 | 0.100 | 0.099 | 0.102 |
| 12 | partly confounded | 0.081 | 0.099 | 0.099 | 0.100 |
| 40 | partly confounded | **0.436** | 0.110 | **0.110** | 0.103 |

Percentage of data sets with any call at a false discovery rate of 0.05 (at most 5; standard
errors 0.6 to 1.2):

| Samples | Hidden batch | None | Automatic | One | Known |
| ---: | --- | ---: | ---: | ---: | ---: |
| 12 | no | 4.8 | 5.2 | 4.8 | |
| 40 | no | 4.8 | 4.8 | 4.5 | |
| 12 | balanced | 3.8 | 4.1 | 3.9 | 4.5 |
| 40 | balanced | 3.3 | 5.5 | 5.3 | 5.4 |
| 12 | partly confounded | 4.5 | 5.9 | 6.1 | 5.2 |
| 40 | partly confounded | **19.0** | 5.9 | 5.6 | 5.6 |

With 40 samples and partial confounding the automatic workflow is slightly above nominal:
5.13% with a standard error of 0.04, and 0.110% with 0.004. That is a real excess, but too
small to count as inflated by the rule. A single data set can be further off: for the
automatic workflow the middle 90% of data sets had between 3.8% and 6.3% of features below
0.05. Without surrogates in the balanced case the tests are too cautious, because the batch
is left in the noise.

## Number of surrogates

The true number is 0 without a batch and 1 with one.

| Samples | Hidden batch | 0 | 1 | 2 | 3 or more |
| ---: | --- | ---: | ---: | ---: | ---: |
| 12 | no | 877 | 110 | 13 | 0 |
| 40 | no | 863 | 119 | 14 | 4 |
| 12 | balanced | 6 | 878 | 112 | 4 |
| 40 | balanced | 9 | 563 | 343 | 85 |
| 12 | partly confounded | 14 | 841 | 138 | 7 |
| 40 | partly confounded | 14 | 499 | 377 | 110 |

The estimate often finds one or two too many. This did not raise the error rates here, but it
costs degrees of freedom. In a few data sets it missed the batch completely, and then the
tests are those without surrogates.

One analysis stopped with an error in 3 data sets: one surrogate for 12 samples without a
batch, "posterior weights support fewer surrogate directions than n_sv". They are left out of
the averages.

## Comparison with R

The first 50 data sets of every scenario, 300 in all, were also analysed in R.

| Analysis | Largest difference in p-values | Data sets above the limit of 1e-6 | Changed calls |
| --- | ---: | ---: | ---: |
| No surrogates | 9.9e-10 | 0 of 300 | 0 |
| Number chosen by Surva | 1.1e-7 | 0 of 300 | 0 |
| **One surrogate** | **0.71** | **7 of 300, failed** | 0 |

The seven are six data sets with a difference (`small_none` 2, 6, 12 and 33, `moderate_none`
32 and 46) and one in which Surva stopped and R did not (`small_none` 15). None has a hidden
batch, so there is nothing to find. These are failures under the protocol and stay listed.

In each of the six, exactly one feature differs by more than 1e-6. The iterations gave it by
far the largest weight, and the surrogate became nearly or exactly a copy of it. After the run
both tools fitted the seven data sets again in 20 other sample orders, to see which values are
stable ([`false-positives-orders.json`](false-positives-orders.json)). There are four causes:

- **`small_none` 2, 6, 12 and 33: an exact copy.** With the surrogate in the model nothing but
  rounding is left of the feature, so its p-value has no defined value. Surva returned
  anything from 0.02 to 0.98, depending on the order. R mostly returned 1, but in 12 and 33
  also values near 0.002.
- **`moderate_none` 46: a weakness of Surva.** The final p-value is well defined, and R gave
  0.2347304 in every order. Surva gave 0.2347 to 0.2584. Its surrogate was an exact copy in the
  last iteration, the random p-value of that moment entered the weights, and so the final
  surrogate depended on the order.
- **`moderate_none` 32: rounding in R.** Surva gave the same value in every order, within
  1e-12. R's values were spread over 5e-6.
- **`small_none` 15: too little is left.** Surva reports that the weights leave no surrogate.
  R returns one, but its p-values changed by up to 0.91 with the order.

### After a correction

Surva now gives p = 1 to a feature that the null model explains up to rounding, because nothing
is left to test. This was decided after seeing the failures and R's values, so the agreement
below is a check of the fix and not a new independent test. The whole study was then run
again with the same data and limits
([`false-positives-rerun.json`](false-positives-rerun.json)):

- With one surrogate, 2 of the 300 data sets still break the limits, not 7: `moderate_none` 32
  (1.6e-6, rounding in R) and `small_none` 15 (Surva stops). In the other five the tools now
  agree, but in 12 and 33 only because R happens to return 1 in the original order.
- Nothing changed for the other analyses, and no rate in the tables above changed after
  rounding.

**In practice: do not force a surrogate when the estimate is zero, and do not interpret the
p-value of a feature that a surrogate copies.** Surva does not warn about a copy.

The rates of both tools were the same wherever both gave a result with the same number of
surrogates, apart from these data sets. With its own permutations R chose the same number as
Surva in 283 of 300 data sets, and its rates were alike:

| Samples | Hidden batch | Same number | p < 0.05 in %, Surva | R with its own number |
| ---: | --- | ---: | ---: | ---: |
| 12 | no | 43 of 50 | 4.89 | 4.93 |
| 40 | no | 47 of 50 | 4.88 | 4.89 |
| 12 | balanced | 49 of 50 | 4.94 | 4.94 |
| 40 | balanced | 47 of 50 | 5.03 | 5.02 |
| 12 | partly confounded | 50 of 50 | 5.04 | 5.04 |
| 40 | partly confounded | 47 of 50 | 4.99 | 4.98 |

## Why an earlier study was worse

In the [stress study](stress.md) 7.9% (standard error 1.1) of the features without an effect
had p < 0.05 after two surrogates, in Surva and in R alike. Its data differ in several ways:
200 features and not 1000, two continuous hidden effects and not one batch, and a real group
effect in 40 features. We have not tested which of these matters. Real effects can leak into
the surrogates, which cannot happen in data without any. So the good rates above hold for data
like those simulated here, and not in general.

**Answered later the same day:** the cause is the real effects, together with too few iterations.
R gives the same rates. See [the study with real effects](real-effects.md).

## Limits

Only null data, normal noise, two equal groups, one two-level batch of one strength, and
features that are independent apart from the batch. Nothing was tested about counts and
`svaseq`, power, or the false discovery rate when some features do differ. No independent
statistician has reviewed the study.

```sh
python reference/false_positives.py <new-file.json>
python reference/false_positives_orders.py <new-file.json>
```

The first exits with status 1 because of the two data sets that still differ. The second
repeats the check in other sample orders; it takes `PYTHONPATH=<older source>` to run an
earlier version.
