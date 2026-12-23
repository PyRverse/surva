# False positives when some features do differ

Run on 2026-12-23 under the [protocol](real-effects-protocol.md), which was committed before the
runs. [`real-effects-results.json`](real-effects-results.json) and
[`real-effects-iterations.json`](real-effects-iterations.json) have all numbers. A
[later run](#96-samples-with-a-weaker-relation-or-none), in
[`real-effects-96.json`](real-effects-96.json), was added after a review of this report. Python
3.14.5, NumPy 2.5.5, SciPy 1.18.1; R 4.6.1 with sva 3.60.0.

**Changed since.** In these runs Surva stopped with an error on many data sets with 96 samples. On
the same day this was corrected and all runs were repeated. The tables below are the first ones,
with the numbers of data sets that Surva could fit then. [Negative densities](#negative-densities)
has the new results.

## Answer

The [stress study](stress.md) had found 7.9% false positives in place of 5%. With 1000 data sets
in place of 20 the rate is **9.4%**.

- **It is not an error in Surva.** R gives the same rate on the same data.
- **It is not the small size.** More features left the rate at 8.3%. More samples made it much
  worse.
- **The real effects are the cause.** With the same data, but surrogates fitted after the
  true effects were subtracted, the rate is 5.2%.
- **Five iterations, the default of both tools, are too few here.** With 50 the rate is 5.2%,
  with the real effects still in the data. In a second run 10 were enough.
- A hidden factor that is related to the groups is needed too. Without that relation the rate
  is 5.0%.

**A more serious finding:** with 96 samples, about 62% of the unaffected features had p < 0.05, in
both tools. In these data the hidden factor acts on every feature and is related to the groups,
and `sva` hardly corrected for it. The relation is what matters: without it the rate with 96
samples was 5%.

**Surva also stopped with an error on some data sets with 96 samples; R did not.** This happened
without any relation to the groups too, where R's results are good. It is
[corrected](#negative-densities).

## Rates

Percentage of unaffected features with p < 0.05 (nominal 5). Bold is inflated by the rule of the
protocol. Standard errors are at most 0.2, unless given.

| Scenario | No surrogates | True factors | `sva`, 5 iterations | `sva`, 50 iterations | Effects removed first | Supervised, true controls |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `base`: 24 samples, 200 features | **29.9** | 5.1 | **9.4** | 5.2 | 5.2 | 5.1 |
| `no_effect`: no real effects | **29.5** | 5.0 | 5.1 | 5.0 | 5.1 | 5.0 |
| `random_effects` | **29.6** | 4.9 | **6.2** | 5.0 | 5.0 | 4.9 |
| `weak_effects` | **29.7** | 5.0 | **5.6** | 5.0 | 5.1 | 5.0 |
| `more_features`: 2000 | **29.7** | 5.0 | **8.3** | 5.1 | 5.0 | 5.0 |
| `more_samples`: 96 (a) | **64.0** | 5.0 | **63.0** ± 0.3 | **21.9** ± 1.3 | **46.9** ± 0.7 | 5.0 |
| `more_of_both` (a) | **64.0** | 5.0 | **62.0** | 5.0 | **9.6** | 5.0 |
| `not_confounded` | 1.0 | 4.9 | 5.0 | 5.0 | 5.0 | 5.0 |
| `neither` | 0.9 | 5.0 | 4.9 | 4.9 | 4.9 | 5.0 |

- In every data set the estimated number of surrogates was the true one, 2, so the usual
  workflow gives the same rates as the column "5 iterations".
- (a) Only over the data sets that Surva could fit. The 5.0% of `more_of_both` with 50 iterations
  rests on 14 of 1000. See [below](#where-surva-stops).
- In `base` 11.7% of the calls at a false discovery rate of 0.05 were false; with 50 iterations
  4.2% were. Of the true effects, 80.6% and 78.1% had p < 0.05, and 79.7% with the true factors
  known.

## Why

The first surrogates come from what is left after the groups are removed. They contain nothing
that runs parallel to the groups. The hidden factor does, so this part must be found in the
iterations, from features that seem to depend on the hidden factor and not on the group. Real
group effects blur that choice, and more iterations are needed. What is still missing after the last
one is counted as a group difference in every feature that depends on the factor.

The size of this missing part was measured in each data set. The rate it predicts agrees with the
one observed: 9.3% and 9.4% in `base`, 8.3% and 8.3% in `more_features`, 62.0% and 63.0% in
`more_samples`. It is only an approximation: without surrogates it is too low, 27.4% against 29.9%
in `base` and 58.7% against 64.0% in `more_samples`. We have not looked into the reason.

So leakage, as the protocol defines it, is the whole explanation in `base`. More exactly, it is
slow convergence caused by the real effects.

**With 96 samples this explanation is not enough.** Even with the real effects removed, 47% remain
in `more_samples`. The likely reason is that the tests are then so powerful that the confounded factor alone makes nearly
every feature look like a group difference, and few features are left to learn the factor from.

## More iterations

200 new data sets per scenario. Percentage of unaffected features with p < 0.05; in brackets the
data sets that Surva could fit, if not all.

| Scenario | 5 | 10 | 20 | 50 | 100 | 200 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `base` | 9.6 | 5.0 | 5.0 | 5.0 | 5.0 | 5.0 |
| `no_effect` | 5.1 | 4.9 | 4.9 | 4.9 | 4.9 | 4.9 |
| `random_effects` | 5.8 | 4.8 | 4.8 | 4.8 | 4.8 | 4.8 |
| `weak_effects` | 5.4 | 5.0 | 5.0 | 5.0 | 5.0 | 5.0 |
| `more_features` | 8.4 | 5.0 | 5.1 | 5.1 | 5.1 | 5.1 |
| `more_samples` | 63.4 [181] | 44.6 [119] | 27.0 [95] | 21.7 [89] | 21.7 [89] | 21.8 [89] |
| `more_of_both` | 62.6 [84] | none [1] | none [1] | none [1] | none [1] | none [1] |
| `not_confounded` | 5.0 | 5.1 | 5.1 | 5.1 | 5.1 | 5.1 |
| `neither` | 4.9 | 4.9 | 4.9 | 4.9 | 4.9 | 4.9 |
| `small_confounded` | 5.1 | 5.0 | 5.0 | 5.0 | 5.0 | 5.0 |
| `moderate_confounded` | 5.1 | 5.1 | 5.1 | 5.1 | 5.1 | 5.1 |

- **With 24 samples, 10 iterations were enough** in every scenario, and more changed nothing.
- With 96 samples more iterations lowered the rate in `more_samples`, but not to 5%, and Surva could
  fit fewer data sets.
- The last two rows are the null data of the [earlier study](false-positives.md) (12 and 40
  samples). More iterations did no harm there.

## 96 samples with a weaker relation or none

The runs above had 96 samples only with a correlation of 0.6 between the hidden factor and the
groups. This run has other strengths, with 400 data sets each. It was planned after the results
above and some trials in a review were known; see the
[protocol](real-effects-protocol.md#second-addition-96-samples-without-or-with-a-weaker-relation). Percentage of unaffected features with p < 0.05; in brackets the data sets on which
Surva stopped, of 400. Standard errors are at most 0.1, unless given.

| Scenario | Correlation | No surrogates | True factors | `sva`, 5 iterations | `sva`, 50 iterations |
| --- | ---: | ---: | ---: | ---: | ---: |
| `unrelated` | 0 | 0.9 | 5.1 | 4.9 [45] | 4.9 [45] |
| `unrelated_no_effect` | 0 | 1.0 | 5.0 | 5.1 [19] | 5.1 [19] |
| `unrelated_more_features`: 2000 | 0 | 1.0 | 5.1 | 5.1 [6] | 5.1 [6] |
| `weakly_related` | 0.2 | **9.4** | 5.0 | 4.9 [90] | 4.9 [92] |
| `more_related` | 0.4 | **46.0** ± 0.2 | 4.9 | **16.9** ± 1.0 [158] | 5.8 ± 0.5 [192] |
| `more_samples` | 0.6 | **64.0** ± 0.2 | 5.1 | **62.3** ± 0.6 [42] | **21.6** ± 2.1 [203] |

**Two settings that agree can both be wrong.** In `more_samples` both numbers of iterations gave a
fit on 197 data sets. In 48 of them more than 30% of the unaffected features had p < 0.05 even
with 50 iterations, and in 46 of these 48 the rate with 5 was within 5 percentage points.

## Where Surva stopped

This section describes the first runs. With 96 samples Surva raised an error for many data sets,
mostly "local-FDR density became nonpositive": for 106 of 1000 in `more_samples` and 577 of 1000
in `more_of_both` with 5 iterations, and for 498 and 986 with 50. R carries on with a negative
density.

**The cause is not the group.** Every iteration tests each feature for the group and then for the
surrogates. In the run with other strengths the density that failed always belonged to the test of
the surrogates, in every data set. It fails when nearly every feature depends on the hidden
factor, so that most p-values are extremely small. This needs neither a relation to the groups nor
real effects: Surva stopped on 45 of 400 data sets (11%) of `unrelated` and on 19 (5%) of
`unrelated_no_effect`.

The error protects only sometimes. In the subset analysed in R, the data sets on which Surva
stopped had these average rates in R:

| Scenario | 5 iterations | 50 iterations |
| --- | ---: | ---: |
| `more_samples` | 61.7% (7 data sets) | 12.7% (24) |
| `more_of_both` | 61.0% (32) | **5.0%** (47) |
| `unrelated` (b) | **5.3%** (13) | **5.3%** (13) |
| `unrelated_no_effect` (b) | **4.4%** (9) | **4.4%** (9) |
| `unrelated_more_features` (b) | **4.4%** (2) | **4.4%** (2) |
| `weakly_related` (b) | **4.9%** (23) | **5.0%** (24) |
| `more_related` (b) | 15.0% (44) | **4.6%** (54) |

(b) From the later run, first 100 data sets of each scenario.

So R gave good results on many ordinary data sets where Surva gave none. The averages of Surva in
the tables above cover only the fits that worked.

## Negative densities

Run on 2026-12-23, after the results above, under [its own protocol](corrections-protocol.md).
[`negative-density-results.json`](negative-density-results.json) has every fit that failed a limit.

**What R does.** Each iteration turns p-values into local false discovery rates, by dividing by a
smoothed density of the p-values. When three quarters of the p-values are below 1e-8, all of these
are set to 1e-8, and the density has one very sharp peak. The smoothing spline swings below zero
right beside it. R divides by the negative density. Then it makes the result nondecreasing in p,
which replaces the negative value by that of the next smaller p-value. There the local FDR is
close to zero, so the replacement is harmless. In all 8590 fits compared, R's probabilities were
between 0 and 1.

**What Surva does now.** The same. Only if the density is negative at the smallest p-values does
this fail, because there is no smaller p-value to use. R then returns a negative local FDR and a
probability above 1. Surva sets the local FDR of these p-values to 0, which is R's value limited to
the range from 0 to 1. All other features keep R's values. No simulated data set needed this. It takes
nearly equal p-values, usually with one slightly smaller.

A first version used the density before smoothing at these p-values. A review found that this could
raise the local FDR of every other feature, in one example to 1. It was replaced on the same day.
None of the fits below needed either rule, so their results are the same. Only the entry
"constructed" in the results file belongs to the first version.

**Constructed p-values.** 18 sets with a sharp peak were compared with R, feature by feature
([results](constructed-density-results.json)). R has negative values in 13 of them. **All 18
failed the limit of 1e-7**, which was expected because of the
[difference in smoothing](#agreement-with-r). The largest difference is 2.5e-5.

### Error rates of the fits that used to stop

Percentage of unaffected features with p < 0.05. *New* data sets were not used before. Brackets
hold the number of fits. Bold is inflated by the rule of the protocol.

| Scenario | Iterations | Used to stop, archived | Used to stop, new | All others, archived |
| --- | ---: | ---: | ---: | ---: |
| `unrelated` | 5 | 5.3 ± 0.2 [45] | 4.7 ± 0.4 [24] | 4.9 |
| `unrelated_no_effect` | 5 | 4.4 ± 0.3 [19] | 4.8 ± 0.6 [8] | 5.1 |
| `unrelated_more_features` | 5 | 4.9 ± 0.2 [6] | 4.9 ± 0.6 [2] | 5.1 |
| `weakly_related` | 5 | 5.0 ± 0.2 [90] | 4.8 ± 0.3 [46] | 4.9 |
| `more_related` | 5 | **14.3** ± 0.9 [158] | **14.7** ± 1.2 [68] | **16.9** |
| | 50 | 4.9 ± 0.1 [192] | 5.1 ± 0.2 [87] | 5.8 ± 0.5 |
| `more_samples` | 5 | **58.4** ± 1.1 [118] | **56.5** ± 3.3 [22] | **63.0** |
| | 50 | **6.7** ± 0.4 [601] | 7.1 ± 1.2 [103] | **21.9** ± 1.2 |
| `more_of_both` | 5 | **59.8** ± 0.2 [693] | **60.3** ± 0.3 [119] | **62.1** |
| | 50 | 5.0 ± 0.0 [1185] | 5.0 ± 0.0 [200] | 5.1 ± 0.1 |

- **Without a relation between hidden factor and groups, or with a weak one, the fits that used to
  stop have the nominal rate**, with 5 and with 50 iterations. The numbers of such fits are small
  in some rows, so small deviations would not be seen.
- **With a strong relation they do not.** With 5 iterations their rates are as bad as those of the
  other fits. The old error was no protection worth having, but a fit that now succeeds is not a
  sign that the result is right.
- With 50 iterations the fits that used to stop are better than the others in `more_samples`,
  probably because the density becomes negative when the surrogates fit well. Their rate is still
  inflated.
- `more_samples` with 50 iterations on new data has a rate of 7.1%, but its standard error is too
  large for the rule to call it inflated. It is not evidence of control.

### Agreement with R

8590 fits were compared: 4390 on archived data, which used to stop, and 4200 on new data.

- **8429 passed and 161 did not.** No call and no rate differed where both gave a result.
- In 154 a posterior probability or p-value exceeds the limit of 1e-6. In 153 of them the largest
  difference is 1.6e-4. In one, with 50 iterations and no negative density
  (`unrelated_no_effect` 2128), a probability differs by 0.015 and a p-value by 0.0019. This fit
  does not settle: its p-values still move by up to 0.004 between iterations.
- In 7, all in `more_samples`, Surva [still stops](#where-surva-stops).
- The local FDR alone, from the same p-values, was compared for 1130 sets of p-values. 434 differ
  by more than the limit of 1e-7, at most by 1.6e-4.

**Most of these failures have one cause, which is not corrected.** R tries several strengths of
smoothing and keeps the best, but the curve it uses belongs to the last one tried. The two differ
very little, which only matters for a very sharp density. Surva uses the best one. When Surva was
changed on trial to use the last one, 137 of the 154 fits passed, and in the 125 sets of p-values
looked at first the local FDR agreed within 1.3e-8. The change would alter every result of `sva`
slightly, and all recorded comparisons would have to be repeated, so it is left for later. The
other 17 fits were not examined further. This trial was made after the results were seen and is
not in the committed scripts.

**1.6e-4 is the largest difference of the local FDR seen in simulated data, not a bound.** For 5000
constructed p-values, 90% of them within about 0.1% of 0.001, a review found a difference of 0.018. With
the last smoothing strength it was 3e-6. This check is not in the committed scripts either.

### The earlier runs, repeated

All three scripts were run again in full: [`real-effects-rerun.json`](real-effects-rerun.json),
[`real-effects-iterations-rerun.json`](real-effects-iterations-rerun.json) and
[`real-effects-96-rerun.json`](real-effects-96-rerun.json). In the scenarios with 12, 24 or 40
samples nothing changed in any digit. With 96 samples the rates are now, in percent of the
unaffected features, with the number of fits if not all worked:

| Scenario | Correlation | `sva`, 5 iterations | `sva`, 50 iterations | Effects removed first |
| --- | ---: | ---: | ---: | ---: |
| `unrelated` | 0 | 5.0 | 5.0 | 5.0 |
| `unrelated_no_effect` | 0 | 5.0 | 5.0 | 5.0 |
| `unrelated_more_features` | 0 | 5.1 | 5.1 | 5.1 |
| `weakly_related` | 0.2 | 4.9 | 4.9 | 4.9 |
| `more_related` | 0.4 | **15.8** ± 0.7 | 5.4 ± 0.3 | **6.0** |
| `more_samples`, 1000 data sets | 0.6 | **62.4** ± 0.3 [993] | **14.2** ± 0.7 [993] | **45.1** ± 0.6 [994] |
| `more_of_both`, 1000 data sets | 0.6 | **60.7** | 5.0 | **9.6** |

| New rates by iterations, 200 data sets | 5 | 10 | 20 | 50 | 100 | 200 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `more_samples` | 63.3 | 36.9 [199] | 19.2 [199] | 14.4 [199] | 14.4 [199] | 14.5 [199] |
| `more_of_both` | 61.0 | 12.9 | 5.0 | 5.0 | 5.0 | 5.0 |

- The conclusions about the rates stay. Five iterations fail badly with 96 samples and a strong
  relation.
- With 2000 features 20 iterations were enough there. The first runs could not show this, because
  only 14 of 1000 fits worked. With 200 features even 200 iterations left 14%.
- Agreement of the two settings is still no proof. In 51 of the 395 `more_samples` fits of the
  last run the rate was above 30% with 50 iterations and within 5 points of it with 5.
- **Comparisons with R that failed**: 16 of 2250 in place of 168, and 30 of 3000 in place of 362. In
  7 and 9 of these Surva stops. The others are the ones listed [below](#comparison-with-r): single
  p-values above 0.9999, and `no_effect` 27.

The [study without real effects](false-positives.md) had no error of this kind. A repeat without R
gave the same numbers in every digit.

## Where Surva stops

One error remains, "posterior weights support fewer surrogate directions than n_sv". In the
simulations above it occurred only in `more_samples`, in 9 of 1400 data sets with 5 iterations and
in 10 with 50.

**The cause.** The share of features without a group effect is estimated from the p-values of the
group that are 0.8 or more. If there is none, the estimate is zero. Every feature then counts as
affected by the group and gets a weight of exactly zero, also features with a large p-value. Nothing is
left to learn the surrogates from. This was so in all 9 fits with 5 iterations. R continues with
arbitrary directions, from which a later iteration can recover.

**A relation to the groups is not needed.** A strong hidden factor makes the p-values of all
features move together, so by chance none may reach 0.8. With few features this is more likely. In a
[further simulation](corrections-protocol.md#addition-a-changed-rule-small-data-sets-and-dispersions)
the hidden factor was strong and unrelated to the groups
([results](zero-weights-results.json)):

| Features | Samples | Surva stopped, of 300 | R: at most 10% of unaffected features with p < 0.05 |
| ---: | ---: | ---: | ---: |
| 200 | 24 | 11 | 6 of 11 |
| 200 | 96 | 7 | 5 of 7 |
| 500 | 24 | 1 | 1 of 1 |
| 1000 | 24 | 0 | |

**R's result can be good or very bad there.** In the other 7 of these 19 data sets 12% to 92% of the
unaffected features had p < 0.05. In the four data sets of `more_samples` that were compared with
R (first 100) it was 64% to 70% with 5 iterations, and with 50 two of the four recovered. The result
of R does not show which case it is. Surva therefore still stops, also where R's result would have
been good, and the message names the cause. Whether a safe rule could replace this error is open.

The same error has a second cause: no feature seems to depend on the surrogates. This stopped 3 of
1000 data sets [without a hidden effect](false-positives.md), on which one surrogate was forced.

## Comparison with R

The first 50 data sets of each scenario, five analyses each: 2250 comparisons.

- **2082 passed** and 168 did not. No call and no rate differed where both gave a result.
- In 159 of the 168 Surva stops, as described above, all with 96 samples.
- In 8, a single p-value above 0.9999 exceeds the 1e-10 limit, by at most 1.5e-8. A check with
  50-digit arithmetic showed Surva within 1e-15 of the exact value. R's subtraction loses accuracy
  there.
- In one, `no_effect` 27 with 50 iterations, p-values differ by 4.1e-5, with a limit of 1e-6.
  This fit does not settle: its surrogates still move by 1e-4 between iterations. When the
  samples are reordered, R's own p-values change by 2.6e-4 and Surva's by 4e-9.
- `base`, the case that raised the question, has no failure.

In the later run, 100 data sets per scenario and 3000 comparisons, 2638 passed and 362 did not. In
341 of these Surva stops. In the other 21, one or two p-values above 0.9999 exceed the 1e-10
limit, by at most 5.2e-9, as in the 8 above. No call differed.

The checks with exact arithmetic and with reordered samples were made after the results were seen
and are not in the committed scripts.

## What to do

- If you expect real effects and a hidden factor that may be related to the groups, compare the
  default with `n_iter=50`. If the results differ much, do not trust the default. If they agree,
  that **does not show that either is right**: with 96 samples both were often
  [wrong together](#96-samples-with-a-weaker-relation-or-none). Use the checks below too.
- If you know features that the groups cannot affect, pass them as `controls`. With true controls
  the rate was 5% in every scenario, also with 96 samples.
- Measure and record batches. With the true factors in the model every rate was 5%.
- Look at the p-values of the group without surrogates. If most features seem to
  differ, a hidden factor may be tied to the groups, and surrogates may not repair it.

The default stays at 5 iterations, as in R.

## Limits

One kind of simulated data: normal noise, two groups, one strength of confounding (0.6) except
with 96 samples, hidden factors that act on **every** feature, and a true number of factors that
is easy to find. Real data often have features that a batch does not touch, which should make the
task easier. The [study without real effects](false-positives.md) had such features and rates near
5% for 40 samples. The controls were the true ones, which nobody has in practice.

## Reproduce

```sh
python reference/real_effects.py new-results.json        # about an hour; exits 1, see above
python reference/real_effects_iterations.py new-file.json # no R needed
python reference/real_effects_96.py new-96.json           # about 20 minutes; exits 1, see above
python reference/negative_density.py new-density.json     # about 90 minutes; exits 1, see above
python reference/negative_density.py constructed new-constructed.json # exits 1, see above
python reference/zero_weights.py new-zero-weights.json    # a few minutes
```

All but the second need Rscript with sva 3.60.0 on PATH.
