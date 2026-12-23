# Protocol: negative densities, and the corrected edgeR constant

Written and committed on 2026-12-23, before Surva's new results were compared with R. It follows
[how results are judged against R](acceptance.md). It covers two changes made after the
[study with real effects](real-effects.md) and the [comparison with
Bioconductor 3.24](bioc-3.24.md). Results will be added to those two pages.

## Negative densities in `sva`

**Known before.** Surva stopped with "local-FDR density became nonpositive" where R returned a
result. A look at 125 such data sets showed why. Most p-values are below 1e-8 and are set to that
value, so their density has one very sharp peak. The spline that smooths it swings below zero right
beside the peak. R divides by the negative number. Its next step makes the local FDR nondecreasing
in p, which replaces the negative ratio by the value of the next smaller p-value. R's local FDR was
between 0 and 1 in all 125.

**The new rule.** Surva does the same as R, with one exception. If the density is negative at the
smallest p-values, there is nothing to replace the ratio by, and R returns a negative local FDR and so
a probability above 1. There Surva uses the density before smoothing, which is positive. This was
seen only in constructed p-values. An error remains if no density can be computed.

**Data.** The seven scenarios with 96 samples of the
[study with real effects](real-effects-protocol.md): `more_samples`, `more_of_both` and the five
of its second addition.

- *Archived*: every data set of the three earlier runs of these scenarios, numbers 0 to 1199 for
  the first two and 0 to 399 for the others.
- *New*: numbers 2000 to 2199 of every scenario, never used before.

**Fits.** `sva` with two surrogates and 5 iterations, the same with 50, and with 5 after the true
effects were subtracted (`no_leak`).

**Comparison with R**, sva 3.60.0:

- Every archived fit with a density that is zero or negative at some p-value, which is every fit that used
  to stop with this error, and every new fit, whether it would have stopped or not.
- Limits, as before: 1e-6 for the p-values of the group with the surrogates in the model, 1e-6 for both
  posterior probabilities, and the same calls at a false discovery rate of 0.05. Every fit that breaks one is
  listed.
- The local FDR alone, from the first p-values at which each archived 5-iteration fit used to stop:
  1e-7, the limit of the [smoothing step](speed-protocol.md).
- How often R returns a probability outside 0 to 1.

**False positives.** The share of unaffected features with p < 0.05, separately for the fits that used
to stop and for the others, with the earlier rule for *inflated*. Error rates are called controlled
only where the fits that used to stop are not inflated. The three earlier runs are also repeated in full
with their own scripts. In scenarios without such an error their numbers must not change.

The [study without real effects](false-positives.md) had no error of this kind. It is repeated without R
to confirm that nothing changes.

## The edgeR constant in `combat_seq`

**Known before.** The corrected constant had been tried in Surva after the comparison with Bioconductor 3.24. It
made 10 differing cells of `nearly_poisson` and 11 of the pasilla data identical to edgeR 5.0.1.

**The change.** `combat_seq` uses 2/3, as edgeR 5.0.1 does. `edger_4_10_7=True` gives the value of
edgeR 4.10.7, which is 0.

**Comparisons.** The limits are the original ones: identical integers in every cell, and 1e-6 for the
common dispersion.

- With `edger_4_10_7=True`: the 65 cases of the [first](combatseq.md) and [second](combatseq-2.md)
  comparison and the 7 [public](public-data.md) cases with edgeR 4.10.7. Every case must pass or fail as
  before, with the same differing cells and values.
- By default: the 65 cases, run again in R with sva 3.62.1 and edgeR 5.0.1, and the 7 public
  cases with these versions. Every differing cell is listed.
