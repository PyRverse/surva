# How results are judged against R

These rules apply to every new comparison between Surva and the R package sva.
They are the project's own rules. No independent statistician has reviewed them.

## Reference versions

| | Bioconductor 3.23 | Bioconductor 3.24 (released 2026-11-26) |
| --- | --- | --- |
| sva | 3.60.0 | 3.62.1 |
| edgeR (used by ComBat-seq) | 4.10.7 | 5.0.1 |
| limma (used by `psva`) | 3.68.4 | 4.0.1 |
| Use | All comparisons recorded so far, with R 4.6.1 | Second run of ComBat-seq (edgeR only); target for new methods |

New methods target Bioconductor 3.24. ComBat-seq is an exception: its limits
[were set](combatseq-protocol.md) against sva 3.60.0 with edgeR 4.10.7 (3.23), and edgeR 5.0.1
was run beside it to show how much R changes. ComBat was [compared](combat.md) with sva
3.60.0 only, because its R code is identical in 3.62.1. The R code, compiled code and exported
functions of sva 3.62.1 and 3.60.0 are identical, so no change is expected for
the methods Surva already has. That is a reading of the source: the recorded
comparisons have not been rerun with 3.24. The other packages that sva uses are
pinned when a reference is generated, as in
[`provenance.json`](../tests/fixtures/provenance.json).

## Three separate judgements

Each data set gets three answers. A good answer to one does not replace another.

**1. Same inputs, same calculation.** Each step is started from the same numbers in
both tools: the same data, design, permutation schedule and, for a later step, R's own
output of the step before. The results must agree tightly. Limits in use are 1e-7 for
the projection matrix of the surrogates in iterative fits, 1e-10 for the same matrix in
supervised fits, 1e-6 for the posterior probabilities and 1e-10 for F test p-values on
shared designs; the [validation page](validation.md) has the full list. A new method
states its own limits in its protocol.

**2. The whole run.** Each tool runs from the input to the final table without help
from the other. Both must

- test the same features;
- give missing values in the same places;
- choose the same number of surrogates when they share a permutation schedule;
- make the same calls at the stated false discovery rate, which is 0.05 after
  Benjamini-Hochberg adjustment unless the protocol says otherwise.

Every feature that breaks one of these is listed. A data set with few or no calls
in either tool is weak evidence on calls, and the report says so.

**3. The differences that remain.** R also gives slightly different numbers when the
samples are reordered, because of rounding. Samples and design rows are reordered
together and R is run again: with every distinct ordering if there are fewer than
20, otherwise with at least 20 orderings drawn from a recorded seed. The difference
between Surva and R is set beside the largest change in R itself. The report counts
the features where Surva differs by more than R does. This puts a difference in
context. It does not turn a failure under 1 or 2 into a pass.

The SVA comparisons recorded so far cover the first judgement and parts of the second.
Only the comparisons of [ComBat](combat.md) and ComBat-seq ([first](combatseq.md),
[second](combatseq-2.md)) include the third.

## Rules for every comparison

- Data, versions, seeds, limits and the false discovery rate are written down
  before the Python result is seen. The limits do not change afterwards.
- A failed comparison stays in the reports as failed. If the code is corrected, the
  new result is added beside the old one. Seed 75111 of the
  [stress study](stress.md) still fails its 1e-7 limit and stays listed under
  [known limitations](support.md#known-limitations).
- Each deliberate difference from R is on a
  [named list](support.md#deliberate-differences-and-numerical-choices). A difference
  that is not on the list counts as a failure.
- Signs and rotations of surrogates are arbitrary, so their projection matrices are
  compared, not their columns.

## What agreement does not show

Matching R is not evidence of error control. A faithful port repeats the errors of
the original, including any false positives in small studies. That needs separate
simulations with a known answer. The [false-positive study](false-positives.md) is the first
for Surva and covers only data without any group difference.
