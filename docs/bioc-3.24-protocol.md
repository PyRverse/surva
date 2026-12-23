# Protocol: the recorded comparisons with Bioconductor 3.24

Written and committed on 2026-12-23, before any of these runs. It follows [how results are
judged against R](acceptance.md). Results will be in bioc-3.24.md.

## Question

All references so far come from sva 3.60.0 of Bioconductor 3.23. Does Surva agree equally well
with Bioconductor 3.24, released on 2026-11-26? The pinned reference of the package stays
3.60.0, and no committed fixture or report is replaced.

## Reference

R 4.6.1 with sva 3.62.1, edgeR 5.0.1, limma 4.0.1, genefilter 1.96.0, Biobase 2.74.1,
BiocParallel 1.48.1 and AnnotationDbi 1.76.1. mgcv, matrixStats and locfit come from CRAN and are
the same versions as before.

## What is run

[`reference/bioc324.py`](../reference/bioc324.py) copies the repository, replaces the three
version numbers that the R scripts require, and runs the documented commands of the earlier
comparisons there. Nothing else in the scripts changes, with one exception: the non-parametric
ComBat fit on all 22,283 probe sets is left out, because R needs hours for it.

| Function | Comparison | Its limits |
| --- | --- | --- |
| `sva`, `svaseq`, `f.pvalue`, supervised SVA | fixtures, [stress study](stress.md), [spectrum cases](stress.md#spectrum-cases-nearly-repeated-values-and-mixed-weights), [tie study](ties.md), [bladderbatch](bladder-protocol.md), 300 data sets of the [false-positive study](false-positives-protocol.md) | as in each protocol |
| `num.sv` | fixtures with a shared permutation schedule | same number, equal p-values |
| `ComBat` | fixtures and [bladderbatch](combat-protocol.md) | 1e-10 and the same calls |
| `ComBat_seq` | [first](combatseq-protocol.md) and [second](combatseq-protocol-2.md) set, simulated and public | identical integers, common dispersion within 1e-6 |
| `fsva` | fixtures and bladderbatch | as in the [protocol](speed-protocol.md) |

The limits are the original ones. The test suite is also run in the copy, so that Surva is
tested against the new fixtures with the existing tolerances.

## What is reported

- Every command with its exit status.
- Every failed case. The runs with 3.23 already have failures: seed 75111 of the stress study,
  `moderate_none` 32 and `small_none` 15 of the false-positive study, and 15 of 65 ComBat-seq
  cases. They are expected to fail again. A case that failed before and passes now, or the other
  way round, is named.
- Every feature whose call at a false discovery rate of 0.05 differs, and every ComBat-seq cell
  that differs, with the cause: rounding in the common dispersion, if the cell is identical when
  Surva is given R's dispersions, or something else.
- How much R itself changed: the largest difference between each committed fixture and the new
  one.
