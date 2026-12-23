# The recorded comparisons with Bioconductor 3.24

Run on 2026-12-23 under the [protocol](bioc-3.24-protocol.md), which was committed before the
runs. [`bioc-3.24-results.json`](bioc-3.24-results.json) has every failed case and every differing
cell. Reference: R 4.6.1 with sva 3.62.1, edgeR 5.0.1, limma 4.0.1 and genefilter 1.96.0. Python
3.14.5, NumPy 2.5.5, SciPy 1.18.1.

## In short

Surva agrees with Bioconductor 3.24 about as well as with 3.23. The pinned reference stays
3.60.0. ComBat-seq was changed after these runs and
[compared again](#with-the-corrected-constant); the numbers up to there are the first ones.

- **No call at a false discovery rate of 0.05 differs** in any comparison that has calls.
- `sva`, `svaseq`, `fsva`, `num.sv`, `f.pvalue`: the same four cases fail as before, and no new
  one.
- `ComBat`: all 165 cases passed.
- **`ComBat_seq`: 14 of 65 cases failed**; it was 15 with 3.23. 261 of 2.05 million counts differ.
- The only change in R that matters is [one constant](#the-corrected-constant-in-edger-501) in
  edgeR.

## Results

| Comparison | Cases | Failed | Before, with 3.23 |
| --- | ---: | --- | --- |
| Fixtures: `sva`, `svaseq`, supervised, F test, `num.sv`, `fsva` | all | none | none |
| [bladderbatch](bladder.md), 1 to 3 surrogates | 3 | none | none |
| Frozen SVA on bladderbatch | 6 | none | none |
| [Stress study](stress.md) | 100 | seed 75111, 6.6e-7 | the same |
| [Spectrum cases](stress.md#spectrum-cases-nearly-repeated-values-and-mixed-weights) | 300 | none | none |
| [Tie study](ties.md) | 48 | seed 75110 `group1_plus_one`, 2.2e-6 | the same |
| [False-positive study](false-positives.md#comparison-with-r), 300 data sets | 900 | `moderate_none` 32 and `small_none` 15 | the same |
| [ComBat](combat.md), simulated and bladderbatch | 165 | none; largest difference 1.3e-13 | none |
| ComBat-seq, [first set](combatseq.md) with public counts | 49 | 9; the public counts are identical | 9 |
| ComBat-seq, [second set](combatseq-2.md) | 16 | 5 | 6 |

The four failures outside ComBat-seq have [known causes](support.md#known-limitations): rounding in
R's F test, and one data set on which Surva stops where R returns an unstable result.

## Exit status

19 of the 24 commands returned 0. The others:

| Command | Why it returned 1 |
| --- | --- |
| stress, ties, false positives, ComBat-seq comparison | the failed cases above |
| test suite of the copy | 457 passed and 1 failed. `test_archive_requires_original_notice` compares the fixtures with recorded checksums, and the fixtures were replaced here. All tests against the new R numbers passed with the existing tolerances |

## Changes in R itself

The new fixtures differ from the committed ones by at most 5e-12, apart from those of ComBat-seq.
There corrected counts change by up to 13, and dispersions change too. The R code of sva is the
same in both versions, so this comes from edgeR.

## ComBat-seq cells that differ

| Case | Cells | Of | Largest difference | Cause |
| --- | ---: | ---: | ---: | --- |
| `numeric_covariates` | 5 | 72,000 | 1 | rounding in the common dispersion |
| `numeric_covariates`, shrinkage | 2 | 10,800 | 1 | the same |
| `text_covariates_only` | 1 | 72,000 | 1 | the same |
| `unequal_depth` | 10 | 48,000 | 1 | the same |
| `nearly_poisson` | 116 | 40,000 | 59 | the same |
| `nearly_poisson`, gene 284 | 10 | | **5,924** | the edgeR constant |
| `high_counts`, first of two | 5 | 1,920 | 1 | rounding in the common dispersion |
| `high_counts`, second | 3 | 32,000 | 1 | the same |
| `several` | 5 | 36,000 | 1 | the same |
| `high_counts_dispersed` | 98 | 32,000 | 1 | the same |
| `high_counts_dispersed`, gene 1049 | 6 | | 24, of 5.6 million | rounding in the fit of this gene |

Five more cases have identical counts and fail only the 1e-6 limit for the common dispersion:
`numeric_covariates` (with and without shrinkage), `text_covariates_only` and `nearly_poisson`
in the first fixture, and `several` in the second. R's own common dispersion changes as much or
more in all five when its samples are reordered, except for `nearly_poisson`, where R changes
by a factor of 2.7 and Surva differs by a factor of 3.5.

- **Rounding in the common dispersion**: the cells are identical when Surva is given R's
  dispersions. This explains 245 of the 261.
- **The edgeR constant** explains 10, all in one gene of `nearly_poisson`.
- **Rounding in the fit of one gene** explains the last 6, in `high_counts_dispersed`. When its
  samples were reordered, R gave exactly Surva's counts in 8 of 8 orders.

One case that failed before passes now (`height` in the second set). No case failed for the first
time, but two that had only dispersion differences now have differing cells
(`numeric_covariates` with shrinkage: 2, `several`: 5), and `high_counts_dispersed` went from 3 to
104 cells.

## The corrected constant in edgeR 5.0.1

For dispersions below 1e-4, edgeR computes the deviance with a short series. In edgeR 4.10.7 the
C code writes one of its constants as `2/3`, which in C is a division of integers and gives 0.
edgeR 5.0.1 writes `2.0 / 3.0`. The deviance decides which fitting steps are accepted, so the
fit of a gene can end at another point.

In the runs above Surva followed the pinned 4.10.7, mistake included. When the constant was
changed in Surva, the 10 cells above and all 11 differing cells of the [pasilla
data](public-data.md#combat-seq) became identical to R.

**Usually this changes a few counts, but not always.** For one simulated gene, number 284 of
`nearly_poisson`, all ten corrected counts are about 4.5 times too high. The largest difference is
in a count of 571: edgeR 5 turns it into 1,670 and edgeR 4.10.7 into 7,594. The old
constant stops the fit far from the solution there, so the values of edgeR 5 are the better ones.

**Since then `combat_seq` uses the corrected constant.** `edger_4_10_7=True` repeats the calculation
of edgeR 4.10.7. In both cases `combat_seq` warns and names every gene whose fit ends far from the
maximum of the likelihood. A
[small script](../reference/edger_constant.R) repeats the fit of this gene in both edgeR versions,
and the tests check that Surva agrees with each when it uses the same constant.

### With the corrected constant

On 2026-12-23 the ComBat-seq comparisons were run again under a
[new protocol](corrections-protocol.md), with the original limits and fresh runs of R.
[`bioc-3.24-rerun.json`](bioc-3.24-rerun.json) lists every failed case and all 251 differing cells.

- **By default, against edgeR 5.0.1: 51 of 65 cases passed and 14 failed**, the same as before.
  251 counts differ instead of 261: the 10 of gene 284 now agree. `nearly_poisson` still fails,
  because its other 116 cells remain.
- 245 of the 251 come from rounding in the common dispersion and are identical when Surva is given
  R's dispersions. The other 6 are those of gene 1049 in `high_counts_dispersed`.
- All 7 cases of the [public data](public-data.md#with-the-corrected-constant) passed, one more
  than before.
- With `edger_4_10_7=True`, against edgeR 4.10.7, the 65 cases gave the same results as
  [archived](combatseq.md): 50 passed, 15 failed, with the same cells and values.
- That holds with the package versions of the archive, NumPy 2.4.6 and SciPy 1.17.1. With NumPy
  2.5.5 and SciPy 1.18.1, 7 instead of 76 cells of `numeric_covariates` differ, with the code
  before this change too. The same 15 cases fail.
- No fit in these cases ended far from the maximum with the corrected constant. The largest distance
  was 0.36 standard errors of the score, and the warning starts at 1. With the old constant it was
  193, in gene 284. These distances were computed apart and are not in the committed scripts.

**Fits can still go wrong with the corrected constant.** A review found an example: 40 genes with
Poisson counts around 10,000 in 3 batches of 4 samples, a group, a numeric covariate, and one count
50 times the largest one in another gene. Two genes stopped up to 65 standard errors from the
maximum, and `combat_seq` named both. In one of them counts of 9,951 and 31,176 became 1, in R too.
Two more counts of that gene, 3,369 and 5,514, became 6,979 and 11,668 in Surva and 5,862 and
9,718 with edgeR 5.0.1. This example is
not in the committed scripts.

**Dispersions.** One simulated batch with little variation was compared with both versions of edgeR
([script](../reference/edger_dispersions.R)). The gene-wise dispersions agree within 1e-7, given R's
common dispersion. The common dispersion agrees within 9.4e-7 with edgeR 5.0.1. **With
`edger_4_10_7=True` it differs from edgeR 4.10.7 by 5.9e-6 and fails the limit of 1e-6.** It also
changes by about 1e-5 when the samples are reordered. The two constants differ by 4e-3 here.

## Not done

- The non-parametric ComBat fit on all 22,283 probe sets was left out, as announced. The first 100
  probe sets of that mode and smaller sets were compared and passed.
- The comparison with R in [20 sample orders](false-positives.md#comparison-with-r) was not
  repeated.
- The [public data](public-data.md) were compared with 3.24 in a study of their own.
- The check of the edgeR constant and the reordered fits of the single gene were added after the
  results were seen, to find the causes. The second is not in the committed scripts.

## Reproduce

With the 3.24 packages in the R library, and the two public files named in the
[ComBat](combat.md) and [ComBat-seq](combatseq.md) reports:

```sh
python reference/bioc324.py new-directory bladderbatch_1.50.0.tar.gz counts.tsv
```

It takes about two hours and exits 1, see above. With `combatseq` as a further argument it runs only
the ComBat-seq comparisons.
