# Second ComBat-seq comparison

Run on 2026-12-23, after a review of the [first comparison](combatseq.md). It follows
[its own protocol](combatseq-protocol-2.md). The reference is again sva 3.60.0 with edgeR 4.10.7.
[`combatseq-results-2.json`](combatseq-results-2.json) has every case and every differing cell.

Two things are new since the first comparison. Numeric covariates are now centred and scaled by
default, and there are cases with very high counts. The numbers belong to the calculation of
edgeR 4.10.7, which now needs `edger_4_10_7=True`; see the [first comparison](combatseq.md).

## Result

**Not all cases passed.** Of the 16 new cases, 10 passed every limit. Twelve had identical
counts. In the other four, 13 cells differed, each by one count.

| New cases | Cases | Identical counts | Passed every limit | Differing cells |
| --- | ---: | ---: | ---: | ---: |
| 120 genes (test fixture) | 8 | 7 | 6 | 5 of 16,800 |
| 2,000 genes, or 600 with shrinkage | 8 | 5 | 4 | 8 of 254,800 |

The 49 cases of the first comparison were run again with the changed code and
`standardize=False`, which is R's calculation. Every count and every estimate was the same as
before: 40 passed and 9 failed. So 50 of all 65 cases passed.

## Numeric covariates

R was given covariates standardised with `scale()`. Surva got the original values.

| Case, 2,000 genes by 18 samples | Differing cells | Common dispersion, largest relative difference |
| --- | ---: | ---: |
| Age and group | 0 | 4.0e-9 |
| Height and group | 0 | 4.6e-9 |
| Calendar year and group | 0 | 1.5e-7 |
| Sex as 0/1, site as text, and height | 0 | 1.6e-6, **failed** |
| Height and group with shrinkage, 600 genes | 0 | 6.8e-8 |
| Height and group, `standardize=False` | 2, **failed** | 3.4e-7 |

With 120 genes all counts were identical; the case with three covariates again failed the limit
for the common dispersion (1.9e-5). R's own common dispersions change by more than that in both
sizes when its samples are reordered (6.8e-5 and 1.1e-4).

The last row shows why the default differs from R. The largest corrected count was 24,819,748 in
R and 24,819,747 in Surva. With height standardised it was 130,757 in both.

Numeric covariates remain slow in Surva: 9 to 17 s for 2,000 genes by 18 samples on one thread of
a busy machine, against 2 to 3 s in R.

## High counts

These cases have a log mean of 10, so a typical count is about 20,000. They were expected to
fail, and three of the four did.

| Case | Differing cells | Cells in which R changes when samples are reordered |
| --- | ---: | ---: |
| 120 genes, small dispersions | 5 of 1,920, **failed** | 3 |
| 120 genes, larger dispersions | 0 of 1,920 | 19 |
| 2,000 genes, small dispersions | 3 of 32,000, **failed** | 43 |
| 2,000 genes, larger dispersions | 3 of 32,000, **failed** | 107 |

All differences are one count, in counts of 116,000 to 5,400,000. The cause is again the common
dispersion: a change in its eighth digit moves such a count by one. Given R's dispersions, 10 of
these 11 cells are identical. The other one, 3,541,330 instead of 3,541,329, is rounding in the
quantile step.

**It can be worse.** The review used other simulated data, which is not part of this archive. Six
data sets of 150 to 400 genes with a log mean of 10 differed in 116 to 921 cells each, at worst
in 921 of 4,410 cells. The largest difference was 270, and no count changed by more than 0.05% of
its value. In that data set R itself changed at most 106 cells when samples were reordered.
Eight data sets of 2,000 genes with a log mean of 5 to 8 were identical.

## Extreme outliers

The review also had two data sets with counts of up to 10^9 next to counts near zero. One
differed in 1,564 of 5,168 cells, some of them by a factor of eight. The cause is a value that
edgeR never sets, which is a [known difference](support.md#combat-seq): for one gene its fit of a
mean does not finish. R's result then depends on the gene fitted before, and reordering the
genes changed about 1,400 of these cells in R itself. Surva solves for the mean.

## Reproduce

Set up `$work` and run the scripts as in the [first comparison](combatseq.md#reproduce). Then:

```sh
Rscript --vanilla reference/combatseq_second.R
Rscript --vanilla reference/combatseq_second.R "$work/second"
python reference/combatseq_compare.py "$work/large" "$work/large5" "$work/counts.tsv" "$work/griffith" "$work/griffith5" "$work/second" "$work/report"
```

The last command exits 1 because of the failed cases. The first rewrites the test fixture
`tests/fixtures/combatseq_second.json`; use a disposable checkout. It takes about two minutes and
the second about ten.

## Limits of this evidence

Simulated data on Linux only. No public data set with a numeric covariate was compared. Whether
standardised covariates give better corrections on real data has not been studied; the change only
removes the dependence on where the zero of a covariate lies.
