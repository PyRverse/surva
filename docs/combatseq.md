# ComBat-seq comparison

Run on 2026-12-23. This report follows the [protocol](combatseq-protocol.md). `combat_seq` is
compared with `ComBat_seq` from sva 3.60.0, which uses edgeR 4.10.7.
[`combatseq-results.json`](combatseq-results.json) has every case and every differing cell,
with versions and digests.

A [second comparison](combatseq-2.md) covers standardised covariates, which became the default
later, and high counts. The numbers below are those of the first run. They were the same in a
repeat with the later code and `standardize=False`.

Since then `combat_seq` uses a constant that edgeR 5.0.1
[corrected](bioc-3.24.md#the-corrected-constant-in-edger-501). `edger_4_10_7=True` gives the
calculation compared here. With it and the package versions of the first run, all cases of both
comparisons were repeated and every count, estimate and failure was the same
([`combatseq-rerun.json`](combatseq-rerun.json)).

The protocol and the first R outputs were committed before the Python code was run on them.
After that, one field was added to the R outputs: how much R's dispersions change when samples
are reordered. All other values in the committed fixture stayed the same.

## Result

**Not all cases passed.** The corrected counts were identical in 45 of 49 cases, including all
three on the public data. In the other four, 213 cells differed, out of the 232,000 in those
cases. Five more cases had identical counts but missed the limit of 1e-6 for the common
dispersion. So 40 of 49 cases passed every limit.

| Data | Cases | Identical counts | Passed every limit | Differing cells |
| --- | ---: | ---: | ---: | ---: |
| Simulated, 120 genes (test fixture) | 23 | 23 | 19 | 0 of 34,200 |
| Simulated, 4,000 genes, or 600 with shrinkage | 23 | 19 | 18 | 213 of 915,600 |
| GSE48035 counts, 17,302 genes by 16 samples | 3 | 3 | 3 | 0 of 830,496 |

The simulated runs cover two to four batches, with and without group, text and three-level
groups, numeric and text covariates, unbalanced batches, a batch with one group, two samples per
batch, many zeros, nearly Poisson and very dispersed counts, very unequal depth, no residual
degrees of freedom, `full_mod=False`, and shrinkage of batch effects alone or with
dispersions. A subset of all other genes, the only one that is not random, also gave
identical counts. Genes with only zeros in a batch were always returned unchanged.

## Where R and Surva differ

These cases failed, on 4,000 genes unless stated otherwise:

| Case | Differing cells | Common dispersion, largest relative difference from R | Cells in which R changes when samples are reordered | R's own change in common dispersion |
| --- | ---: | ---: | ---: | ---: |
| Numeric covariates | 76 of 72,000 | 1.2e-3 | 280 | 5.7e-3 |
| Text and numeric covariate | 1 of 72,000 | 1.7e-5 | 2 | 5.1e-5 |
| Very unequal depth | 10 of 48,000 | 1.7e-5 | 10 | 1.7e-5 |
| Nearly Poisson counts | 126 of 40,000 | 1.0 (1.3e-10 instead of 1.3e-7) | 0 | 5.3e-4 |
| Numeric covariates, shrinkage, 600 genes | 0 of 10,800 | 1.0e-4 | 2 | 5.7e-5 |
| Numeric covariates, 120 genes | 0 of 2,160 | 3.8e-5 | 0 | 9.4e-5 |
| Same with shrinkage | 0 of 2,160 | 3.8e-5 | 0 | 5.7e-5 |
| Text and numeric covariate, 120 genes | 0 of 2,160 | 4.5e-5 | 0 | 1.3e-4 |
| Nearly Poisson counts, 120 genes | 0 of 1,200 | 4.1e-2 (of 1.2e-8) | 0 | 1.0 |

**Cause.** Every differing cell comes from the common dispersion. When Surva is given R's
dispersions, all 213 cells are identical to R; the results file lists this for each cell.
In the cases looked at in detail, both tools compute the same likelihood for a given
dispersion up to rounding. The rounding then decides where the search for the best dispersion
ends:

- With numeric covariates, edgeR stops its iterative fits at a point that depends on rounding.
  The likelihood is therefore slightly rough and has many small peaks. R itself moves by more
  than Surva differs from it, except in the small run with shrinkage of 600 genes.
- With very unequal depth, one last step of the search is taken or not. R makes the same jump
  when its samples are reordered.
- Nearly Poisson counts have a dispersion close to zero, where the likelihood is flat and
  rounding is larger than its slope. R does not change its counts when samples are reordered,
  so this difference is larger than R's own instability. RNA-seq data with biological
  replicates is far from this limit.

Of the 213 differences, 176 are by one count. With numeric covariates the largest is 4. With
nearly Poisson counts two cells differ by 55 and 59, and the others by at most 10.

**edgeR 5.0.1.** The same R code with edgeR 5.0.1 changed 2, 2, 10 and 2 cells in four of the
larger simulated cases (numeric covariates, text and numeric covariate, nearly Poisson,
numeric covariates with shrinkage) and none on the public data.

## Public data

The [Griffith Lab RNA-seq course](https://rnabio.org/) uses a subset of GEO series GSE48035:
two reference RNAs as groups, two library preparations as batches, four replicates each. It
was run without a group, with it, and with `full_mod=False`. 16,401 genes had counts in both
batches. All 276,832 counts were identical in each run, and stayed identical in R with 5
orderings of the samples. Common dispersions agreed within 2.3e-9 of their value. These are
technical replicates of a balanced design, which is easier than most real studies.

## Time and memory

Measured on one shared, busy Linux machine with one thread. Timings vary.

| Case | Surva | sva 3.60.0 with edgeR 4.10.7 |
| --- | ---: | ---: |
| 20,000 genes by 100 samples, 4 batches, group: time of 3 runs | 33 to 41 s | 60 to 81 s |
| Same: extra peak memory over 3 runs | 151 MB | 391 MB |
| Public data with group, one run | 10 s | 8 s |
| 4,000 genes by 18 samples, group and numeric covariates, one run | 22 s | 5 s |
| 600 genes by 8 samples, shrinkage, one run | 0.5 to 0.7 s | 10 to 12 s |

The first two rows come from [`combatseq_speed.py`](../reference/combatseq_speed.py), where all
2,000,000 corrected counts were identical. Numeric covariates are slower in Surva than in R,
because some genes need many small steps.

## Reproduce

Needs R 4.6.1 with sva 3.60.0, edgeR 4.10.7 and jsonlite 2.0.0 on PATH, a second R library
with edgeR 5.0.1 and limma 4.0.1, sha256sum, and pandas in Python. The R runs take about half
an hour. The outputs hold expression data, so keep them in a temporary directory.

```sh
work=$(mktemp -d)
edger5=/path/to/library/with/edgeR-5.0.1
curl -fL http://genomedata.org/rnaseq-tutorial/batch_correction/GSE48035_ILMN.Counts.SampleSubset.ProteinCodingGenes.tsv -o "$work/counts.tsv"
Rscript --vanilla reference/combatseq.R
Rscript --vanilla reference/combatseq.R "$work/large"
Rscript --vanilla reference/combatseq.R "$work/large5" "$edger5"
Rscript --vanilla reference/combatseq_griffith.R "$work/counts.tsv" "$work/griffith"
Rscript --vanilla reference/combatseq_griffith.R "$work/counts.tsv" "$work/griffith5" "$edger5"
```

The [second comparison](combatseq-2.md#reproduce) has the command that compares all outputs. It
exits 1 because of the failed cases above. The first R command rewrites the
test fixture `tests/fixtures/combatseq.json`; use a disposable checkout.

## Limits of this evidence

Simulated counts and one small public data set, on Linux only. Random subsets of genes
(`gene_subset_n`) cannot be compared with R; tests check them against a direct calculation.
Agreement with R does not show that a correction is right, or that later tests are valid;
see [the warning](support.md#combat-seq). False positives after ComBat-seq have not been
studied for Surva.
