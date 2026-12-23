# Protocol: public data

Written and committed on 2026-12-23, before Surva was compared with R in these runs. It follows
[how results are judged against R](acceptance.md). Results will be in public-data.md.

## What was known before

An exploratory comparison in December 2026 found that 6 of 16 `svaseq` fits on three public count
sets were outside the limit of 1e-7. It was not archived. It used an earlier version of Surva,
with [two other smoothing constants](speed.md#two-smoothing-constants) and another F test for
features without residuals. Those 16 fits are repeated here, so some are **expected to fail**. A
trial version of ComBat-seq had matched R on the pasilla counts. Nothing had been compared on the
bottomly counts or the two microarray sets.

## Reference

R 4.6.1 with sva 3.60.0 and edgeR 4.10.7. The same script is run again with sva 3.62.1 and edgeR
5.0.1 (Bioconductor 3.24), without reordering, and both are compared.

## Data

Each file is downloaded from its public source and checked by SHA-256. None is committed.

| Name | Source | Samples | Groups | Batches |
| --- | --- | ---: | --- | --- |
| griffith | GSE48035 counts of the [Griffith Lab course](https://rnabio.org/) | 16 | 2 RNAs | 2 library types |
| zebrafish | Bioconductor zebrafishRNASeq 1.34.0 | 6 | control, treated | none recorded |
| airway | Bioconductor airway 1.34.0 | 8 | dexamethasone or not | none used |
| bottomly | [ReCount](https://bowtie-bio.sourceforge.net/recount/), mouse brain | 21 | 2 strains | 3 experiments |
| pasilla | Bioconductor pasilla 1.42.0 | 7 | treated, untreated | single or paired reads |
| olf | HarmanData 1.42.0, [olfactory cells](https://doi.org/10.1186/1743-8977-10-54), Affymetrix, RMA | 28 | 7 treatments | 4 |
| imr90 | HarmanData 1.42.0, from the [ComBat paper](https://doi.org/10.1093/biostatistics/kxj037), Affymetrix, RMA | 12 | 4 conditions | 3 |

## 1. svaseq

Genes with more than 5 counts in at least two samples and with more than one value are kept. Raw
counts, `constant=1`, 5 iterations, group against intercept.

- The 16 earlier fits: griffith with 1 to 8 surrogates, zebrafish with 1 to 3, airway with 1 to 5.
- New: bottomly with 1 to 5 surrogates.

| Quantity | Limit |
| --- | --- |
| Projection matrix of the surrogates | 1e-7 |
| Both posterior probabilities | 1e-6 |
| F test p-values after adding the surrogates of each tool | 1e-6 |
| F test p-values with R's surrogates in both tools | 1e-10 |
| Calls at a false discovery rate of 0.05 | the same genes |

A fit fails if any of these does not hold. R is run again with 20 orders of the samples (seed
310850), and the largest change of its projection matrix and p-values is reported.

**Cause of a failure.** R computes the F test from two nearly equal sums, which loses accuracy
([tie study](ties.md)). For every fit R is also run with this one function replaced by the same
test computed from the difference of the residuals. If Surva agrees with that run within the
limits, the failure is attributed to rounding in R's F test. It still counts as a failure.

**Number of surrogates.** For the four count sets, `num.sv` with the default method and 20
permutations (seed 310851) gives its number, and its permutation schedule is passed to Surva.
Both must choose the same number.

## 2. ComBat

olf and imr90, all probe sets. For both: no covariate or the groups as covariate, each with the
parametric prior, with `mean_only`, and with the first batch as reference. The non-parametric
prior is run on 500 probe sets drawn with seed 310852, with and without the groups.

Limits: 1e-10 for corrected values, exactly unchanged values where they must be, F test p-values
of the groups on the corrected values within 1e-10, and the same calls. R is run again with 20
orders (seed 310853). The F tests only compare the tools; tests on corrected values are not
valid evidence.

## 3. ComBat-seq

bottomly (batch: experiment, group: strain) and pasilla (batch: read type, group: treatment),
all genes. For each: no group, group, and group with `full_mod=False`. Bottomly also gets
`shrink=True` with `shrink_disp=True` on 500 genes drawn with seed 310852.

Limits: identical integers in every cell, unchanged genes exactly equal to the input, common
dispersions within 1e-6 of their value. R is run again with 5 orders (seed 310854). Every
differing cell is listed, and also computed with R's dispersions to find the cause.

## Limits of this evidence

Five count sets and two small microarray sets, on Linux only. Agreement with R does not show that
the surrogates or corrections are right.
