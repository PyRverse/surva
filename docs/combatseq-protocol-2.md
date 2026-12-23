# Second ComBat-seq comparison: protocol

This plan was written, and committed, before any Surva result was compared with the new
references. It adds to the [first protocol](combatseq-protocol.md) and leaves it, its limits and
[its results](combatseq-results.json) as they are.

## Why

A review of the first version found two gaps:

1. ComBat-seq estimates each batch effect at the point where all covariates are zero. For a
   covariate such as height in centimetres, that point is far from the data. R then returns
   absurd counts for some genes with few reads, for example 69,268,333,867 for a count of 4, and
   gives no warning. Surva will therefore centre and scale numeric covariates by default
   (`standardize=True`). `standardize=False` is R's calculation.
2. The first comparison had no ordinary design with very high counts. The review found
   116 to 921 differing cells in six such data sets of 150 to 400 genes, so these cases are
   **expected to fail** the limit below. They are included to show how often and by how much.

## Reference

R 4.6.1, sva 3.60.0 and edgeR 4.10.7, as before. For item 1, R gets covariates that were
standardised with R's `scale()`, and Surva gets the original values. Columns that
hold only 0 and 1 are left as they are in both.

## Inputs

[`reference/combatseq_second.R`](../reference/combatseq_second.R), seed 310843. Three batches of
six samples or two of eight, with 120 genes for the committed test fixture and with 2,000 genes
for the report:

- one numeric covariate with a group: age, height, calendar year;
- a 0/1 covariate, a text covariate and height together, without a group;
- height with shrinkage of means and dispersions (600 genes in the large run);
- height without standardising, in both tools;
- high counts (log mean 10) with a group and no covariate, with small and with large
  dispersions.

The 49 cases of the first protocol are run again with the final code and `standardize=False`.

## Limits

The same as before, for every case: identical integers in every cell, unchanged genes exactly
equal to the input, and common dispersions within 1e-6 of their value. Every differing cell is
listed with its cause. R is run again with 20 orderings of the samples (5 with shrinkage),
seed 310841.

## Not compared

Genes for which a corrected count cannot be represented as a whole number. R did not finish
such data sets within a minute in the review. Surva returns these genes unchanged with a
warning, and tests check that.
