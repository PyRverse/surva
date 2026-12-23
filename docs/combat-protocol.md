# ComBat comparison protocol

This plan was written, and committed, before any Surva ComBat result was compared with
these references. It follows [how results are judged against R](acceptance.md). Results
will be in combat.md.

## Reference

`ComBat` from sva 3.60.0 with R 4.6.1, called directly. The R code of sva 3.62.1
(Bioconductor 3.24) is identical, so the comparison is not repeated with it.

## Inputs

1. **Simulated edge cases.** [`reference/combat.R`](../reference/combat.R), seeds 310829
   to 310831: 16 features by 14 samples in batches of 6, 5 and 3, log2-like values,
   samples of the batches interleaved. Variants: complete; missing values; features
   constant within a batch; both together; one batch with a single sample; that batch
   with missing values elsewhere. Every variant is run with all combinations of
   parametric or non-parametric prior, mean-only or not, reference batch or none, and
   covariates or none. Mean-only is not varied for the single-sample batch, because R
   forces it there.
2. **The simulated data of the upstream ComBat tests**, with the values published there.
3. **bladderbatch 1.50.0**, with the input checks of the [SVA protocol](bladder-protocol.md).
   A subset of 500 probe sets drawn with seed 310832 gets the same combinations. The full
   matrix (22,283 by 57) gets the main ones, including one non-parametric run. Missing
   values (1%), constant features and a single-sample batch are made with recorded seeds.
   Neither the expression data nor the corrected matrices are committed, as for the
   earlier comparison; only aggregate numbers are.

## Limits

A case fails if any of these does not hold.

| Quantity | Limit |
| --- | --- |
| Corrected values, log2 scale | largest absolute difference 1e-10 |
| Missing values | in the same places |
| Features constant within a batch | exactly the input |
| Samples of the reference batch | exactly the input |
| Batch estimates and adjustments (`gamma`, `delta`) | largest absolute difference 1e-10 |
| Prior parameters | largest relative difference 1e-10 |
| F test p-values on the corrected full matrix | largest absolute difference 1e-10 |
| Calls at a false discovery rate of 0.05 | the same features |
| Counts of p-values below 0.05 in the upstream tests | the published numbers |

The F tests repeat what the upstream tests do. Their p-values are not valid evidence,
because corrected data is treated as if it were raw data.

## Reordered samples

For every case R is run again with 20 orderings of the samples (the batch and covariates
move with them; seed 310833) and its largest change per feature is recorded. The report
gives the number of features where Surva differs from R by more than R differs from
itself. The one non-parametric run on the full matrix is not reordered, because it is slow.

## Known deliberate differences

Input that makes R stop with an unclear error, or return a result made of rounding
errors, raises an error in Surva. The non-parametric method works with logarithms, so it
still gives an answer where R returns missing values for large batches. These cases are
tested in Python and are not part of the numerical comparison.
