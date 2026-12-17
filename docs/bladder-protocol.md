# Protected expression design for bladderbatch

This proposed benchmark asks how closely the two implementations estimate
technical variation while retaining a prespecified phenotype contrast. Freeze
the plan before fitting. The [GSE3167](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE3167)
series and Jeffrey Leek's [bladderbatch](https://bioconductor.org/packages/3.23/data/experiment/html/bladderbatch.html)
supply public Affymetrix HG-U133A (GPL96) measurements. See the package's
Dyrskjøt et al. and Leek et al. references. Respect the package's Artistic-2.0
terms and the [GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html).
Keep the input and individual-level metadata outside Git.

## Input check

Run with R 4.6.1, Biobase 2.72.0 and sha256sum. The script checks the archive
digest before reading the ExpressionSet, requires unique ordered labels and
finite, nonconstant features, and verifies rank. The archive SHA-256 is
`431b6c2e2b751f706a897a2d6162e6735617975d8f3d783775418a35c6e9de74`.

Matching row names alone would accept values moved under fixed names. The
script therefore also requires the packaged `sample` index to equal column
order, each detailed `outcome` to map to its phenotype, and the ordered
phenotype and batch labels to match a pinned SHA-256 digest, so the labels
themselves stay outside Git. Its self-test rejects a shift of whole rows with
their names, a shift of values under fixed row names and a shift of the batch
column alone.

`reference/check_inputs.py` applies the same rules in Python to exported
labels and uses the same pinned digest. `tests/test_inputs.py` runs these
three rejections and the other input checks on a small synthetic cohort,
without a download or R.

```bash
work=$(mktemp -d)
curl -fL https://bioconductor.org/packages/3.23/data/experiment/src/contrib/bladderbatch_1.50.0.tar.gz -o "$work/bladder.tar.gz"
Rscript --vanilla reference/check_bladder.R "$work/bladder.tar.gz"
```

Use the packaged RMA expression values on the log2 scale without further
normalization, variance filtering or sorting. Keep 22,283 probe sets by 57
samples, GSM71019–GSM71077 in accession order excluding GSM71027 and GSM71057.

| Phenotype | Batch 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Normal | 0 | 4 | 4 | 0 | 0 |
| Biopsy | 0 | 0 | 0 | 5 | 4 |
| Cancer | 11 | 14 | 0 | 0 | 15 |

Use an intercept-only null and a full design with intercept, Biopsy and Cancer
indicators, Normal as reference. Treat batch as categorical for diagnostics only.
The combined phenotype and batch design has rank seven. Batches 2 and 5 connect
phenotype levels, but several cells are empty. No interaction, independent
validation of disease biology or causal removal of batch effects is claimed.

## Frozen comparison

Compare dense IRW Surva and sva 3.60.0 with two surrogates and five iterations.
Repeat with one and three for sensitivity. Use the same nested designs and
ordered matrix. Reject any label mismatch or unreported change in rank.
Require finite output, equal dimensions and maximum absolute differences
of 1e-7 for sample projection matrices and 1e-6 for both posterior vectors.
These follow existing synthetic checks. Report principal angles as well.

Known risk, gate unchanged: in the synthetic low-count stress study (#12),
features whose first-round group test p-value is mathematically one, from
exactly equal group means, reached p-values that differed between tools by
about 5e-8 through cancellation. The probit step near p = 1 amplified this
into projector differences up to 1.59e-6. The 1e-7 projector gate may
therefore fail on this cohort for numerical reasons. Report any such failure
with the affected features and p-values rather than relaxing the gate.

For each probe fit the full and null models both before and after appending
the same surrogate columns to both designs. Compare nested F-test p-values
within 1e-6 absolute and list BH decision differences at 0.05. Report the
median and interquartile range of partial batch R² given phenotype before and
after adjustment, computed as the fractional residual sum of squares reduction
on adding batch. For signal preservation report Cancer versus Normal coefficient
correlation, median absolute shift and sign reversals. Flag rank losses or zero
denominators explicitly. These observational diagnostics have no target
direction. Report failures and sensitivity separately from numerical agreement.

## Results

See the [comparison report](bladder.md) for results under this protocol.
