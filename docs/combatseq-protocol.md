# ComBat-seq comparison protocol

This plan was written, and committed, before any Surva ComBat-seq result was compared with
these references. It follows [how results are judged against R](acceptance.md). Results will
be in combatseq.md.

The limits were not chosen blindly. Earlier trial code reproduced R's integers on several
data sets, and differed in 10 of 24,000 cells on one design with two samples per batch,
because its one-dimensional optimiser was not R's. Its common dispersions agreed with R
within about 4e-9 of their value on most data and within 1.7e-5 in one case.

## Reference

`ComBat_seq` from sva 3.60.0 with edgeR 4.10.7 and R 4.6.1 (Bioconductor 3.23), called
directly. The R code of `ComBat_seq` in sva 3.62.1 (Bioconductor 3.24) is identical, but
edgeR 5.0.1 fits the models with other C code. The large simulated runs are therefore
repeated in R with sva 3.60.0 and edgeR 5.0.1, to show how much R itself changes. The
limits apply to edgeR 4.10.7.

## Inputs

1. **Simulated designs.** [`reference/combatseq.R`](../reference/combatseq.R), seed 310840.
   Two to four batches with and without group, group as text or with three levels, numeric and
   text covariates, unbalanced batches, a batch with only one group, two samples per batch,
   many zeros, nearly Poisson counts, very dispersed counts, very unequal depth, no residual
   degrees of freedom, `full_mod=FALSE`, and shrinkage of the means, or of means and
   dispersions. The script runs every design twice: with 120 genes for the committed test
   fixture, and with 4,000 genes (600 with shrinkage) for the report.
2. **Public counts.** The GSE48035 subset used by the Griffith Lab RNA-seq course: 17,302
   protein-coding genes by 16 samples, two library preparations as batches and two
   reference RNAs as groups. Run without a group, as in the course with the group, and with
   `full_mod=FALSE`. The file is downloaded and checked by its SHA-256. The counts are not
   committed.

## Limits

A case fails if any of these does not hold.

| Quantity | Limit |
| --- | --- |
| Corrected counts | identical integers in every cell |
| Genes with only zeros in a batch | exactly the input |
| Common dispersion of each batch | largest relative difference 1e-6 |
| Gene-wise dispersions and batch coefficients | recorded, no limit |

Every differing cell is counted, and listed with its gene, sample, input, both results and
its cause. Finding the cause does not turn a failed case into a passed one.

## Reordered samples

Each case is run again in R with 20 orderings of the samples (seed 310841). The report gives
the number of cells in which R differs from itself. It puts a difference in context and does
not excuse it. Cases with shrinkage and the public counts use 5 orderings, because they are
slow.

## Not compared

`gene.subset.n` draws random genes in R, and those draws cannot be repeated in Python. The one
exception is a subset of all other genes, which is the same as no subset and is compared.
Input that makes R stop raises an error in Surva and is tested in Python only.
