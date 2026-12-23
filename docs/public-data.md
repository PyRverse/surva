# Public data

Run on 2026-12-23 under the [protocol](public-data-protocol.md), which was committed before the
runs. [`public-data-results.json`](public-data-results.json) has every case, for sva 3.60.0 with
edgeR 4.10.7 and for sva 3.62.1 with edgeR 5.0.1. Python 3.14.5, NumPy 2.5.5, SciPy 1.18.1.

## In short

| Function | Data | Cases | Passed, 3.23 | Passed, 3.24 |
| --- | --- | ---: | ---: | ---: |
| `svaseq` | 4 count sets, 1 to 8 surrogates | 21 | **10** | **10** |
| `num.sv` | the same 4 count sets | 4 | 4 | 4 |
| `ComBat` | 2 microarray sets | 16 | 16 | 16 |
| `ComBat_seq` | 2 count sets with real batches | 7 | 7 | **6** |

- **11 of 21 `svaseq` fits failed.** No call at a false discovery rate of 0.05 changed, but 6 of
  the 11 have no calls in either tool, so they say little about calls.
- In 9 of the 11, the cause is rounding in R's F test. In the other two, one residual degree of
  freedom is left, and such a fit enlarges the smallest differences.
- The one failed ComBat-seq case has a clear cause: edgeR 5.0.1 corrected a constant, and Surva
  still followed edgeR 4.10.7. **It passes now**, see [below](#with-the-corrected-constant).

## svaseq

The 16 fits on griffith, zebrafish and airway repeat the exploratory comparison that was never
archived. It found 6 of 16 projection matrices beyond 1e-7; now there are 5. The protocol also
has limits for posterior probabilities and p-values, and with those 9 of the 16 fail.
Bottomly is new, and 2 of its 5 fits fail.

Largest differences from sva 3.60.0; those from 3.62.1 are the same. Values beyond the limit are
bold. "Reordered" is R's own largest change when the samples are reordered.

| Data, surrogates | Residual df | Projection | Posterior | P-value | P-value, R's surrogates | Projection, R reordered | Calls | Result |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Limit | | 1e-7 | 1e-6 | 1e-6 | 1e-10 | | same | |
| griffith, 1 | 13 | 4.8e-13 | 1.3e-10 | 2.0e-11 | 5.5e-12 | 1.2e-09 | 12,764 | pass |
| griffith, 2 | 12 | 7.3e-10 | 3.7e-08 | 8.6e-09 | 5.4e-12 | 6.3e-08 | 13,043 | pass |
| griffith, 3 | 11 | 9.1e-12 | 7.8e-10 | 4.8e-10 | 9.2e-12 | 9.3e-08 | 13,951 | pass |
| griffith, 4 | 10 | 4.4e-12 | 7.0e-10 | 3.2e-10 | **3.6e-10** | 4.6e-07 | 13,914 | **failed** |
| griffith, 5 | 9 | 2.7e-11 | 3.1e-10 | 1.3e-10 | 3.7e-11 | 7.1e-06 | 13,968 | pass |
| griffith, 6 | 8 | 4.3e-10 | 4.3e-09 | 8.2e-10 | 1.3e-11 | 1.4e-06 | 13,635 | pass |
| griffith, 7 | 7 | 3.1e-11 | 8.1e-10 | 3.0e-10 | 4.3e-12 | 1.9e-06 | 13,954 | pass |
| griffith, 8 | 6 | 2.3e-09 | 1.8e-08 | 1.2e-08 | 6.9e-11 | 6.4e-06 | 13,982 | pass |
| zebrafish, 1 | 3 | 4.3e-08 | **1.1e-05** | **1.4e-06** | 7.5e-12 | 1.6e-06 | 0 | **failed** |
| zebrafish, 2 | 2 | **1.5e-07** | **6.7e-06** | **9.1e-06** | **5.9e-10** | 1.2e-07 | 0 | **failed** |
| zebrafish, 3 | 1 | **1.1e-05** | **9.4e-03** | **7.8e-03** | 4.2e-12 | 2.7e-05 | 0 | **failed** |
| airway, 1 | 5 | **4.1e-07** | **1.7e-05** | **1.6e-05** | 1.4e-11 | 3.6e-07 | 381 | **failed** |
| airway, 2 | 4 | **5.0e-06** | **9.8e-05** | **5.1e-05** | **1.1e-10** | 5.0e-06 | 0 | **failed** |
| airway, 3 | 3 | **7.8e-07** | **5.9e-05** | **1.1e-05** | 1.4e-11 | 1.1e-06 | 0 | **failed** |
| airway, 4 | 2 | 9.8e-08 | **2.0e-05** | **1.4e-05** | 5.1e-11 | 7.4e-08 | 6 | **failed** |
| airway, 5 | 1 | 6.3e-08 | **6.6e-05** | **2.1e-05** | 1.1e-11 | 3.0e-08 | 0 | **failed** |
| bottomly, 1 | 18 | 5.2e-12 | 9.1e-10 | 3.7e-10 | 5.4e-11 | 1.4e-12 | 1,285 | pass |
| bottomly, 2 | 17 | 5.8e-12 | 7.0e-10 | 1.6e-10 | **1.1e-10** | 6.5e-12 | 2,131 | **failed** |
| bottomly, 3 | 16 | 5.5e-11 | 4.1e-10 | 9.9e-10 | **6.8e-10** | 4.0e-11 | 2,387 | **failed** |
| bottomly, 4 | 15 | 2.1e-11 | 6.9e-10 | 4.1e-10 | 1.9e-11 | 1.8e-11 | 1,756 | pass |
| bottomly, 5 | 14 | 7.0e-10 | 2.2e-09 | 1.5e-09 | 1.7e-11 | 9.6e-10 | 1,786 | pass |

**Cause.** R's F test subtracts two nearly equal sums ([tie study](ties.md)). For p-values near 1
this leaves an error of about 1e-10 to 1e-8, and the next step, `qnorm(p)`, enlarges it.

- With R's F test replaced by one that does not subtract, 19 of the 21 fits agree within every
  limit, and the projection matrices within 1e-9.
- The five failures in the column "P-value, R's surrogates" were checked with 50-digit
  arithmetic, for the two genes in each that differ most. Surva was within 1e-14 of the exact
  p-value. R was off by as much as the table shows.
- In the zebrafish and airway fits the projection matrix of R itself moves by about as much when
  its samples are reordered.

**The two others, zebrafish with 3 and airway with 5 surrogates,** have one residual degree of
freedom. Followed step by step, zebrafish starts with equal surrogates. The smoothing step then
differs by 1e-8, as usual, and each of the five iterations enlarges this about tenfold, to 2e-5. R
changes by 2.7e-5 when its samples are reordered, Surva by 8e-9. **Do not fit so many
surrogates that hardly any residual degrees of freedom are left.** The p-values then depend on
rounding: here they differ by up to 0.0078 between the tools, and by 0.020 between sample
orders in R.

**Number of surrogates.** With shared permutations both tools chose 1 for griffith and 2 for
zebrafish, airway and bottomly.

## ComBat

olf (33,297 probe sets, 28 samples, 4 batches, 7 groups) and imr90 (22,223 probe sets, 12 samples,
3 batches, 4 groups; from the ComBat paper). All 16 cases passed: parametric, mean-only, reference
batch and non-parametric (500 probe sets), each with and without the groups.

- Largest difference in a corrected value: 1.5e-13, with a limit of 1e-10. R changes by up to
  4.2e-13 when samples are reordered.
- Largest difference in an F test p-value: 2.0e-13. Calls were the same in every case, from 12 to
  11,711 probe sets.
- Seven imr90 probe sets are constant within a batch and came back unchanged.

**A warning in these numbers.** In imr90, protecting the groups and using a reference batch raised
the calls to 11,711 of 22,223, from 2,105 without protecting them. Such tests on corrected values
are [not valid evidence](support.md#combat).

## ComBat-seq

| Data | Case | Genes corrected | Differing cells, edgeR 4.10.7 | edgeR 5.0.1 |
| --- | --- | ---: | ---: | ---: |
| bottomly, 36,536 genes by 21 samples | no group | 12,307 | 0 | 0 |
| | group | 12,307 | 0 | 0 |
| | group, `full_mod=False` | 12,307 | 0 | 0 |
| | group, shrinkage, 500 genes | 185 | 0 | 0 |
| pasilla, 14,599 genes by 7 samples | no group | 11,141 | 0 | 0 |
| | group | 11,141 | 0 | **11** |
| | group, `full_mod=False` | 11,141 | 0 | 0 |

Common dispersions agreed within 5.9e-9 of their value. With edgeR 4.10.7, nothing changed when R's
samples were reordered.

**The 11 cells** are in five pasilla genes and differ by 1 to 4 counts of 1,500 to 19,000. All
come from [a constant that edgeR corrected](bioc-3.24.md#the-corrected-constant-in-edger-501).
With the corrected constant in Surva, all 11 agree.

### With the corrected constant

On the same day the corrected constant became the default of `combat_seq`, and the comparison was
repeated from the same R outputs ([`public-data-rerun.json`](public-data-rerun.json)). All 7 cases
pass with edgeR 5.0.1, without a differing cell. With `edger_4_10_7=True` all 7 pass with edgeR
4.10.7 as before. The other results of this page did not change in any digit.

## Deviations from the protocol

- The script ran twice. In the first run the 500 imr90 probe sets were not the same for the two
  releases, because the random numbers were drawn in another place, and the run with the other F
  test kept only the projection matrix. Both were corrected. The failed cases were the same in
  both runs.
- The 50-digit check, the step-by-step comparison, the reordering of Surva and the check
  of the edgeR constant were added after the results were seen, to find causes. The first
  three are not in the committed scripts.

## Reproduce

Needs R 4.6.1 with the packages named in the results file and SummarizedExperiment, and pandas in
Python. The R script checks the SHA-256 of every download. It takes about 20 minutes with sva
3.60.0. The outputs hold expression data; keep them in a temporary directory.

```sh
work=$(mktemp -d)
data=https://bioconductor.org/packages/3.24/data/experiment/src/contrib
mkdir "$work/data"
cd "$work/data"
curl -fL http://genomedata.org/rnaseq-tutorial/batch_correction/GSE48035_ILMN.Counts.SampleSubset.ProteinCodingGenes.tsv -o griffith.tsv
curl -fLO "$data/zebrafishRNASeq_1.34.0.tar.gz" -LO "$data/airway_1.34.0.tar.gz"
curl -fLO "$data/pasilla_1.42.0.tar.gz" -LO "$data/HarmanData_1.42.0.tar.gz"
curl -fLO http://bowtie-bio.sourceforge.net/recount/countTables/bottomly_count_table.txt
curl -fLO http://bowtie-bio.sourceforge.net/recount/phenotypeTables/bottomly_phenodata.txt
cd -
Rscript --vanilla reference/public_data.R "$work/data" "$work/raw"
Rscript --vanilla reference/public_data.R "$work/data" "$work/raw24"   # with the 3.24 packages
python reference/public_data.py "$work/raw" "$work/raw24" "$work/public-data-results.json"
```

The last command exits 1 because of the failed cases.

## Limits of this evidence

Four sets of counts for `svaseq`, two for ComBat-seq and two small microarray sets, on Linux only.
Zebrafish, airway and pasilla are very small. Raw counts were given to `svaseq` without
correcting for sequencing depth, to repeat the earlier comparison; an analysis should
[correct for it first](tutorial.md#6-counts). Agreement with R does not show that surrogates or
corrected values are right.
