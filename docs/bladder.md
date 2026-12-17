# bladderbatch comparison

This report applies the merged [protocol](bladder-protocol.md) (PR #10,
last changed in 272edad) without deviation. It compares dense IRW Surva with
sva 3.60.0 on 22,283 probe sets by 57 samples, full design intercept plus
Biopsy and Cancer indicators, intercept-only null, five iterations. Two
surrogates are primary and one and three are sensitivity fits. The
[machine-readable metrics](bladder-results.json) record versions, archive and
script digests, R warnings, timings and every gate.

## Reproduce

Requires R 4.6.1 with sva 3.60.0, Biobase 2.72.0 and jsonlite 2.0.0 on PATH,
plus sha256sum. Pass a new output directory. Raw R outputs and sample labels
stay in a temporary directory, and the report holds only aggregate metrics
and probe identifiers.

```sh
work=$(mktemp -d)
curl -fL https://bioconductor.org/packages/3.23/data/experiment/src/contrib/bladderbatch_1.50.0.tar.gz -o "$work/bladder.tar.gz"
python reference/bladder.py "$work/bladder.tar.gz" "$work/report"
```

The script runs `reference/check_bladder.R` with its self-test, then
`reference/bladder.R`, which reuses the same input check before fitting.
Python repeats the rules with `reference/check_inputs.py` on the exported
labels and requires the accession order. It exits 1 if any gate fails.
`tests/test_bladder.py` checks that misaligned columns or labels are
rejected, without a download or R.

## Environment

R 4.6.1, sva 3.60.0, Biobase 2.72.0, limma 3.68.4, genefilter 1.94.0,
mgcv 1.9.4, OpenBLAS 0.3.26 and LAPACK 3.12.0 for the reference. Python
3.11.18, NumPy 2.4.6 and SciPy 1.17.1, with one OpenBLAS thread. Archive
SHA-256 `431b6c2e…e9de74` as pinned. R raised no warnings in any fit. Two
runs in fresh directories gave identical reports apart from timings.

## Numerical agreement

All gates passed for every dimension. Gates are 1e-7 for projectors and
1e-6 for posteriors and F-test p-values.

| Surrogates | Projector | Max principal angle (rad) | `pprob_gam` | `pprob_b` | Adjusted F p-value |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 (primary) | 9.04e-12 | 7.30e-11 | 2.98e-9 | 5.32e-10 | 1.68e-10 |
| 1 | 1.36e-10 | 1.36e-9 | **9.67e-7** | 1.33e-9 | 9.15e-10 |
| 3 | 3.33e-11 | 1.39e-10 | 2.21e-9 | 1.17e-9 | 2.26e-10 |

Unadjusted F-test p-values differed by at most 1.60e-13. Each adjusted
comparison uses each tool's own surrogates. Python's F test on R's
surrogates differed from R by at most 1.1e-13, so the adjusted differences
come from the fitted surrogates. BH decisions at 0.05 were identical
between tools: 15,193 discoveries unadjusted and 15,523, 14,813 and 15,037
with one, two and three surrogates.

The one-surrogate `pprob_gam` difference passed with only 3% margin. It
occurs on a group of probes, the largest five of them AFFX controls, whose
posteriors share one value near 0.0071 in each tool because the monotone
local-FDR step makes them equal.
The local-FDR smoothing solver differs from R (see the
[support matrix](support.md)), so this is the likely source.

Known risk from #12: no first-round group-test p-value exceeded 1 − 1e-7
in either tool for any dimension, and first-round p-values agreed within
1.1e-13. The p ≈ 1 conditioning seen in the low-count stress study did not
arise here. The projector gate is unchanged.

## Observational diagnostics

Diagnostics are computed in Python with each tool's surrogates and agreed
between tools to about nine significant digits or better, with equal
sign-reversal counts. The values below are
Python's. No rank losses or zero denominators were flagged. Partial batch
R² is the fractional reduction in residual sum of squares on adding
categorical batch given phenotype and any surrogates.

| Surrogates | Partial batch R², median (IQR) | Cancer vs Normal coefficient correlation | Median absolute shift | Sign reversals |
| ---: | --- | ---: | ---: | ---: |
| 0 | 0.201 (0.118–0.304) | — | — | — |
| 1 | 0.180 (0.097–0.289) | 0.9969 | 0.0190 | 405 |
| 2 | 0.099 (0.057–0.159) | 0.9575 | 0.1366 | 1,881 |
| 3 | 0.095 (0.054–0.153) | 0.9666 | 0.1224 | 1,663 |

Coefficients are compared with the unadjusted full model. Sign reversals
count probes whose coefficient changes sign and include many near zero.
These diagnostics have no target direction. Lower partial batch R² after
adjustment shows only that the surrogates span variation associated with
batch in this cohort. It does not show causal removal of batch effects or
that the protected Cancer contrast is more accurate.

## Sensitivity to dimension

Moving from two to three surrogates changed the diagnostics little. One
surrogate left most batch association in place. Fits of different
dimension are not nested because the IRW weights depend on the
dimension. Python's one-surrogate fit lies at 0.030 rad from the
two-surrogate span, and the two-surrogate fit at up to 0.054 rad from
the three-surrogate span. Agreement between tools held at every dimension.

## Limitations

One public microarray cohort with RMA values and confounded design cells
(Normal only in batches 2 and 3, Biopsy only in 4 and 5) cannot establish
agreement on other assays, designs or count data. Equal tool behaviour on
this cohort does not validate the biology or the choice of dimension.
Python and R differ only by small numerical amounts here. The closest gate
was the one-surrogate latent posterior above.
