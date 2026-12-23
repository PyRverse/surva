# ComBat comparison

This report follows the [protocol](combat-protocol.md). `combat` is compared with `ComBat`
from sva 3.60.0. [`combat-results.json`](combat-results.json) has every case, with versions,
digests and timings.

The protocol, its limits and the first R outputs were committed before the Python code. The
limits were not chosen blindly: an earlier trial version had been compared with R on part of
the bladderbatch data and agreed within 6.2e-14, so 1e-10 was known to be realistic. The
simulated data has one variant more than the protocol lists, a missing value only in an
unchanged feature. It was in the script committed with the protocol.

After a review the input checks were extended and the comparison was run again with the final
code against the same R outputs. No difference or result changed. The review also led to the
checks of estimates and priors in this script, and to a [small case](support.md#combat) in
which R returns `NaN` and Surva does not; that case is tested in `tests/test_combat.py`.

## Result

All 166 cases passed the limits that were checked for them. The largest difference in a
corrected value was 1.3e-13 on the log2 scale; the limit is 1e-10. Corrected values, missing
values and unchanged values were checked in every case, F tests in 11. Batch estimates were
checked in only two simulated cases and priors in one of them. In the other cases an error
there would show only through the corrected values.

| Data | Cases | Largest difference | Largest change in R when samples are reordered |
| --- | ---: | ---: | ---: |
| Simulated: complete | 16 | 7.3e-14 | 1.3e-13 |
| Simulated: missing values | 16 | 8.0e-14 | 3.5e-13 |
| Simulated: features constant within a batch | 16 | 8.7e-14 | 1.8e-13 |
| Simulated: both together | 16 | 7.8e-14 | 3.5e-13 |
| Simulated: missing value only in an unchanged feature | 16 | 8.7e-14 | 1.8e-13 |
| Simulated: a single-sample batch | 8 | 8.2e-14 | 1.2e-13 |
| Simulated: a single-sample batch and missing values | 8 | 2.1e-14 | 6.9e-14 |
| bladderbatch subset: complete | 16 | 7.6e-14 | 2.0e-13 |
| bladderbatch subset: missing values | 16 | 4.7e-14 | 9.1e-14 |
| bladderbatch subset: features constant within a batch | 16 | 8.2e-14 | 2.0e-13 |
| bladderbatch subset: a single-sample batch | 8 | 6.6e-14 | 1.5e-13 |
| Full bladderbatch: complete | 9 | 1.3e-13 | 1.8e-13 |
| Full bladderbatch: missing values | 3 | 6.8e-14 | 9.1e-14 |
| Full bladderbatch: features constant within a batch | 1 | 6.9e-14 | 1.1e-13 |
| Full bladderbatch: a single-sample batch | 1 | 5.2e-14 | 7.8e-14 |

The first eleven rows cover all combinations of parametric or non-parametric prior,
mean-only or not, reference batch or none, and covariates or none. With a single-sample
batch, mean-only is forced, so those have half as many. The simulated data has 16 features
by 14 samples, the bladderbatch subset 500 probe sets by 57 samples and the full matrix
22,283 by 57, with 5 batches. The one non-parametric fit on the full matrix was not
reordered, as planned.

- Missing values stayed in the same places. Features constant within a batch and samples
  of the reference batch were returned exactly.
- In the two cases with recorded batch estimates, one parametric and one non-parametric,
  the largest difference was 5.2e-14. The priors, recorded for the parametric case, differed
  by at most 1.5e-14 of their value.
- On the full matrix, F test p-values differed by at most 2.7e-13 and the calls at a
  false discovery rate of 0.05 were the same probe sets in all 11 cases with F tests.
- The counts of p-values below 0.05 that the upstream tests publish were reproduced:
  12,468, 18,507, 17,115, 11,614, 18,153 and 19,122 on the full matrix and 78 for the first
  100 probe sets with the non-parametric prior. The count of 19,122 is commented out
  upstream. These counts check the arithmetic. They are not evidence about the biology,
  because corrected values are tested as if they were raw data.
- The published values of the upstream simulation tests were reproduced within 1e-6, about
  their printed precision. `tests/test_combat.py` checks this.

## Reordered samples

R itself changes by up to 3.5e-13 when samples are reordered. Surva differs from R by more
than R differs from itself for some features: at most 6,392 of 22,283 in one case. Those
differences are at most 1.3e-13, the size of rounding in double precision.

## Time and memory

Measured on one shared, busy Linux machine with one thread. Timings vary.

| Case | Surva | sva 3.60.0 |
| --- | ---: | ---: |
| 20,000 features by 200 samples, 4 batches, 1 covariate: time of 3 runs, twice | 0.4 to 0.7 s | 2.9 to 8.0 s |
| Same: extra peak memory over 3 runs | 70 MB | 413 MB |
| Non-parametric, 22,283 by 57, 5 batches: three runs of Surva, one of sva | 50 to 54 s | about 2.5 h |

The first two rows come from [`combat_speed.py`](../reference/combat_speed.py) on simulated
data, where the largest difference from R was 7.1e-15. The slowest R run of each set is the
first.

## Reproduce

Needs R 4.6.1 with sva 3.60.0, Biobase 2.72.0 and jsonlite 2.0.0 on PATH, and sha256sum.
The R run takes hours, mostly for the non-parametric fit on the full matrix. Its raw
outputs hold expression data, so keep them in a temporary directory.

```sh
work=$(mktemp -d)
curl -fL https://bioconductor.org/packages/3.23/data/experiment/src/contrib/bladderbatch_1.50.0.tar.gz -o "$work/bladder.tar.gz"
Rscript --vanilla reference/combat.R
Rscript --vanilla reference/combat_bladder.R "$work/bladder.tar.gz" "$work/raw"
python reference/combat_bladder.py "$work/raw" "$work/report"
```

The last command exits 1 if any limit it checks fails. `reference/combat.R` rewrites the test
fixture `tests/fixtures/combat.json`; use a disposable checkout.

## Limits of this evidence

One microarray cohort and small simulated data, on Linux only. The bladderbatch groups are
confounded with batch in several cells. Agreement with R does not show that a correction
is right, or that later tests are valid; see [the warning](support.md#combat). The
comparison was not repeated with sva 3.62.1, whose ComBat source is identical.
