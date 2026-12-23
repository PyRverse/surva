# Smoothing constants and speed

Results of 2026-12-23 under the [protocol](speed-protocol.md), which was committed before
these runs. Python 3.14.5, NumPy 2.5.5, SciPy 1.18.1, one thread; R 4.6.1 with sva 3.60.0.
[`rerun-2026-12-23.json`](rerun-2026-12-23.json) has the numbers for three versions of the
code: before, with the new constants, and with the constants and the faster calculations.

## Two smoothing constants

R's `smooth.spline` leaves out two spline terms at the start and three at the end when it
sets the scale of its smoothing parameter. Surva left out two and one. R also writes 0.3330
where an integral has 1/3, and Surva used 1/3. Both now follow R.

From the same p-values, the errors fell in all ten test vectors, and all are below the 1e-7
limits. Before, the smoothing parameter was off by more than 0.003 in every vector, and one
vector was above the limit for the local false discovery rate as well.

| P-values | Smoothing parameter, before | after | Local FDR, before | after |
| --- | ---: | ---: | ---: | ---: |
| `uniform_1000` | 3.4e-3 | 1.1e-10 | 5.5e-8 | 1.1e-8 |
| `uniform_100` | 3.3e-3 | 1.0e-9 | 1.5e-8 | 2.7e-9 |
| `few_small` | 3.4e-3 | 1.4e-9 | 1.8e-8 | 1.4e-13 |
| `many_small` | 3.4e-3 | 6.9e-10 | 4.2e-9 | 4.4e-10 |
| `mostly_tiny` | 3.7e-3 | 2.4e-9 | 6.1e-9 | 3.9e-10 |
| `small_set` | 3.3e-3 | 8.0e-11 | 1.8e-8 | 3.1e-9 |
| `large_set` | 3.4e-3 | 1.2e-11 | 9.4e-9 | 1.7e-9 |
| `near_one` | 3.4e-3 | 6.7e-11 | 3.5e-8 | 2.7e-9 |
| `discrete` | 3.5e-3 | 3.6e-10 | 2.3e-8 | 3.4e-14 |
| `end_points` | 3.5e-3 | 4.0e-10 | 1.6e-7 | 2.4e-8 |

## The archived comparisons again

These were run again with the old and the new code in the same environment. The limits are
the original ones, and the archived reports are unchanged. "After" is the final code.

| Comparison | Largest difference from R, before | after | Result |
| --- | ---: | ---: | --- |
| Fixtures, IRW and `svaseq`: projection matrix | 1.6e-10 | 3.6e-11 | pass |
| The same: posterior probabilities | 1.9e-8 | 2.2e-9 | pass |
| Automatic selection: projection matrix | 7.8e-10 | 1.3e-10 | pass, same numbers chosen |
| Stress study, partial confounding | 6.2e-10 | 1.4e-10 | pass, 20 of 20 seeds better |
| Stress study, low counts, other 19 seeds | 6.05e-9 | 6.04e-9 | pass, 19 of 19 better |
| Stress study, low counts, **seed 75111** | 6.620e-7 | **6.621e-7** | **still fails** the 1e-7 limit |
| Spectrum study, 300 rows | | | pass, same outcomes |
| Tie study, projection test, 48 inputs | 6.620e-7 | 6.621e-7 | seed 75111 **still fails**, 46 of 48 better |
| bladderbatch, 1 surrogate: `pprob_gam` | 4.52e-7 | 4.59e-7 | pass, slightly worse |
| bladderbatch, 2 surrogates: projection matrix | 9.0e-12 | 9.2e-13 | pass |
| bladderbatch, 3 surrogates: projection matrix | 3.3e-11 | 1.5e-12 | pass |

**What became worse:**

- Seed 75111, in the fourth digit. Its cause is rounding in R for a tied feature
  ([explanation](stress.md#first-round-low-count-diagnostic-for-12)), not the smoothing.
- One changed input of the tie study (seed 75102), from 7.636e-8 to 7.639e-8.
- `pprob_gam` of bladderbatch with one surrogate, as in the table.
- Supervised fits, from about 5e-16 to 2e-15. This is rounding from the faster calculation;
  the limit is 1e-10.

The tie study also repeats the F test of 0.1.0rc1, which Surva no longer uses. In it seeds
75108 and 75111 failed before and now pass, while a changed input of seed 75110 still fails.
That is no improvement: the outcome of that test depends on the last digit of its input.
The new tables are [stress-2026-12-23.csv](stress-2026-12-23.csv) and
[ties-2026-12-23.csv](ties-2026-12-23.csv).

The comparison on real RNA-seq counts, in which 6 of 16 fits exceeded 1e-7, was never
archived and **was not rerun**. An earlier trial of the same two constants reduced the
largest of these differences from 3.7e-4 to 1.1e-5 and left the other five above 1e-7.

## Speed

`sva` now takes the surrogates from the samples x samples cross-product, as R does inside its
iterations. The cross-product is built from 2,048 features at a time, and the F tests use the
same blocks. If the smallest eigenvalue needed is below 1e-6 of the largest, the
cross-product is not accurate enough, and the full decomposition is used as before. The
dimension estimate removes the model from the cross-product and not from the shuffled data,
with the same rule for small eigenvalues. It then needs as much time and memory as before, for
example if one feature varies a thousand times more than all others.
It draws the same random numbers, so a seed gives the same answer as before.

20,000 features by 100 samples, processor time, best and worst of three runs:

| Call | Seconds, before | after | Largest extra memory in MB, before | after |
| --- | ---: | ---: | ---: | ---: |
| `sva`, 3 surrogates | 2.83 to 3.13 | 0.48 to 0.50 | 65 | 4 |
| `estimate_n_sv`, 20 permutations | 4.70 to 4.88 | 1.75 to 1.81 | 80 | 23 |
| `sva` with controls, 3 surrogates | 0.42 to 0.43 | 0.02 to 0.03 | 32 | 4 |
| `f_pvalues` | 0.05 | 0.03 | 48 | 4 |

The data itself takes 16 MB. The main fit is about 6 times faster and the dimension estimate
about 2.7 times. In the bladderbatch runs (22,283 by 57, a shared machine) a fit took 0.40 to
0.49 seconds in Surva and 1.38 to 1.83 in R; before, Surva took 1.30 to 1.38.

Shuffling with another NumPy function would make the dimension estimate faster still, but
the same seed would then give other permutations. It was left out for that reason.

## Same results

The faster code was compared with the code just before it on the four SVA fixtures and 26
simulated data sets, from 150 by 200 to 20,000 by 100, including fewer features than samples
and 40 surrogates.

| Quantity | Largest difference | Limit |
| --- | ---: | ---: |
| Projection matrix of the surrogates | 9.2e-12 | 1e-10 |
| Posterior probabilities | 2.0e-10 | 1e-8 |
| F test p-values | 8.5e-14 | 1e-12 |
| Shares of variance, same seed | 3.6e-16 | 1e-12 |
| Number of surrogates and its p-values, same seed | 0 | 0 |

The first line includes p-values of F tests that use each version's own surrogates. The
script gives them the limit of the projection matrix, since they change with it. The
protocol did not say this. The largest value in that line is one of them, so under the
stricter limit of 1e-12 for F tests these would have failed.

## A later correction

After a review the F test and the dimension estimate were changed once more: the units of
the design columns no longer affect rounding, small eigenvalues in the dimension estimate lead
to the full decomposition, and a feature that the null model explains completely gets p = 1.
All comparisons on this page were run again with this code. Every pass and failure stayed the
same, and the values moved only in digits that are not shown, apart from `f_pvalues` in the
table above (now 8.6e-14). On a busier machine `sva` took 0.50 to 0.61 seconds and
`estimate_n_sv` 1.83 to 2.47, with the same extra memory.

## Repeat it

```sh
python reference/smoothing.py
PYTHONPATH=<older source> python reference/speed.py results old.npz
python reference/speed.py compare old.npz
python reference/speed.py time
```

The scripts of the archived comparisons are described in the [validation](validation.md),
[stress](stress.md), [tie](ties.md) and [bladderbatch](bladder.md) reports.
