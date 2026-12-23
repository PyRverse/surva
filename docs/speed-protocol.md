# Protocol: smoothing constants, speed and frozen SVA

Written and committed on 2026-12-23, before the new code was compared with R. It follows
[how results are judged against R](acceptance.md). Results will be in speed.md and fsva.md.

A trial version had already shown that both changes are possible, so the limits below are
informed guesses, not blind ones. They do not change after this commit.

## 1. Smoothing constants

The local false discovery rate uses R's `smooth.spline`. Surva differs from R in two
constants: which spline terms set the scale of the smoothing parameter, and an integral in
which R writes 0.3330 where Surva has 1/3.

- `reference/smoothing.R` makes ten p-value vectors of different shapes and sizes (seed
  310840) and stores the smoothing parameter and local false discovery rates of sva 3.60.0
  and R 4.6.1.
- Both versions of Surva read the same p-values. Limit for the new one: 1e-7 for the
  smoothing parameter (`spar`) and 1e-7 for the local false discovery rate, on every vector.
- The report shows old and new errors side by side and names each vector that gets worse.
- The archived comparisons are rerun with their original limits: synthetic fixtures,
  automatic selection, stress, spectrum and tie studies, and bladderbatch. Earlier results
  stay as they are. New ones are added beside them.

## 2. Speed

The faster code is compared with the code just before it, which already has the new
constants. The inputs are the committed fixtures and simulated data of several sizes and
numbers of surrogates.

| Quantity | Largest allowed absolute difference |
| --- | --- |
| Projection matrix of the surrogates | 1e-10 |
| Posterior probabilities | 1e-8 |
| F test p-values | 1e-12 |
| Dimension estimate: shares of variance, same seed | 1e-12 |
| Dimension estimate: number and p-values, same seed | none |

Time and extra memory are measured at 20,000 features by 100 samples, one thread. The aim
is at least three times faster for `sva` with three surrogates, and less extra memory. The
aim is not a limit; the measured values are reported either way.

## 3. Frozen SVA

`fsva` of sva 3.60.0 is called directly, with methods "fast" and "exact".

- **Simulated:** 300 features, 24 training and 10 new samples, one to three surrogates
  (`reference/fsva.R`, seed 310841).
- **bladderbatch 1.50.0:** samples in odd positions train, samples in even positions are
  new; cancer status (three groups) as the model; one to three surrogates.

| Start | Quantity | Largest allowed absolute difference |
| --- | --- | --- |
| R's surrogates and probabilities | corrected training and new data | 1e-10 |
| R's surrogates and probabilities | surrogates of the new samples | 1e-10 |
| Surva's own fit | corrected training and new data | 1e-6 |

R returns only missing values for one new sample with "fast", and stops with zero
surrogates or a supervised fit. Surva gives an error for the first and third. With zero
surrogates it returns the data unchanged with a warning. These are deliberate differences.
