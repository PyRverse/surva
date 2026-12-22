# Exact and near ties in low-count svaseq

This study for #20 measures how a feature with exactly equal group means changes
the fitted surrogate subspace. It extends the
[first-round diagnostic](stress.md#first-round-low-count-diagnostic-for-12) from
#12. **The 1e-7 projector gate and the archived failures are
unchanged.** "Runtime" below means 0.1.0rc1. The recommended calculation was
adopted in 0.1.0rc2.

## Finding

For an exact tie, the first group test should give p = 1. Both tools subtract two
nearly equal residual sums of squares, and the rounded difference is about
±1e-15. If it is positive, p falls to about 1 − 5e-8. If it is zero or negative,
p is 1. This held for all 22 tie evaluations in both tools.

The probit step turns that gap into a shift of 0.23 to 0.35. The shift only
matters when the tie is the most extreme p-value, because it then sets the end of
the grid on which the local-FDR density is estimated. That changes the density,
and so the weights, of every feature.

| Largest probit value, 48 inputs | Inputs | Largest projector error | Failures |
| --- | ---: | ---: | ---: |
| Same in both tools | 41 | 3.2e-9 | 0 |
| Different | 7 | 2.2e-6 | 3 |

Two conditions affect the size:

- **A second tie at p = 1 hides the effect.** Seed 75110 has two ties. Both tools
  put feature 152 at 1, so a difference in feature 51 has no effect.
- **The bandwidth can move too.** It uses the smaller of the standard deviation
  and a scaled interquartile range. Only the standard deviation responds to one
  extreme value. It is used at 75108 and 75111, where other features' first-round
  local FDR moves by about 9e-4, against 3.1e-5 or less in the other five inputs.

These conditions do not fully predict failure. The perturbed 75110 input fails
although it uses the interquartile range.

## Inputs

All 20 low-count seeds were replayed. They contain 14 exact ties in 12 seeds. For
each tie, one count was added to the first sample of either group. This rule was
fixed before those 28 fits. It gives 48 inputs and includes passing controls with
ties.

The smallest first-round 1 − p among untied features was 0.0036, and the tools
agreed on all untied p-values within 5.3e-13. Adding one count to a tied feature
moved 1 − p to at least 0.04. Cancellation therefore affected exact ties only. No
p-value fell between 1e-7 and 3e-3 of 1, so such near ties remain untested.

## Results where the largest value differs

| Seed | Input | Python 1 − p | R 1 − p | Projector error | With projection |
| --- | --- | ---: | ---: | ---: | ---: |
| 75108 | original | 5.6e-8 | 0 | **1.6e-6** | 9.5e-10 |
| 75111 | original | 0 | 4.7e-8 | **6.6e-7** | **6.6e-7** |
| 75110 | feature 152, group 1 plus one | 3.8e-8 | 0 | **2.2e-6** | 1.9e-9 |
| 75102 | feature 28, group 0 plus one | 0 | 3.9e-8 | 7.6e-8 | 7.6e-8 |
| 75102 | feature 66, group 1 plus one | 5.9e-8 | 0 | 6.8e-8 | 2.5e-10 |
| 75120 | original | 3.9e-8 | 0 | 1.3e-8 | 2.8e-10 |
| 75104 | original | 0 | 7.0e-8 | 6.0e-9 | 6.0e-9 |

Bold values exceed the gate. The 75110 row is a new failure. Its perturbation
breaks the tie at feature 152, which leaves feature 51 as the extreme value.

The first round creates the error and later rounds reduce it. At 75108 the
projector error falls from 3.0e-5 after round 1 to 1.6e-6 after round 5, and at
75111 from 4.4e-5 to 6.6e-7. The [per-round trace](ties-rounds.csv) has
p-value, probit, weight and projector differences.

## Diagnostics

| Variant | Failures in 48 | Largest error |
| --- | ---: | ---: |
| Direct subtraction (runtime) | 3 | 2.2e-6 |
| Projection calculation in Python | 1 | 6.6e-7 |
| Exact ties set to p = 1 in Python only | 1 | 6.6e-7 |
| R's first-round p for the ties, in Python | 0 | 3.0e-9 |
| Exact ties set to p = 1 in both tools | 0 | 3.0e-9 |

The projection calculation squares the difference of nested residuals. For ties
it gives at most 3.2e-30, so p is 1 to rounding. It fixes every case where Python
rounds upward and cannot fix those where R does. It did not increase the error in
any of the 48 inputs by more than 5%.

It also held on the [existing controls](ties-controls.json):

| Control | Runtime | Projection |
| --- | --- | --- |
| Partial, tied and tiny stress cases | 60 of 60 pass | 60 of 60 pass |
| Deficient stress cases | 20 rejected | 20 rejected |
| bladderbatch, 1, 2 and 3 surrogates | all gates pass | all gates pass |
| bladderbatch BH calls against R | identical | identical |

Dimensions matched and all bladderbatch outputs were finite. No fit raised an R
warning.

## Outcome

Version 0.1.0rc2 uses the projection calculation. It is closer to the exact answer,
removed two of three failures and harmed no control. A rerun of the
[stress study](stress-0.1.0rc2.csv) changed one result, seed 75108, from failed to
matched. Every error rate and sensitivity stayed the same.

Agreement with sva still fails where R rounds upward, as at 75111. That is not an
error in Surva. Do not adjust data to avoid ties.

## Reproduce

With the pinned R installation on PATH, from the repository root:

```sh
work=$(mktemp -d)
Rscript --vanilla reference/ties.R "$work/trace"
python reference/ties.py "$work/trace" "$work/out"
mkdir "$work/stress"
Rscript --vanilla reference/stress.R "$work/stress"
python reference/projection_controls.py "$work/stress" bladder.tar.gz "$work/controls.json"
```

The [bladderbatch report](bladder.md#reproduce) gives the archive download. Both
Python commands exit 1 because the archived failures remain. `ties.R` stops if its
observer changes a p-value or a posterior.

[ties.csv](ties.csv) has one row per input. Two complete runs gave identical
files. They used R 4.6.1, sva 3.60.0, Python 3.11, NumPy 2.4.6 and SciPy 1.17.1 on
Linux x86-64. Rounding directions can differ on other platforms or when other
rows are present, so the regression test fixes the p-values instead of relying on
them.
