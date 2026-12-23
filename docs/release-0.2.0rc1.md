# Release record for 0.2.0rc1

**Not yet released.** This page describes the state prepared for release. Nothing has been tagged
or uploaded. The reference is sva 3.60.0 with edgeR 4.10.7 (Bioconductor 3.23) in R 4.6.1. One
constant of ComBat-seq is that of [edgeR 5.0.1](bioc-3.24.md#the-corrected-constant-in-edger-501),
which corrected a mistake. `edger_4_10_7=True` gives the old one.

## What is new

- [`combat`](combat.md) and [`combat_seq`](combatseq.md) correct for known batches.
- [`fsva`](fsva.md) removes hidden effects from new samples.
- pandas tables are [matched by name](support.md#labels).
- Fits are several times [faster](speed.md#speed).
- A [tutorial](tutorial.md) and a page for people [coming from R](coming-from-r.md).

## Changed since 0.1.0rc2

Code written for 0.1.0rc2 can give other results or an error:

- Tables in a different order are now matched by name. Names that do not fit raise an error.
- Text and categories in a design raise an error, also if they look like numbers.
- Two smoothing constants now have R's values. All results of the iterative method change slightly.
- A feature that the null model explains up to rounding gets p = 1.
- `sva` no longer stops when the [density of the p-values is
  negative](real-effects.md#negative-densities).

The numerical defaults, such as five iterations and 20 permutations, are the same. The
[changelog](../CHANGELOG.md) has the full list.

## Evidence

| Study | Result |
| --- | --- |
| [ComBat](combat.md) | passed; simulated data and one microarray cohort |
| ComBat-seq, [first](combatseq.md) and [second](combatseq-2.md) set, with `edger_4_10_7=True` | 50 of 65 cases passed, **15 failed** |
| [Frozen SVA, corrected constants and speed](speed.md) | passed, except seed 75111 of the stress study |
| [Public data](public-data.md) | ComBat 16 of 16, ComBat-seq 7 of 7 with either edgeR, number of surrogates 4 of 4, `svaseq` 10 of 21; **11 failed** |
| [Bioconductor 3.24](bioc-3.24.md) | no new failure outside ComBat-seq, and no changed call; ComBat 165 of 165, ComBat-seq 51 of 65, **14 failed** |
| [False positives without real effects](false-positives.md) | rates near nominal; 2 of 300 comparisons with R **failed** |
| [False positives with real effects](real-effects.md) | **rates up to 9.4% in place of 5% with 24 samples and about 62% with 96**, in R too, if a hidden factor is strongly related to the groups; 46 of 5250 comparisons with R **failed**, 16 of them because Surva stops (530 and 500 before the correction) |
| [Fits that used to stop](real-effects.md#negative-densities) | nominal rates, **except with a hidden factor strongly related to the groups**; 161 of 8590 comparisons with R **failed**, 7 of them because Surva stops; no call changed |

## Known failures

- **False positives.** The usual workflow can give far too many if a hidden factor is related to the
  groups. Surva repeats R here.
- **An error where R returns a result.** `sva` stops if every feature gets a weight of zero. This
  can happen with a strong hidden factor, related to the groups or not, mostly with few features. With 200
  features it stopped 2% to 4% of the simulated data sets with a strong unrelated factor. R's
  results were good on some of them and very bad on others. See
  [where Surva stops](real-effects.md#where-surva-stops).
- **Posterior probabilities** exceed the limit of 1e-6 in about 2% of the fits in which nearly
  every feature depends on the hidden factor, almost always by less than 2e-4. The cause is
  [known](real-effects.md#agreement-with-r) and not corrected.
- **`svaseq` on small count data** exceeds the limits. No call changed, but many of those
  fits have no calls at all.
- **ComBat-seq** can differ from R in some counts, and in many (921 of 4,410 at worst) for very
  high ones, by less than 0.05% there. A fit can still stop far from the best one in nearly Poisson
  genes. `combat_seq` then warns, and such genes can
  [differ much more](bioc-3.24.md#with-the-corrected-constant) from R.
- Seed 75111 of the [stress study](stress.md) still exceeds 1e-7.

The [support page](support.md#known-limitations) describes each of them.

## Limits

- Comparisons with R ran on Linux x86-64 only.
- Missing: two-step SVA, the Leek estimate, `vfilter`, `psva`, `qsva`, `sva_network` and `fstats`.
- All studies were designed, run and judged within the project.

## Review

**No independent statistician has reviewed this version.**

## Before a release

- CI passes on the release commit: tests, Ruff and both archives in clean environments.
- The first README example runs from the built wheel.
- The README says how to install the version from PyPI.
- The changelog gets the date.
