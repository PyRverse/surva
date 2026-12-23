# Release record for 0.2.0rc1

**Not yet released.** This page describes the state prepared for release. Nothing has been tagged
or uploaded. The reference is sva 3.60.0 with edgeR 4.10.7 (Bioconductor 3.23) in R 4.6.1.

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

The numerical defaults, such as five iterations and 20 permutations, are the same. The
[changelog](../CHANGELOG.md) has the full list.

## Evidence

| Study | Result |
| --- | --- |
| [ComBat](combat.md) | passed; simulated data and one microarray cohort |
| ComBat-seq, [first](combatseq.md) and [second](combatseq-2.md) set | 50 of 65 cases passed, **15 failed** |
| [Frozen SVA, corrected constants and speed](speed.md) | passed, except seed 75111 of the stress study |
| [Public data](public-data.md) | ComBat 16 of 16, ComBat-seq 7 of 7, number of surrogates 4 of 4, `svaseq` 10 of 21; **11 failed** |
| [Bioconductor 3.24](bioc-3.24.md) | no new failure outside ComBat-seq, and no changed call; ComBat 165 of 165, ComBat-seq 51 of 65, **14 failed** |
| [False positives without real effects](false-positives.md) | rates near nominal; 2 of 300 comparisons with R **failed** |
| [False positives with real effects](real-effects.md) | **rates up to 9.4% in place of 5% with 24 samples and about 62% with 96**, in R too; 168 of 2250 comparisons with R **failed** |

## Known failures

- **False positives.** The usual workflow can give far too many if a hidden factor is related to the
  groups. Surva repeats R here.
- **Errors where R returns a result.** Surva stopped on 11% to 58% of the simulated data sets with
  96 samples. See [where Surva stops](real-effects.md#where-surva-stops).
- **`svaseq` on small count data** exceeds the limits. No call changed, but many of those
  fits have no calls at all.
- **ComBat-seq** can differ from R in a few counts, more often for very high ones, and
  Surva keeps a mistake of the pinned edgeR 4.10.7 that edgeR 5.0.1 corrected. In one simulated
  gene of low variation this changed a count from 1,670 to 7,594. See
  [the constant](bioc-3.24.md#the-corrected-constant-in-edger-501).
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
