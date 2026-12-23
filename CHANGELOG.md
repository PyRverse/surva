# Changelog

## 0.2.0rc1 (not yet released)

Known batches (ComBat, ComBat-seq), new samples (frozen SVA), labelled tables and faster fits. See
the [release page](docs/release-0.2.0rc1.md).

### New

- `combat`, a port of `ComBat` from sva 3.60.0: covariates, parametric and non-parametric
  priors, mean-only, reference batch, missing values, features constant within a batch and
  batches of one sample. See the [comparison with R](docs/combat.md) and
  [its limits](docs/support.md#combat).
- `combat_seq`, a port of `ComBat_seq` from sva 3.60.0 with the parts of edgeR 4.10.7 that it
  needs: group, covariates, `full_mod`, shrinkage of batch effects and dispersions, and random
  subsets of genes with a seed. It takes raw counts and returns whole numbers. See the
  comparisons with R ([first](docs/combatseq.md), [second](docs/combatseq-2.md)) and
  [its limits](docs/support.md#combat-seq).
- `fsva`, a port of `fsva` from sva 3.60.0, removes hidden effects from new samples
  (`method="fast"` or `"exact"`). See the [description and comparison](docs/fsva.md).
- `combat_seq` names genes whose model fit stopped far from the best one, which R does not.
- `combat_seq` uses a constant that edgeR 5.0.1 corrected. In rare genes with very little
  variation the old one made all corrected counts several times too high. `edger_4_10_7=True`
  gives the calculation of edgeR 4.10.7. See [the
  details](docs/bioc-3.24.md#the-corrected-constant-in-edger-501).
- `return_fit=True` of `combat` and `combat_seq` also returns the estimates. Both functions and
  `fsva` keep the labels of DataFrames.

### Changed

- **Samples and features are matched by name** when `data` and a design (or a `controls`
  Series) are pandas objects. Before, tables in a different order gave a wrong result without a
  message. Names that differ, repeat or are missing now raise an error, and so does a default
  integer index next to named samples or next to the same integers in another order. Two
  labelled designs must agree with each other. Results are still arrays, and input that was
  already aligned is read as before.
- Text and categories in `model` or `null_model` raise an error in every function. Before,
  labels such as "1", "2" and "3" were read as numbers without a message.
- Two constants in the smoothing of the local false discovery rate now have R's values. All
  results of the iterative method change slightly. Most differences from R became smaller; the
  known failure at seed 75111 remains. See [the results](docs/speed.md).
- **`sva` no longer stops with "local-FDR density became nonpositive".** With 96 samples
  this happened on 2% to 58% of the simulated data sets with the default five iterations, and on
  up to 99% with 50. R returned a result. Surva now handles such a density as R does. Where R's
  probabilities are above 1, which is very rare, Surva returns 1. See [negative densities](docs/real-effects.md#negative-densities).
- If every feature gets a weight of zero, `sva` still stops, and the error now
  [says why](docs/real-effects.md#where-surva-stops).
- `sva` is about 6 times faster and `estimate_n_sv` about 2.7 times at 20,000 features by 100
  samples, with less memory. Results agree with the slower code within 1e-10 for the space of
  the surrogates, and a seed gives the same number of surrogates.
- F tests give p = 1 to a feature that the null model explains up to rounding, for example one
  that a surrogate copies. Before, its p-value was random and could make a fit depend on the
  order of the samples.
- Unlike R, `combat_seq` centres and scales numeric covariates (`standardize=False` turns this
  off), and returns genes unchanged, with a warning, if a corrected count would be too large to
  be exact.

### Evidence

- The recorded comparisons were [repeated with Bioconductor 3.24](docs/bioc-3.24.md) (sva 3.62.1,
  edgeR 5.0.1). No call changed. 14 of 65 ComBat-seq cases fail because of rounding; it is 15 with
  3.23 and `edger_4_10_7=True`.
- [Public data](docs/public-data.md): ComBat and ComBat-seq agree on every new set with the pinned
  versions and with Bioconductor 3.24. 11 of 21 `svaseq` fits exceed a limit, mostly because of
  rounding in R.
- [False positives with real effects](docs/real-effects.md): the usual workflow can give too many,
  in R as well. Five iterations can be too few, and with 96 samples in which a hidden factor
  strongly related to the groups acts on every feature, more did not reliably help. The fits
  that used to stop have nominal rates if that relation is weak or absent, and not if it is strong.
- [False positives without real effects](docs/false-positives.md) were close to nominal.
- A [tutorial](docs/tutorial.md), [how results are judged against R](docs/acceptance.md) and
  [coming from R](docs/coming-from-r.md).

## 0.1.0rc2

- The nested F test uses the squared difference of the residuals instead of
  subtracting two sums. Exactly tied features now give p = 1. One of two
  low-count comparison failures is resolved (#20).
- Packaging metadata, platform tests and a self-contained README example.
  See [docs/release-0.1.0rc2.md](docs/release-0.1.0rc2.md).

## 0.1.0rc1 (not published)

Release candidate for dense SVA, supervised SVA, `svaseq`, nested-model F tests
and permutation dimension estimation. Not tagged or published.

- Automatic dimension selection is compared through the final fit with shared
  permutation schedules (#1, PR #11).
- Supervised SVA rejects insufficient control rows before computing matrix
  rank, including at the NumPy dependency floor (#8, PR #9).
- Installed wheels and source archives are tested in clean environments
  (#5, PR #7, contributed by zzh-bio).
- Public-cohort protocol and input checks for bladderbatch, with a Python port
  of the input rules and misalignment tests (#2, PRs #10 and #16).
- Seeded stress study covering partial confounding, low counts, tied and
  nearly repeated singular values, near-zero and mixed weights and deficient
  weighted rank (#4, PRs #13 and #17).
- Diagnosis of low-count projector differences at tied first-round tests,
  documented as a known limitation without runtime change (#12, PRs #14 and #15).
- Tie study tracing low-count differences to the most extreme first-round
  p-value, with a regression fixture. No runtime change (#20).
- bladderbatch comparison against sva 3.60.0 with machine-readable metrics
  (#3, PR #18).
- Release evidence, support matrix scope and notices updated (#6).

## 0.1.0a1

Initial implementation adapted from sva 3.60.0 with committed R reference
fixtures.
