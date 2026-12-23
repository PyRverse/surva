# Support matrix

This matrix describes version 0.2.0rc1, which is [not yet released](release-0.2.0rc1.md).
“Needs 0.2.0rc1” marks what 0.1.0rc2 does not have. “Reference checked” means compared with sva
3.60.0 in R 4.6.1, on committed synthetic examples unless a page is named. It does not mean
universal parity or downstream biological calibration. See [validation](validation.md) for
tolerances and limitations.

Evidence beyond the synthetic examples: the [stress study](stress.md) (confounding, low counts,
nearly repeated singular values, near-zero and mixed weights, deficient weighted rank), the
[bladderbatch](bladder.md) microarray cohort, [seven more public data sets](public-data.md) and a
[rerun with Bioconductor 3.24](bioc-3.24.md).

| Feature | Implemented | Reference checked | Boundary |
| --- | --- | --- | --- |
| IRW SVA, fixed dimension | Yes | 1 and 2 variables; 3 and 5 iterations | Dense finite matrix, >=2 nonconstant features; warnings below 100 features |
| `svaseq` | Yes | Counts, `constant=1`, 2 variables | Moderated natural log only; no library normalization |
| Supervised SVA | Yes | Mixed 0, 0.5 and 1 controls, 2 variables | Requires sufficient independent weighted feature directions |
| Zero-variable result | Yes | R zero-selection case | Always a samples-by-0 matrix, including svaseq |
| Nested-model F tests | Yes | Intercept, group and continuous covariate | Full-rank nested designs; intercept in null |
| Probit local FDR, private helper | Yes | Mixture p-values, ties, 0/1; exercised in IRW | Fixed upstream defaults, 512-point density, GCV spline |
| BE dimension estimate | Yes | 12 shared row-wise permutation replicates | Integer model rank; NumPy RNG differs from R |
| Automatic dimension followed by SVA | Yes | Shared schedule through fitted projectors, 0 and 2 selected | Estimated dimension must fit residual degrees of freedom |
| Custom positive `svaseq` constant | Yes | Automatic selection with constant=2.5 | Other constants lack direct comparison |
| Negative-control dimension estimation | Yes, standard estimator | BE on full matrix then supervised fit | Controls affect the fit only |
| Feature variance filtering (`vfilter`) | No | No | Filter explicitly and preserve alignment yourself |
| Two-step SVA / Leek dimension estimator | No | No | Rejected / absent |
| ComBat | Needs 0.2.0rc1 | All options and their combinations, simulated data and three microarray cohorts ([first](combat.md), [others](public-data.md)) | Log-scale data; see [ComBat](#combat) |
| ComBat-seq | Needs 0.2.0rc1 | Simulated runs ([first](combatseq.md), [second](combatseq-2.md)) and three public RNA-seq data sets ([one](combatseq.md), [two](public-data.md)) | Raw counts, two or more samples per batch; see [ComBat-seq](#combat-seq) |
| Frozen SVA, `fsva` | Needs 0.2.0rc1 | "fast" and "exact", 1 to 3 surrogates, simulated data and [one microarray cohort](fsva.md) | Fits of the iterative method; "fast" needs two or more new samples |
| qsva | No | No | Outside this release |
| Matching samples and features by name | Needs 0.2.0rc1 | Not applicable | pandas objects on both sides; plain arrays are positional |
| Sparse, missing-data or out-of-core inputs | No | No | Dense numeric arrays only. `combat` accepts missing values |
| R RNG compatibility, bitwise equality | No | No | Supply a common permutation schedule instead |

## Outside the release scope

The following are not part of 0.2.0rc1: variance filtering (`vfilter`), two-step SVA, the Leek
dimension estimator, quality SVA (`qsva`), `psva`, `sva_network`, sparse, missing-data or
out-of-core inputs, R RNG compatibility and bitwise equality with R. Surva also has no
Bioconductor object layer and makes no power, FDR-calibration or large-data performance claims.
The [false-positive study](false-positives.md) and the [timings](speed.md#speed) show what was
measured.

## Scope decision on ComBat

The maintainer decided in December 2026 that ComBat and ComBat-seq belong in Surva.
They were outside its scope before. Both need 0.2.0rc1. See [coming from
R](coming-from-r.md#other-python-tools) for other tools that have them.

## ComBat

`combat` follows `ComBat` of sva 3.60.0 with all its numerical options. The
[comparison](combat.md) lists what was checked. Prior plots and parallel backends are not
included.

**Do not treat corrected values as raw data.** A later test does not know that batch
effects were estimated and removed, so it counts too many degrees of freedom. If the
groups are spread unevenly over the batches and `model` protects them, group differences
can look far more certain than they are, even if there are none ([Nygaard, Rødland and
Hovig 2016](https://doi.org/10.1093/biostatistics/kxv027)). Without `model`, part of the
real difference is removed instead. For tests, use the original data and put the batch in
the model. If groups and batches coincide completely, no method can separate them, and
`combat` raises an error if the group is in `model`. Without it `combat` cannot notice.

What the data must look like:

- Normalised values on a log-like scale. Counts are not checked for and not suitable; use
  [`combat_seq`](#combat-seq).
- At least two batches, and at least two features that vary within every batch.
- At least two values per feature in every batch, or one with `mean_only=True`. A
  reference batch always needs two. Surva names the features and batch that fall short.

Behaviour of R that Surva keeps:

- Features constant within any batch of two or more samples are returned unchanged, here
  with a warning. A batch in which the feature has a missing value does not count.
- One missing value in any adjusted feature changes the variance divisor from n to n - 1
  for **all** features. With 18 samples this changes every pooled variance by 6%.
- A batch of one sample switches the whole run to `mean_only=True`, here with a warning.
- The parametric iterations stop when the largest change, divided by the signed old value,
  is at most 1e-4. The result depends on this rule: it is an approximation, not the exact
  solution, and changes in negative values are not noticed.

What differs from R:

- R stops with unclear messages, or returns values made of rounding errors, for a single
  batch, missing batch labels, too few values in a batch, a reference batch of one sample,
  features that batch and covariates explain completely, no residual degrees of freedom,
  and infinite or extremely large values. Surva raises an error that says what is wrong.
- Text and categories in `model` raise an error, also if they look like numbers, such as
  "1", "2" and "3". R rejects text too, but reads the codes of a factor as numbers.
- In non-parametric mode R's likelihood can underflow, and R then returns `NaN`. With 700
  samples per batch this happened to every value. In small batches it happens to single
  features whose batch effect or variance is far from that of all others: R gives `NaN` for
  that feature in that batch. A [small example](../reference/combat_underflow.R) has batches
  of 9 and 6 samples. Surva works with logarithms and gives a value, without a message.
- If the variance estimates of a batch are the same for all features, R stops. Surva uses
  that shared value.
- Covariates on very different scales make R stop; Surva accepts them.

The non-parametric mode compares every feature with every other. It runs in blocks, so its
memory stays bounded, but time grows with the square of the number of features.

## ComBat-seq

`combat_seq` follows `ComBat_seq` of sva 3.60.0, with the dispersions and model fits of edgeR
4.10.7 and one constant corrected as in edgeR 5.0.1. The [first](combatseq.md) and
[second](combatseq-2.md) comparisons list what was checked.

**Do not treat corrected counts as raw data.** They are whole numbers and look like raw
counts, so tools such as DESeq2 and edgeR accept them without a message. Those tools do not
know that batch effects were estimated and removed, and that `group` was protected while doing
so. Any correction before the analysis makes the corrected samples depend on each other, and
ignoring this can exaggerate or hide differences between groups, depending on the design and
the batch effects ([Li et al. 2023](https://doi.org/10.1093/biostatistics/kxab039)). For
ComBat on log-scale data the exaggeration was largest when groups are spread unevenly over the
batches ([Nygaard et al. 2016](https://doi.org/10.1093/biostatistics/kxv027)). Surva has not
measured the size of the effect for ComBat-seq. For tests, use the raw counts and put the batch
in the model. Corrected counts are for plots, clustering and tools that cannot take a batch.

What the data must look like:

- Raw counts: whole numbers, not normalised, no missing or negative values. Library sizes are
  accounted for inside. Round estimated counts, such as those of Salmon, first.
- At least two batches with at least two samples each.
- Groups and covariates that are not confounded with batch.
- At least two genes with counts in every batch.

Behaviour of R that Surva keeps:

- Genes with only zeros in a batch are returned unchanged. Surva warns if such a gene has
  counts in another batch, because its batch effect stays in the data.
- `group` is a set of categories, also if it holds numbers.
- A batch with too few samples for the group and covariates, or in which they cannot be
  separated, gets one dispersion for all genes, estimated without them. With two samples per
  batch this is always so if a group or covariate is used.
- Counts of 0 and 1 are never changed, and neither are counts in the upper 0.01% of the
  distribution fitted to them.
- **Outliers are not protected.** A single very large count usually inflates the dispersion
  fitted to its batch. It is then not in the upper 0.01% and can change a lot, and small counts
  of the same gene can rise in all batches. In one test with eight samples, the gene
  1, 2, 0, 3, 1, 0, 2, 289188 became 1, 46, 0, 162, 1, 0, 2, 2608 in both tools.
- Designs without residual degrees of freedom are accepted.
- With `shrink=True` a gene keeps its own estimates if the likelihood under every other gene is
  too small for double precision. In simulations this started at about a hundred samples per
  batch, earlier for higher counts. Those genes are then not shrunk.
- `shrink=True` compares every gene with every other. Time grows with the square of the number
  of genes.

What differs from R:

- **Numeric covariates are centred and scaled by default.** ComBat-seq estimates the batch
  effects at the point where all covariates are zero, and adds prior counts there. For height,
  age or a calendar year that point is far from the data, and some genes with few reads then get
  absurd counts. In one simulation with height in centimetres, R turned a count of 4 into
  78,508,579,638,878 without a warning, although no input count was above 8,178.
  Standardising leaves the model itself unchanged. `standardize=False` uses the values as they
  are, as R does. Columns that hold only 0 and 1, and expanded categories, are never changed.
  To get the default in R, pass covariates through `scale()` first.
- A gene is returned unchanged, with a warning that names it, if a corrected count would be too
  large to be an exact whole number (2^53). This happens when a few extreme counts decide the
  fit. In our tests R did not finish on such data within a minute. The gene is False in
  `adjusted` of the fit.
- A warning names genes that have a corrected count more than 100 times their largest count.
  The result is still returned, as R does without a warning. Leave such genes out.
- **One constant in the model fits is that of edgeR 5.0.1.** edgeR 4.10.7 has 0 where 2/3 is
  right, by a mistake. This affects dispersions below 1e-4. Usually a few counts change a little,
  but in one simulated gene all were about 4.5 times too high. `edger_4_10_7=True` gives the old
  value. See [the details](bioc-3.24.md#the-corrected-constant-in-edger-501).
- A warning names genes whose model fit stopped far from the best one, that is, more than one
  standard error of the score away from the maximum of the likelihood. R says nothing. **This can
  also happen with the corrected constant**, though not in our recorded comparisons. The
  [example](bioc-3.24.md#with-the-corrected-constant) has nearly Poisson counts and one extreme count
  in another gene. The counts of such genes can be useless, and can differ from edgeR 5.0.1 by far
  more than rounding.
- `gene_subset_n` draws random genes with NumPy and `seed`. **R's random genes cannot be
  reproduced.** Without this argument nothing is random. `gene_subset_n` and `shrink_disp`
  raise an error without `shrink=True`, where R ignores them.
- Non-integer counts raise an error. R accepts them.
- A single batch, missing labels, confounded groups or covariates, samples or batches without
  usable counts, and fewer than two usable genes raise an error that says what is wrong. R stops
  in most of these cases, partly with unclear messages.
- Text in an array of covariates raises an error; in a DataFrame it is expanded as in R.
- Text categories are sorted by character code. R sorts them by the rules of the language in
  use. The first one is the baseline, which is not expected to matter beyond rounding.
- When edgeR fits the mean of one group of very dispersed counts and does not finish in 50
  steps, it returns a value that was never set. Surva finds the mean by bisection. With extreme
  outliers this [changed many counts](combatseq-2.md#extreme-outliers).

**Corrected counts can differ from R in some cells.** Rounding can decide the estimated
dispersion, and all counts of a batch depend on it. This happened

- with numeric covariates that were not standardised, very unequal sequencing depth, and counts
  with almost no variation beyond Poisson noise: in 1 to 126 cells of 40,000 to 72,000. Most
  differences were one count; the largest was 59, in a corrected count of about 26,000;
- **with high counts, about 100,000 and more, in ordinary designs.** The share of cells can be
  much larger, at worst 921 of 4,410. The differences are small for such counts: at most 270, and
  below 0.05% of the count.

R itself often changes in these cases when its samples are reordered, but not always as much. The
[first](combatseq.md#where-r-and-surva-differ) and [second](combatseq-2.md) comparisons have the
numbers.

## Rule for bugs in the R package

By default Surva follows R, including behaviour that looks like a bug, and documents
it. The exception is behaviour that would silently mislead the user. There Surva is
safe by default and offers R's behaviour as an option. The rule applies to new work.
The differences listed below came before it and are kept.

An example is [one wrong constant](bioc-3.24.md#the-corrected-constant-in-edger-501) in edgeR
4.10.7, which `combat_seq` repeats only with `edger_4_10_7=True`.

## Labels

If `data` is a DataFrame, the rows of a DataFrame `model` or `null_model` are matched
to its columns, and a `controls` Series to its rows. Both sides must have the same
names, each once. A different order is corrected; anything else raises `ValueError`
with the first few names.

A default index (0, 1, 2, ...) next to named samples raises an error too. Reading it by
position would hide the mistake that matching is meant to catch. Set
`model.index = data.columns` if the order is right, or pass arrays. The same error is
raised when one side has the labels 0, 1, 2, ... in that order and the other has the same integers in
another order, because the first may be plain row numbers. Other integer labels, such as
sample numbers 101 to 120, are matched as names. If `data` is an array, two labelled
designs must have the same labels in the same order, since the data cannot say which
order is right.

`combat` applies the same rules to a `batch` Series and to `model`, `combat_seq` to `batch`,
`group` and `covariates`, and `fsva` to the rows of `new_data` and `data`.

Everything else is positional, including one labelled input next to plain arrays. The
indices in `permutations` are sample positions in `data`. Result arrays follow the order
of `data`; `combat`, `combat_seq` and `fsva` return a DataFrame if they were given one. Labels
are recognised on pandas objects only; pandas is not required.

## API return values

`sva` and `svaseq` return an `SVAResult` containing `sv`, `pprob_gam`, `pprob_b`,
`n_sv`, `method`, and `n_iter`. The probability arrays correspond to feature
association with latent variation and biological variables in the upstream
algorithm; they are not calibrated discovery probabilities for arbitrary data.
For supervised SVA, `pprob_gam` is a copy of the supplied controls and `pprob_b`
is `None`. Surrogate vectors have unit norms, matching the reference convention.

`estimate_n_sv` returns a `DimensionEstimate` containing the selected `n_sv`,
monotonized component `pvalues`, `observed` singular-value proportions,
`permuted` proportions, and `n_permutations`. It uses the upstream 0.1 threshold.

`combat` returns the corrected matrix, or with `return_fit=True` a `ComBatFit` that adds
the estimates and prior parameters of each batch.

`combat_seq` returns the corrected counts, or with `return_fit=True` a `ComBatSeqFit` that adds
the batch effects and dispersions.
`fsva` returns an `FSVAResult` with `corrected`, `new` and `new_sv`.

## Deliberate differences and numerical choices

1. QR residual projection and SVD replace normal-equation inversion and covariance
   eigendecomposition in 0.1.0rc2. Since then the fits and the dimension estimate use the
   samples x samples cross-product, unless it is too inaccurate; then the decomposition of
   the data itself is used. R uses the cross-product in its fits. See [speed](speed.md).
   Well-conditioned reference fixtures agree within recorded tolerances. With nearly repeated singular values at the requested dimension,
   individual directions are not identifiable and can differ from sva. See the
   [stress study](stress.md#spectrum-cases-nearly-repeated-values-and-mixed-weights).
2. The local-FDR density grid follows R's post-4.4 coordinate convention. SciPy
   solves a penalized cubic B-spline fit with generalized cross-validation.
   The optimization solver differs from R's Fortran solver, so small probability
   and subspace differences remain. No bitwise equality is claimed.
3. Dimension estimation uses the integer column rank. Upstream computes
   `ceiling(trace(H))`, which can round a trace slightly above an integer to the
   next rank. Surva avoids that observed off-by-one behavior. A balanced design
   without this issue is used for the direct BE comparison.
4. Surva validates inputs and fails on constant features, invalid controls,
   deficient designs and insufficient weighted rank. It does not preserve upstream warnings,
   errors or arbitrary zero-weight
   eigenvectors as compatibility behavior.
5. Surva standardizes a zero-variable result to a samples-by-0 matrix. Upstream
   `svaseq` uses a different zero case. Surva's default random seed is 0; R's RNG
   defaults and sequence are not emulated.
6. The F test squares the difference of the two residuals. R subtracts two sums of
   squares, which loses accuracy for tied features. See the [tie study](ties.md). If the null
   model explains a feature up to rounding, p is 1. R returns a rounding result, often also 1.
7. Labelled tables are matched by name, see [Labels](#labels). R does not compare names.
   Pass plain arrays to get R's reading by position.
8. For supervised SVA with zero surrogates, Surva returns the supplied controls as
   `pprob_gam`. R's `sva` returns zeros, while its `ssva` returns the controls.
9. `combat` gives clear errors or a safe result where R fails or returns rounding errors.
   The cases are listed under [ComBat](#combat).
10. Text and categories in a design raise an error, also if they look like numbers.
11. `fsva` raises an error for one new sample with "fast", where R returns missing values,
    and for a fit that does not belong to the data. Without surrogates it returns the data
    unchanged with a warning, where R stops.
12. `combat_seq` standardises numeric covariates by default, leaves genes unchanged that it
    cannot correct, rejects input that R accepts or fails on without a clear message, and
    draws other random genes. It uses the constant that edgeR 5.0.1 corrected, unless
    `edger_4_10_7=True`. The cases are listed under [ComBat-seq](#combat-seq).
13. If the smoothed density of the p-values is negative at the smallest of them, R's `sva` returns
    a probability above 1. Surva returns 1 for these features and R's values for all others. This was
    seen only in constructed p-values. Everywhere else a negative density is handled as in R. See
    [negative densities](real-effects.md#negative-densities).
14. If every feature gets a weight of zero, no surrogate can be estimated and `sva` raises an
    error. R continues with arbitrary directions. See
    [where Surva stops](real-effects.md#where-surva-stops).

## Known limitations

- **A surrogate can become a copy of one feature.** This happened when one surrogate was
  forced on data without a hidden effect, and 7 of 300 such
  [comparisons](false-positives.md#comparison-with-r) with R failed: four because nothing but
  rounding was left of the copied feature, one because this made Surva's surrogate depend on
  the sample order, one because of rounding in R, and one because Surva stops where R returns
  an unstable result. Surva now gives such a feature p = 1, which resolved the first five. The
  other two remain. Surva does not warn about a copy. Do not fit surrogates when the estimated
  number is zero.
- **Tests with surrogates in the model can give too many false positives, as in R.** In
  [simulations with real effects](real-effects.md) and a hidden factor related to the groups, 9.4%
  of the unaffected features had p < 0.05 in place of 5%. Five iterations, the default of both
  tools, were too few: `n_iter=50` gave 5.2%. With 96 samples and the same strong relation the
  rate was about 62% in both tools, and more iterations did not reliably help. Without the
  relation it was [5%](real-effects.md#96-samples-with-a-weaker-relation-or-none). Rates were
  close to nominal in data [without any group effect](false-positives.md).
- **`sva` stops if every feature gets a weight of zero**, with "posterior weights support fewer
  surrogate directions than n_sv". No feature is then left to learn the surrogates from. This
  happens if no p-value of the group is 0.8 or more. A strong hidden factor can cause it, related to
  the groups or not, mostly with few features: with 200 features it stopped 2% to 4% of the
  simulated data sets with a strong unrelated factor. **R returns a result there, which can be
  [good or very bad](real-effects.md#where-surva-stops).** The same error stopped 3 of 1000
  [small data sets](false-positives.md) without a hidden effect, on which one surrogate was forced,
  because no feature seemed to depend on it. An earlier error, "local-FDR density became nonpositive", also stopped
  good fits and [is gone](real-effects.md#negative-densities).
- **Posterior probabilities can differ from R if nearly every feature depends on the hidden
  factor.** This broke the limit of 1e-6 in about 2% of such fits, by less than 2e-4 in all but one.
  That one had not settled after 50 iterations and differed by 0.015. No call changed. These are the
  largest differences seen in simulations, not bounds: for constructed p-values with a very narrow
  peak the local FDR differed by 0.018. The
  [main cause](real-effects.md#agreement-with-r) is known: R smooths with the last strength that it
  tried and Surva with the best one.
- **Small or nearly saturated fits on real counts can exceed our limits.** In a recorded
  [comparison on four public count sets](public-data.md), 11 of 21 `svaseq` fits failed at least
  one limit, 5 of them the 1e-7 limit for the projection matrix. The fits with a handful of
  samples failed most. No call at a false discovery rate of 0.05 changed, but 6 of the 11 have
  no calls in either tool. In 9 of the 11 the cause is rounding in R's F test. Leave more than one
  or two residual degrees of freedom: with one left, p-values differed by up to 0.0078, and R's
  own by 0.020 when its samples were reordered. This replaces an exploratory comparison, not
  archived, in which 6 of 16 fits exceeded 1e-7. It was made before the smoothing constants were
  corrected.
- **Two smoothing constants differed from R** in 0.1.0rc2 and affected every IRW fit
  slightly. They are corrected since, and most errors against R fell. The failure at seed
  75111 below remains. See [the results](speed.md#two-smoothing-constants).
- **Low-count IRW projectors can exceed the 1e-7 gate (#12).** In the
  synthetic [stress study](stress.md), `svaseq` projector differences
  against sva 3.60.0 were 1.59e-6 at seed 75108 and 6.62e-7 at seed 75111.
  The original 1e-7 gate and the failing rows in [stress.csv](stress.csv)
  are retained. In each failing seed the most discrepant first-round
  feature has exactly equal group means after transformation, so its
  exact group-test p-value is one. Cancellation moves one implementation's
  p-value slightly below one and the probit step near p = 1 amplifies the
  difference. Ties are not sufficient for a failure: the most discrepant
  feature is exactly tied in 5 of 20 low-count seeds, and 3 of those 5 pass
  the gate. At seed 75111 Python returns p = 1 exactly and the residual
  difference comes from cancellation in the R reference. See the
  [diagnostic](stress.md#first-round-low-count-diagnostic-for-12) and
  [low-trace.csv](low-trace.csv).
  The [tie study](ties.md) (#20) shows that the tie matters when it is the
  most extreme p-value, because it then sets the density grid for every feature.
  Since 0.1.0rc2 the F test avoids this cancellation, and seed 75108
  [passes](stress-0.1.0rc2.csv). Seed 75111 still fails because R rounds
  there. Low-count inputs whose features have exactly
  tied group means may not agree with sva within 1e-7.
