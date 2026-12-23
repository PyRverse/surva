# Source and fixture provenance

This is a source-informed adaptation, not a clean-room implementation. No code
from the independently developed pySVA repositories was copied.

## SVA reference

- Package: **sva 3.60.0**, Bioconductor 3.23.
- Official distribution: <https://bioconductor.org/packages/sva/>.
- Official Git endpoint: <https://git.bioconductor.org/packages/sva>.
- Bioconductor mirror revision:
  [`87a4798db8134fd0952a516489dd555545a92d36`](https://github.com/bioc/sva/tree/87a4798db8134fd0952a516489dd555545a92d36).
- Source paths inspected: `R/sva.R`, `R/svaseq.R`, `R/ssva.R`,
  `R/irwsva.build.R`, `R/f.pvalue.R`, `R/num.sv.R`, `R/helper.R`, and
  `src/sva.c`, and `R/fsva.R` for `src/surva/_fsva.py`. The IRW, BE, control-weighting and monotone local-FDR operations
  are adapted here. ComBat is adapted from `R/ComBat.R` and the functions `aprior`,
  `bprior`, `postmean`, `postvar`, `it.sol`, `int.eprior` and `Beta.NA` in `R/helper.R`.
  ComBat-seq is adapted from `R/ComBat_seq.R` and the functions `monte_carlo_int_NB` and
  `match_quantiles` in `R/helper_seq.R`.
  `tests/test_combat.py` ports the ideas, simulated data and published values of
  `tests/testthat/test_combat_sim.R`, `test_combat_errors.R` and
  `test_combat_bladderbatch.R`. Package metadata declares **Artistic-2.0**.
- Authors credited in upstream metadata: Jeffrey T. Leek, W. Evan Johnson,
  Hilary S. Parker, Elana J. Fertig, Andrew E. Jaffe, Yuqing Zhang,
  John D. Storey, and Leonardo Collado Torres.

Primary method references:

- Leek JT and Storey JD (2007), *Capturing Heterogeneity in Gene Expression
  Studies by Surrogate Variable Analysis*,
  <https://doi.org/10.1371/journal.pgen.0030161>.
- Johnson WE, Li C and Rabinovic A (2007), *Adjusting batch effects in microarray
  expression data using empirical Bayes methods*, Biostatistics 8(1):118-127,
  <https://doi.org/10.1093/biostatistics/kxj037>. This is the ComBat method.
- Zhang Y, Parmigiani G and Johnson WE (2020), *ComBat-seq: batch effect adjustment for
  RNA-seq count data*, NAR Genomics and Bioinformatics 2(3):lqaa078,
  <https://doi.org/10.1093/nargab/lqaa078>.
- Leek JT (2014), *svaseq: removing batch effects and other unwanted noise from
  sequencing data*, <https://doi.org/10.1093/nar/gku864>.
- Leek JT et al. (2012), *The sva package for removing batch effects and other
  unwanted variation in high-throughput experiments*,
  <https://doi.org/10.1093/bioinformatics/bts034>.

## R stats numerical reference

R **4.6.1**, SVN revision **90187**, supplied the reference `density` and
`smooth.spline` behavior. Their R source was inspected from the installed runtime
and the [R source mirror](https://github.com/wch/r-source/tree/trunk/src/library/stats).
Relevant paths are `src/library/stats/R/density.R` and `R/smspline.R`, and `src/sbart.c` and
`src/sgram.f` for the two constants of the smoothing step. `sbart.c`
credits the GAMFIT sources and Finbarr O'Sullivan. No code was copied from them.
They declare **GPL-2.0-or-later**, copyright R Core Team (density header
1995–2025; spline header 1994–2025 at inspection).

Surva's `_numerics.py` follows the density binning/grid rules, default bandwidth,
probit transform, reduced knot construction and GCV smoothing approach. Its
linear algebra, quadrature and optimizer are SciPy calls, not copied R Fortran
binaries. The numerical adaptation is distributed under GPL-3.0-or-later;
upstream notices and both upstream license texts are included.

## edgeR reference for ComBat-seq

`ComBat_seq` calls edgeR for dispersions and model fits. Surva's version is in
`src/surva/_edger`. It was copied from the `_edger` folder of
[PyRverse/csawpy](https://github.com/PyRverse/csawpy) at revision
`6a6c4eaececec80ae462db141624e28bf20069b8`, whose files are derived only from edgeR, limma,
locfit and R and are offered under GPL-3.0-or-later by the same maintainer. Unused parts were
removed. No other csawpy file was used.

- Package: **edgeR 4.10.7**, Bioconductor 3.23, revision
  `27ba7b39d819e68df2ecdea9f32a4b6039b2a0b5`, **GPL-2.0-or-later**.
- Source paths: `src/glm.c`, `src/compute_nbdev.c`, `src/compute_apl.c`,
  `src/add_prior_count.c`, `src/interpolator.c`, `src/fmm_spline.c`, `R/dispCoxReid.R`,
  `R/dispCoxReidInterpolateTagwise.R`, `R/adjustedProfileLik.R`, `R/estimateGLMCommonDisp.R`,
  `R/estimateGLMTagwiseDisp.R`, `R/glmfit.R` and the `mglm*.R` files.
- `brent_minimum` follows `Brent_fmin` behind R's `optimize`, and `CubicSpline` follows
  `fmm_spline`. `_quantile` in `_combat_seq.py` follows the rules of `qnbinom`. All three are
  part of R (GPL-2.0-or-later).
- Methods: McCarthy DJ, Chen Y and Smyth GK (2012), <https://doi.org/10.1093/nar/gks042>.

## Synthetic reference generation

[`reference/generate.R`](../reference/generate.R) calls the installed R functions
directly with fixed synthetic data and seeds. It records package versions in
[`tests/fixtures/provenance.json`](../tests/fixtures/provenance.json). No patient
data, external experiment, or upstream package dataset is bundled. JSON files
are generated numerical observations; their generator is original project code.
[`validation-results.json`](validation-results.json) records fixture SHA-256 values.

The dimension fixture replays R's row-wise `sample.int` draws using a fixed seed
and verifies that its explicit schedule recovers the actual `num.sv` result.
This separates algorithm comparison from RNG differences.

## Stress and public-cohort references

[`reference/stress.R`](../reference/stress.R) and
[`reference/stress_spectrum.R`](../reference/stress_spectrum.R) generate
seeded synthetic data and call sva 3.60.0 directly. Their results are archived
as CSV files in `docs/`. The bladderbatch comparison
([`reference/bladder.R`](../reference/bladder.R)) reads the public
bladderbatch 1.50.0 archive (Artistic-2.0; GEO series GSE3167) after checking
its SHA-256. The expression data and sample metadata are not bundled. Raw
outputs stay in a temporary directory and only aggregate metrics and probe
identifiers are archived in [`bladder-results.json`](bladder-results.json).
[`reference/check_inputs.py`](../reference/check_inputs.py) is original
project code that ports the input rules of
[`reference/check_bladder.R`](../reference/check_bladder.R).

## ComBat references

[`reference/combat.R`](../reference/combat.R) simulates data, calls `ComBat` of sva 3.60.0
and writes `tests/fixtures/combat.json`. It also repeats the simulated data of the upstream
tests. [`reference/combat_underflow.R`](../reference/combat_underflow.R) writes
`tests/fixtures/combat_underflow.json`, a small case in which R returns `NaN`.
[`reference/combat_bladder.R`](../reference/combat_bladder.R) runs the same function
on bladderbatch. As above, that data and its corrected values are not bundled; only
aggregate numbers are in [`combat-results.json`](combat-results.json).

## Frozen SVA, smoothing and simulation studies

[`reference/fsva.R`](../reference/fsva.R) and
[`reference/smoothing.R`](../reference/smoothing.R) simulate data, call sva 3.60.0 and write
`tests/fixtures/fsva.json` and `tests/fixtures/smoothing.json`.
[`reference/fsva_bladder.R`](../reference/fsva_bladder.R) uses bladderbatch as described above.
[`reference/false_positives.py`](../reference/false_positives.py) simulates its own data. The
tutorial follows the order of the sva vignette; its text, code and data are original.

## ComBat-seq references

[`reference/combatseq.R`](../reference/combatseq.R) simulates counts, calls `ComBat_seq` of sva
3.60.0 and writes `tests/fixtures/combatseq.json`, or larger runs to a temporary directory.
[`reference/combatseq_record.R`](../reference/combatseq_record.R) wraps two edgeR functions to
record the estimates that `ComBat_seq` does not return.
[`reference/combatseq_griffith.R`](../reference/combatseq_griffith.R) runs it on public counts:
the [Griffith Lab RNA-seq course](https://rnabio.org/) subset of GEO series
[GSE48035](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48035). The course
site is CC BY-SA 4.0, but the count file has no license statement of its own, so neither the
counts nor the corrected counts are bundled. Only aggregate numbers are in
[`combatseq-results.json`](combatseq-results.json) and
[`combatseq-results-2.json`](combatseq-results-2.json).
[`reference/combatseq_second.R`](../reference/combatseq_second.R) writes the simulated references
of the [second comparison](combatseq-2.md), with `tests/fixtures/combatseq_second.json`.

## Public data of the 0.2.0rc1 comparisons

[`reference/public_data.R`](../reference/public_data.R) checks the SHA-256 of each download and
analyses it with sva. No data and no corrected values are bundled; only aggregate numbers and the
rows and samples of differing cells are in
[`public-data-results.json`](public-data-results.json).

| Data | Source |
| --- | --- |
| griffith | as [above](#combat-seq-references) |
| zebrafish | Bioconductor zebrafishRNASeq 1.34.0 |
| airway | Bioconductor airway 1.34.0 |
| pasilla | Bioconductor pasilla 1.42.0 |
| olf, imr90 | Bioconductor HarmanData 1.42.0 |
| bottomly | count table and sample table of [ReCount](http://bowtie-bio.sourceforge.net/recount/index.shtml) |

The [rerun with Bioconductor 3.24](bioc-3.24.md) used sva 3.62.1 and edgeR 5.0.1 as references.
The C source of edgeR 5.0.1 (GPL-2.0-or-later) was compared with that of 4.10.7 to explain
differences. One corrected constant was taken over from it, 2/3 in the deviance near the Poisson
limit (`src/compute_nbdev.c`), and nothing else.
[`reference/edger_constant.R`](../reference/edger_constant.R) fits one simulated gene with either
version and prints numbers used in `tests/test_combat_seq.py`.
[`reference/edger_dispersions.R`](../reference/edger_dispersions.R) does the same for the dispersions
of one simulated batch.

## Existing Python work

Python SVA work already exists. This project makes no claim to be the first:

- [InMoose](https://inmoose.readthedocs.io/en/latest/) documents `pycombat_norm`
  and `pycombat_seq`; these overlap the batch-adjustment part of the R package.
- [narayananr/pySVA](https://github.com/narayananr/pySVA) provides an independently
  implemented weighted bootstrap/BIC approach. It is not the numerical reference
  used here and no code was reused.
- [illumination-k/pysva](https://github.com/illumination-k/pysva) includes dimension
  estimation work. Its inspected revision `dce3cdbe4f92f883caff1d620c4bca9f9e5879a8`
  had no functional `svaseq` implementation; that is a revision-specific statement,
  not a claim about future coverage or maintenance.

Surva's distinct scope here is a native, reference-checked implementation of the
iterative reweighted SVA path, of ComBat with all its numerical options and of ComBat-seq,
with explicit numerical and validation boundaries.
