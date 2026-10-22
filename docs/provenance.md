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
  `src/sva.c`. The IRW, BE, control-weighting and monotone local-FDR operations
  are adapted here. Package metadata declares **Artistic-2.0**.
- Authors credited in upstream metadata: Jeffrey T. Leek, W. Evan Johnson,
  Hilary S. Parker, Elana J. Fertig, Andrew E. Jaffe, Yuqing Zhang,
  John D. Storey, and Leonardo Collado Torres.

Primary method references:

- Leek JT and Storey JD (2007), *Capturing Heterogeneity in Gene Expression
  Studies by Surrogate Variable Analysis*,
  <https://doi.org/10.1371/journal.pgen.0030161>.
- Leek JT (2014), *svaseq: removing batch effects and other unwanted noise from
  sequencing data*, <https://doi.org/10.1093/nar/gku864>.
- Leek JT et al. (2012), *The sva package for removing batch effects and other
  unwanted variation in high-throughput experiments*,
  <https://doi.org/10.1093/bioinformatics/bts034>.

## R stats numerical reference

R **4.6.1**, SVN revision **90187**, supplied the reference `density` and
`smooth.spline` behavior. Their R source was inspected from the installed runtime
and the [R source mirror](https://github.com/wch/r-source/tree/trunk/src/library/stats).
Relevant paths are `src/library/stats/R/density.R` and `R/smspline.R`.
They declare **GPL-2.0-or-later**, copyright R Core Team (density header
1995–2025; spline header 1994–2025 at inspection).

Surva's `_numerics.py` follows the density binning/grid rules, default bandwidth,
probit transform, reduced knot construction and GCV smoothing approach. Its
linear algebra, quadrature and optimizer are SciPy calls, not copied R Fortran
binaries. The numerical adaptation is distributed under GPL-3.0-or-later;
upstream notices and both upstream license texts are included.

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
iterative reweighted SVA path, with explicit numerical and validation boundaries.

