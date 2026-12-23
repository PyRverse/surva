# Attribution and licensing notices

Surva is a modified native Python adaptation, released in 2026 by PyRverse
contributors under **GNU GPL version 3 or later**. The distinct name and this
notice identify it as a modified work; upstream authors do not endorse it.

## Bioconductor sva

The algorithms adapted in `src/surva/core.py`, `src/surva/_combat.py`,
`src/surva/_combat_seq.py`, `src/surva/_fsva.py` and `src/surva/_numerics.py` come from
sva 3.60.0, revision `87a4798db8134fd0952a516489dd555545a92d36`.
Upstream authors are Jeffrey T. Leek, W. Evan Johnson, Hilary S. Parker,
Elana J. Fertig, Andrew E. Jaffe, Yuqing Zhang, John D. Storey,
and Leonardo Collado Torres. Upstream is licensed **Artistic-2.0**; the complete
text is in `LICENSES/Artistic-2.0.txt`. The package source inspected did not
provide a separate package-level copyright notice beyond authorship and license
metadata; no additional ownership is inferred here.

Modifications include translation to Python, a new input-validation contract,
NumPy/SciPy linear algebra, dataclass results, fixed-shape zero-variable output,
integer-rank dimension estimation, explicit permutation schedules, a rewritten
ComBat (per-batch sums, blocked non-parametric averages on the log scale), a rewritten
ComBat-seq (all genes at once, in blocks, with numeric covariates standardised by
default), fits computed from blocks of features, frozen SVA with input checks, tests and
documentation. Original terms and attribution are retained. GPL
distribution of the modified version follows the alternative-license provision in
Artistic-2.0 section 4(c)(ii).

## edgeR, through csawpy

The files in `src/surva/_edger` were copied from the folder `src/csawpy/_edger` of
[PyRverse/csawpy](https://github.com/PyRverse/csawpy), revision
`6a6c4eaececec80ae462db141624e28bf20069b8`, and reduced to what ComBat-seq needs. They
are Copyright 2026 PyRverse contributors. csawpy as a whole is GPL-3.0-only, but the files
in that folder are derived only from edgeR, limma, locfit and R, and their author offers
them under **GPL-3.0-or-later**, as each file states. No other csawpy file and nothing from
csaw was used.

They are adapted from edgeR 4.10.7 (revision `27ba7b39d819e68df2ecdea9f32a4b6039b2a0b5`) by
Mark Robinson, Davis McCarthy, Yunshun Chen, Aaron Lun, Lizhong Chen, Gordon Smyth and the
edgeR contributors, licensed **GPL version 2 or later**: negative-binomial fits, Cox-Reid
adjusted likelihood, common and gene-wise dispersion and prior counts. `numerics.py` also
follows `optimize` and `spline` of the R stats package (The R Core Team, with code by
R. Brent, G. Forsythe, M. Malcolm and C. Moler; GPL version 2 or later).

Changes made in Surva: unused parts were removed, `genewise_dispersions` was added after
edgeR's `dispCoxReidInterpolateTagwise.R`, means that edgeR leaves unfinished are found
by bisection, and one constant of the deviance has the value corrected in edgeR 5.0.1.

## R stats

The density and smoothing numerical adaptation in `src/surva/_numerics.py` was
informed by R stats `density.R` and `smspline.R` (R 4.6.1 behavior, SVN 90187).
Copyright (C) 1995–2025 The R Core Team (`density.R`) and
Copyright (C) 1994–2025 The R Core Team (`smspline.R`). These sources are free
software under **GNU GPL version 2 or later** and come without warranty.
The complete upstream GPL-2 text is in `LICENSES/GPL-2.0.txt` and the GPL-3
distribution license is in `LICENSE`.

`src/surva/_combat_seq.py` follows the search rules of `qnbinom` in R 4.6.1 (nmath library,
Copyright (C) The R Core Team, GPL version 2 or later): the starting value and the allowance
for rounding.

Changes replace R's runtime routines with NumPy binning/FFT, SciPy cubic B-splines,
interval quadrature with R's constant 0.3330, generalized eigenvalue decomposition and bounded GCV
optimization. No R runtime or compiled R code is bundled.

## Reference data

The ComBat tests in `tests/test_combat.py` repeat simulated examples and expected values
from the sva test suite, under the same terms.

No upstream or public dataset is bundled. The optional ComBat-seq comparison downloads
counts from GEO series GSE48035 as prepared for the Griffith Lab RNA-seq course; only
aggregate numbers are kept. The optional bladderbatch comparison
downloads the Bioconductor bladderbatch 1.50.0 archive (Artistic-2.0), which
packages GEO series GSE3167. Its terms and the GEO disclaimer apply to that
input. See `docs/bladder-protocol.md`.

## Dependencies

NumPy and SciPy are separate runtime dependencies under BSD-style licenses.
They are not vendored into this repository. Binary wheels supplied by dependency
distributors can include further components with their own notices. Redistributors
must preserve the applicable notices for the dependency builds they ship. Dev-only
tools and R reference-generation dependencies retain their own licenses.

Complete project source and modifications accompany this distribution. No
warranty of numerical fitness or scientific validity is provided.

