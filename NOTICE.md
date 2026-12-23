# Attribution and licensing notices

Surva is a modified native Python adaptation, released in 2026 by PyRverse
contributors under **GNU GPL version 3 or later**. The distinct name and this
notice identify it as a modified work; upstream authors do not endorse it.

## Bioconductor sva

The algorithms adapted in `src/surva/core.py`, `src/surva/_combat.py`,
`src/surva/_fsva.py` and `src/surva/_numerics.py` come from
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
ComBat (per-batch sums, blocked non-parametric averages on the log scale), fits computed
from blocks of features, frozen SVA with input checks, tests and
documentation. Original terms and attribution are retained. GPL distribution of
the modified version follows the alternative-license provision in Artistic-2.0
section 4(c)(ii).

## R stats

The density and smoothing numerical adaptation in `src/surva/_numerics.py` was
informed by R stats `density.R` and `smspline.R` (R 4.6.1 behavior, SVN 90187).
Copyright (C) 1995–2025 The R Core Team (`density.R`) and
Copyright (C) 1994–2025 The R Core Team (`smspline.R`). These sources are free
software under **GNU GPL version 2 or later** and come without warranty.
The complete upstream GPL-2 text is in `LICENSES/GPL-2.0.txt` and the GPL-3
distribution license is in `LICENSE`.

Changes replace R's runtime routines with NumPy binning/FFT, SciPy cubic B-splines,
interval quadrature with R's constant 0.3330, generalized eigenvalue decomposition and bounded GCV
optimization. No R runtime or compiled R code is bundled.

## Reference data

The ComBat tests in `tests/test_combat.py` repeat simulated examples and expected values
from the sva test suite, under the same terms.

No upstream or public dataset is bundled. The optional bladderbatch comparison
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

