# SPDX-License-Identifier: GPL-3.0-or-later
"""The negative-binomial parts of edgeR that ComBat-seq needs, in NumPy and SciPy.

Copied from the ``_edger`` folder of PyRverse/csawpy (files offered under GPL-3.0-or-later by
their author, derived only from edgeR, limma, locfit and R) and reduced to what is used here.
Adapted there from edgeR 4.10.7 and the C code of the R stats package, both GPL (>= 2) and
credited in NOTICE.md. Nothing here comes from csaw. The gene-wise dispersions were added in
Surva, from the same version of edgeR.

- ``nb``: model fits, Cox-Reid adjusted likelihood and dispersions
- ``numerics``: one-dimensional search and cubic splines with the rules of R

These functions expect checked arrays with one row for each gene. Counts are floats. Offsets
are natural logs, one for each sample or a full matrix. A dispersion is a single number, one
value for each row, or a full matrix.
"""
