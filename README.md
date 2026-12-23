# Surva

**Native Python surrogate variable analysis.** Surva estimates hidden nuisance
covariates while protecting effects specified in a biological model. It implements
the iterative reweighted SVA algorithm, supervised SVA, the `svaseq` moderated-log
path, and Buja–Eyuboglu permutation dimension estimation. After 0.1.0rc2 (on GitHub,
not yet released) it also has ComBat and ComBat-seq, which remove known batch effects, and
frozen SVA, which removes hidden effects from new samples. The
[tutorial](https://github.com/PyRverse/surva/blob/main/docs/tutorial.md) goes from a table
to a result that accounts for batches.

Version **0.1.0rc2** is a release candidate of a bounded research implementation
adapted from [Bioconductor sva 3.60.0](https://bioconductor.org/packages/sva/).
It has numerical comparisons against real R output on committed synthetic
fixtures, a seeded stress study and one public microarray cohort. That evidence
does not establish equivalence for all datasets or replace scientific validation.
See the [support matrix](https://github.com/PyRverse/surva/blob/main/docs/support.md), [validation evidence](https://github.com/PyRverse/surva/blob/main/docs/validation.md),
[release evidence](https://github.com/PyRverse/surva/blob/main/docs/release-0.1.0rc2.md) and [changelog](https://github.com/PyRverse/surva/blob/main/CHANGELOG.md).

## What works and what is missing

Surva is an independent port. It is not made or endorsed by the authors of the R
package. It follows sva 3.60.0 from Bioconductor 3.23.

**Works:** `sva` with its default iterative method, supervised SVA, `svaseq`, the
default estimate of the number of surrogates (`num.sv`), the F test (`f.pvalue`) and,
after 0.1.0rc2, `ComBat`, `ComBat_seq` and `fsva`.

**Missing or limited:**

- Two-step SVA and the Leek estimate are missing. Surva does not replace the whole R
  package.
- On real RNA-seq counts, differences from R can exceed our 1e-7 limit. They grow when
  few residual degrees of freedom are left.
- False positives have been studied only in simple simulated data. Without any group effect
  the workflow kept its error rates close to nominal ([study](https://github.com/PyRverse/surva/blob/main/docs/false-positives.md)). In a smaller
  study with real effects 7.9% of the unaffected features had p < 0.05, not 5%. Agreement
  with R does not show that false positives are controlled. In a small pilot, three other
  PyRverse ports, run with settings that match R, largely repeated the false positives
  of their R packages. The pilot did not include sva.
- Comparisons with R were made on Linux only, and no independent statistician has
  reviewed the package.

See [coming from R](https://github.com/PyRverse/surva/blob/main/docs/coming-from-r.md) for every R function and its Python counterpart, and
[how results are judged against R](https://github.com/PyRverse/surva/blob/main/docs/acceptance.md).

## Install

Python 3.11 or newer is required.

```bash
python -m pip install surva==0.1.0rc2
```

Runtime dependencies are NumPy and SciPy. R is used only to regenerate reference
fixtures.

## Use

```python
import numpy as np
from surva import sva

# Simulate 500 features (rows) by 20 samples (columns) with a hidden batch.
rng = np.random.default_rng(1)
condition = np.repeat([0.0, 1.0], 10)  # One value per sample, in column order.
batch = np.tile([0.0, 1.0], 10)
expression = rng.normal(size=(500, 20))
expression[:50] += 2 * condition
expression[200:400] += 2 * batch

model = np.column_stack([np.ones(expression.shape[1]), condition])
null_model = model[:, :1]

fit = sva(expression, model, null_model, n_sv=1)
augmented_model = np.column_stack([model, fit.sv])
```

`fit.sv` has shape `(samples, n_sv)`. Include these covariates in a downstream
model appropriate to the assay. `sva` does not return a “batch-corrected” matrix.
Surrogate signs are arbitrary; compare subspaces, not signed vectors.

**In version 0.1.0rc2, samples and features are read by position, also in pandas
tables. Align them first, for example with `model = model.loc[data.columns]`.**

After 0.1.0rc2 (on GitHub, not yet released), plain arrays are still read by position.
If the data and the design are both pandas DataFrames, the rows of the design are
matched by name to the columns of the data, and a `controls` Series to its rows. A
different order is corrected. Names that differ, repeat or are missing raise an error,
and so does a default 0, 1, 2, ... index next to named samples or next to the same
numbers in another order. Results are always arrays in the order of the data.

### Known batches: ComBat

If the batches are known, `combat` returns a corrected matrix. This continues the example
above and needs a version after 0.1.0rc2.

```python
from surva import combat

corrected = combat(expression, batch, condition)
```

`batch` has one label per sample, as text or numbers. The third argument holds covariates
whose effects should be kept. Options are `par_prior=False`, `mean_only=True` and
`ref_batch=`. A DataFrame gives a DataFrame with the same labels, and NaN marks missing
values. The data must be normalised and on a log-like scale.

**Do not test the corrected values as if they were raw data.** If the groups are spread
unevenly over the batches, differences between groups can look far more certain than they
are ([Nygaard et al. 2016](https://doi.org/10.1093/biostatistics/kxv027)). For tests, keep
the original data and put the batch in the model. See
[the limits of ComBat](https://github.com/PyRverse/surva/blob/main/docs/support.md#combat).

### Known batches in raw counts: ComBat-seq

Use `combat_seq` for raw counts, such as RNA-seq read counts. It fits a negative-binomial model
to each gene and returns whole numbers again. This continues the example above.

```python
from surva import combat_seq

counts = rng.negative_binomial(5, 0.05, size=(500, 20))
counts[200:400] *= 1 + batch.astype(int)
corrected_counts = combat_seq(counts, batch, condition)
```

The third argument is the biological group. Its values are always categories. Other effects to
keep go into `covariates=`. Numeric ones are centred and scaled by default, because R's use of
them as they are can give absurd counts. Every batch needs two samples or more. Genes that have
only zeros in a batch are returned unchanged. DataFrames keep their labels.

**The warning above applies to corrected counts too.** They look like raw counts and any
count-based test accepts them, but the test does not know that a batch effect was estimated,
with the group in the model. Differences between groups can look more certain than they are
([Li et al. 2023](https://doi.org/10.1093/biostatistics/kxab039)). For tests, keep the raw
counts and put the batch in the model. See
[the limits of ComBat-seq](https://github.com/PyRverse/surva/blob/main/docs/support.md#combat-seq)
and the comparisons with R ([first](https://github.com/PyRverse/surva/blob/main/docs/combatseq.md),
[second](https://github.com/PyRverse/surva/blob/main/docs/combatseq-2.md)).

### More options

Run [the complete synthetic example](https://github.com/PyRverse/surva/blob/main/examples/quickstart.py):

```bash
python examples/quickstart.py
```

For a nonnegative assay matrix use `svaseq(counts, model, null_model, n_sv=2)`;
this applies `log(counts + 1)` before SVA. It does not normalize library sizes.
For supervised SVA, pass `controls=probabilities`, one value per feature in
`[0, 1]`; 1 identifies a negative control expected to reflect nuisance variation.
Controls multiply the data directly, as in upstream `ssva`.

If `n_sv` is omitted, Surva uses the permutation estimator with 20 permutations
and a reproducible NumPy seed of 0. For an auditable estimate:

```python
from surva import estimate_n_sv

estimate = estimate_n_sv(expression, model, n_permutations=100, seed=42)
fit = sva(expression, model, null_model, n_sv=estimate.n_sv)
```

A fixed NumPy seed does not reproduce R's random draws. Shared explicit
permutation schedules are supported for cross-language validation.

## Scope and interpretation

Models must be full rank and nested, with an intercept in the null model and
positive residual degrees of freedom after adding surrogates. Filter constant
features before IRW. Missing values (except in `combat`), sparse inputs, unsupported
methods and degenerate weighted fits are rejected. Surva cannot identify confounded
biological and nuisance effects from a design that does not distinguish them.

The package has no two-step SVA, Leek dimension estimation, feature
filtering, or a full Bioconductor object/API layer. Existing Python tools already cover
some related functionality; see
[alternatives and provenance](https://github.com/PyRverse/surva/blob/main/docs/provenance.md).

## Development and attribution

```bash
python -m pip install -e '.[dev]'
pytest -q
ruff check .
python reference/measure.py
python -m build
```

Read [CONTRIBUTING.md](https://github.com/PyRverse/surva/blob/main/CONTRIBUTING.md) before extending numerical scope.
Surva is **GPL-3.0-or-later**: its SVA adaptation includes Artistic-2.0 upstream
work, and its edgeR and R stats numerical adaptations include GPL-2.0-or-later
upstream work. [NOTICE.md](https://github.com/PyRverse/surva/blob/main/NOTICE.md) records attribution and modifications; complete
license texts are included. Surva is an independent PyRverse project and does
not imply upstream endorsement.

