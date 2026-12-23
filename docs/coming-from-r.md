# Coming from R

This page is for users of the Bioconductor package sva. It lists all 17
functions exported by sva 3.60.0; sva 3.62.1 exports the same ones. Surva is an independent
port and covers only part of the package. The [tutorial](tutorial.md) shows a whole analysis
in Python.

- **supported**: does the same job; agreement with R has been checked on the
  [recorded comparisons](validation.md).
- **different**: the job can be done, but the call or the result differs.
- **partial**: some options are missing.
- **missing**: not available.

| R function | Python | Status | Notes |
| --- | --- | --- | --- |
| `sva` | `sva` | partial | `irw` and `supervised` only. No `two-step`, `vfilter` or `numSVmethod="leek"` |
| `svaseq` | `svaseq` | partial | As `sva`, on `log(data + constant)` |
| `num.sv` | `estimate_n_sv` | partial | `method="be"` only, no `vfilter`; returns the statistics as well as the number |
| `f.pvalue` | `f_pvalues` | supported | Constant features raise an error |
| `irwsva.build` | `sva(..., n_sv=k)` | supported | `B` is `n_iter` |
| `ssva` | `sva(..., controls=c, n_sv=k)` | supported | |
| `empirical.controls` | `sva(..., n_sv=k).pprob_gam` | different | No function of its own. Use `svaseq` for `type="counts"`. R ignores the `mod0` and `B` you pass; Surva uses them |
| `fstats` | none | missing | `f_pvalues` returns p-values only |
| `ComBat` | `combat` | supported | Needs 0.2.0rc1. All numerical options; no prior plots and no parallel backend |
| `ComBat_seq` | `combat_seq` | supported | Needs 0.2.0rc1. All options; the random genes of `gene.subset.n` differ from R. Numeric covariates are standardised by default. Some counts can [differ](support.md#combat-seq), more of them if counts are very high |
| `fsva` | `fsva` | supported | Needs 0.2.0rc1. `method="fast"` and `"exact"`; see [frozen SVA](fsva.md) |
| `psva` | none | missing | |
| `qsva` | none | missing | |
| `read.degradation.matrix` | none | missing | |
| `sva_network` | none | missing | |
| `sva.check` | none | missing | |
| `twostepsva.build` | none | missing | |

## Arguments and defaults

| R | Python | Difference |
| --- | --- | --- |
| `dat` | `data` | Features in rows and samples in columns, as in R |
| `mod`, `mod0` | `model`, `null_model` | Numeric matrices; there are no formulas. Text and categories raise an error, also if they look like numbers (from 0.2.0rc1 on). By default the null is the first model column, as in R |
| `n.sv` | `n_sv` | Estimated when omitted, as in R |
| `B` in `sva`, `svaseq` | `n_iter` | Default 5 in both |
| `B` in `num.sv` | `n_permutations` | Default 20 in both. It can also be set in `sva` and `svaseq` |
| `seed` in `num.sv` | `seed` | Python uses 0 unless told otherwise. The same seed gives different permutations in R and Python; pass `permutations` to share them |
| `controls` | `controls` | The same probabilities from 0 to 1. Both tools switch to supervised SVA |
| `constant` | `constant` | Default 1 in both |

### fsva

`fsva(dbdat, mod, sv, newdat)` becomes `fsva(data, model, fit, new_data)`, with the same
`method`. In the result, `db`, `new` and `newsv` are `corrected`, `new` and `new_sv`. One new
sample with "fast" is an error in Surva and gives only missing values in R.

### ComBat

`ComBat(dat, batch, mod)` becomes `combat(data, batch, model)`. The other arguments must be
given by name.

| R | Python | Difference |
| --- | --- | --- |
| `dat` | `data` | A matrix or DataFrame. NaN marks missing values, as `NA` does in R |
| `batch` | `batch` | Text, numbers, a list or a Series. Unused categories are ignored; in R they cause an error |
| `mod` | `model` | A numeric matrix or one covariate. An intercept is dropped, as in R. Text and categories raise an error: turn them into 0/1 columns first, leaving out one category |
| `par.prior` | `par_prior` | Default `True`, as in R |
| `mean.only` | `mean_only` | Default `False`, as in R. A batch of one sample switches it on, in Surva with a warning |
| `ref.batch` | `ref_batch` | Must have the type of the labels: `2` and `"2"` are different |
| `prior.plots` | none | Use `return_fit=True` and plot the estimates and priors yourself |
| `BPPARAM` | none | Runs in one process |

With `return_fit=True` the result is a `ComBatFit`. `corrected` is the matrix. In R's
names, `gamma_hat`, `delta_hat`, `gamma_star`, `delta_star`, `gamma_bar`, `t2`, `a_prior`
and `b_prior` are the variables inside `ComBat`, which R does not return.

### ComBat-seq

`ComBat_seq(counts, batch, group)` becomes `combat_seq(counts, batch, group)`.

| R | Python | Difference |
| --- | --- | --- |
| `counts` | `counts` | Whole numbers only. A DataFrame works; R returns a malformed result for a data frame |
| `batch` | `batch` | Unused categories are ignored |
| `group` | `group` | Categories, as in R, also if they are numbers |
| `covar_mod` | `covariates` | A numeric matrix, or a DataFrame whose text and categorical columns are expanded as R does. Columns of ones are dropped, as in R |
| none | `standardize` | Default `True`: numeric covariates other than 0/1 columns are centred and scaled. `False` uses them as R does; see [why](support.md#combat-seq) |
| `full_mod` | `full_mod` | Default `True`, as in R |
| `shrink`, `shrink.disp` | `shrink`, `shrink_disp` | Default `False`, as in R |
| `gene.subset.n` | `gene_subset_n` | Random genes are drawn with `seed`. The same seed gives other genes than in R |
| none | `edger_4_10_7` | Default `False`. `True` repeats a [mistake](bioc-3.24.md#the-corrected-constant-in-edger-501) of edgeR 4.10.7, for comparisons with results of that version |
| none | `return_fit` | Also returns the batch effects and dispersions |

R prints progress messages; Surva does not.

### Newer Bioconductor versions

Surva is pinned to Bioconductor 3.23. Against [3.24](bioc-3.24.md) no call changed, and only
ComBat-seq has differences, all small. Its default follows edgeR 5.0.1 of Bioconductor 3.24 in
[one constant](bioc-3.24.md#the-corrected-constant-in-edger-501) that was wrong in edgeR 4.10.7.
`edger_4_10_7=True` gives the old value.

## Names

R's sva does not compare the column names of `dat` with the row names of `mod`.
Surva does when both are pandas DataFrames. **This needs version 0.2.0rc1.** In
0.1.0rc2 tables are read by position too, so align them yourself first, for example with
`model = model.loc[data.columns]`.

- The rows of `model` and `null_model` are matched to the columns of `data`, and a
  `controls` Series to its rows. A different order is corrected.
- Names that differ, repeat or are missing raise an error that shows the first few.
- A design with the default index 0, 1, 2, ... next to named samples also raises an
  error, because its order cannot be checked. If the rows are in the order of the
  columns, write `model.index = data.columns`. The same applies if one table has the
  labels 0, 1, 2, ... and the other has the same integers in another order.
- Two labelled designs must agree with each other even if `data` is a plain array.
- A labelled table next to a plain array is read by position. So are plain arrays.
- For `combat`, a `batch` Series and a `model` DataFrame or Series are matched to the
  columns of `data` by the same rules. For `combat_seq`, so are `batch`, `group` and
  `covariates`.
- `combat`, `combat_seq` and `fsva` return DataFrames with the labels of the input if it was
  one. `fsva` matches the rows of `new_data` to those of `data`. Other results are plain
  arrays in the order of `data`. To label them, use
  `pd.DataFrame(fit.sv, index=data.columns)` or
  `pd.Series(fit.pprob_gam, index=data.index)`.

## Outputs

- `sva` returns an object, so `svobj$sv` becomes `fit.sv`, and `pprob.gam`,
  `pprob.b` and `n.sv` become `pprob_gam`, `pprob_b` and `n_sv`.
- The sign of a surrogate is arbitrary in both tools. Compare the space they span.
- With zero surrogates `fit.sv` has shape `(samples, 0)`. R's `svaseq` returns the
  single number 0 there.
- Surva raises errors for some input that R accepts, such as constant features or a
  null model without an intercept.

The [support page](support.md#deliberate-differences-and-numerical-choices) has the
full list of deliberate differences.

## Other Python tools

We looked at these in December 2026. Versions and behaviour can change.

| Need | Tool | What we found |
| --- | --- | --- |
| ComBat | [InMoose](https://inmoose.readthedocs.io/en/latest/) 0.9.1 | Differs from R on bladderbatch by up to 0.28 log2 units without a covariate, 0.30 with one and 0.56 with batches of 2 to 4 samples. Dividing variances by n instead of n - 1 explains the first of these |
| ComBat | [Scanpy](https://scanpy.readthedocs.io/) 1.13.1 | Within 6.2e-5 of R in one comparison and 5e-4 in another. Parametric only; no reference batch or mean-only option. Version 1.13.1 needs Python 3.13 or newer. The older 1.11.5 gave badly wrong values with a categorical covariate |
| ComBat | neuroCombat 0.2.12 | Within 1.6e-8 of R on batches of ordinary size. Released in 2021; its reference batch option fails with current NumPy |
| ComBat, ComBat-seq | combatlearn 2.4.0 | Not run by us |
| ComBat-seq | InMoose 0.9.1 | Same counts as R without a group. With a group, from no differences to 2.5% of counts, depending on the data |
| Surrogate variables | pylimma 0.3.0 | Has limma's `wsva`, a related but simpler method than sva |

All three ComBat tools we ran also change features that are constant within a batch,
which R leaves alone. In the test with very small batches this moved a few features by
up to 0.45, while Scanpy and neuroCombat agreed with R within 1.9e-4 on all others.
These were exploratory comparisons and are not archived in this repository. A few small
GitHub projects cover parts of SVA or use other algorithms; see [existing Python
work](provenance.md#existing-python-work). We found no other usable Python version of
sva's iteratively reweighted method, which does not prove that there is none.
