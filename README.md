# Surva

Surva is a Python port of the R package [sva](https://bioconductor.org/packages/sva/). It
estimates hidden effects in expression data, such as unrecorded batches (`sva`, `svaseq`), removes
known batch effects (`combat`, `combat_seq`) and removes hidden effects from new samples
(`fsva`). It needs only NumPy and SciPy, not R. The numbers are
[compared with sva 3.60.0](https://github.com/PyRverse/surva/blob/main/docs/acceptance.md).

This is version **0.2.0rc1**, a release candidate that is not yet released. Surva is an independent
project. It is not made or endorsed by the authors of the R package.

## What is missing

- Two-step SVA, the Leek estimate of the number of surrogates, `vfilter`, `psva`, `qsva`,
  `sva_network` and `fstats`. [Coming from R](https://github.com/PyRverse/surva/blob/main/docs/coming-from-r.md)
  lists every R function.
- Exact agreement with R in every case. Small count data and fits that leave hardly any residual
  degrees of freedom exceed our limits
  ([public data](https://github.com/PyRverse/surva/blob/main/docs/public-data.md)). ComBat-seq can
  differ in some counts, and in many (up to a fifth in one test) when counts are very high. The
  differences are usually tiny, but
  [not always](https://github.com/PyRverse/surva/blob/main/docs/support.md#known-limitations).
- A review by an independent statistician, and comparisons with R on other systems than Linux.

## Small studies and strong hidden effects

**P-values with surrogates in the model can be too small, in Surva as in R.** The surrogates come
from the same data as the test. In
[simulations](https://github.com/PyRverse/surva/blob/main/docs/real-effects.md) with two groups of
12, real effects and a hidden factor related to the groups, 9.4% of the unaffected features had
p < 0.05 in place of 5%. More iterations (`n_iter=50`) gave 5.2%. With two groups of 48 and a
hidden factor that acts on every feature and is strongly related to the groups (correlation 0.6),
`sva` did not work in either tool: about 62% of the unaffected features had p < 0.05. Without a
relation to the groups the rate was 5%. Where a batch is recorded, use it in the model instead. A
result that matches R is not proof that it is right.

With a strong hidden factor and few features, `sva` can stop with an error where R returns a result.
That result can be [good or very bad](https://github.com/PyRverse/surva/blob/main/docs/real-effects.md#where-surva-stops).

## Install

Python 3.11 or newer is required. Until 0.2.0rc1 is released, install it from GitHub:

```bash
python -m pip install "surva @ git+https://github.com/PyRverse/surva"
```

The version on PyPI, 0.1.0rc2, has only `sva`, `svaseq`, `estimate_n_sv` and `f_pvalues`, and
reads tables by position.

## First example

```python
import numpy as np
from surva import f_pvalues, sva

# Simulate 500 features (rows) by 20 samples (columns) with a hidden batch.
rng = np.random.default_rng(1)
condition = np.repeat([0.0, 1.0], 10)  # One value per sample, in column order.
batch = np.tile([0.0, 1.0], 10)
expression = rng.normal(size=(500, 20))
expression[:50] += 2 * condition
expression[200:400] += 2 * batch

model = np.column_stack([np.ones(20), condition])
null_model = model[:, :1]

fit = sva(expression, model, null_model)
print(fit.n_sv)  # 1

# Put the surrogates into both models of the test.
p = f_pvalues(expression, np.column_stack([model, fit.sv]),
              np.column_stack([null_model, fit.sv]))
```

`fit.sv` has one row per sample and one column per surrogate. Their signs are arbitrary. `sva` does
not change the data. If the data and the models are pandas DataFrames, samples are
[matched by name](https://github.com/PyRverse/surva/blob/main/docs/support.md#labels).

If the batches are known, put them in the model of the test. For plots, clustering and tools
without a place for a batch, there are corrected tables:

```python
from surva import combat, combat_seq

corrected = combat(expression, batch, condition)  # Normalised values on a log scale.

counts = rng.negative_binomial(5, 0.05, size=(500, 20))
counts[200:400] *= 1 + batch.astype(int)
corrected_counts = combat_seq(counts, batch, condition)  # Raw counts.
```

**Do not test corrected values as if they were raw data.** Differences between groups can look
far more certain than they are
([Nygaard et al. 2016](https://doi.org/10.1093/biostatistics/kxv027),
[Li et al. 2023](https://doi.org/10.1093/biostatistics/kxab039)).

## More

- [Tutorial](https://github.com/PyRverse/surva/blob/main/docs/tutorial.md): from a table to a
  result that accounts for batches
- [Coming from R](https://github.com/PyRverse/surva/blob/main/docs/coming-from-r.md): functions,
  arguments and other Python tools
- [What is supported, and known limitations](https://github.com/PyRverse/surva/blob/main/docs/support.md)
- [How results are judged against R](https://github.com/PyRverse/surva/blob/main/docs/acceptance.md)
  and [all evidence for 0.2.0rc1](https://github.com/PyRverse/surva/blob/main/docs/release-0.2.0rc1.md)
- [Changelog](https://github.com/PyRverse/surva/blob/main/CHANGELOG.md) and
  [contributing](https://github.com/PyRverse/surva/blob/main/CONTRIBUTING.md)

Surva is licensed under **GPL-3.0-or-later**. It adapts work from sva (Artistic-2.0), and from edgeR and R
(GPL-2.0-or-later). See [NOTICE.md](https://github.com/PyRverse/surva/blob/main/NOTICE.md) and
[provenance](https://github.com/PyRverse/surva/blob/main/docs/provenance.md). Please cite the
original methods.
