# From a table to a result that accounts for batches

This tutorial follows the order of the guide of the R package sva, in Python and with small
simulated data. It takes a few seconds to run and also needs pandas. `combat`, `combat_seq`
and `fsva` need version 0.2.0rc1.

If your data have batches, decide first what you know:

- **The batches are not recorded, or there may be other hidden effects:** estimate
  surrogate variables with `sva` and put them in the model (steps 2 to 4).
- **The batches are known:** put them in the model (step 5). Use `combat` if you need a
  corrected table, for example for a plot or clustering.
- **The data are counts:** use `svaseq` (step 6).

## 1. The data

The table has genes in rows and samples in columns, normalised and on a log scale. Here 100
of 1000 genes differ between the groups, and a batch changes about half of all genes.

```python
import numpy as np
import pandas as pd

rng = np.random.default_rng(1)
samples = [f"s{i + 1}" for i in range(24)]
genes = [f"gene{i + 1}" for i in range(1000)]
condition = pd.Series(np.repeat(["control", "treated"], 12), index=samples)
batch = pd.Series(np.tile(["A", "A", "B"], 8), index=samples)

effect = np.zeros(1000)
effect[:100] = rng.choice([-1.5, 1.5], 100)
shift = np.where(rng.random(1000) < 0.5, rng.normal(0, 1.5, 1000), 0)
values = rng.normal(8, 1.5, (1000, 1)) + rng.normal(0, 0.8, (1000, 24))
values += np.outer(effect, condition == "treated") + np.outer(shift, batch == "B")
expression = pd.DataFrame(values, index=genes, columns=samples)
```

Two designs are needed. The full model has everything you want to keep, here the condition.
The null model has the same columns without the condition. Both have an intercept.

```python
model = pd.get_dummies(condition, drop_first=True, dtype=float)
model.insert(0, "intercept", 1.0)
null_model = model[["intercept"]]
```

Text has to become 0/1 columns, as `get_dummies` does here. Categories raise an error, also
if they look like numbers. The rows of the designs are matched to the columns of the table
by sample name.

## 2. How many surrogate variables?

```python
from surva import estimate_n_sv

estimate = estimate_n_sv(expression, model)
print(estimate.n_sv)
```

This prints 1. The estimate compares the data with random permutations. If another `seed`
gives another number, say so in your report and check how much the results depend on it.

## 3. Estimate them

```python
from surva import sva

fit = sva(expression, model, null_model, n_sv=estimate.n_sv)
names = [f"sv{i + 1}" for i in range(fit.n_sv)]
surrogates = pd.DataFrame(fit.sv, index=samples, columns=names)
```

`sva` does not change the data. It returns one value per sample and surrogate. Here the
surrogate follows the batch that `sva` was not told about:

```python
hidden = np.corrcoef(surrogates["sv1"], batch == "B")[0, 1]
print(round(abs(hidden), 2))
```

This prints 1.0. The sign of a surrogate has no meaning.

## 4. Test with the surrogates in the model

Add the surrogates to both designs. `f_pvalues` compares the two designs for each gene, like
`f.pvalue` in R.

```python
from scipy.stats import false_discovery_control
from surva import f_pvalues


def discoveries(full, null):
    adjusted = false_discovery_control(f_pvalues(expression, full, null))
    return pd.Series(adjusted < 0.05, index=genes)


without = discoveries(model, null_model)
with_sv = discoveries(model.join(surrogates), null_model.join(surrogates))
print(without[:100].sum(), without[100:].sum())
print(with_sv[:100].sum(), with_sv[100:].sum())
```

Without the surrogate the test finds 75 of the 100 real differences, with it 86. Both have 2
or 3 false ones.

**The p-values can be too small.** The surrogates come from the same data as the test, which
the test does not know. In simulated data without any group effect this did little harm:
with 12 or 40 samples, 5.0 to 5.1% of the genes had p < 0.05
([false-positive study](false-positives.md)). In simulations with real effects and a hidden
effect related to the groups, 9.4% of the unaffected genes did, in R too. With `n_iter=50` in
place of 5 it was 5.2%, so compare both settings. With 96 samples and the same relation, more
iterations did not reliably help, and Surva often stopped with an error. Two settings that agree
can both be wrong ([study with real effects](real-effects.md)).

## 5. Known batches

If the batch is recorded, put it in both designs. This is the best choice for tests.

```python
known = pd.get_dummies(batch, prefix="batch", drop_first=True, dtype=float)
with_batch = discoveries(model.join(known), null_model.join(known))
print(with_batch[:100].sum(), with_batch[100:].sum())
```

This finds 87 real differences and 4 false ones. `combat` returns a corrected table instead:

```python
from surva import combat

corrected = combat(expression, batch, model[["treated"]])
```

Use it for plots, clustering or a tool that has no place for a batch. **Do not test the
corrected values as if they were raw data**: the test would not know that the batch was
removed, and its p-values can be too small. See [the limits of ComBat](support.md#combat).

## 6. Counts

`svaseq` takes counts and uses `log(counts + 1)`. It does not correct for sequencing depth,
so scale the samples first if their totals differ, and remove genes that are the same
everywhere.

```python
from surva import svaseq

mean = np.exp(expression.to_numpy() * 0.5)
counts = pd.DataFrame(rng.poisson(mean), index=genes, columns=samples)
counts = counts[counts.max(axis=1) > counts.min(axis=1)]

count_fit = svaseq(counts, model, null_model, n_sv=1)
count_model = model.join(pd.DataFrame(count_fit.sv, index=samples, columns=["sv1"]))
```

Give `count_model` to a tool made for counts, such as PyDESeq2, with the original counts.

If the batches of raw counts are known, `combat_seq` returns corrected whole numbers:

```python
from surva import combat_seq

raw = pd.DataFrame(rng.poisson(50, (200, 8)))
raw.loc[:, 4:] *= 2  # The second batch has twice the counts in every gene.
raw.loc[:99, 4:] *= 2  # Half of the genes have a further batch effect.
corrected_counts = combat_seq(raw, batch=[1, 1, 1, 1, 2, 2, 2, 2], group=list("abababab"))
```

Use the result for figures or clustering. For tests, use the raw counts and put the batch in
the model. See [the limits of ComBat-seq](support.md#combat-seq).

## 7. New samples

`fsva` removes the hidden effects found in one data set from samples that arrive later, for
example before a classifier is applied. It does not need their groups. Here every
other sample of the table plays the training data.

```python
from surva import fsva

old = list(expression.columns[::2])
new = list(expression.columns[1::2])
training_fit = sva(expression[old], model.loc[old], null_model.loc[old], n_sv=1)
frozen = fsva(expression[old], model.loc[old], training_fit, expression[new], method="exact")
print(frozen.new.shape)
```

`frozen.new` is the corrected table of the new samples and `frozen.corrected` that of the old
ones. The default, `method="fast"`, is quicker, but its result for one sample depends on the
other new samples, so use "exact" for few or single samples. See
[frozen SVA](fsva.md).

## What to report

State the version of Surva, both designs, how the number of surrogates was chosen (with the
seed) and the test. Do not call the data "batch corrected" if only the model changed.
