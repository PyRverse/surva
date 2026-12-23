# Frozen SVA for new samples

`fsva` removes the hidden effects found in training data from samples that arrive later. It
ports `fsva` of sva 3.60.0; the method is by [Parker, Corrada Bravo and Leek
(2014)](https://doi.org/10.7717/peerj.561). The [tutorial](tutorial.md#7-new-samples) has an
example.

```python
result = fsva(data, model, fit, new_data, method="fast")
```

`data`, `model` and `fit` are the training data, its full design and the result of `sva`.
`result.new` is the corrected new data, `result.corrected` the corrected training data and
`result.new_sv` the surrogates of the new samples. In R these are `new`, `db` and `newsv`.

## Which method

- **"fast"** is the default, as in R. It scales the surrogates over the new samples, so the
  result for a sample depends on which others are passed with it. This works if the new
  samples are many and similar in mixture to the training samples.
- **"exact"** adds one new sample at a time to the training data. Samples do not affect each
  other. Use it for few samples, or when results must not change later.

Both assume that the hidden effects in the new samples are those of the training samples. A
new batch that the training data did not have is not removed. As after `combat`, corrected
values are not raw data: do not use them for group tests.

## Rules

- `data` must be the table that was given to `sva`. After `svaseq` pass
  `log(data + constant)`. A fit that does not belong to the data raises an error.
- If both tables are DataFrames, the new features are matched by name, by the
  [usual rules](support.md#labels), and the results are DataFrames.
- Fits with `controls` do not work, because they have no `pprob_b`. R stops there too.
- One new sample with "fast" is an error. R returns only missing values.
- If the fit has no surrogates, the data come back unchanged with a warning. R stops.

## Comparison with R

Run on 2026-12-23 under the [protocol](speed-protocol.md#3-frozen-sva), committed before the
Python code was written. An earlier trial version had agreed with R within about 1e-14, so
the limits were known to be realistic. All comparisons passed.

| Data | Start | Surrogates, both methods | Largest difference | Limit |
| --- | --- | --- | ---: | ---: |
| bladderbatch, 29 training and 28 new samples | R's fit | 1, 2, 3 | 3.2e-14 | 1e-10 |
| bladderbatch | Surva's own fit | 1, 2, 3 | 2.8e-10 | 1e-6 |
| Simulated, 24 training and 10 new samples | R's fit | 1, 2, 3 | 3.5e-14 | 1e-10 |
| Simulated | Surva's own fit | 1, 2, 3 | 3.6e-9 | 1e-6 |

The simulated comparison runs in the tests (`tests/test_fsva.py`). For bladderbatch every
case is in [`fsva-results.json`](fsva-results.json). R was not run again with reordered
samples, which the [general rules](acceptance.md) ask for, so its own rounding is not known
here. The comparison shows the same calculation as in R, not that prediction improves.

```sh
Rscript --vanilla reference/fsva.R tests/fixtures/fsva.json
python reference/fsva_bladder.py <bladderbatch_1.50.0.tar.gz> <new-file.json>
```
