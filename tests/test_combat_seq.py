"""ComBat-seq against sva 3.60.0 on simulated counts, and the behaviour that differs from R.

The limits are those of docs/combatseq-protocol.md.
"""

import json
import tracemalloc
import warnings
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

from surva import ComBatSeqFit, combat_seq
from surva import _combat_seq as module
from surva._edger import nb
from surva._edger.numerics import brent_minimum

REFERENCE = json.loads((Path(__file__).parent / "fixtures/combatseq.json").read_text())
# With numeric covariates edgeR's fits stop at a point that depends on rounding, so R's own
# common dispersions change by about 1e-4 of their value when the samples are reordered. These
# comparisons fail the limit of 1e-6; see docs/combatseq.md.
NOISY = {"numeric_covariates", "text_covariates_only"}


def case_name(case):
    subset = case.get("gene_subset_n")
    return "-".join([case["data"], *["group_ignored"] * (not case["full_mod"]),
                     *["shrink"] * case["shrink"], *["shrink_disp"] * case["shrink_disp"],
                     *["all_other_genes"] * (subset is not None)])


def columns(covariates):
    """Expand the covariates of the fixture by hand, so that pandas is not needed."""
    if covariates is None:
        return None
    if isinstance(covariates, str):
        covariates = REFERENCE["covariates"][covariates]
    parts = []
    for values in covariates.values():
        if isinstance(values[0], str):
            parts += [[value == level for value in values] for level in sorted(set(values))[1:]]
        else:
            parts.append(values)
    return np.array(parts, dtype=float).T


def inputs(case):
    data = REFERENCE["datasets"][case["data"]]
    options = {key: case.get(key) for key in ("full_mod", "shrink", "shrink_disp",
                                              "gene_subset_n")}
    return (np.array(data["counts"]), data["batch"], data.get("group"),
            columns(data.get("covariates"))), options


@pytest.mark.filterwarnings("ignore:.*only zeros in others")
@pytest.mark.parametrize("case", REFERENCE["cases"], ids=case_name)
def test_matches_r(case, monkeypatch):
    (counts, *design), options = inputs(case)
    before = counts.copy()
    if case["data"] in NOISY:
        # Which cells move by one could differ between machines, so allow for a few here. The
        # report requires all to be equal. Given R's dispersions they must be equal here too.
        free = combat_seq(counts, *design, **options)
        assert np.sum(free != case["corrected"]) <= 5
        given = iter(zip(case["common_dispersion"], np.transpose(case["dispersion"]), strict=True))
        monkeypatch.setattr(module, "_batch_dispersions", lambda *_: next(given))
    fit = combat_seq(counts, *design, **options, return_fit=True)
    np.testing.assert_array_equal(fit.corrected, case["corrected"])
    assert fit.corrected.dtype == np.int64
    np.testing.assert_array_equal(counts, before)
    assert not fit.adjusted[[4, 8]].any()
    np.testing.assert_array_equal(fit.corrected[~fit.adjusted], counts[~fit.adjusted])
    if case["data"] == "nearly_poisson":  # One of the two is almost zero: 1e-8.
        np.testing.assert_allclose(fit.common_dispersion, case["common_dispersion"], atol=1e-7)
    elif case["data"] not in NOISY:
        np.testing.assert_allclose(fit.common_dispersion, case["common_dispersion"], rtol=1e-6)


@pytest.fixture
def example():
    rng = np.random.default_rng(21)
    batch, group = np.repeat([1, 2], 6), np.tile([0, 1], 6)
    mean = np.exp(rng.normal(4, 1, size=(80, 1)) + rng.normal(0, 0.6, size=(80, 2))[:, batch - 1])
    return rng.negative_binomial(5, 5 / (5 + mean)), batch, group


def test_fit_holds_the_estimates(example):
    counts, batch, group = example
    counts[3, :6] = 0
    with pytest.warns(UserWarning, match="1 gene with counts in some batches"):
        fit = combat_seq(counts, batch, group, shrink=True, return_fit=True)
    assert isinstance(fit, ComBatSeqFit) and fit.batches == [1, 2]
    np.testing.assert_array_equal(np.flatnonzero(~fit.adjusted), [3])
    for value in (fit.dispersion, fit.dispersion_star, fit.gamma_hat, fit.gamma_star):
        assert value.shape == (2, 80)
        np.testing.assert_array_equal(np.isnan(value).any(axis=0), ~fit.adjusted)
    np.testing.assert_array_equal(fit.dispersion, fit.dispersion_star)
    assert np.nanmax(np.abs(fit.gamma_hat - fit.gamma_star)) > 0.01
    # The effects are relative to the average over samples, apart from the prior count.
    np.testing.assert_allclose(np.nansum(fit.gamma_hat, axis=0), 0, atol=1e-3)


def test_genes_with_only_zeros_do_not_warn(example):
    counts, batch, group = example
    counts[3] = 0
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        corrected = combat_seq(counts, batch, group)
    np.testing.assert_array_equal(corrected[3], 0)


def test_names_and_types_of_labels_do_not_matter(example):
    counts, batch, group = example
    expected = combat_seq(counts, batch, group)
    text = np.where(group == 0, "control", "treated")
    np.testing.assert_array_equal(combat_seq(counts.astype(float), batch.tolist(), text), expected)
    np.testing.assert_array_equal(combat_seq(counts, batch, 5 * group + 2), expected)
    # Two groups are the same as one covariate, and columns of ones are dropped.
    np.testing.assert_array_equal(combat_seq(counts, batch, None, group), expected)
    np.testing.assert_array_equal(
        combat_seq(counts, batch, None, np.column_stack((np.ones(12), group))), expected)


def test_group_is_always_a_category(example):
    counts, batch, _ = example
    group = np.tile([1, 2, 3], 4)
    dummies = np.column_stack((group == 2, group == 3)).astype(float)
    expected = combat_seq(counts, batch, covariates=dummies)
    np.testing.assert_array_equal(combat_seq(counts, batch, group), expected)
    assert (combat_seq(counts, batch, covariates=group) != expected).any()


def test_group_can_be_ignored(example):
    counts, batch, group = example
    expected = combat_seq(counts, batch)
    np.testing.assert_array_equal(combat_seq(counts, batch, group, full_mod=False), expected)
    np.testing.assert_array_equal(combat_seq(counts, batch, np.ones(12)), expected)
    # A group that equals the batch is an error only if it is used.
    np.testing.assert_array_equal(combat_seq(counts, batch, batch, full_mod=False), expected)


def test_random_subsets_follow_the_seed(example):
    counts, batch, group = example
    options = {"shrink": True, "gene_subset_n": 20, "return_fit": True}
    first = combat_seq(counts, batch, group, **options)
    again = combat_seq(counts, batch, group, **options, seed=0)
    other = combat_seq(counts, batch, group, **options, seed=1)
    np.testing.assert_array_equal(first.gamma_star, again.gamma_star)
    assert (first.gamma_star != other.gamma_star).any()


def test_subsets_and_blocks_agree_with_the_full_average(example, monkeypatch):
    counts, batch, group = example
    counts[5, (batch == 1) & (group == 1)] = 0  # A group of zeros has a mean of zero.
    kept = []
    monkeypatch.setattr(module, "_shrink", lambda *parts: kept.append(parts) or parts[:1:-1])
    combat_seq(counts, batch, group, shrink=True)
    monkeypatch.undo()
    for y, mean, dispersion, gamma in kept:
        likelihood = np.array([[np.prod(stats.nbinom.pmf(x, 1 / d, 1 / (1 + d * m)))
                                for m, d in zip(mean, dispersion, strict=True)] for x in y])
        np.fill_diagonal(likelihood, 0)
        weight = likelihood / likelihood.sum(axis=1, keepdims=True)
        expected = weight @ gamma, weight @ dispersion
        rng = np.random.default_rng(0)
        subset = module._shrink_subset(y, mean, dispersion, gamma, len(y) - 1, rng)
        monkeypatch.setattr(module, "_BLOCK", 7 * len(y))
        blocks = module._shrink(y, mean, dispersion, gamma)
        monkeypatch.undo()
        for actual in (module._shrink(y, mean, dispersion, gamma), blocks, subset):
            np.testing.assert_allclose(actual, expected, rtol=1e-9)


def test_genes_unlike_all_others_keep_their_estimates():
    # The likelihoods are products over samples and underflow, as in R.
    y = np.array([[100_000.0] * 40, [1.0] * 40, [2.0] * 40])
    gamma, dispersion = np.array([0.5, 0.1, 0.2]), np.array([0.01, 0.02, 0.03])
    shrunk = module._shrink(y, y, dispersion, gamma)
    np.testing.assert_allclose(shrunk, [[0.5, 0.2, 0.1], [0.01, 0.03, 0.02]], rtol=1e-12)


def test_blocks_do_not_change_the_result(example, monkeypatch):
    counts, batch, group = example
    expected = combat_seq(counts, batch, group)
    monkeypatch.setattr(nb, "BLOCK", 100)
    np.testing.assert_array_equal(combat_seq(counts, batch, group), expected)


def test_memory_is_bounded():
    rng = np.random.default_rng(22)
    counts = rng.negative_binomial(3, 0.02, size=(3000, 80))
    tracemalloc.start()
    try:
        combat_seq(counts, np.tile([1, 2], 40), np.repeat([0, 1], 40), shrink=True,
                   gene_subset_n=5)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert peak < 200e6


def test_quantiles_are_the_smallest_that_reach_the_probability():
    # Includes nearly Poisson and extremely dispersed cases, and counts far from the start.
    rng = np.random.default_rng(23)
    mean, size = np.exp(rng.uniform(-3, 13, 3000)), np.exp(rng.uniform(-4, 46, 3000))
    p = np.r_[rng.uniform(0, 0.9999, 2500), 10 ** -rng.uniform(1, 200, 500)]
    count = module._quantile(p, mean, size)
    assert (module._cumulative(count, mean, size) >= p * (1 - 1e-14)).all()
    positive = count > 0
    below = module._cumulative(count[positive] - 1, mean[positive], size[positive])
    assert (below < p[positive]).all()
    assert module._quantile(np.array([0.0]), np.array([5.0]), np.array([2.0])) == 0


def test_probabilities():
    x, mean = np.array([0.0, 3, 40, 1000]), np.array([0.5, 7, 30, 1200])
    for size in (0.05, 3.0, 500.0, 1e5):
        expected = stats.nbinom(size, size / (size + mean))
        np.testing.assert_allclose(module._cumulative(x, mean, np.full(4, size)),
                                   expected.cdf(x), rtol=1e-9)
        np.testing.assert_allclose(module._log_probability(x, mean, size),
                                   expected.logpmf(x), rtol=1e-9)
    # A size this large is a Poisson distribution, also where naive formulas lose all digits.
    np.testing.assert_allclose(module._log_probability(x, mean, 1e18),
                               stats.poisson.logpmf(x, mean), rtol=1e-12)


def test_optimizer_stops_where_r_does():
    # R 4.6.1: optimize(function(x) (x - 1/3)^2, c(0, 1), tol = 1e-5)$minimum and
    # optimize(function(x) abs(x - 0.7)^1.5 + x/10, c(0, 2), tol = 1e-5)$minimum
    assert brent_minimum(lambda x: (x - 1 / 3) ** 2, 0, 1, 1e-5) == pytest.approx(
        0.33333333333333331, rel=1e-12)
    assert brent_minimum(lambda x: abs(x - 0.7) ** 1.5 + x / 10, 0, 2, 1e-5) == pytest.approx(
        0.69555577374627864, rel=1e-9)


def test_unfinished_means_are_solved():
    # Fisher scoring swings around the maximum here. edgeR gives up after 50 steps.
    y = np.array([[0.0, 0, 0, 0, 900], [1, 0, 0, 0, 0]])
    offset, phi = np.log(np.array([1e-3, 40, 2e3, 1e6, 3])), np.full((2, 5), 200.0)
    beta = module.nb._bisect_mean(y, np.broadcast_to(np.exp(offset), y.shape), phi)
    np.testing.assert_allclose(nb._fit_mean(y, np.broadcast_to(offset, y.shape), phi), beta,
                               atol=1e-8)
    mean = np.exp(beta[:, None] + offset)
    np.testing.assert_allclose(np.sum((y - mean) / (1 + phi * mean), axis=1), 0, atol=1e-10)


@pytest.mark.parametrize(("change", "message"), [
    ({"batch": np.ones(12)}, "at least two batches"),
    ({"batch": np.r_[0, np.ones(11)]}, "two or more samples in every batch; one sample in: 0"),
    ({"batch": np.ones(11)}, "one label per sample"),
    ({"batch": ["a"] * 6 + [None] * 6}, "batch has missing labels"),
    ({"batch": np.ones((12, 2))}, "batch must be one-dimensional"),
    ({"group": np.ones((12, 2))}, "group must be one-dimensional"),
    ({"group": np.ones(5)}, "group must have one label per sample"),
    ({"group": [1.0, np.nan] * 6}, "group has missing labels"),
    ({"group": np.repeat([1, 2], 6)}, "group is confounded with batch"),
    ({"group": np.arange(12)}, "group is confounded with batch"),
    ({"covariates": np.repeat([1.0, 2], 6)}, "covariate is confounded with batch.*new: 0"),
    ({"covariates": np.zeros((12, 1))}, "the same in all samples: 0"),
    ({"covariates": np.tile([[1.0, 2], [3, 6]], (6, 1))}, "confounded with each other.*new: 1"),
    ({"covariates": np.ones((5, 1))}, "covariates must have one row per sample"),
    ({"covariates": np.r_[np.nan, np.ones(11)]}, "covariates has missing values"),
    ({"covariates": ["a", "b"] * 6}, "put text and other categories in a DataFrame"),
    ({"covariates": np.random.default_rng(1).normal(size=(12, 1)) * [[1e-9]]}, "very different"),
    ({"shrink": 1}, "shrink must be True or False"),
    ({"shrink_disp": True}, "no effect without shrink=True"),
    ({"gene_subset_n": 10}, "no effect without shrink=True"),
    ({"shrink": True, "gene_subset_n": 80}, "whole number from 1 to 79"),
    ({"shrink": True, "gene_subset_n": 2.5}, "whole number from 1 to 79"),
])
def test_unusable_design(example, change, message):
    counts, batch, group = example
    if "covariates" in change:
        group = None
    with pytest.raises(ValueError, match=message):
        combat_seq(**{"counts": counts, "batch": batch, "group": group, **change})


@pytest.mark.parametrize(("value", "message"), [
    (-1, "negative values"), (0.5, "whole numbers.*combat"), (np.nan, "missing values"),
    (np.inf, "infinite"), (2.0**60, "too large"),
])
def test_unusable_counts(example, value, message):
    counts, batch, group = example
    counts = counts.astype(float)
    counts[2, 3] = value
    with pytest.raises(ValueError, match=message):
        combat_seq(counts, batch, group)


def test_counts_that_leave_nothing_to_estimate(example):
    counts, batch, group = example
    with pytest.raises(ValueError, match="nonempty"):
        combat_seq(counts[0], batch, group)
    with pytest.raises(ValueError, match="at least two genes with counts in every batch"):
        combat_seq(counts * (np.arange(80) == 1)[:, None], batch, group)
    empty = counts.copy()
    empty[:, 4] = 0
    with pytest.raises(ValueError, match="positions 4 have no counts"):
        combat_seq(empty, batch, group)
    few = np.zeros((5, 12), dtype=int)
    few[np.arange(5) % 5, np.arange(5)] = few[:, 6] = 1
    few[:, :6] = np.eye(5, 6, dtype=int)
    few[:, 5] = few[0, 6:] = 1
    with pytest.raises(ValueError, match="no gene has five or more counts in batch 1"):
        combat_seq(few, batch)
