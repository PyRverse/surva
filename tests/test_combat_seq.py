"""ComBat-seq against sva 3.60.0 on simulated counts, and the behaviour that differs from R.

The limits are those of docs/combatseq-protocol.md and docs/combatseq-protocol-2.md.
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

FIXTURES = Path(__file__).parent / "fixtures"
REFERENCE = json.loads((FIXTURES / "combatseq.json").read_text())
SECOND = json.loads((FIXTURES / "combatseq_second.json").read_text())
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
    options["standardize"] = False  # R used the covariates as they are.
    options["edger_4_10_7"] = REFERENCE["packages"]["edgeR"] == "4.10.7"
    return (np.array(data["counts"]), data["batch"], data.get("group"),
            columns(data.get("covariates"))), options


@pytest.mark.filterwarnings("ignore:.*only zeros in others", "ignore:.*more than 100 times")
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


def second_name(case):
    return "-".join([case["data"], *["as_in_R"] * (not case["standardize"]),
                     *["shrink"] * case["shrink"]])


@pytest.mark.filterwarnings("ignore:.*only zeros in others")
@pytest.mark.parametrize("case", SECOND["cases"], ids=second_name)
def test_matches_r_with_standardized_covariates_and_high_counts(case, monkeypatch):
    # R was given standardised covariates, and Surva gets the original values.
    data = SECOND["datasets"][case["data"]]
    design = data["batch"], data.get("group"), columns(data.get("covariates"))
    options = {key: case[key] for key in ("standardize", "shrink", "shrink_disp")}
    options["edger_4_10_7"] = SECOND["packages"]["edgeR"] == "4.10.7"
    counts, corrected = np.array(data["counts"]), np.array(case["corrected"])
    free = combat_seq(counts, *design, **options)
    # Five high counts differ by one, which fails the protocol; see docs/combatseq-2.md. Which
    # cells do can depend on the machine, so allow for the 19 cells in which R itself changes.
    assert np.sum(free != corrected) <= (19 if "high" in case["data"] else 5)
    np.testing.assert_allclose(free, corrected, rtol=1e-4, atol=1)
    given = iter(zip(case["common_dispersion"], np.transpose(case["dispersion"]), strict=True))
    monkeypatch.setattr(module, "_batch_dispersions", lambda *_: next(given))
    np.testing.assert_array_equal(combat_seq(counts, *design, **options), corrected)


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


@pytest.mark.filterwarnings("ignore:.*only zeros in others", "ignore:.*returned unchanged")
def test_covariates_far_from_zero():
    # R uses covariates as they are, and extrapolates each batch effect to a covariate of zero.
    rng = np.random.default_rng(0)
    batch, group = np.repeat([0, 1], 8), np.tile([0, 1], 8)
    mean = np.exp(rng.normal(3, 2, (120, 1)) + rng.normal(0, 0.6, (120, 2))[:, batch])
    counts = rng.negative_binomial(2, 1 / (1 + 0.5 * mean))
    height = rng.normal(600, 10, 16)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        expected = combat_seq(counts, batch, group, (height - height.mean()) / height.std(ddof=1))
        year = np.tile([2015.0, 2016, 2017, 2018, 2019], 4)[:16]
        for covariate in (height, year):
            corrected = combat_seq(counts, batch, group, covariate)
            assert corrected.max() < 2 * counts.max()
            if covariate is height:
                assert np.sum(corrected != expected) <= 5
        with pytest.raises(ValueError, match="use standardize=True"):
            combat_seq(counts, batch, group, year, standardize=False)
    with pytest.warns(UserWarning, match="more than 100 times .*row positions [0-9]"):
        corrected = combat_seq(counts, batch, group, height, standardize=False)
    assert corrected.max() > 1e6 > 10 * counts.max()


def test_only_numeric_covariates_are_standardized():
    values = np.column_stack(([0.0, 1, 1, 0], [170.0, 180, 190, 160], [1.0, 2, 1, 2]))
    out = module._standardized(values)
    np.testing.assert_array_equal(out[:, 0], values[:, 0])
    np.testing.assert_allclose(out[:, 1:].mean(axis=0), 0, atol=1e-15)
    np.testing.assert_allclose(out[:, 1:].std(axis=0, ddof=1), 1)
    assert values[0, 1] == 170


def test_overflow_gives_advice(example, monkeypatch):
    counts, batch, group = example

    def overflow(*_):
        raise FloatingPointError("negative-binomial fit overflowed")

    monkeypatch.setattr(nb, "fit", overflow)
    with pytest.raises(ValueError, match="overflowed; remove genes with extreme counts"):
        combat_seq(counts, batch, group)
    with pytest.raises(ValueError, match="overflowed; use standardize=True"):
        combat_seq(counts, batch, None, np.arange(12) % 5, standardize=False)


def test_genes_that_cannot_be_corrected_are_named():
    # Gene 12 has one count of 117,391 and six below 5. Its fitted batch effects are so large
    # that a corrected mean would be 1e52. R does not finish.
    rng = np.random.default_rng(10)
    mean = np.exp(rng.normal(1, 1, (60, 1)))
    counts = rng.negative_binomial(1, 1 / (1 + mean), (60, 7))
    for i in range(20):
        counts[i, rng.integers(7)] = rng.integers(1e4, 3e5)
    batch, group = [0, 0, 0, 1, 1, 1, 1], [0, 1, 1, 1, 0, 0, 1]
    with pytest.warns(UserWarning) as caught:
        fit = combat_seq(counts, batch, group, return_fit=True)
    messages = [str(warning.message) for warning in caught]
    assert any("1 gene returned unchanged" in m and "(row positions 12)" in m for m in messages)
    empty = ~(counts[:, :3].any(axis=1) & counts[:, 3:].any(axis=1))
    np.testing.assert_array_equal(np.flatnonzero(~fit.adjusted & ~empty), [12])
    np.testing.assert_array_equal(fit.corrected[12], counts[12])
    assert np.isnan(fit.gamma_hat[:, 12]).all()
    assert np.isfinite(fit.gamma_hat[:, fit.adjusted]).all()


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
    group = np.where(batch == 2, 0, group)  # The groups can then be fitted on their own,
    counts[5, (batch == 1) & (group == 1)] = 0  # and one without counts has a mean of zero.
    kept = []
    monkeypatch.setattr(module, "_shrink", lambda *parts: kept.append(parts) or parts[:1:-1])
    combat_seq(counts, batch, group, shrink=True)
    monkeypatch.undo()
    assert (kept[0][1] == 0).any()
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
    # R's qnbinom gives 1.0187e17 for the first. Such numbers are not exact.
    mean, size = np.array([9.8e16, np.inf, 1e300, 3e15]), np.array([0.0853, 1, 1, 0.05])
    count = module._quantile(np.array([0.8437, 0.5, 0.5, 0.9]), mean, size)
    np.testing.assert_array_equal(np.isinf(count), [True, True, True, False])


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


@pytest.mark.parametrize("constant", [0, 2 / 3])
def test_deviance_near_the_poisson_limit(constant):
    # edgeR 4.10.7 has 0 where edgeR 5.0.1 has 2/3. Surva has 2/3 unless told otherwise.
    options = () if constant else (0.0,)
    y, mean, phi = 1000, 900, 5e-5
    expected = 2 * (y * np.log(y / mean) - 100
                    - 0.5 * 100**2 * phi * (1 + phi * (constant * 100 - y)))
    found = nb._deviance(np.array([[float(y)]]), np.array([[float(mean)]]), np.array([[phi]]),
                         *options)
    # The two constants differ by 1.7e-3, or 1.6e-4 of the value.
    np.testing.assert_allclose(found, expected, rtol=1e-8)


# A gene for which the constant matters, with the outputs of reference/edger_constant.R.
STOPPED = np.array([2158, 3037, 3834, 2596, 3152, 213, 571, 217, 359, 155])
LIBRARY = np.array([438047, 652006, 928481, 623441, 764979, 367903, 1181282, 392792, 757535,
                    277816])
STOPPED_BATCH, STOPPED_GROUP = np.repeat([0, 1], 5), np.array([0, 0, 1, 1, 1, 0, 1, 0, 1, 0])
STOPPED_DISPERSION = np.array([8.5e-5, 3.6e-12])


@pytest.mark.parametrize("constant, expected", [
    (0, [-2.5613653051, -7.2438909316, -0.5833045351]),  # edgeR 4.10.7
    (2 / 3, [-5.3439725719, -7.4915031999, -0.1447825765])])  # edgeR 5.0.1
def test_fit_stops_where_edger_does(constant, expected):
    options = () if constant else (0.0,)
    y, offset = nb.add_prior(STOPPED[None].astype(float), np.log(LIBRARY), 1e-4)
    design = np.column_stack([STOPPED_BATCH == 0, STOPPED_BATCH == 1, STOPPED_GROUP]).astype(float)
    phi = STOPPED_DISPERSION[STOPPED_BATCH][None]
    coefficients, mean = nb.fit(y, offset, phi, design, *options)
    np.testing.assert_allclose(coefficients[0], expected, rtol=0, atol=1e-6)
    distance = nb.distance_from_maximum(y, mean, phi, design)[0]
    assert distance < 0.01 if constant else distance > 100


def test_fits_far_from_the_maximum_are_named(monkeypatch):
    counts = np.array([LIBRARY - STOPPED, STOPPED])  # The library sizes are as above.
    monkeypatch.setattr(module, "_batch_dispersions", lambda y, offset, model, level, cubic: (
        STOPPED_DISPERSION[level], np.full(2, STOPPED_DISPERSION[level])))
    with pytest.warns(UserWarning, match=r"1 gene whose model fit stopped far .*positions 1\)"):
        stopped = combat_seq(counts, STOPPED_BATCH, STOPPED_GROUP, edger_4_10_7=True)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        finished = combat_seq(counts, STOPPED_BATCH, STOPPED_GROUP)
    assert np.all(stopped[1] > 3 * finished[1])  # All counts of the gene are wrong.


# One batch with little variation, with the outputs of reference/edger_dispersions.R.
QUIET = np.array([[9293, 22459, 10097, 58615, 6653, 56878, 7292, 26362],
                  [163926, 6806, 169318, 10040, 143596, 10056, 148274, 7061],
                  [21877, 28137, 21675, 27562, 22133, 27557, 21886, 29105],
                  [47713, 636, 59745, 14934, 15019, 13103, 21407, 1083]])
QUIET = np.vstack([QUIET, 10**7 - QUIET.sum(axis=0)])
QUIET_GROUP = np.tile([0, 1], 4)
QUIET_COVARIATE = np.array([-0.6, 2.4, -0.8, -0.4, 0.4, -0.3, 0.1, 1.9])
QUIET_DISPERSIONS = {  # The common dispersion, and those of the genes.
    True: (1.51084851888e-05, [2.36070081075e-07, 1.24797377845e-05, 0.000149248569342,
                               2.36070081075e-07, 3.14216200451e-06]),  # edgeR 4.10.7
    False: (1.51657516807e-05, [2.36964870011e-07, 1.25242516165e-05, 0.000149229638679,
                                2.36964870011e-07, 3.14183043943e-06])}  # edgeR 5.0.1


@pytest.mark.parametrize("old", [True, False])
def test_dispersions_use_the_chosen_constant(old):
    options = (0.0,) if old else ()
    common, genewise = QUIET_DISPERSIONS[old]
    y, offset = QUIET.astype(float), np.log(QUIET.sum(axis=0))
    design = np.column_stack([np.ones(8), QUIET_GROUP, QUIET_COVARIATE])
    # The two constants differ by 4e-3. With the old one the difference from R is 6e-6, which
    # fails the protocol; see docs/bioc-3.24.md.
    assert nb.common_dispersion(y, offset, design, *options) == pytest.approx(common, rel=1e-4)
    found = nb.genewise_dispersions(y, offset, design, common, *options)
    # With the other constant one gene is off by 4e-5, and with the old one another 16-fold.
    np.testing.assert_allclose(found, genewise, rtol=1e-5)

    # The same batch twice, so that combat_seq has to pass the constant on to both functions.
    fit = combat_seq(np.hstack([QUIET, QUIET]), np.repeat([0, 1], 8), np.tile(QUIET_GROUP, 2),
                     np.tile(QUIET_COVARIATE, 2), standardize=False, edger_4_10_7=old,
                     return_fit=True)
    np.testing.assert_allclose(fit.common_dispersion, common, rtol=1e-4)
    for own, dispersion in zip(fit.common_dispersion, fit.dispersion, strict=True):
        direct = nb.genewise_dispersions(y, offset, design, own, *options)
        np.testing.assert_allclose(dispersion, direct, rtol=1e-6)


def test_unfinished_means_are_solved(monkeypatch):
    # In the first row Fisher scoring swings around the maximum, and edgeR gives up after 50
    # steps. It is solved by bisection. The second row is finished within a few steps.
    y, phi = np.array([[2.0, 1], [2, 1]]), np.ones((2, 2))
    offset = np.array([[11.43562153, 5.37852438], [1, 1]])
    solved, bisect = [], nb._bisect_mean
    monkeypatch.setattr(nb, "_bisect_mean",
                        lambda *parts: solved.append(len(parts[0])) or bisect(*parts))
    beta = nb._fit_mean(y, offset, phi)
    assert solved == [1]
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
    ({"covariates": np.random.default_rng(1).normal(size=(12, 1)) * [[1e-9]],
      "standardize": False}, "scales are too different"),
    ({"standardize": 1}, "standardize must be True or False"),
    ({"edger_4_10_7": "yes"}, "edger_4_10_7 must be True or False"),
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
