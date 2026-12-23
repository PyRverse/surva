"""ComBat against sva 3.60.0 on simulated data, and the behaviour that differs from R.

The limits are those of docs/combat-protocol.md.
"""

import json
import tracemalloc
import warnings
from pathlib import Path

import numpy as np
import pytest

from surva import ComBatFit, combat
from surva import _combat as module

FIXTURES = Path(__file__).parent / "fixtures"
REFERENCE = json.loads((FIXTURES / "combat.json").read_text())
LIMIT = 1e-10


def case_name(case):
    return "-".join([
        case["dataset"], "parametric" if case["par_prior"] else "nonparametric",
        *["mean_only"] * case["mean_only"], *["ref"] * (case["ref_batch"] is not None),
        *["covariates"] * case["covariates"],
    ])


def inputs(case):
    dataset = REFERENCE["datasets"][case["dataset"]]
    model = REFERENCE["covariates"] if case["covariates"] else None
    options = {key: case[key] for key in ("par_prior", "mean_only", "ref_batch")}
    return np.array(dataset["data"], dtype=float), dataset["batch"], model, options


@pytest.mark.filterwarnings("ignore:.*constant within a batch", "ignore:only batch means")
@pytest.mark.parametrize("case", REFERENCE["cases"], ids=case_name)
def test_matches_r(case):
    data, batch, model, options = inputs(case)
    before = data.copy()
    corrected = combat(data, batch, model, **options)
    expected = np.array(case["corrected"], dtype=float)
    np.testing.assert_allclose(corrected, expected, rtol=0, atol=LIMIT)
    np.testing.assert_array_equal(np.isnan(corrected), np.isnan(data))
    np.testing.assert_array_equal(data, before)
    if case["dataset"] in ("constant", "constant_missing", "missing_unadjusted"):
        np.testing.assert_array_equal(corrected[[2, 6, 11]], data[[2, 6, 11]])
        assert not np.allclose(corrected[4], data[4], equal_nan=True)
    if case["ref_batch"] is not None:
        kept = np.array(batch) == case["ref_batch"]
        np.testing.assert_array_equal(corrected[:, kept], data[:, kept])


@pytest.mark.filterwarnings("ignore:.*constant within a batch")
@pytest.mark.parametrize("case", [c for c in REFERENCE["cases"] if c["estimates"]], ids=case_name)
def test_estimates_and_priors_match_r(case):
    data, batch, model, options = inputs(case)
    fit = combat(data, batch, model, **options, return_fit=True)
    assert isinstance(fit, ComBatFit) and fit.batches == ["a", "b", "c"]
    np.testing.assert_array_equal(np.flatnonzero(~fit.adjusted), [2, 6, 11])
    assert np.isnan(fit.gamma_star[:, ~fit.adjusted]).all()
    for k, expected in enumerate(case["estimates"]):
        for name in ("gamma_hat", "delta_hat", "gamma_star", "delta_star"):
            np.testing.assert_allclose(getattr(fit, name)[k, fit.adjusted], expected[name],
                                       rtol=0, atol=LIMIT)
        for name in ("gamma_bar", "t2", "a_prior", "b_prior"):
            if name in expected:
                np.testing.assert_allclose(getattr(fit, name)[k], expected[name],
                                           rtol=LIMIT, atol=0)


# First feature in tests/testthat/test_combat_sim.R of sva 3.60.0 (Artistic-2.0), which
# rounds to seven decimals, or to six for the single-sample batch.
UPSTREAM = {
    "batch_only": "6.5275687 1.9434116 3.3016615 6.5353399 5.8317968 -0.3314552 3.9485709 "
                  "4.5368716 4.8050618 7.0422784 4.2176928 2.6528653 2.3037212 7.1688336 3.1533711",
    "batch_only_nonparametric":
        "6.5041159 1.9798940 3.3203856 6.5117856 5.8174409 -0.2101846 3.9735703 4.5486383 "
        "4.8107961 6.9976908 4.1925793 2.6502177 2.3060862 7.1013511 3.1435378",
    "treat": "6.9550540 1.3750580 3.0128757 6.9644248 6.1160719 0.8808531 5.5188802 6.0339045 "
             "6.2686899 8.2272474 2.8499106 1.3062056 0.9617743 5.8187037 1.7999553",
    "treat_nonparametric":
        "6.9621810 1.4557761 2.9477604 6.9707174 6.1979029 0.9018672 5.5466543 6.0315322 "
        "6.2525748 8.0964907 2.7563817 1.3122575 0.9900446 5.8403030 1.7741566",
    "treat_missing": "7.0249052 1.4302766 3.0979753 nan 6.1706164 0.7848869 nan 5.9650280 "
                     "6.2100799 8.2542787 2.8907924 1.3319739 0.9841704 5.8422657 1.8305576",
    "treat_mean_only": "7.2030495 1.6138619 3.2698945 7.2125245 6.3547367 0.5918231 5.2032061 "
                       "5.8370527 6.1260060 8.5364265 2.7343902 1.1717875 0.8231397 5.6813352 "
                       "1.6715816",
    "treat_mean_only_nonparametric":
        "6.9822181 1.3930305 3.0490631 6.9916932 6.1339053 0.7107136 5.3220966 5.9559432 "
        "6.2448965 8.6553171 2.8420714 1.2794687 0.9308209 5.7890163 1.7792628",
    "treat_single_sample": "7.141462 1.001405 5.612788 6.246634 6.535587 8.946008 2.961106 "
                           "1.398503 1.049856 5.908051 1.898298",
}


@pytest.mark.filterwarnings("ignore:only batch means")
@pytest.mark.parametrize("name", UPSTREAM)
def test_upstream_simulation(name):
    upstream = REFERENCE["upstream"]
    data, batch, treat = (np.array(upstream[key]) for key in ("data", "batch", "treat"))
    if "missing" in name:
        data[tuple(np.transpose(upstream["missing"]))] = np.nan
    if "single" in name:
        keep = np.r_[0, 5:15]
        data, batch, treat = data[:, keep], batch[keep], treat[keep]
    actual = combat(data, batch, treat if "treat" in name else None,
                    par_prior="nonparametric" not in name, mean_only="mean_only" in name)[0]
    expected = np.array(upstream["first_feature"][name], dtype=float)
    np.testing.assert_allclose(actual, expected, rtol=0, atol=LIMIT)
    np.testing.assert_allclose(actual, np.array(UPSTREAM[name].split(), dtype=float),
                               rtol=0, atol=1e-6)


@pytest.fixture
def example():
    rng = np.random.default_rng(5)
    batch = np.repeat([1, 2, 3], 6)
    group = np.tile([0.0, 1.0], 9)
    data = rng.normal(8, 1, size=(40, 18)) + rng.normal(size=(40, 3))[:, batch - 1]
    return data, batch, group


def test_intercept_and_one_dimensional_covariate(example):
    data, batch, group = example
    expected = combat(data, batch, group)
    ones = np.ones(18)
    np.testing.assert_array_equal(combat(data, batch, np.column_stack((ones, group))), expected)
    np.testing.assert_array_equal(combat(data, batch, ones), combat(data, batch))


def test_sample_order_and_batch_names_do_not_matter(example):
    data, batch, group = example
    expected = combat(data, batch, group, ref_batch=2)
    order = np.random.default_rng(6).permutation(18)
    moved = combat(data[:, order], batch[order], group[order], ref_batch=2)
    np.testing.assert_allclose(moved, expected[:, order], rtol=0, atol=1e-12)
    renamed = [{1: "z", 2: "x", 3: "y"}[label] for label in batch.tolist()]
    np.testing.assert_allclose(combat(data, renamed, group, ref_batch="x"), expected,
                               rtol=0, atol=1e-12)


def test_badly_scaled_covariate(example):
    data, batch, _ = example
    age = np.random.default_rng(7).uniform(20, 70, size=18)
    expected = combat(data, batch, age)
    # R stops here: the system is computationally singular.
    np.testing.assert_allclose(combat(data, batch, 1e9 * age), expected, rtol=0, atol=1e-10)


def test_a_missing_value_changes_the_variance_divisor_for_all_features(example):
    data, batch, _ = example
    gap = data.copy()
    gap[0, 0] = np.nan
    full, holed = (combat(x, batch, return_fit=True) for x in (data, gap))
    np.testing.assert_allclose(holed.delta_hat[:, 1:] / full.delta_hat[:, 1:], 17 / 18, rtol=1e-12)


@pytest.mark.parametrize("mean_only", [False, True])
def test_nonparametric_blocks_agree(example, monkeypatch, mean_only):
    data, batch, _ = example
    whole = combat(data, batch, par_prior=False, mean_only=mean_only)
    monkeypatch.setattr(module, "_BLOCK", 120)  # Three features at a time.
    np.testing.assert_allclose(combat(data, batch, par_prior=False, mean_only=mean_only), whole,
                               rtol=0, atol=1e-13)


def test_nonparametric_memory_is_bounded(monkeypatch):
    # One full feature-by-feature matrix of 1,000 features takes 8 MB.
    monkeypatch.setattr(module, "_BLOCK", 2**15)
    data = np.random.default_rng(10).normal(8, 1, size=(1000, 6))
    tracemalloc.start()
    try:
        combat(data, [1, 1, 1, 2, 2, 2], par_prior=False)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert peak < 4e6


@pytest.mark.parametrize("size", [800, 2000])
def test_nonparametric_works_for_large_batches(size):
    # R returns only missing values here because its likelihood underflows. With 2,000 samples
    # the logarithms must also be shifted before they are turned back into weights.
    rng = np.random.default_rng(8)
    data = rng.normal(8, 1, size=(10, 2 * size))
    data[:, size:] += rng.normal(1, 0.2, size=(10, 1))
    corrected = combat(data, np.repeat([1, 2], size), par_prior=False)
    gap = corrected[:, size:].mean(axis=1) - corrected[:, :size].mean(axis=1)
    assert np.isfinite(corrected).all() and np.max(np.abs(gap)) < 0.3


def test_nonparametric_gives_values_where_r_underflows_in_small_batches():
    case = json.loads((FIXTURES / "combat_underflow.json").read_text())
    data, expected = (np.array(case[key], dtype=float) for key in ("data", "corrected"))
    corrected = combat(data, case["batch"], par_prior=False)
    np.testing.assert_array_equal(np.flatnonzero(np.isnan(expected).all(axis=1)), [0])
    np.testing.assert_allclose(corrected[1:], expected[1:], rtol=0, atol=LIMIT)
    assert np.isfinite(corrected).all()


def test_parametric_iterations_have_a_guard(example, monkeypatch):
    monkeypatch.setattr(module, "_MAX_ITERATIONS", 1)
    with pytest.raises(RuntimeError, match="did not converge"):
        combat(*example)


def test_identical_batches_are_left_as_they_are():
    part = np.random.default_rng(9).normal(8, 1, size=(20, 5))
    data = np.hstack((part, part))
    corrected = combat(data, [1] * 5 + [2] * 5)
    # The means agree. Only the shrinkage of the variances moves values.
    np.testing.assert_allclose(corrected[:, :5], corrected[:, 5:], rtol=0, atol=1e-12)
    np.testing.assert_allclose(corrected.mean(axis=1), data.mean(axis=1), rtol=0, atol=1e-12)


def test_single_sample_batch_warns_and_uses_means_only(example):
    data, batch, _ = example
    batch = batch.copy()
    batch[0] = 9
    with pytest.warns(UserWarning, match="one sample: 9"):
        fit = combat(data, batch, return_fit=True)
    assert fit.mean_only and (fit.delta_star == 1).all() and np.isnan(fit.a_prior).all()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        np.testing.assert_array_equal(combat(data, batch, mean_only=True), fit.corrected)


def test_constant_features_warn(example):
    data, batch, _ = example
    data[4, batch == 2] = 4.1
    with pytest.warns(UserWarning, match=r"1 feature \(4\) constant within a batch"):
        corrected = combat(data, batch)
    np.testing.assert_array_equal(corrected[4], data[4])


def test_mean_only_accepts_one_value_per_batch(example):
    data, batch, _ = example
    data[3, 1:6] = np.nan
    with pytest.raises(ValueError, match=r"1 feature \(3\) with fewer than 2 values in batch 1"):
        combat(data, batch)
    corrected = combat(data, batch, mean_only=True)
    np.testing.assert_array_equal(np.isnan(corrected), np.isnan(data))
    with pytest.raises(ValueError, match="fewer than 2 values in batch 1"):
        combat(data, batch, mean_only=True, ref_batch=1)
    data[3, 0] = np.nan
    with pytest.raises(ValueError, match="fewer than 1 values in batch 1"):
        combat(data, batch, mean_only=True)


def test_missing_values_can_confound_one_feature(example):
    data, batch, group = example
    data[7, group == 1] = np.nan
    with pytest.raises(ValueError, match=r"covariate confounded with batch in 1 feature \(7\)"):
        combat(data, batch, group)


@pytest.mark.parametrize("columns, message", [
    (lambda batch, group: batch, "the covariate is confounded with batch.*: 0"),
    (lambda batch, group: np.column_stack((group, batch)), "at least one covariate.*: 1"),
    (lambda batch, group: np.column_stack((group, group)), "confounded with each other.*: 1"),
    (lambda batch, group: np.zeros(18), "the covariate is confounded with batch"),
])
def test_confounded_designs(example, columns, message):
    data, batch, group = example
    with pytest.raises(ValueError, match=message):
        combat(data, batch, columns(batch, group))


@pytest.mark.parametrize("batch, message", [
    (np.ones(18), "at least two batches"),
    ([1.0, np.nan] * 9, "missing labels at positions 1, 3"),
    ([None, "a", "b"] * 6, "missing labels at positions 0, 3"),
    ([1, "1"] * 9, "mixes text"),
    ([1, 2], r"one label per sample \(18\), not 2"),
    (np.ones((18, 2)), "one-dimensional"),
    ([[1, 2]] * 18, "one-dimensional"),
    ("ab" * 9, "one-dimensional"),
    (range(18), "no residual degrees of freedom"),
])
def test_bad_batches(example, batch, message):
    with pytest.raises(ValueError, match=message):
        combat(example[0], batch)


@pytest.mark.parametrize("options, message", [
    ({"ref_batch": "yellow"}, "'yellow' is not a batch; found 1, 2, 3"),
    ({"ref_batch": np.nan}, "is not a batch"),
    ({"model": ["a", "b"] * 9}, "0/1 columns"),
    ({"model": ["1", "2", "3"] * 6}, "0/1 columns"),
    ({"model": np.array([1, "2", 3] * 6, dtype=object)}, "0/1 columns"),
    ({"model": np.array([b"1", b"2", b"3"] * 6)}, "0/1 columns"),
    ({"model": [[1, 2]] * 17 + [[1]]}, "model must be numeric"),
    ({"model": [np.nan] + [1.0] * 17}, "missing values at sample positions 0"),
    ({"model": [np.inf] + [1.0] * 17}, "infinite"),
    ({"model": np.ones((17, 1))}, r"one row per sample \(18\)"),
    ({"par_prior": "parametric"}, "par_prior must be True or False"),
])
def test_bad_options(example, options, message):
    data, batch, _ = example
    with pytest.raises(ValueError, match=message):
        combat(data, batch, **options)


def test_bad_data(example):
    data, batch, group = example
    with pytest.raises(ValueError, match="infinite"):
        combat(np.where(data == data[0, 0], np.inf, data), batch)
    with pytest.raises(ValueError, match="two-dimensional"):
        combat(data[0], batch)
    with pytest.raises(ValueError, match="data must be numeric"):
        combat([["x"] * 18] * 3, batch)
    with pytest.raises(ValueError, match="at least two features"):
        combat(data[:1], batch)
    data[5] = 2.0 * batch + group
    with pytest.raises(ValueError, match=r"explain 1 feature \(5\) completely"):
        combat(data, batch, group)
    data[5, 3] = np.nan
    with pytest.raises(ValueError, match=r"explain 1 feature \(5\) completely"):
        combat(data, batch, group)


@pytest.mark.parametrize("factor", [1e160, 1e200])
@pytest.mark.parametrize("options", [{}, {"mean_only": True}, {"ref_batch": 1}])
def test_huge_values_are_rejected(example, factor, options):
    data, batch, group = example
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(ValueError, match="too large"):
            combat(data * factor, batch, group, **options)


def test_single_sample_reference_is_rejected(example):
    data, batch, _ = example
    batch = np.where(np.arange(18) == 0, 9, batch)
    with pytest.raises(ValueError, match="reference batch has one sample"):
        combat(data, batch, ref_batch=9)


def test_missing_value_of_r_is_accepted_without_warnings(example):
    data, batch, group = example
    gap = data.copy()
    gap[2, 3] = np.nan
    data.view(np.uint64)[2, 3] = 0x7FF00000000007A2  # NA_real_ as R writes it.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        corrected = combat(data, batch, group)
    np.testing.assert_array_equal(corrected, combat(gap, batch, group))


def test_masked_values_are_missing(example):
    data, batch, _ = example
    gap = np.where(data == data[2, 3], np.nan, data)
    np.testing.assert_array_equal(combat(np.ma.masked_invalid(gap), batch), combat(gap, batch))
