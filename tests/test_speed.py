"""The fast calculations against direct ones, and text or categories in a design."""

import numpy as np
import pytest
from scipy import linalg, stats

from surva import core, estimate_n_sv, f_pvalues, sva, svaseq

N = 20
MODEL = np.column_stack((np.ones(N), np.repeat([0.0, 1.0], N // 2)))
NULL = MODEL[:, :1]


@pytest.fixture
def data():
    rng = np.random.default_rng(310844)
    hidden = rng.normal(size=(300, 2)) @ rng.normal(size=(2, N))
    return 6 + rng.normal(size=(300, N)) + hidden * (rng.random((300, 1)) < 0.5)


def direct_f(data, model, null):
    rss, rss0 = (np.sum((data.T - d @ linalg.lstsq(d, data.T)[0]) ** 2, axis=0)
                 for d in (model, null))
    df1, df2 = model.shape[1] - null.shape[1], len(model) - model.shape[1]
    return stats.f.sf((rss0 - rss) / df1 / (rss / df2), df1, df2)


@pytest.mark.parametrize("added", [1, 3])
def test_f_test_is_the_usual_one(data, added):
    extra = np.random.default_rng(1).normal(size=(N, added))
    model = np.column_stack((MODEL, extra))
    np.testing.assert_allclose(
        f_pvalues(data, model, MODEL), direct_f(data, model, MODEL), rtol=0, atol=1e-10)


@pytest.mark.parametrize("options", [{}, {"controls": np.linspace(0, 1, 300)}])
@pytest.mark.parametrize("n_sv", [1, 4])
def test_cross_product_and_full_decomposition_agree(data, monkeypatch, options, n_sv):
    fast = sva(data, MODEL, NULL, n_sv=n_sv, **options)
    monkeypatch.setattr(core, "_SEPARATE", np.inf)  # Never trust the cross-product.
    full = sva(data, MODEL, NULL, n_sv=n_sv, **options)
    np.testing.assert_allclose(fast.sv @ fast.sv.T, full.sv @ full.sv.T, rtol=0, atol=1e-10)
    np.testing.assert_allclose(fast.pprob_gam, full.pprob_gam, rtol=0, atol=1e-8)


def test_results_do_not_depend_on_the_block_size(data, monkeypatch):
    fit, estimate = sva(data, MODEL, NULL, n_sv=2), estimate_n_sv(data, MODEL, seed=3)
    monkeypatch.setattr(core, "_ROWS", 7)
    small, again = sva(data, MODEL, NULL, n_sv=2), estimate_n_sv(data, MODEL, seed=3)
    np.testing.assert_allclose(fit.sv @ fit.sv.T, small.sv @ small.sv.T, rtol=0, atol=1e-10)
    np.testing.assert_allclose(estimate.permuted, again.permuted, rtol=0, atol=1e-12)
    np.testing.assert_array_equal(estimate.pvalues, again.pvalues)


@pytest.mark.parametrize("model", [MODEL, MODEL[:, 1:]])
def test_dimension_estimate_is_the_direct_calculation(data, model):
    # The second design has no intercept, so the means must stay in the data.
    schedule = np.argsort(np.random.default_rng(4).random((3, 300, N)), axis=-1)
    estimate = estimate_n_sv(data, model, permutations=schedule)
    keep = np.eye(N) - model @ linalg.pinv(model)
    residual = data @ keep
    matrices = [residual] + [np.take_along_axis(residual, s, axis=1) @ keep for s in schedule]
    for matrix, shares in zip(matrices, [estimate.observed, *estimate.permuted], strict=True):
        values = linalg.svdvals(matrix)[: N - model.shape[1]] ** 2
        np.testing.assert_allclose(shares, values / values.sum(), rtol=0, atol=1e-12)


def test_dimension_estimate_with_one_dominant_feature(data):
    # Rounding of the squared values of the first feature is larger than all other features.
    data[0] = np.random.default_rng(5).normal(0, 1e9, N)
    schedule = np.argsort(np.random.default_rng(4).random((3, 300, N)), axis=-1)
    estimate = estimate_n_sv(data, MODEL, permutations=schedule)
    keep = np.eye(N) - MODEL @ linalg.pinv(MODEL)
    residual = data @ keep
    matrices = [residual] + [np.take_along_axis(residual, s, axis=1) @ keep for s in schedule]
    for matrix, shares in zip(matrices, [estimate.observed, *estimate.permuted], strict=True):
        values = linalg.svdvals(matrix)[: N - 2] ** 2
        np.testing.assert_allclose(shares[1:], (values / values.sum())[1:], rtol=1e-4)


def test_both_decompositions_use_the_same_permutations(data, monkeypatch):
    fast = estimate_n_sv(data, MODEL, seed=3)
    monkeypatch.setattr(core, "_SEPARATE", np.inf)
    full = estimate_n_sv(data, MODEL, seed=3)
    np.testing.assert_allclose(fast.observed, full.observed, rtol=0, atol=1e-12)
    np.testing.assert_allclose(fast.permuted, full.permuted, rtol=0, atol=1e-12)


@pytest.mark.parametrize("unit", [1e-7, 1e-3, 1e5])
def test_f_test_does_not_depend_on_the_units_of_the_design(data, unit):
    large = np.arange(N) ** 2 % 17 / 17
    expected = f_pvalues(data, np.column_stack((MODEL, large)),
                         np.column_stack((NULL, large)))
    found = f_pvalues(data, np.column_stack((NULL, MODEL[:, 1] * unit, large * 1e6)),
                      np.column_stack((NULL, large * 1e6)))
    np.testing.assert_allclose(found, expected, rtol=0, atol=1e-12)


def test_nothing_left_to_test_gives_one(data):
    # The null model has a copy of the first feature. Its ratio would be made of rounding.
    copy = data[0] - data[0].mean()
    pvalues = f_pvalues(data, np.column_stack((MODEL, copy)), np.column_stack((NULL, copy)))
    assert pvalues[0] == 1 and np.all(pvalues[1:] < 1)
    # A feature that only the full model explains is still a clear result.
    data[1] = 3 + MODEL[:, 1] + 1e-15 * data[1]
    assert f_pvalues(data, MODEL, NULL)[1] < 1e-12


def test_input_is_not_changed(data):
    before = data.copy()
    sva(data, MODEL)
    np.testing.assert_array_equal(data, before)


CALLS = {
    "sva": lambda data, model: sva(data, model, n_sv=1),
    "supervised": lambda data, model: sva(data, model, n_sv=1, controls=np.ones(300)),
    "svaseq": lambda data, model: svaseq(np.exp(data), model, n_sv=1),
    "estimate_n_sv": estimate_n_sv,
    "f_pvalues": lambda data, model: f_pvalues(data, model, NULL),
}


@pytest.mark.parametrize("call", CALLS)
@pytest.mark.parametrize("kind", ["text", "category", "number category", "array", "list"])
def test_categories_that_look_like_numbers_are_rejected(data, call, kind):
    pd = pytest.importorskip("pandas")
    codes = np.resize([1, 2, 3], N)
    text = [str(code) for code in codes]
    model = {
        "text": lambda: pd.DataFrame({"one": 1.0, "group": text}),
        "category": lambda: pd.DataFrame({"one": 1.0, "group": pd.Categorical(text)}),
        "number category": lambda: pd.DataFrame({"one": 1.0, "group": pd.Categorical(codes)}),
        "array": lambda: np.column_stack((["1"] * N, text)),
        "list": lambda: [["1", code] for code in text],
    }[kind]()
    with pytest.raises(ValueError, match="model must be numeric; turn categories into 0/1 columns"):
        CALLS[call](data, model)


def test_categories_in_the_null_model_are_rejected(data):
    with pytest.raises(ValueError, match="null_model must be numeric"):
        f_pvalues(data, MODEL, [["1"]] * N)
