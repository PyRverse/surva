"""Frozen SVA against sva 3.60.0, and its own rules."""

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from surva import SVAResult, core, fsva, sva, svaseq

REFERENCE = json.loads((Path(__file__).parent / "fixtures/fsva.json").read_text())
TRAIN, NEW, MODEL = (np.array(REFERENCE[name]) for name in ("train", "new", "model"))
CASES = REFERENCE["cases"]


def names(case):
    return f"{case['method']}-{case['n_sv']}"


def from_r(case):
    sv = np.array(case["sv"]).reshape(len(MODEL), -1)
    return SVAResult(sv, np.array(case["pprob_gam"]), np.array(case["pprob_b"]), case["n_sv"],
                     "irw", 5)


@pytest.fixture(scope="module")
def fit():
    return sva(TRAIN, MODEL, n_sv=2)


@pytest.mark.parametrize("case", CASES, ids=names)
def test_same_calculation_as_r(case):
    result = fsva(TRAIN, MODEL, from_r(case), NEW, method=case["method"])
    new_sv = np.array(case["new_sv"]).reshape(NEW.shape[1], -1)
    np.testing.assert_allclose(result.new_sv, new_sv, rtol=0, atol=1e-10)
    np.testing.assert_allclose(result.new[case["rows"]], case["new"], rtol=0, atol=1e-10)
    np.testing.assert_allclose(
        result.corrected[case["rows"]], case["corrected"], rtol=0, atol=1e-10)


@pytest.mark.parametrize("case", CASES, ids=names)
def test_whole_run_agrees_with_r(case):
    own = sva(TRAIN, MODEL, n_sv=case["n_sv"])
    result = fsva(TRAIN, MODEL, own, NEW, method=case["method"])
    np.testing.assert_allclose(result.new[case["rows"]], case["new"], rtol=0, atol=1e-6)
    np.testing.assert_allclose(
        result.corrected[case["rows"]], case["corrected"], rtol=0, atol=1e-6)


def test_exact_treats_every_sample_alone(fit):
    together = fsva(TRAIN, MODEL, fit, NEW, method="exact")
    alone = fsva(TRAIN, MODEL, fit, NEW[:, [3]], method="exact")
    np.testing.assert_allclose(alone.new[:, 0], together.new[:, 3], rtol=0, atol=1e-10)


def test_fast_scales_over_the_new_samples(fit):
    result = fsva(TRAIN, MODEL, fit, NEW)
    np.testing.assert_allclose(result.new_sv.mean(axis=0), 0, atol=1e-12)
    np.testing.assert_allclose(np.sum(result.new_sv**2, axis=0), 0.9, atol=1e-12)
    fewer = fsva(TRAIN, MODEL, fit, NEW[:, :5])
    assert np.max(np.abs(fewer.new - result.new[:, :5])) > 0.01


def test_exact_without_the_cross_product(fit, monkeypatch):
    expected = fsva(TRAIN, MODEL, fit, NEW, method="exact")
    monkeypatch.setattr(core, "_SEPARATE", np.inf)
    result = fsva(TRAIN, MODEL, fit, NEW, method="exact")
    np.testing.assert_allclose(result.new, expected.new, rtol=0, atol=1e-10)


def test_hidden_batch_is_removed_from_new_samples():
    rng = np.random.default_rng(310845)
    batch, group = np.tile([0.0, 1.0], 20), np.repeat([0.0, 1.0], 20)
    effect = np.where(np.arange(400) < 200, 2.0, 0.0)
    data = 5 + rng.normal(size=(400, 40)) + np.outer(effect, batch)
    train, new = np.arange(40) % 4 < 2, np.arange(40) % 4 >= 2
    model = np.column_stack((np.ones(20), group[train]))
    trained = sva(data[:, train], model, n_sv=1)
    for method in ("fast", "exact"):
        cleaned = fsva(data[:, train], model, trained, data[:, new], method=method).new[:200]
        left = cleaned[:, batch[new] == 1].mean() - cleaned[:, batch[new] == 0].mean()
        assert abs(left) < 0.4  # It was 2.


def test_tables_are_matched_by_feature_name(fit):
    pd = pytest.importorskip("pandas")
    features = [f"g{i}" for i in range(300)]
    train = pd.DataFrame(TRAIN, features, [f"t{i}" for i in range(24)])
    new = pd.DataFrame(NEW, features, [f"n{i}" for i in range(10)])
    model = pd.DataFrame(MODEL, train.columns)
    expected = fsva(TRAIN, MODEL, fit, NEW)
    # Reversed rows would span the same space as the ordered ones here and prove nothing.
    order = np.random.default_rng(0).permutation(24)
    assert np.max(np.abs(fsva(TRAIN, MODEL[order], fit, NEW).new - expected.new)) > 0.1
    result = fsva(train, model.iloc[order], fit, new.iloc[::-1])
    assert list(result.new.index) == features and list(result.new.columns) == list(new.columns)
    assert list(result.corrected.columns) == list(train.columns)
    np.testing.assert_allclose(result.new, expected.new, rtol=0, atol=1e-10)
    np.testing.assert_allclose(result.corrected, expected.corrected, rtol=0, atol=1e-10)
    with pytest.raises(ValueError, match="new_data and data have different feature labels"):
        fsva(train, model, fit, new.rename(index={"g0": "other"}))
    # A plain array next to a table is read by position and stays an array.
    assert isinstance(fsva(train, model, fit, NEW).new, np.ndarray)


def test_input_is_not_changed(fit):
    train, new = TRAIN.copy(), NEW.copy()
    for method in ("fast", "exact"):
        fsva(train, MODEL, fit, new, method=method)
    np.testing.assert_array_equal(train, TRAIN)
    np.testing.assert_array_equal(new, NEW)


def test_no_surrogates_gives_the_data_back():
    empty = sva(TRAIN, MODEL, n_sv=0)
    with pytest.warns(RuntimeWarning, match="no surrogates"):
        result = fsva(TRAIN, MODEL, empty, NEW)
    np.testing.assert_array_equal(result.new, NEW)
    assert result.new_sv.shape == (10, 0)


def test_logged_counts_are_needed_after_svaseq():
    counts = np.rint(np.exp(TRAIN / 2))
    counted = svaseq(counts, MODEL, n_sv=1)
    fsva(np.log(counts + 1), MODEL, counted, np.log(np.rint(np.exp(NEW / 2)) + 1))
    with pytest.raises(ValueError, match="not computed from these data"):
        fsva(counts, MODEL, counted, np.rint(np.exp(NEW / 2)))


def test_unusable_input_is_explained(fit):
    with pytest.raises(ValueError, match="use method='exact' for one sample"):
        fsva(TRAIN, MODEL, fit, NEW[:, :1])
    with pytest.raises(ValueError, match="same in all new samples"):
        fsva(TRAIN, MODEL, fit, np.repeat(NEW[:, :1], 4, axis=1))
    with pytest.raises(ValueError, match="supported methods"):
        fsva(TRAIN, MODEL, fit, NEW, method="slow")
    with pytest.raises(ValueError, match="300 features"):
        fsva(TRAIN, MODEL, fit, NEW[:-1])
    with pytest.raises(ValueError, match="other dimensions"):
        fsva(TRAIN[:, 1:], MODEL[1:], fit, NEW)
    with pytest.raises(ValueError, match="not computed from these data"):
        fsva(TRAIN[:, ::-1], MODEL[::-1], fit, NEW)
    with pytest.raises(ValueError, match="iterative method"):
        fsva(TRAIN, MODEL, sva(TRAIN, MODEL, n_sv=1, controls=np.ones(300)), NEW)
    with pytest.raises(ValueError, match="result of sva"):
        fsva(TRAIN, MODEL, fit.sv, NEW)
    with pytest.raises(ValueError, match="confounded"):
        same = replace(fit, sv=np.column_stack((MODEL[:, 1], fit.sv[:, 1])))
        fsva(TRAIN, MODEL, same, NEW)
    with pytest.raises(ValueError, match="model must be numeric"):
        fsva(TRAIN, MODEL.astype(int).astype(str), fit, NEW)
