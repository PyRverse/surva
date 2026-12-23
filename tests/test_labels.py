"""Samples and features are matched by name when the inputs are labelled."""

import numpy as np
import pytest

from surva import estimate_n_sv, f_pvalues, sva, svaseq

pd = pytest.importorskip("pandas")


@pytest.fixture
def tables():
    rng = np.random.default_rng(7)
    samples = [f"s{i:02d}" for i in range(20)]
    features = [f"g{i:03d}" for i in range(200)]
    # Not symmetric under reordering, so a misread design cannot give the right answer.
    group = np.repeat([0.0, 1.0], 10)
    age = rng.normal(size=20)
    data = rng.normal(5, 1, size=(200, 20)) + np.outer(rng.normal(size=200), rng.normal(size=20))
    data[:60] += 2 * group
    data -= data.min() - 0.1
    model = pd.DataFrame({"intercept": 1.0, "group": group, "age": age}, index=samples)
    data = pd.DataFrame(data, index=features, columns=samples)
    controls = pd.Series(rng.uniform(size=200), index=features)
    return data, model, model[["intercept", "age"]], controls


def fits(data, model, null, controls):
    """Every public function, as plain arrays."""
    dimension = estimate_n_sv(data, model, n_permutations=5)
    irw = sva(data, model, null, n_sv=2)
    sequence = svaseq(data, model, null, n_sv=2)
    supervised = sva(data, model, null, n_sv=2, controls=controls)
    sequence_supervised = svaseq(data, model, null, n_sv=2, controls=controls)
    return [
        f_pvalues(data, model, null),
        dimension.observed, dimension.permuted, dimension.pvalues,
        irw.sv, irw.pprob_gam, irw.pprob_b,
        sequence.sv, sequence.pprob_gam, sequence.pprob_b,
        supervised.sv, supervised.pprob_gam,
        sequence_supervised.sv, sequence_supervised.pprob_gam,
    ]


def test_aligned_tables_equal_arrays_exactly(tables):
    arrays = [np.asarray(table, dtype=float) for table in tables]
    for labelled, plain in zip(fits(*tables), fits(*arrays), strict=True):
        assert type(labelled) is np.ndarray
        np.testing.assert_array_equal(labelled, plain)


def test_reordered_tables_give_the_aligned_result_in_data_order(tables):
    data, model, null, controls = tables
    rng = np.random.default_rng(8)
    shuffled = (
        data,
        model.iloc[rng.permutation(20)],
        null.iloc[rng.permutation(20)],
        controls.iloc[rng.permutation(200)],
    )
    before = [table.copy() for table in shuffled]
    for actual, expected in zip(fits(*shuffled), fits(*tables), strict=True):
        np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-10)
    for table, original in zip(shuffled, before, strict=True):
        assert table.equals(original) and table.index.equals(original.index)


def test_the_order_matters_when_labels_are_dropped(tables):
    data, model, null, _ = tables
    order = np.random.default_rng(8).permutation(20)
    right = f_pvalues(data, model.iloc[order], null.iloc[order])
    wrong = f_pvalues(data, model.iloc[order].to_numpy(), null.iloc[order].to_numpy())
    assert np.max(np.abs(right - wrong)) > 0.1


def test_default_null_follows_a_reordered_model(tables):
    data, model, _, _ = tables
    actual = sva(data, model.iloc[::-1], n_sv=1)
    expected = sva(data, model, n_sv=1)
    np.testing.assert_allclose(actual.pprob_b, expected.pprob_b, rtol=0, atol=1e-10)


def test_permutations_are_positions_in_data(tables):
    data, model, _, _ = tables
    schedule = np.argsort(np.random.default_rng(9).random((4, *data.shape)), axis=-1)
    actual = estimate_n_sv(data, model.iloc[::-1], permutations=schedule)
    expected = estimate_n_sv(data.to_numpy(), model.to_numpy(), permutations=schedule)
    np.testing.assert_allclose(actual.permuted, expected.permuted, rtol=0, atol=1e-12)


CALLS = {
    "sva": lambda data, model, null: sva(data, model, null, n_sv=1),
    "svaseq": lambda data, model, null: svaseq(data, model, null, n_sv=1),
    "f_pvalues": f_pvalues,
}


@pytest.mark.parametrize("name", CALLS)
@pytest.mark.parametrize("table", ["model", "null_model"])
def test_different_samples_are_named(tables, name, table):
    data, model, null, _ = tables
    renamed = {"s03": "x03", "s04": "x04"}
    if table == "model":
        model = model.rename(index=renamed)
    else:
        null = null.rename(index=renamed)
    with pytest.raises(ValueError, match=rf"{table} and data .*'s03', 's04'.*'x03', 'x04'"):
        CALLS[name](data, model, null)


def test_dimension_estimate_rejects_different_samples(tables):
    data, model, _, _ = tables
    with pytest.raises(ValueError, match="only in data: 's19'"):
        estimate_n_sv(data, model.iloc[:-1])


def test_long_lists_of_names_are_cut(tables):
    data, model, null, _ = tables
    model = model.rename(index=str.upper)
    with pytest.raises(ValueError, match="'s04' and 15 more"):
        f_pvalues(data, model, null)


@pytest.mark.parametrize("missing", [None, float("nan"), pd.NA, pd.NaT])
@pytest.mark.parametrize("table", ["data", "model", "null_model"])
def test_missing_labels_rejected(tables, table, missing):
    data, model, null, _ = tables
    labels = pd.Index([*model.index[:2], missing, *model.index[3:]], dtype=object)
    if table == "data":
        data = data.set_axis(labels, axis=1)
    elif table == "model":
        model = model.set_axis(labels)
    else:
        null = null.set_axis(labels)
    with pytest.raises(ValueError, match=f"{table} has missing sample labels at positions 2"):
        f_pvalues(data, model, null)


@pytest.mark.parametrize("table", ["data", "model", "null_model"])
def test_duplicate_labels_rejected(tables, table):
    data, model, null, _ = tables
    if table == "data":
        data = data.rename(columns={"s01": "s00"})
    elif table == "model":
        model = model.rename(index={"s01": "s00"})
    else:
        null = null.rename(index={"s01": "s00"})
    with pytest.raises(ValueError, match=f"{table} has duplicate sample labels: 's00'"):
        f_pvalues(data, model, null)


def test_default_index_next_to_named_samples_is_rejected(tables):
    data, model, null, controls = tables
    with pytest.raises(ValueError, match="model has default integer labels.*plain arrays"):
        sva(data, model.reset_index(drop=True), null, n_sv=1)
    unnamed = data.set_axis(range(20), axis=1)
    with pytest.raises(ValueError, match="data has default integer labels.*plain arrays"):
        sva(unnamed, model, null, n_sv=1)
    with pytest.raises(ValueError, match="controls has default integer labels"):
        sva(data, model, null, n_sv=1, controls=controls.reset_index(drop=True))


def test_default_labels_on_both_sides_are_accepted(tables):
    data, model, null, _ = tables
    actual = f_pvalues(
        data.set_axis(range(20), axis=1),
        model.reset_index(drop=True),
        null.reset_index(drop=True),
    )
    np.testing.assert_array_equal(actual, f_pvalues(data, model, null))


def test_integer_and_text_labels_are_different(tables):
    data, model, null, _ = tables
    data = data.set_axis([str(i) for i in range(20)], axis=1)
    model = model.set_axis(range(20))
    with pytest.raises(ValueError, match="only in data: '0'.*only in model: 0"):
        f_pvalues(data, model, null)


def test_labelled_designs_must_agree_for_array_data(tables):
    data, model, null, _ = tables
    values = data.to_numpy()
    np.testing.assert_array_equal(f_pvalues(values, model, null), f_pvalues(data, model, null))
    for call in CALLS.values():
        with pytest.raises(ValueError, match="same samples in a different order"):
            call(values, model, null.iloc[::-1])
        with pytest.raises(ValueError, match="null_model and model have different sample labels"):
            call(values, model, null.rename(index={"s00": "other"}))


def test_plain_arrays_stay_positional(tables):
    data, model, null, controls = tables
    order = np.random.default_rng(8).permutation(20)
    values = [table.to_numpy() for table in tables]
    # A single labelled input has nothing to be matched with.
    # The memory layouts differ here, so the last bits may too.
    np.testing.assert_allclose(
        f_pvalues(values[0], model.iloc[order], values[2][order]),
        f_pvalues(values[0], values[1][order], values[2][order]),
        rtol=0,
        atol=1e-12,
    )
    np.testing.assert_array_equal(
        f_pvalues(data, values[1][order], values[2][order]),
        f_pvalues(values[0], values[1][order], values[2][order]),
    )
    reverse = controls.iloc[::-1]
    np.testing.assert_array_equal(
        sva(values[0], values[1], n_sv=1, controls=reverse).pprob_gam, reverse.to_numpy()
    )
    np.testing.assert_array_equal(
        sva(values[0], values[1], n_sv=1, controls=list(reverse)).pprob_gam, reverse.to_numpy()
    )


def test_controls_must_name_the_features(tables):
    data, model, null, controls = tables
    for call in (sva, svaseq):
        with pytest.raises(ValueError, match="controls and data have different feature labels"):
            call(data, model, null, n_sv=1, controls=controls.rename({"g000": "other"}))
        with pytest.raises(ValueError, match="controls has duplicate feature labels: 'g000'"):
            call(data, model, null, n_sv=1, controls=controls.rename({"g001": "g000"}))


def test_unmatched_labels_are_not_checked(tables):
    data, model, null, _ = tables
    expected = f_pvalues(data, model, null)
    # Nothing is matched to the features, so repeated feature names do no harm.
    repeated = data.rename(index={"g001": "g000"})
    np.testing.assert_array_equal(f_pvalues(repeated, model, null), expected)
    repeated = data.rename(columns={"s01": "s00"})
    np.testing.assert_array_equal(
        f_pvalues(repeated, model.to_numpy(), null.to_numpy()), expected
    )


def test_integer_labels_are_matched_as_names(tables):
    data, model, null, _ = tables
    names = range(101, 121)
    data, null = data.set_axis(names, axis=1), null.set_axis(names)
    model = model.set_axis(names).iloc[::-1]
    np.testing.assert_allclose(
        f_pvalues(data, model, null), f_pvalues(*tables[:3]), rtol=0, atol=1e-12
    )


@pytest.mark.parametrize("name", [*CALLS, "estimate_n_sv"])
def test_default_index_is_not_matched_to_reordered_integers(tables, name):
    data, model, null, _ = tables
    order = np.random.default_rng(8).permutation(20)
    calls = {**CALLS, "estimate_n_sv": lambda data, model, null: estimate_n_sv(data, model)}
    # Regrouped columns next to a new design in the same order: the index holds row numbers.
    regrouped = data.set_axis(range(20), axis=1).iloc[:, order]
    fresh = [table.iloc[order].reset_index(drop=True) for table in (model, null)]
    with pytest.raises(ValueError, match="model has default integer labels.*different order"):
        calls[name](regrouped, *fresh)
    # The mirror case is as unclear: the data columns may be numbered in either order.
    unnamed = data.set_axis(range(20), axis=1)
    sorted_design = [table.reset_index(drop=True).iloc[order] for table in (model, null)]
    with pytest.raises(ValueError, match="data has default integer labels.*different order"):
        calls[name](unnamed, *sorted_design)


def test_default_null_index_is_not_matched_to_reordered_integers(tables):
    data, model, null, _ = tables
    order = np.random.default_rng(8).permutation(20)
    data = data.set_axis(range(20), axis=1).iloc[:, order]
    model = model.set_axis(range(20)).iloc[order]
    null = null.iloc[order].reset_index(drop=True)
    for values in (data, data.to_numpy()):
        with pytest.raises(ValueError, match="null_model has default integer labels"):
            f_pvalues(values, model, null)


def test_default_controls_index_is_not_matched_to_reordered_integers(tables):
    data, model, null, controls = tables
    data = data.set_axis(range(200)).iloc[::-1]
    controls = controls.iloc[::-1].reset_index(drop=True)
    for call in (sva, svaseq):
        with pytest.raises(ValueError, match="controls has default integer labels"):
            call(data, model, null, n_sv=1, controls=controls)


def test_zero_dimension_controls_follow_data(tables):
    data, model, null, controls = tables
    fit = sva(data, model, null, n_sv=0, controls=controls.iloc[::-1])
    np.testing.assert_array_equal(fit.pprob_gam, controls.to_numpy())


def test_missing_part_of_a_multiindex_label_rejected(tables):
    data, model, null, _ = tables
    pairs = [("donor", name) for name in model.index]
    pairs[2] = ("donor", float("nan"))
    model = model.set_axis(pd.MultiIndex.from_tuples(pairs))
    with pytest.raises(ValueError, match="model has missing sample labels at positions 2"):
        f_pvalues(data, model, null)


def test_multiindex_samples(tables):
    data, model, null, _ = tables
    pairs = pd.MultiIndex.from_tuples([("donor", name) for name in model.index])
    data, model = data.set_axis(pairs, axis=1), model.set_axis(pairs)
    null = null.set_axis(pairs)
    np.testing.assert_allclose(
        f_pvalues(data, model.iloc[::-1], null), f_pvalues(data, model, null), rtol=0, atol=1e-12
    )
