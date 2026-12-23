"""ComBat with pandas input: labels are kept, and samples are matched by name."""

import numpy as np
import pytest

from surva import combat

pd = pytest.importorskip("pandas")


@pytest.fixture
def tables():
    rng = np.random.default_rng(11)
    samples = [f"s{i:02d}" for i in range(18)]
    batch = pd.Series(np.repeat(["x", "y", "z"], [7, 6, 5]), index=samples, name="batch")
    model = pd.DataFrame({"intercept": 1.0, "group": np.tile([0, 1], 9),
                          "age": rng.normal(50, 9, size=18)}, index=samples)
    shift = rng.normal(size=(30, 3))[:, batch.map({"x": 0, "y": 1, "z": 2})]
    data = pd.DataFrame(rng.normal(8, 1, size=(30, 18)) + shift,
                        index=[f"g{i}" for i in range(30)], columns=samples)
    return data, batch, model


def test_tables_equal_arrays_and_keep_labels(tables):
    data, batch, model = tables
    corrected = combat(data, batch, model)
    assert isinstance(corrected, pd.DataFrame)
    assert corrected.index.equals(data.index) and corrected.columns.equals(data.columns)
    plain = combat(data.to_numpy(), batch.tolist(), model.to_numpy())
    assert type(plain) is np.ndarray
    np.testing.assert_array_equal(corrected.to_numpy(), plain)
    assert combat(data, batch, model, return_fit=True).corrected.equals(corrected)


def test_reordered_tables_are_matched(tables):
    data, batch, model = tables
    rng = np.random.default_rng(12)
    moved = combat(data, batch.iloc[rng.permutation(18)], model.iloc[rng.permutation(18)])
    pd.testing.assert_frame_equal(moved, combat(data, batch, model), rtol=0, atol=1e-12)
    unmatched = combat(data, batch.iloc[::-1].to_numpy(), model)
    assert np.max(np.abs(unmatched - moved)) > 0.1


def test_labels_that_cannot_be_matched(tables):
    data, batch, model = tables
    with pytest.raises(ValueError, match="batch and data .*'s03'.*'x03'"):
        combat(data, batch.rename({"s03": "x03"}), model)
    with pytest.raises(ValueError, match="only in data: 's17'"):
        combat(data, batch.iloc[:-1])
    with pytest.raises(ValueError, match="batch has default integer labels"):
        combat(data, batch.reset_index(drop=True))
    with pytest.raises(ValueError, match="batch has duplicate sample labels: 's00'"):
        combat(data, batch.rename({"s01": "s00"}))
    with pytest.raises(ValueError, match="batch and model list the same samples in a different"):
        combat(data.to_numpy(), batch, model.iloc[::-1])


def test_categories_integers_and_nullable_types(tables):
    data, batch, model = tables
    expected = combat(data, batch)
    unused = batch.astype("category").cat.add_categories(["unused"])
    pd.testing.assert_frame_equal(combat(data, unused), expected)
    codes = batch.map({"x": 1, "y": 2, "z": 3})
    pd.testing.assert_frame_equal(combat(data, codes), expected)
    pd.testing.assert_frame_equal(combat(data, codes.astype("Int64"), ref_batch=2),
                                  combat(data, batch, ref_batch="y"))
    gap = data.astype("Float64")
    gap.iloc[3, 4] = pd.NA
    corrected = combat(gap, batch)
    assert corrected.isna().to_numpy().sum() == 1 and np.isnan(corrected.iloc[3, 4])
    batch = batch.astype("string")
    batch.iloc[2] = pd.NA
    with pytest.raises(ValueError, match="missing labels at positions 2"):
        combat(data, batch)


def test_messages_use_names(tables):
    data, batch, model = tables
    with pytest.raises(ValueError, match="nothing new: 'copy'"):
        combat(data, batch, model.assign(copy=2 * model["age"]))
    with pytest.raises(ValueError, match="0/1 columns"):
        combat(data, batch, model.assign(group="a"))
    data.iloc[5, :6] = np.nan
    with pytest.raises(ValueError, match=r"1 feature \('g5'\) with fewer than 2 .* batch 'x'"):
        combat(data, batch)


def test_repeated_feature_names_are_kept(tables):
    data, batch, _ = tables
    data.index = ["same"] * 30
    assert combat(data, batch).index.tolist() == ["same"] * 30


@pytest.mark.parametrize("dtype", [object, "string", "category", "int category"])
def test_categories_coded_as_digits_are_rejected(tables, dtype):
    # Read as numbers, three groups would become one straight line without a message.
    data, batch, _ = tables
    group = pd.Series(np.tile([1, 2, 3], 6), index=batch.index)
    group = group.astype("category") if dtype == "int category" else group.astype(str).astype(dtype)
    for model in (group, group.to_frame("group").assign(intercept=1.0)):
        with pytest.raises(ValueError, match="turn categories into 0/1 columns"):
            combat(data, batch, model)
    dummies = pd.get_dummies(group, drop_first=True)
    assert np.isfinite(combat(data, batch, dummies)).all(axis=None)


@pytest.mark.parametrize("dtype", ["Int64", "boolean", object])
def test_other_numeric_types_are_accepted(tables, dtype):
    data, batch, model = tables
    group = model["group"].astype(dtype)
    pd.testing.assert_frame_equal(combat(data, batch, group), combat(data, batch, model["group"]))
