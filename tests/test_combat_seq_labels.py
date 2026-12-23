"""ComBat-seq with pandas input: labels, categories and factors."""

import json
from pathlib import Path

import numpy as np
import pytest

from surva import combat_seq

pd = pytest.importorskip("pandas")


@pytest.fixture
def tables():
    rng = np.random.default_rng(31)
    samples = [f"s{i:02d}" for i in range(12)]
    batch = pd.Series(["x", "y"] * 6, index=samples)
    group = pd.Series(np.repeat(["a", "b", "c"], 4), index=samples)
    covariates = pd.DataFrame({"site": ["n", "n", "n", "s", "s", "s"] * 2,
                               "age": rng.normal(size=12)}, index=samples)
    mean = np.exp(rng.normal(4, 1, size=(60, 1)) + 0.5 * (batch == "x").to_numpy())
    counts = pd.DataFrame(rng.negative_binomial(4, 4 / (4 + mean)),
                          index=[f"g{i}" for i in range(60)], columns=samples)
    return counts, batch, group, covariates


def test_tables_equal_arrays_and_keep_labels(tables):
    counts, batch, group, covariates = tables
    corrected = combat_seq(counts, batch, group, covariates)
    assert corrected.index.equals(counts.index) and corrected.columns.equals(counts.columns)
    assert (corrected.dtypes == np.int64).all()
    numbers = np.column_stack((covariates["site"] == "s", covariates["age"]))
    plain = combat_seq(counts.to_numpy(), batch.tolist(), group.tolist(), numbers)
    assert type(plain) is np.ndarray
    np.testing.assert_array_equal(corrected.to_numpy(), plain)
    fit = combat_seq(counts, batch, group, covariates, return_fit=True)
    pd.testing.assert_frame_equal(fit.corrected, corrected)


def test_reordered_tables_are_matched(tables):
    counts, batch, group, covariates = tables
    rng = np.random.default_rng(32)
    order = [rng.permutation(12) for _ in range(3)]
    moved = combat_seq(counts, batch.iloc[order[0]], group.iloc[order[1]],
                       covariates.iloc[order[2]])
    pd.testing.assert_frame_equal(moved, combat_seq(counts, batch, group, covariates))


def test_labels_that_cannot_be_matched(tables):
    counts, batch, group, covariates = tables
    with pytest.raises(ValueError, match="group and counts have different.*'s03'.*'x03'"):
        combat_seq(counts, batch, group.rename({"s03": "x03"}))
    with pytest.raises(ValueError, match="batch has default integer labels"):
        combat_seq(counts, batch.reset_index(drop=True))
    with pytest.raises(ValueError, match="batch and covariates list the same samples in a diff"):
        combat_seq(counts.to_numpy(), batch, group.tolist(), covariates.iloc[::-1])
    with pytest.raises(ValueError, match="batch must be one-dimensional"):
        combat_seq(counts, batch.to_frame())


def test_confounded_columns_are_named(tables):
    counts, batch, group, covariates = tables
    with pytest.raises(ValueError, match="confounded with batch.*new: covariate 'kit' 'q'"):
        combat_seq(counts, batch, group, covariates.assign(kit=batch.map({"x": "p", "y": "q"})))
    with pytest.raises(ValueError, match="with each other or with group.*new: covariate 'arm' 'b'"):
        combat_seq(counts, batch, group, group.rename("arm"))


def test_categories(tables):
    counts, batch, group, covariates = tables
    expected = combat_seq(counts, batch, group)
    # Unused categories are ignored. The first category in use is the baseline, as in R.
    ordered = group.astype(pd.CategoricalDtype(["unused", "c", "a", "b"]))
    np.testing.assert_array_equal(combat_seq(counts, batch.astype("category"), ordered), expected)
    pd.testing.assert_frame_equal(combat_seq(counts, batch, covariates=group), expected)
    digits = group.map({"a": 1, "b": 2, "c": 3})
    pd.testing.assert_frame_equal(
        combat_seq(counts, batch, covariates=digits.astype("category")), expected)
    pd.testing.assert_frame_equal(
        combat_seq(counts, batch, covariates=digits.astype(str)), expected)
    assert not combat_seq(counts, batch, covariates=digits).equals(expected)


def test_nullable_integers(tables):
    counts, batch, group, _ = tables
    expected = combat_seq(counts, batch, group)
    pd.testing.assert_frame_equal(combat_seq(counts.astype("Int64"), batch, group), expected)
    gap = counts.astype("Int64")
    gap.iloc[1, 2] = pd.NA
    with pytest.raises(ValueError, match="missing values"):
        combat_seq(gap, batch, group)


@pytest.mark.filterwarnings("ignore:.*only zeros in others")
def test_text_covariates_are_expanded_as_in_r():
    reference = json.loads((Path(__file__).parent / "fixtures/combatseq.json").read_text())
    data = reference["datasets"]["text_covariates_only"]
    covariates = pd.DataFrame(reference["covariates"]["text"])
    counts = np.array(data["counts"])
    expected = combat_seq(counts, data["batch"], covariates=np.column_stack([
        covariates["site"] == "north", covariates["site"] == "west", covariates["age"]]))
    np.testing.assert_array_equal(
        combat_seq(counts, data["batch"], covariates=covariates), expected)


@pytest.mark.filterwarnings("ignore:.*only zeros in others")
def test_warnings_name_genes_by_label(tables):
    counts, batch, group, _ = tables
    height = pd.Series(np.random.default_rng(3).normal(300, 10, 12), index=counts.columns)
    counts = counts // 50
    with pytest.warns(UserWarning, match="100 times the largest count of the gene .'g[0-9]+'"):
        combat_seq(counts, batch, group, height, standardize=False)
