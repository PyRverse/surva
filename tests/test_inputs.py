"""Synthetic misalignment checks for reference/check_inputs.py (no download, no R)."""

from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def checker(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "reference"))
    import check_inputs

    return check_inputs


@pytest.fixture
def cohort(checker):
    outcome = ["Normal"] * 3 + ["Biopsy"] * 3 + ["mTCC", "sTCC-CIS", "sTCC+CIS"] * 2
    cancer = [o if o in ("Normal", "Biopsy") else "Cancer" for o in outcome]
    batch = ["1", "2", "2", "2", "3", "3", "1", "1", "2", "3", "3", "1"]
    samples = [f"GSM{i}.CEL" for i in range(12)]
    pdata = {"names": samples, "sample": list(range(1, 13)), "outcome": outcome,
             "cancer": cancer, "batch": batch}
    x = np.random.default_rng(2).normal(size=(20, 12))
    features = [f"probe{i}" for i in range(20)]
    options = {"digest": checker.label_digest(cancer, batch), "batches": ("1", "2", "3"),
               "combined_rank": 5}
    return x, features, samples, pdata, options


def shift(values):
    return list(values[1:]) + list(values[:1])


def test_aligned_input_passes(checker, cohort):
    x, features, samples, pdata, options = cohort
    # Digest computed independently with R writeLines and sha256sum.
    assert options["digest"] == (
        "6b34f8af8212aac27bb7d925f8806c49c0e24748980b8f15626fb613eec628d3")
    checked = checker.check_inputs(x, features, samples, pdata, **options)
    assert checked["full"].shape == (12, 3) and checked["null"].shape == (12, 1)
    np.testing.assert_array_equal(checked["full"][:, 2], [0] * 6 + [1] * 6)


def test_whole_row_shift_with_names_is_rejected(checker, cohort):
    x, features, samples, pdata, options = cohort
    shifted = {key: shift(value) for key, value in pdata.items()}
    with pytest.raises(ValueError, match="row names"):
        checker.check_inputs(x, features, samples, shifted, **options)


@pytest.mark.parametrize("keep_index", [False, True])
def test_value_shift_under_fixed_names_is_rejected(checker, cohort, keep_index):
    x, features, samples, pdata, options = cohort
    shifted = {key: value if key == "names" else shift(value) for key, value in pdata.items()}
    if keep_index:
        # Even with a repaired index the label digest still detects the move.
        shifted["sample"] = pdata["sample"]
    with pytest.raises(ValueError, match="digest" if keep_index else "sample index"):
        checker.check_inputs(x, features, samples, shifted, **options)


def test_batch_column_shift_is_rejected(checker, cohort):
    x, features, samples, pdata, options = cohort
    shifted = {**pdata, "batch": shift(pdata["batch"])}
    with pytest.raises(ValueError, match="digest"):
        checker.check_inputs(x, features, samples, shifted, **options)


def test_outcome_must_map_to_phenotype(checker, cohort):
    x, features, samples, pdata, options = cohort
    cancer = list(pdata["cancer"])
    cancer[0] = "Cancer"
    with pytest.raises(ValueError, match="phenotype"):
        checker.check_inputs(x, features, samples, {**pdata, "cancer": cancer}, **options)


@pytest.mark.parametrize("defect", ["duplicate", "nonfinite", "constant", "rank", "missing"])
def test_other_input_defects_are_rejected(checker, cohort, defect):
    x, features, samples, pdata, options = cohort
    x = x.copy()
    if defect == "duplicate":
        features = features[:-1] + features[:1]
    elif defect == "nonfinite":
        x[3, 4] = np.nan
    elif defect == "constant":
        x[5] = 1.0
    elif defect == "rank":
        options = {**options, "combined_rank": 4}
    else:
        pdata = {**pdata, "batch": pdata["batch"][:-1] + [None]}
    with pytest.raises(ValueError):
        checker.check_inputs(x, features, samples, pdata, **options)
