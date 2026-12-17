"""Failure checks for reference/bladder.py on synthetic inputs (no download, no R)."""

from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def bladder(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "reference"))
    import bladder

    return bladder


@pytest.fixture
def cohort(bladder):
    from check_inputs import label_digest

    outcome = ["Normal"] * 3 + ["Biopsy"] * 3 + ["mTCC", "sTCC-CIS", "sTCC+CIS"] * 2
    cancer = [o if o in ("Normal", "Biopsy") else "Cancer" for o in outcome]
    batch = ["1", "2", "2", "2", "3", "3", "1", "1", "2", "3", "3", "1"]
    samples = [f"GSM{i}.CEL" for i in range(12)]
    labels = {"names": samples, "sample": list(range(1, 13)), "outcome": outcome,
              "cancer": cancer, "batch": batch}
    x = np.random.default_rng(3).normal(size=(20, 12))
    options = {"expected": samples, "shape": (20, 12), "batches": ("1", "2", "3"),
               "digest": label_digest(cancer, batch), "combined_rank": 5}
    return x, [f"p{i}" for i in range(20)], samples, labels, options


def test_aligned_cohort_is_accepted(bladder, cohort):
    x, features, samples, labels, options = cohort
    inputs = bladder.checked_inputs(x, features, samples, labels, **options)
    assert inputs["full"].shape == (12, 3)


def test_columns_moved_with_their_names_are_rejected(bladder, cohort):
    x, features, samples, labels, options = cohort
    order = list(range(1, 12)) + [0]
    moved = {k: [v[i] for i in order] for k, v in labels.items()}
    with pytest.raises(ValueError, match="sample order"):
        bladder.checked_inputs(x[:, order], features, [samples[i] for i in order], moved,
                               **options)


@pytest.mark.parametrize("column", ["batch", "cancer"])
def test_labels_moved_under_fixed_columns_are_rejected(bladder, cohort, column):
    x, features, samples, labels, options = cohort
    moved = {**labels, column: labels[column][1:] + labels[column][:1]}
    with pytest.raises(ValueError, match="digest|phenotype"):
        bladder.checked_inputs(x, features, samples, moved, **options)


def test_bh_matches_r_p_adjust(bladder):
    p = np.array([0.01, 0.04, 0.03, 0.2, 0.04, 0.9, 0.001])
    # R 4.6.1: p.adjust(p, "BH")
    expected = [0.035, 0.056, 0.056, 0.2333333333333333648, 0.056, 0.9, 0.007]
    np.testing.assert_allclose(bladder.bh(p), expected, rtol=1e-15, atol=0)
