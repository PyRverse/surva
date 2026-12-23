"""Fits in which the smoothed density of the p-values is negative, against sva 3.60.0."""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

from surva import _numerics

ROOT = Path(__file__).parents[1]
sys.path.append(str(ROOT / "reference"))

import negative_density  # noqa: E402
import real_effects  # noqa: E402
from false_positives import test_group as group_pvalues  # noqa: E402

REFERENCE = json.loads((ROOT / "tests/fixtures/negative_density.json").read_text())


@pytest.mark.parametrize("case", REFERENCE["fits"], ids=lambda case: case["scenario"])
def test_fits_that_used_to_stop_agree_with_r(case):
    data, _, model, _ = real_effects.simulate(case["scenario"], case["data_set"])
    fit, stopped, _ = negative_density.watched_fit(data, model, 5)
    assert stopped is not None  # Otherwise this tests nothing.
    own = group_pvalues(data, model, fit.sv), fit.pprob_gam, fit.pprob_b
    for (name, limit), values in zip(negative_density.LIMITS.items(), own, strict=True):
        np.testing.assert_allclose(values, case[name], rtol=0, atol=limit)


@pytest.mark.parametrize("case", REFERENCE["constructed"])
def test_negative_density_at_the_smallest_p_value(case):
    local_fdr = _numerics.local_fdr(case["pvalues"])
    assert local_fdr.min() > 0 and local_fdr.max() <= 1
    if case["smallest"] > 0:  # The density is positive there, so nothing differs from R.
        assert local_fdr.min() == pytest.approx(case["smallest"], abs=1e-5)
    else:
        assert case["smallest"] < -1e-3 and local_fdr.min() < 0.1


def test_density_that_cannot_be_computed(monkeypatch):
    monkeypatch.setattr(_numerics, "_smooth_density", lambda *_: np.full(100, np.nan))
    with pytest.raises(ValueError, match="density of the p-values could not be estimated"):
        _numerics.local_fdr(np.linspace(0, 1, 100))
