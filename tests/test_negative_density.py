"""Fits in which the smoothed density of the p-values is negative, against sva 3.60.0."""

import json
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import special

from surva import _numerics, core, sva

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


@pytest.mark.parametrize("name", REFERENCE["constructed"])
def test_every_local_fdr_of_constructed_p_values_agrees_with_r(name):
    # R returns negative values at the smallest p-values, and nowhere else. The limit only serves
    # to notice another rule. docs/real-effects.md has the comparison with the limit of 1e-7.
    reference = np.array(REFERENCE["constructed"][name])
    local_fdr = _numerics.local_fdr(negative_density.constructed()[name])
    np.testing.assert_allclose(local_fdr, np.clip(reference, 0, 1), rtol=0, atol=1e-3)
    assert local_fdr.min() >= 0


def test_constructed_p_values_cover_both_rules():
    lowest = [min(values) for values in REFERENCE["constructed"].values()]
    assert sum(low < -1e-3 for low in lowest) > 5
    inside = 0
    for name, p in negative_density.constructed().items():
        x = special.ndtri(p)
        fitted = _numerics._smooth_density(*_numerics._density(x), x)
        inside += bool((fitted[p > np.median(p)] < 0).any())
    assert inside > 5  # Beside the peak, where a smaller p-value has a positive density.


def test_density_that_cannot_be_computed(monkeypatch):
    monkeypatch.setattr(_numerics, "_smooth_density", lambda *_: np.full(100, np.nan))
    with pytest.raises(ValueError, match="density of the p-values could not be estimated"):
        _numerics.local_fdr(np.linspace(0, 1, 100))


@pytest.mark.parametrize("bad", ["group", "hidden"])
def test_the_error_says_why_every_weight_is_zero(bad, monkeypatch):
    # The first call of each iteration is for the group and the second for the surrogates.
    results = iter([np.zeros(100), np.zeros(100)] if bad == "group"
                   else [np.ones(100), np.ones(100)])
    monkeypatch.setattr(core, "local_fdr", lambda p: next(results))
    data = np.random.default_rng(1).normal(size=(100, 12))
    model = np.column_stack((np.ones(12), np.repeat([0, 1], 6)))
    message = "no p-value of the group is 0.8 or more" if bad == "group" else "no hidden factor"
    with pytest.raises(ValueError, match=f"fewer surrogate directions than n_sv; .*{message}"):
        sva(data, model, n_sv=1)
