"""The simulated data of reference/real_effects.py and its prediction of false positives."""

import sys
from pathlib import Path

import numpy as np

sys.path.append(str(Path(__file__).resolve().parents[1] / "reference"))

import real_effects  # noqa: E402


def test_data_follow_the_protocol():
    data, effect, model, factors = real_effects.simulate("base", 0)
    assert data.shape == (200, 24)
    assert np.all(effect[:40] == 1.5) and not effect[40:].any()
    correlation = np.corrcoef(np.column_stack((model[:, 1], factors)), rowvar=False)
    np.testing.assert_allclose(correlation, [[1, 0.6, 0], [0.6, 1, 0], [0, 0, 1]], atol=1e-10)


def test_only_an_incomplete_adjustment_leaves_group_differences():
    _, _, model, factors = real_effects.simulate("base", 0)
    left, predicted = real_effects.leftover(model, factors, factors)
    np.testing.assert_allclose([left, predicted], [0, 0.05], atol=1e-10)
    left, predicted = real_effects.leftover(model, factors, factors[:, 1:])
    assert left > 1 and predicted > 0.2
