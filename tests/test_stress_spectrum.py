"""Deterministic spectrum stress checks without R, mirroring stress_spectrum.R."""

import numpy as np
import pytest

from surva import sva

MODEL = np.column_stack((np.ones(24), np.repeat([0, 1], 12)))


def construction(seed=75121):
    rng = np.random.default_rng(seed)
    basis = np.linalg.qr(np.column_stack((MODEL, rng.normal(size=(24, 3)))))[0][:, 2:]
    left = np.linalg.qr(rng.normal(size=(200, 3)))[0]
    return basis, left, rng


@pytest.mark.parametrize("gap", [1e-2, 1e-10])
def test_nearly_repeated_values_stay_in_identifiable_span(gap):
    basis, left, _ = construction()
    x = left @ np.diag([1, 0.5, 0.5 * (1 - gap)]) @ basis.T
    sv = sva(x, MODEL, controls=np.ones(200), n_sv=2).sv
    span = basis @ basis.T
    np.testing.assert_allclose(span @ sv, sv, atol=1e-12, rtol=0)
    first = np.outer(sv[:, 0], sv[:, 0])
    np.testing.assert_allclose(first, np.outer(basis[:, 0], basis[:, 0]), atol=1e-12, rtol=0)
    if gap == 1e-2:
        np.testing.assert_allclose(sv @ sv.T, basis[:, :2] @ basis[:, :2].T, atol=1e-12, rtol=0)


@pytest.mark.parametrize("weight,accepted", [(1e-4, True), (1e-12, True), (1e-14, False),
                                             (1e-16, False)])
def test_mixed_weights_follow_rank_tolerance(weight, accepted):
    basis, _, rng = construction()
    x = np.vstack((np.outer(rng.normal(size=100), basis[:, 0]),
                   rng.normal(size=(100, 2)) @ np.diag([1, 0.5]) @ basis[:, 1:].T))
    controls = np.repeat([1.0, weight], 100)
    if not accepted:
        with pytest.raises(ValueError, match="independent"):
            sva(x, MODEL, controls=controls, n_sv=2)
        return
    sv = sva(x, MODEL, controls=controls, n_sv=2).sv
    np.testing.assert_allclose(np.outer(sv[:, 0], sv[:, 0]),
                               np.outer(basis[:, 0], basis[:, 0]), atol=1e-12, rtol=0)
    top = np.linalg.svd(x[100:], full_matrices=False)[2][0]
    truth = np.column_stack((basis[:, 0], top))
    tolerance = 1e-12 if weight == 1e-4 else 1e-6
    np.testing.assert_allclose(sv @ sv.T, truth @ truth.T, atol=tolerance, rtol=0)
