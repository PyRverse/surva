import numpy as np
import pytest

from surva import sva


def test_rank_and_tiny_weights():
    x = np.random.default_rng(75100).normal(size=(200, 24))
    model = np.column_stack((np.ones(24), np.repeat([0, 1], 12)))
    with pytest.raises(ValueError, match="independent"):
        sva(x, model, controls=np.eye(200)[0], n_sv=2)
    with pytest.raises(ValueError, match="rank"):
        sva(x, model[:, [0, 0]], n_sv=2)
    a, b = [sva(x, model, controls=np.full(200, w), n_sv=2).sv for w in (1.0, 1e-12)]
    np.testing.assert_allclose(a @ a.T, b @ b.T, atol=1e-10, rtol=0)
