"""Failure modes and invariants that matter to downstream model construction."""

import numpy as np
import pytest

from surva import estimate_n_sv, f_pvalues, sva, svaseq


@pytest.fixture
def experiment():
    rng = np.random.default_rng(100)
    group = np.repeat([0.0, 1.0], 12)
    design = np.column_stack((np.ones(24), group))
    nuisance = rng.normal(size=24)
    loadings = rng.normal(size=240)
    loadings[::3] = 0
    biology = rng.normal(size=240)
    biology[::2] = 0
    data = (rng.normal(size=(240, 24)) + np.outer(loadings, nuisance)
            + np.outer(biology, group))
    return data, design, design[:, :1]


def test_sample_order_and_feature_offsets_do_not_change_subspace(experiment):
    data, model, null = experiment
    baseline = sva(data, model, null, n_sv=1)
    order = np.random.default_rng(42).permutation(data.shape[1])
    shifted = data + np.arange(len(data))[:, None] / 10
    permuted = sva(shifted[:, order], model[order], null[order], n_sv=1)
    projector = baseline.sv @ baseline.sv.T
    np.testing.assert_allclose(permuted.sv @ permuted.sv.T,
                               projector[np.ix_(order, order)], atol=1e-7, rtol=0)


def test_irw_performs_biological_reweighting(experiment):
    data, model, null = experiment
    fit = sva(data, model, null, n_sv=1)
    q = np.linalg.qr(model)[0]
    residual = data - data @ q @ q.T
    pca = np.linalg.svd(residual, full_matrices=False)[2][:1].T
    assert np.max(np.abs(fit.sv @ fit.sv.T - pca @ pca.T)) > 1e-3
    assert np.ptp(fit.pprob_b) > 0.1
    assert np.ptp(fit.pprob_gam) > 0.1


def test_inputs_are_not_mutated(experiment):
    data, model, null = experiment
    original = tuple(x.copy() for x in experiment)
    sva(data, model, null, n_sv=1)
    for actual, before in zip(experiment, original):
        np.testing.assert_array_equal(actual, before)


def test_zero_dimension_shape(experiment):
    data, model, null = experiment
    for function, values in ((sva, data), (svaseq, np.exp(data))):
        result = function(values, model, null, n_sv=0)
        assert result.sv.shape == (data.shape[1], 0)
        assert result.pprob_b is None
        np.testing.assert_array_equal(result.pprob_gam, np.zeros(len(data)))


def test_default_null_matches_explicit_intercept(experiment):
    data, model, null = experiment
    explicit = sva(data, model, null, n_sv=1)
    inferred = sva(data, model, n_sv=1)
    np.testing.assert_allclose(explicit.sv @ explicit.sv.T, inferred.sv @ inferred.sv.T)


@pytest.mark.parametrize("bad", [-1, True, 1.5, 23])
def test_invalid_dimension_rejected(experiment, bad):
    with pytest.raises(ValueError, match="n_sv"):
        sva(*experiment, n_sv=bad)


@pytest.mark.parametrize("bad", [0, -1, 2.5, True])
def test_invalid_iterations_rejected(experiment, bad):
    with pytest.raises(ValueError, match="n_iter"):
        sva(*experiment, n_sv=1, n_iter=bad)


def test_nonfinite_and_constant_features_rejected(experiment):
    data, model, null = experiment
    invalid = data.copy()
    invalid[0, 0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        sva(invalid, model, null, n_sv=1)
    invalid[0] = 5
    with pytest.raises(ValueError, match="constant"):
        sva(invalid, model, null, n_sv=1)


def test_design_contract(experiment):
    data, model, null = experiment
    with pytest.raises(ValueError, match="rank"):
        sva(data, np.column_stack((model, model[:, 0])), null, n_sv=1)
    with pytest.raises(ValueError, match="nested"):
        sva(data, model, np.arange(len(model))[:, None], n_sv=1)
    with pytest.raises(ValueError, match="intercept"):
        sva(data, model, model[:, 1:], n_sv=1)
    with pytest.raises(ValueError, match="one row per sample"):
        sva(data, model[:-1], null, n_sv=1)


def test_bad_controls_rejected(experiment):
    for weights in [np.zeros(240), np.ones(239), np.full(240, -0.1), np.full(240, np.inf)]:
        with pytest.raises(ValueError, match="controls"):
            sva(*experiment, n_sv=1, controls=weights)
    with pytest.raises(ValueError, match="requires controls"):
        sva(*experiment, n_sv=1, method="supervised")


def test_unsupplied_method_rejected(experiment):
    with pytest.raises(ValueError, match="supported methods"):
        sva(*experiment, n_sv=1, method="two-step")


@pytest.mark.parametrize("constant", [0, -1, np.inf, np.nan])
def test_bad_sequence_constant(experiment, constant):
    data, model, null = experiment
    with pytest.raises(ValueError, match="constant"):
        svaseq(np.exp(data), model, null, constant=constant, n_sv=1)


def test_negative_counts_rejected(experiment):
    with pytest.raises(ValueError, match="nonnegative"):
        svaseq(*experiment, n_sv=1)


def test_dimension_estimator_reproducible_and_auditable(experiment):
    data, model, _ = experiment
    a = estimate_n_sv(data, model, n_permutations=10, seed=42)
    b = estimate_n_sv(data, model, n_permutations=10, seed=42)
    assert a.n_sv == b.n_sv
    np.testing.assert_array_equal(a.permuted, b.permuted)
    assert np.all(np.diff(a.pvalues) >= 0)
    np.testing.assert_allclose(a.permuted.sum(axis=1), 1)


def test_invalid_permutations_rejected(experiment):
    data, model, _ = experiment
    with pytest.raises(ValueError, match="every sample"):
        estimate_n_sv(data, model, permutations=np.zeros((2, *data.shape), dtype=int))
    with pytest.raises(ValueError, match="integer"):
        estimate_n_sv(data, model, permutations=np.zeros((2, *data.shape), dtype=float))


def test_f_test_constant_feature_rejected(experiment):
    data, model, null = experiment
    with pytest.raises(ValueError, match="constant"):
        f_pvalues(np.ones_like(data), model, null)


def test_empty_weighted_controls_do_not_require_matrix_rank(experiment, monkeypatch):
    # NumPy 1.26 cannot reduce the singular values of a zero-row matrix.
    matrix_rank = np.linalg.matrix_rank

    def nonempty_rank(matrix):
        assert matrix.shape[0] > 0
        return matrix_rank(matrix)

    monkeypatch.setattr(np.linalg, "matrix_rank", nonempty_rank)
    controls = np.zeros(experiment[0].shape[0])
    with pytest.raises(ValueError, match="controls provide fewer"):
        sva(*experiment, n_sv=1, controls=controls)
    result = sva(*experiment, n_sv=0, controls=controls)
    assert result.sv.shape == (experiment[0].shape[1], 0)
    np.testing.assert_array_equal(result.pprob_gam, controls)
