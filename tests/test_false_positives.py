"""The null simulation and its archived results."""

import json
from pathlib import Path

import numpy as np
import pytest

from surva import sva

ROOT = Path(__file__).parents[1]
RESULTS = json.loads((ROOT / "docs/false-positives-results.json").read_text())


@pytest.fixture
def study(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "reference"))
    import false_positives

    return false_positives


def test_simulated_batches_follow_the_protocol(study):
    for scenario, (half, second) in study.SCENARIOS.items():
        data, model, batch = study.simulate(scenario, 0)
        assert data.shape == (1000, 2 * half) and model[:, 1].sum() == half
        if second is not None:
            assert (batch[:half].sum(), batch[half:].sum()) == second


def test_known_batch_keeps_the_nominal_rate(study):
    pvalues = []
    for i in range(10):
        data, model, batch = study.simulate("moderate_confounded", i)
        pvalues.append(study.test_group(data, model, batch))
    assert abs(np.mean(np.array(pvalues) < 0.05) - 0.05) < 0.01


def test_a_forced_surrogate_can_be_a_copy_of_one_feature(study):
    # One of the archived disagreements with R. The p-value of that feature is only rounding.
    data, model, _ = study.simulate("small_none", 2)
    fit = sva(data, model, n_sv=1)
    centred = data - data.mean(axis=1, keepdims=True)
    correlation = np.abs(centred @ fit.sv[:, 0]) / np.linalg.norm(centred, axis=1)
    assert np.sum(correlation > 1 - 1e-9) == 1


@pytest.mark.parametrize(("scenario", "i"), [("small_none", 6), ("moderate_none", 46)])
def test_a_copied_feature_does_not_make_the_fit_depend_on_sample_order(study, scenario, i):
    # Within the iterations the surrogate copies one feature, whose group test is undefined.
    data, model, _ = study.simulate(scenario, i)
    fit = sva(data, model, n_sv=1)
    for seed in range(3):
        order = np.random.default_rng(seed).permutation(len(model))
        again = sva(data[:, order], model[order], n_sv=1)
        np.testing.assert_allclose(
            again.sv @ again.sv.T, (fit.sv @ fit.sv.T)[np.ix_(order, order)], rtol=0, atol=1e-9)


def test_archived_results_and_failures_are_retained():
    assert all(RESULTS["scenarios"][name]["automatic"]["data_sets"] == 1000
               for name in RESULTS["scenarios"])
    assert RESULTS["R_subset"]["largest_p_value_difference"]["automatic"] < 1e-6
    found = [(p["scenario"], p["data_set"]) for p in RESULTS["R_subset"]["problems"]]
    assert found == [("small_none", 2), ("small_none", 6), ("small_none", 12),
                     ("small_none", 15), ("small_none", 33), ("moderate_none", 32),
                     ("moderate_none", 46)]


def test_rerun_after_the_correction_keeps_the_two_remaining_failures():
    rerun = json.loads((ROOT / "docs/false-positives-rerun.json").read_text())
    found = [(p["scenario"], p["data_set"]) for p in rerun["R_subset"]["problems"]]
    assert found == [("small_none", 15), ("moderate_none", 32)]
