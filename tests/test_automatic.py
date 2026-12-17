"""Compare shared BE schedules and subsequent SVA fits with sva 3.60.0."""

import json
from pathlib import Path

import numpy as np
import pytest

from surva import estimate_n_sv, sva, svaseq

FIXTURES = Path(__file__).parent / "fixtures"
SOURCE = json.loads((FIXTURES / "dimension.json").read_text())
REFERENCE = json.loads((FIXTURES / "automatic.json").read_text())


@pytest.mark.parametrize("name", ["irw", "zero", "moderated", "controls"])
def test_shared_selection_and_fit(name):
    case = REFERENCE["cases"][name]
    data = np.asarray(SOURCE["data"])
    m, n = data.shape
    schedule = np.asarray(SOURCE["permutations"])
    model = SOURCE["model"]
    options = {}
    if name == "zero":
        data = np.eye(n)[np.arange(m) % n]
    if name == "controls":
        options["controls"] = np.resize([1, 0, 0.5, 0], m)
    if name == "moderated":
        data = np.rint(10 * data.clip(min=0))
        options["constant"] = 2.5
    assay = np.log(data + 2.5) if name == "moderated" else data
    selection = estimate_n_sv(assay, model, permutations=schedule)
    assert selection.n_sv == case["n_sv"]
    np.testing.assert_array_equal(selection.pvalues, np.array(case["hits"]) / len(schedule))
    method = svaseq if name == "moderated" else sva
    fit = method(data, model, REFERENCE["null_model"], permutations=schedule, **options)
    assert fit.n_sv == selection.n_sv
    assert fit.sv.shape == tuple(case["shape"])
    tol = 1e-10 if name == "controls" else 1e-7
    np.testing.assert_allclose(fit.sv @ fit.sv.T, case["projector"], atol=tol, rtol=0)
    np.testing.assert_allclose(fit.pprob_gam, case["gamma"], atol=1e-6, rtol=0)
    if case["biology"] is None:
        assert fit.pprob_b is None
    else:
        np.testing.assert_allclose(fit.pprob_b, case["biology"], atol=1e-6, rtol=0)


def test_schedule_must_be_valid_and_used():
    schedule = np.array(SOURCE["permutations"])
    schedule[0, 0, 0] = schedule[0, 0, 1]
    with pytest.raises(ValueError, match="every sample index"):
        sva(SOURCE["data"], SOURCE["model"], permutations=schedule)
    with pytest.raises(ValueError, match="automatic"):
        sva(SOURCE["data"], SOURCE["model"], n_sv=2, permutations=schedule)
