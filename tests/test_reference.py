"""Numerical comparisons to real R sva 3.60.0 output, not Python self-comparisons."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.special import ndtri

from surva import estimate_n_sv, f_pvalues, sva, svaseq
from surva._numerics import _density, _smooth_density, local_fdr

FIXTURES = Path(__file__).parent / "fixtures"


def fixture(name):
    return json.loads((FIXTURES / f"{name}.json").read_text())


@pytest.mark.parametrize("name", ["irw_two", "irw_one", "supervised", "svaseq"])
def test_reference_sva(name):
    ref = fixture(name)
    fun = svaseq if ref["seq"] else sva
    fit = fun(ref["data"], ref["model"], ref["null_model"], n_sv=ref["n_sv"],
              n_iter=ref["n_iter"], controls=ref["controls"])
    projector = fit.sv @ fit.sv.T
    tolerance = 1e-10 if name == "supervised" else 1e-7
    np.testing.assert_allclose(projector, ref["projector"], atol=tolerance, rtol=0)
    np.testing.assert_allclose(fit.sv.T @ fit.sv, np.eye(fit.n_sv), atol=1e-12)
    np.testing.assert_allclose(fit.pprob_gam, ref["pprob_gam"], atol=1e-6, rtol=0)
    if ref["pprob_b"] is not None:
        np.testing.assert_allclose(fit.pprob_b, ref["pprob_b"], atol=1e-6, rtol=0)


def test_reference_f_test():
    ref = fixture("f_test")
    np.testing.assert_allclose(f_pvalues(ref["data"], ref["model"], ref["null_model"]),
                               ref["pvalues"], atol=1e-10, rtol=0)


def test_reference_local_fdr():
    ref = fixture("local_fdr")
    x = ndtri(np.clip(ref["pvalues"], 1e-8, 1-1e-8))
    grid, density = _density(x)
    np.testing.assert_allclose(grid, ref["density_x"], atol=2e-12, rtol=0)
    np.testing.assert_allclose(density, ref["density_y"], atol=2e-12, rtol=0)
    np.testing.assert_allclose(_smooth_density(grid, density, x), ref["smooth_at_x"],
                               atol=1e-7, rtol=0)
    np.testing.assert_allclose(local_fdr(ref["pvalues"]), ref["lfdr"], atol=1e-6, rtol=0)


def test_reference_dimension_estimate():
    ref = fixture("dimension")
    fit = estimate_n_sv(ref["data"], ref["model"], permutations=ref["permutations"])
    assert fit.n_sv == ref["n_sv"]
    np.testing.assert_allclose(fit.observed, ref["observed"], atol=2e-12, rtol=0)
    np.testing.assert_allclose(fit.permuted, ref["permuted"], atol=2e-12, rtol=0)
    np.testing.assert_array_equal(fit.pvalues, ref["pvalues"])
