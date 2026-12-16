"""Record quantitative differences from the committed real R fixtures."""

import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import subspace_angles

from surva import estimate_n_sv, f_pvalues, sva, svaseq
from surva._numerics import local_fdr

root = Path(__file__).resolve().parents[1]
fixtures = root / "tests" / "fixtures"
for fixture in fixtures.glob("*.json"):
    fixture.write_bytes(fixture.read_bytes().replace(b"\r\n", b"\n"))
results = {}
for name in ["irw_one", "irw_two", "supervised", "svaseq"]:
    ref = json.loads((fixtures / f"{name}.json").read_text())
    fit = (svaseq if ref["seq"] else sva)(
        ref["data"], ref["model"], ref["null_model"], n_sv=ref["n_sv"],
        n_iter=ref["n_iter"], controls=ref["controls"])
    metrics = {
        "max_projector_absolute_difference": float(np.max(np.abs(fit.sv @ fit.sv.T
                                                                   - ref["projector"]))),
        "max_subspace_angle_radians": float(np.max(subspace_angles(fit.sv, ref["sv"]))),
        "max_pprob_gam_absolute_difference": float(np.max(np.abs(fit.pprob_gam
                                                                   - ref["pprob_gam"]))),
    }
    if fit.pprob_b is not None:
        metrics["max_pprob_b_absolute_difference"] = float(np.max(np.abs(fit.pprob_b
                                                                         - ref["pprob_b"])))
    results[name] = metrics
ref = json.loads((fixtures / "f_test.json").read_text())
results["f_test"] = {"max_pvalue_absolute_difference": float(np.max(np.abs(
    f_pvalues(ref["data"], ref["model"], ref["null_model"]) - ref["pvalues"])))}
ref = json.loads((fixtures / "local_fdr.json").read_text())
results["local_fdr"] = {"max_absolute_difference": float(np.max(np.abs(
    local_fdr(ref["pvalues"]) - ref["lfdr"])))}
ref = json.loads((fixtures / "dimension.json").read_text())
dimension = estimate_n_sv(ref["data"], ref["model"], permutations=ref["permutations"])
results["dimension"] = {"python": dimension.n_sv, "R": ref["n_sv"],
                         "max_permutation_statistic_absolute_difference": float(np.max(np.abs(
                             dimension.permuted - ref["permuted"])))}
auto = json.loads((fixtures / "automatic.json").read_text())
for name, case in auto["cases"].items():
    data = np.asarray(ref["data"])
    m, n = data.shape
    if name == "zero":
        data = np.eye(n)[np.arange(m) % n]
    options = {}
    if name == "controls":
        options["controls"] = np.resize([1, 0, 0.5, 0], m)
    if name == "moderated":
        data = np.rint(10 * data.clip(min=0))
        options["constant"] = 2.5
    method = svaseq if name == "moderated" else sva
    fit = method(data, ref["model"], auto["null_model"],
                 permutations=ref["permutations"], **options)
    metrics = {"python": fit.n_sv, "R": case["n_sv"],
               "max_projector_absolute_difference": float(np.max(np.abs(
                   fit.sv @ fit.sv.T - case["projector"]))),
               "max_pprob_gam_absolute_difference": float(np.max(np.abs(
                   fit.pprob_gam - case["gamma"])))}
    if case["biology"] is not None:
        metrics["max_pprob_b_absolute_difference"] = float(np.max(np.abs(
            fit.pprob_b - case["biology"])))
    results["automatic_" + name] = metrics
report = {
    "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
    "reference": json.loads((fixtures / "provenance.json").read_text()),
    "metrics": results,
    "fixture_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                       for p in sorted(fixtures.glob("*.json"))},
}
(root / "docs" / "validation-results.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(results, indent=2))

