"""Record automatic selection through the final fit against automatic.json.

Writes docs/automatic-results.json and leaves the original validation report
untouched. Run in a disposable checkout to preserve the archived results.
"""

import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import scipy

from surva import sva, svaseq

root = Path(__file__).resolve().parents[1]
fixtures = root / "tests" / "fixtures"
ref = json.loads((fixtures / "dimension.json").read_text())
auto = json.loads((fixtures / "automatic.json").read_text())
results = {}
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
    "reference": {"R": auto["R"], "sva": auto["sva"], "seed": auto["seed"]},
    "metrics": results,
    "fixture_sha256": {name: hashlib.sha256((fixtures / name).read_bytes()).hexdigest()
                       for name in ("automatic.json", "dimension.json")},
}
(root / "docs" / "automatic-results.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(results, indent=2))
