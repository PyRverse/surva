"""Compare ComBat in Surva with the outputs of combat.R and combat_bladder.R.

Usage: python reference/combat_bladder.py <raw-directory> <new-directory>

The raw directory is the output of reference/combat_bladder.R. Only aggregate metrics and
probe identifiers are written, to <new-directory>/combat-results.json. Exits 1 if any limit
in docs/combat-protocol.md that is checked here fails. Batch estimates and priors are
checked for the simulated cases in which combat.R records them, not for bladderbatch.
"""

import hashlib
import json
import platform
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import scipy
from bladder import bh

import surva
from surva import combat, f_pvalues

ROOT = Path(__file__).resolve().parents[1]
LIMIT = 1e-10
# Counts of F test p-values at 0.05 published in the upstream test_combat_bladderbatch.R.
# The one for ref_batch=2 is commented out there.
UPSTREAM = {
    ("none", False, None): 12468, ("intercept", False, None): 12468,
    ("cancer", False, None): 18507, ("cancer", True, None): 17115,
    ("none", False, 1): 11614, ("cancer", True, 3): 18153, ("cancer", False, 2): 19122,
}


def distances(corrected, expected, change):
    """Largest differences, and how Surva's compare with those of R after reordering."""
    difference = np.abs(corrected - expected)
    worst = np.nanmax(difference, axis=1)
    metrics = {"maximum": float(worst.max()), "median": float(np.nanmedian(difference))}
    if change is not None:
        metrics |= {"R_reordered_maximum": float(change.max()),
                    "features_beyond_R_reordered": int(np.sum(worst > change))}
    return metrics


def unchanged(data, corrected, batch, ref):
    """Check that constant features and the reference batch are returned exactly."""
    constant = np.zeros(len(data), dtype=bool)
    for label in np.unique(batch):
        part = data[:, batch == label]
        if part.shape[1] > 1:
            constant |= np.ptp(part, axis=1) == 0
    same = np.array_equal(corrected[constant], data[constant], equal_nan=True)
    if ref is not None:
        kept = batch == ref
        same &= np.array_equal(corrected[:, kept], data[:, kept], equal_nan=True)
    return bool(same), int(constant.sum())


def estimate_distances(fit, estimates):
    """Largest absolute difference in the estimates and relative difference in the priors."""
    worst = {}  # A non-parametric fit has no recorded priors.
    for k, expected in enumerate(estimates):
        for name, value in expected.items():
            actual = getattr(fit, name)[k]
            if name.endswith(("_hat", "_star")):
                key, change = "estimates_maximum", np.abs(actual[fit.adjusted] - value)
            else:
                key, change = "priors_maximum_relative", np.abs(actual - value) / np.abs(value)
            worst[key] = max(worst.get(key, 0.0), float(np.max(change)))
    return worst


def simulated():
    reference = json.loads((ROOT / "tests/fixtures/combat.json").read_text())
    results = []
    for case in reference["cases"]:
        dataset = reference["datasets"][case["dataset"]]
        data = np.array(dataset["data"], dtype=float)
        options = {key: case[key] for key in ("par_prior", "mean_only", "ref_batch")}
        fit = combat(data, dataset["batch"],
                     reference["covariates"] if case["covariates"] else None, **options,
                     return_fit=True)
        corrected = fit.corrected
        same, _ = unchanged(data, corrected, np.array(dataset["batch"]), case["ref_batch"])
        metrics = distances(corrected, np.array(case["corrected"], dtype=float),
                            np.array(case["reorder_change"]))
        gaps = np.array_equal(np.isnan(corrected), np.isnan(data))
        passed = metrics["maximum"] <= LIMIT and same and gaps
        if case["estimates"]:
            extra = estimate_distances(fit, case["estimates"])
            passed = passed and all(value <= LIMIT for value in extra.values())
            metrics |= extra
        results.append({"dataset": case["dataset"], **options, "covariates": case["covariates"],
                        **metrics, "passed": passed})
    return results


def bladder(raw):
    meta = json.loads((raw / "meta.json").read_text())

    def read(name, width=1):
        values = np.fromfile(raw / f"{name}.bin", dtype="<f8")
        values[np.isnan(values)] = np.nan  # R's NA makes NumPy warn.
        return values if width == 1 else values.reshape(width, -1).T

    cancer = read("covariates", 3)
    models = {"none": None, "intercept": cancer[:, :1], "cancer": cancer}
    results = []
    for i, case in enumerate(meta["cases"], 1):
        data, batch = read(case["data"], 57), read(f"{case['data']}_batch")
        options = {key: case[key] for key in ("par_prior", "mean_only", "ref_batch")}
        started = time.perf_counter()
        corrected = combat(data, batch, models[case["model"]], **options)
        seconds = time.perf_counter() - started
        expected = read(f"case{i}", 57)
        change = read(f"reorder{i}") if case["reorder"] else None
        same, constant = unchanged(data, corrected, batch, case["ref_batch"])
        result = {"data": case["data"], "model": case["model"], **options,
                  "shape": list(data.shape), "missing_values": int(np.isnan(data).sum()),
                  "constant_features": constant, **distances(corrected, expected, change),
                  "seconds_python": seconds, "seconds_R": case["seconds"]}
        gates = {"values": result["maximum"] <= LIMIT, "unchanged": same,
                 "missing": np.array_equal(np.isnan(corrected), np.isnan(expected))}
        if case["f_test"]:
            p, r_p = f_pvalues(corrected, cancer, cancer[:, :1]), read(f"p{i}")
            calls, r_calls = bh(p) < 0.05, read(f"bh{i}") < 0.05
            result["f_test"] = {
                "maximum": float(np.max(np.abs(p - r_p))), "p_below_0.05": int(np.sum(p < 0.05)),
                "calls_python": int(calls.sum()), "calls_R": int(r_calls.sum()),
                "different_calls": [meta["features"][j] for j in np.flatnonzero(calls != r_calls)]}
            gates["p_values"] = result["f_test"]["maximum"] <= LIMIT
            gates["calls"] = not result["f_test"]["different_calls"]
            key = (case["model"], case["mean_only"], case["ref_batch"])
            if case["data"] == "full_complete" and case["par_prior"] and key in UPSTREAM:
                result["f_test"]["upstream_count"] = UPSTREAM[key]
                gates["upstream_count"] = result["f_test"]["p_below_0.05"] == UPSTREAM[key]
        results.append({**result, "gates": gates, "passed": all(gates.values())})
    first = combat(read("full_complete", 57)[:100], read("full_complete_batch"), par_prior=False)
    count = int(np.sum(f_pvalues(first, cancer, cancer[:, :1]) <= 0.05))
    small = {"p_below_0.05": count, "upstream_count": 78, "passed": count == 78}
    return meta, results, small


if __name__ == "__main__":
    raw, output = Path(sys.argv[1]), Path(sys.argv[2])
    output.mkdir(parents=True, exist_ok=True)
    warnings.simplefilter("ignore", UserWarning)
    cases = simulated()
    meta, public, small = bladder(raw)
    paths = ("reference/combat.R", "reference/combat_bladder.R", "reference/combat_bladder.py",
             "reference/check_bladder.R", "src/surva/_combat.py")
    fixture = ROOT / "tests/fixtures/combat.json"
    report = {
        "protocol": "docs/combat-protocol.md", "limit": LIMIT,
        "python": platform.python_version(), "numpy": np.__version__,
        "scipy": scipy.__version__, "surva": surva.__version__,
        "reference": {k: meta[k] for k in ("R", "packages", "blas", "lapack")},
        "archive_sha256": meta["archive_sha256"],
        "script_sha256": {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in paths},
        "fixture_sha256": {fixture.name: hashlib.sha256(fixture.read_bytes()).hexdigest()},
        "simulated": cases, "bladderbatch": public, "bladderbatch_first_100_nonparametric": small,
        "passed": all(c["passed"] for c in cases + public) and small["passed"],
    }
    with (output / "combat-results.json").open("x") as stream:
        stream.write(json.dumps(report, indent=1) + "\n")
    for name, group in (("simulated", cases), ("bladderbatch", public)):
        print(name, len(group), "cases,", sum(not c["passed"] for c in group), "failed, maximum",
              max(c["maximum"] for c in group))
    print("first 100 features, non-parametric:", small)
    raise SystemExit(0 if report["passed"] else 1)
