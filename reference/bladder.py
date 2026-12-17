"""Compare Surva with sva 3.60.0 on the bladderbatch protocol cohort.

Usage: python reference/bladder.py <bladderbatch_1.50.0.tar.gz> <new-directory>

Runs the R input check and reference/bladder.R with the pinned R installation
on PATH, keeps raw R outputs and sample labels in a temporary directory, and
writes only aggregate metrics to <new-directory>/bladder-results.json. Exits 1
if any frozen gate in docs/bladder-protocol.md fails.
"""

import hashlib
import json
import platform
import subprocess
import sys
import time
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import scipy
from check_inputs import check_inputs
from scipy.linalg import subspace_angles

import surva
from surva import core, f_pvalues, sva

HERE = Path(__file__).resolve().parent
SAMPLES = [f"GSM{i}.CEL" for i in range(71019, 71078) if i not in (71027, 71057)]
SHAPE = (22283, 57)
GATES = {"projector": 1e-7, "pprob_gam": 1e-6, "pprob_b": 1e-6, "f_pvalue": 1e-6}
BATCHES = ("1", "2", "3", "4", "5")


def checked_inputs(x, features, samples, labels, *, expected=SAMPLES, shape=SHAPE, **options):
    """Require the protocol dimensions and accession order, then apply check_inputs."""
    if x.shape != shape or list(samples) != list(expected):
        raise ValueError("expression dimensions or sample order differ from the protocol")
    return check_inputs(x, features, samples, labels, **options)


def bh(p):
    """Benjamini-Hochberg adjusted p-values, as R p.adjust(method = 'BH')."""
    order = np.argsort(p, kind="stable")[::-1]
    ranked = p[order] * len(p) / np.arange(len(p), 0, -1)
    adjusted = np.empty_like(p)
    adjusted[order] = np.minimum(1, np.minimum.accumulate(ranked))
    return adjusted


def residual_ss(x, design):
    return np.sum(core._residual(x, design) ** 2, axis=1)


def partial_batch_r2(x, base, batch):
    """Fractional RSS reduction on adding batch indicators to ``base``."""
    indicators = np.column_stack([[b == level for b in batch] for level in BATCHES[1:]])
    combined = np.column_stack((base, indicators))
    reduced, full = residual_ss(x, base), residual_ss(x, combined)
    zero = int(np.sum(reduced <= np.finfo(float).tiny))
    r2 = np.divide(reduced - full, reduced, out=np.full_like(reduced, np.nan),
                   where=reduced > np.finfo(float).tiny)
    quartiles = np.nanquantile(r2, [0.25, 0.5, 0.75])
    return {"design_rank": int(np.linalg.matrix_rank(combined)),
            "design_columns": combined.shape[1], "zero_denominators": zero,
            "median": float(quartiles[1]), "iqr": [float(quartiles[0]), float(quartiles[2])]}


def cancer_coefficient(x, design):
    return np.linalg.lstsq(design, x.T, rcond=None)[0][2]


def signal(before, after):
    return {"correlation": float(np.corrcoef(before, after)[0, 1]),
            "median_absolute_shift": float(np.median(np.abs(after - before))),
            "sign_reversals": int(np.sum(np.sign(before) * np.sign(after) < 0))}


def diagnostics(x, full, sv, batch, before_coefficient):
    design = np.column_stack((full, sv))
    return {"design_rank": int(np.linalg.matrix_rank(design)),
            "design_columns": design.shape[1],
            "partial_batch_r2": partial_batch_r2(x, design, batch),
            "cancer_vs_normal": signal(before_coefficient, cancer_coefficient(x, design))}


def largest(values_py, values_r, features, first_py, first_r, count=5):
    difference = np.abs(values_py - values_r)
    return [{"feature": features[i], "python": float(values_py[i]), "R": float(values_r[i]),
             "first_round_p_python": float(first_py[i]), "first_round_p_R": float(first_r[i])}
            for i in np.argsort(difference, kind="stable")[::-1][:count]]


def compare(raw, x, inputs, features, before_coefficient, n):
    full, null, batch = inputs["full"], inputs["null"], inputs["batch"]
    read = lambda name: np.fromfile(raw / f"{name}.bin", dtype="<f8")  # noqa: E731
    r_sv = read(f"sv{n}").reshape(n, 57).T
    started = time.perf_counter()
    fit = sva(x, full, null, n_sv=n, n_iter=5)
    seconds = time.perf_counter() - started
    r_gam, r_b, r_after, r_bh = (read(f"{k}{n}") for k in ("gam", "b", "after", "bh"))
    r_first = read(f"first{n}")
    first = core._f_pvalues(
        x, *(np.column_stack((d, core._right_vectors(core._residual(x, full), n)))
             for d in (full, null)))
    after = f_pvalues(x, np.column_stack((full, fit.sv)), np.column_stack((null, fit.sv)))
    after_on_r = f_pvalues(x, np.column_stack((full, r_sv)), np.column_stack((null, r_sv)))
    decisions, r_decisions = bh(after) < 0.05, r_bh < 0.05
    changed = np.flatnonzero(decisions != r_decisions)
    arrays = [fit.sv, fit.pprob_gam, fit.pprob_b, after]
    metrics = {
        "finite": bool(all(np.isfinite(a).all() for a in arrays + [r_sv, r_gam, r_b])),
        "equal_dimensions": fit.sv.shape == r_sv.shape and fit.pprob_gam.shape == r_gam.shape,
        "projector": float(np.max(np.abs(fit.sv @ fit.sv.T - r_sv @ r_sv.T))),
        "principal_angles_radians": [float(a) for a in subspace_angles(fit.sv, r_sv)],
        "pprob_gam": float(np.max(np.abs(fit.pprob_gam - r_gam))),
        "pprob_b": float(np.max(np.abs(fit.pprob_b - r_b))),
        "f_pvalue": float(np.max(np.abs(after - r_after))),
        "f_pvalue_python_test_on_r_surrogates": float(np.max(np.abs(after_on_r - r_after))),
        "first_round_p": float(np.max(np.abs(first - r_first))),
        "first_round_p_above_1_minus_1e-7": {"python": int(np.sum(first > 1 - 1e-7)),
                                              "R": int(np.sum(r_first > 1 - 1e-7))},
        "bh_0.05": {"python": int(decisions.sum()), "R": int(r_decisions.sum()),
                    "differences": [features[i] for i in changed]},
    }
    gates = {k: metrics[k] <= v for k, v in GATES.items()}
    gates["finite"] = metrics["finite"]
    gates["equal_dimensions"] = metrics["equal_dimensions"]
    return {
        "n_sv": n, "seconds_python": seconds, "metrics": metrics, "gates": gates,
        "passed": all(gates.values()),
        "largest_pprob_gam_differences": largest(fit.pprob_gam, r_gam, features, first, r_first),
        "largest_pprob_b_differences": largest(fit.pprob_b, r_b, features, first, r_first),
        "diagnostics": {"python": diagnostics(x, full, fit.sv, batch, before_coefficient),
                        "R": diagnostics(x, full, r_sv, batch, before_coefficient)},
    }, fit.sv


def run(archive, raw):
    subprocess.run(["Rscript", "--vanilla", HERE / "check_bladder.R", archive], check=True,
                   stdout=subprocess.DEVNULL)
    subprocess.run(["Rscript", "--vanilla", HERE / "bladder.R", archive, raw], check=True)
    meta = json.loads((raw / "meta.json").read_text())
    x = np.fromfile(raw / "x.bin", dtype="<f8").reshape(57, -1).T
    features, samples, labels = meta["features"], meta["samples"], meta["labels"]
    inputs = checked_inputs(x, features, samples, labels)
    full, null, batch = inputs["full"], inputs["null"], inputs["batch"]
    before = f_pvalues(x, full, null)
    r_before = np.fromfile(raw / "before.bin", dtype="<f8")
    r_bh0 = np.fromfile(raw / "bh0.bin", dtype="<f8")
    coefficient = cancer_coefficient(x, full)
    fits, svs = [], {}
    for n in (1, 2, 3):
        result, svs[n] = compare(raw, x, inputs, features, coefficient, n)
        result["R_warnings"] = meta["fits"][n - 1]["warnings"]
        result["seconds_R"] = meta["fits"][n - 1]["seconds"]
        fits.append(result)
    unadjusted = {
        "f_pvalue": float(np.max(np.abs(before - r_before))),
        "bh_0.05": {"python": int(np.sum(bh(before) < 0.05)), "R": int(np.sum(r_bh0 < 0.05)),
                    "differences": [features[i] for i in
                                    np.flatnonzero((bh(before) < 0.05) != (r_bh0 < 0.05))]},
        "partial_batch_r2": partial_batch_r2(x, full, batch),
    }
    unadjusted["passed"] = unadjusted["f_pvalue"] <= GATES["f_pvalue"]
    scripts = ("bladder.R", "bladder.py", "check_bladder.R", "check_inputs.py")
    return {
        "protocol": "docs/bladder-protocol.md",
        "python": platform.python_version(), "numpy": np.__version__,
        "scipy": scipy.__version__, "surva": surva.__version__,
        "reference": {k: meta[k] for k in ("R", "packages", "blas", "lapack")},
        "archive_sha256": meta["archive_sha256"],
        "script_sha256": {name: hashlib.sha256((HERE / name).read_bytes()).hexdigest()
                          for name in scripts},
        "input": {"features": x.shape[0], "samples": x.shape[1], "full_rank": 3,
                  "combined_rank": 7, "label_check": "passed"},
        "gates": GATES, "primary_n_sv": 2, "n_iter": 5,
        "unadjusted": unadjusted,
        "fits": fits,
        "python_subspace_sensitivity_radians": {
            f"{a}_within_{b}": [float(v) for v in subspace_angles(svs[a], svs[b])]
            for a, b in ((1, 2), (2, 3))},
        "flags": flags(unadjusted, fits),
        "passed": unadjusted["passed"] and all(f["passed"] for f in fits),
    }


def flags(unadjusted, fits):
    """List rank losses and zero denominators in the observational diagnostics."""
    found = []
    checks = [("unadjusted", unadjusted["partial_batch_r2"])]
    for fit in fits:
        for tool, d in fit["diagnostics"].items():
            checks += [(f"n_sv={fit['n_sv']} {tool} design", d),
                       (f"n_sv={fit['n_sv']} {tool} batch", d["partial_batch_r2"])]
    for name, d in checks:
        if d["design_rank"] < d["design_columns"]:
            found.append(f"{name}: rank {d['design_rank']} < {d['design_columns']}")
        if d.get("zero_denominators"):
            found.append(f"{name}: {d['zero_denominators']} zero denominators")
    return found


if __name__ == "__main__":
    archive, output = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as root:
        report = run(archive, Path(root) / "raw")
    with (output / "bladder-results.json").open("x") as stream:
        stream.write(json.dumps(report, indent=2) + "\n")
    for fit in report["fits"]:
        print(fit["n_sv"], "passed" if fit["passed"] else "FAILED",
              {k: fit["metrics"][k] for k in GATES})
    print("unadjusted F", report["unadjusted"]["f_pvalue"])
    raise SystemExit(0 if report["passed"] else 1)
