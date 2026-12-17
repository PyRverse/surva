"""Opt-in spectrum stress comparison. Pass a new directory for the report.

near: nearly repeated second and third singular values around two requested
surrogates. mixed: unit-weight rank-one rows with a weight-w rank-two block.
Projector differences are gated at 1e-10 only where the construction makes
the requested subspace numerically identifiable (kappa <= 1e-11).
"""

import csv
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from surva import sva

EPS = np.finfo(float).eps
GATE = 1e-10
KAPPA = 1e-11


def design_values(ref):
    """Exact singular values of the construction, largest first, then zero."""
    x, w = np.array(ref["x"]), ref["parameter"]
    if ref["case"] == "near":
        return np.array([1, 0.5, 0.5 * (1 - w), 0])
    tiny = np.linalg.svd(x[100:], compute_uv=False)[:2]
    return np.r_[np.linalg.norm(x[:100], 2), w * tiny, 0]


def truth(ref, n):
    basis = np.array(ref["basis"])
    if ref["case"] == "mixed" and n >= 2:
        # Leading direction of the weight-w block lies in the span of basis[:, 1:].
        top = np.linalg.svd(np.array(ref["x"])[100:], full_matrices=False)[2][0]
        basis = np.column_stack((basis[:, 0], top))
    return basis[:, :n] @ basis[:, :n].T


def gap(values, n):
    ordered = np.sort(values)[::-1]
    return ordered[n - 1] - ordered[n]


def compare(ref, fit_ref):
    n = fit_ref["n_sv"]
    x, weights = np.array(ref["x"]), np.array(ref["weights"])
    values = design_values(ref)
    kappa = EPS * values.max() / gap(values, n)
    row = dict(seed=ref["seed"], case=ref["case"], parameter=ref["parameter"], n_sv=n,
               kappa=kappa, gated=bool(kappa <= KAPPA), status="failed",
               error=None, first_error=None, leak=None, python_truth=None,
               r_truth=None, r_error=fit_ref.get("error", ""),
               warnings=" | ".join(fit_ref["notes"]), python_error="")
    model = np.column_stack((np.ones(24), np.repeat([0, 1], 12)))
    reject = values[1] <= values[0] * max(x.shape) * EPS
    try:
        sv = sva(x, model, controls=weights, n_sv=n).sv
    except ValueError as exc:
        row["python_error"] = str(exc)
        if reject and "independent" in str(exc):
            row["status"] = "rank rejection"
        if not row["r_error"]:
            row["r_truth"] = np.max(np.abs(np.array(fit_ref["projector"]) - truth(ref, n)))
        return row
    if reject or row["r_error"]:
        return row
    projector, r_projector = sv @ sv.T, np.array(fit_ref["projector"])
    row["error"] = np.max(np.abs(projector - r_projector))
    row["python_truth"] = np.max(np.abs(projector - truth(ref, n)))
    row["r_truth"] = np.max(np.abs(r_projector - truth(ref, n)))
    # The first direction is separated by a large gap in both constructions.
    first, r_first = sv[:, :1], np.array(fit_ref["sv"])[:, :1]
    row["first_error"] = np.max(np.abs(first @ first.T - r_first @ r_first.T))
    ok = row["first_error"] <= GATE
    if ref["case"] == "near" and n == 2:
        # Both two-dimensional fits must lie inside the identifiable three-dimensional span.
        span = truth(ref, 3)
        row["leak"] = max(np.max(np.abs(projector - span @ projector)),
                          np.max(np.abs(r_projector - span @ r_projector)))
        ok &= row["leak"] <= GATE
    if row["gated"]:
        ok &= row["error"] <= GATE
        row["status"] = "matched" if ok else "failed"
    elif ok:
        row["status"] = "nonidentifiable" if ref["case"] == "near" else "ill-conditioned"
    return row


if __name__ == "__main__":
    output = Path(sys.argv[1])
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as root:
        subprocess.run(["Rscript", "--vanilla", Path(__file__).with_suffix(".R"), root],
                       check=True, stdout=subprocess.DEVNULL)
        rows = [compare(ref, f) for p in sorted(Path(root).glob("*.json"))
                for ref in [json.loads(p.read_text())] for f in ref["fits"]]
    if len(rows) != 300:
        raise RuntimeError("Incomplete spectrum stress run")
    rows.sort(key=lambda r: (r["case"], r["parameter"], r["n_sv"], r["seed"]))
    with (output / "stress-spectrum.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    raise SystemExit(int(any(r["status"] == "failed" for r in rows)))
