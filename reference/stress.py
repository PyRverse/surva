"""Opt-in comparison. Pass a new directory for the per-replicate report."""

import csv
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from surva import f_pvalues, sva, svaseq


def compare(ref):
    name = ref["case"]
    row = dict(
        seed=ref["seed"],
        case=name,
        r_error=ref.get("error", ""),
        warnings=" | ".join(ref["notes"]),
        python_error="",
        status="failed",
        error=None,
        fpr=None,
        sensitivity=None,
        r_fpr=None,
        r_sensitivity=None,
    )
    x = np.array(ref["x"])
    model = np.column_stack((np.ones(24), np.repeat([0, 1], 12)))
    null = model[:, :1]
    low = name == "low"
    try:
        fit = (svaseq if low else sva)(x, model, null, controls=ref["weights"], n_sv=2)
    except ValueError as exc:
        row["python_error"] = str(exc)
        if name == "deficient" and "independent" in str(exc):
            row["status"] = "rank rejection"
        elif low and (np.ptp(x, axis=1) == 0).any() and "constant" in str(exc):
            row["status"] = "constant rejection"
        return row
    if row["r_error"] or name == "deficient":
        return row
    row["error"] = np.max(np.abs(fit.sv @ fit.sv.T - ref["projector"]))
    if row["error"] <= (1e-7 if ref["weights"] is None else 1e-10):
        row["status"] = "matched"
    if ref["weights"] is None:
        p = f_pvalues(
            np.log1p(x) if low else x,
            np.column_stack((model, fit.sv)),
            np.column_stack((null, fit.sv)),
        )
        for prefix, values in [("", p), ("r_", np.array(ref["p"]))]:
            row[prefix + "fpr"] = np.mean(values[40:] < 0.05)
            row[prefix + "sensitivity"] = np.mean(values[:40] < 0.05)
    return row


if __name__ == "__main__":
    output = Path(sys.argv[1])
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as root:
        subprocess.run(["Rscript", "--vanilla", Path(__file__).with_suffix(".R"), root], check=True)
        rows = [compare(json.loads(p.read_text())) for p in sorted(Path(root).glob("*.json"))]
    if len(rows) != 100:
        raise RuntimeError("Incomplete stress run")
    with (output / "stress.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    raise SystemExit(int(any(r["status"] == "failed" for r in rows)))
