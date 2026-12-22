"""Check the projection F test, used since 0.1.0rc2, on the existing stress and bladderbatch controls.

Usage: python reference/projection_controls.py STRESS_DIRECTORY BLADDER_ARCHIVE OUTPUT.json

STRESS_DIRECTORY comes from reference/stress.R. Reports each control with the
0.1.0rc1 test, labelled "runtime", and with the projection. Exits 1 if any
0.1.0rc1 comparison fails.
"""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import bladder
from stress import compare
from trace_low import direct_pvalues, projection_pvalues

from surva import core

TESTS = {"runtime": direct_pvalues, "projection": projection_pvalues}


def stress(source, test):
    counts = {}
    with patch.object(core, "_f_pvalues", TESTS[test]):
        for path in sorted(source.glob("*.json")):
            row = compare(json.loads(path.read_text()))
            case = counts.setdefault(row["case"], {"runs": 0, "status": {}, "max_projector": 0.0})
            case["runs"] += 1
            case["status"][row["status"]] = case["status"].get(row["status"], 0) + 1
            case["max_projector"] = max(case["max_projector"], float(row["error"] or 0))
    return counts


def cohort(archive, test):
    with TemporaryDirectory() as root, patch.object(core, "_f_pvalues", TESTS[test]):
        report = bladder.run(archive, Path(root) / "raw")
    names = ("finite", "equal_dimensions", *bladder.GATES, "bh_0.05")
    return {"passed": report["passed"], "unadjusted_f_pvalue": report["unadjusted"]["f_pvalue"],
            "fits": {f["n_sv"]: {k: f["metrics"][k] for k in names} for f in report["fits"]}}


if __name__ == "__main__":
    source, archive, output = map(Path, sys.argv[1:])
    with ProcessPoolExecutor(4) as pool:
        jobs = {(kind.__name__, test): pool.submit(kind, path, test)
                for kind, path in ((stress, source), (cohort, archive.resolve()))
                for test in TESTS}
        report = {test: {"stress": jobs["stress", test].result(),
                         "bladderbatch": jobs["cohort", test].result()} for test in TESTS}
    with output.open("x") as stream:
        stream.write(json.dumps(report, indent=2) + "\n")
    runtime = report["runtime"]
    failed = any("failed" in case["status"] for case in runtime["stress"].values())
    raise SystemExit(int(failed or not runtime["bladderbatch"]["passed"]))
