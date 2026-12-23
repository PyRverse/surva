"""Compare ComBat-seq in Surva with the outputs of combatseq.R and combatseq_griffith.R.

Usage: python reference/combatseq_compare.py <large> <large-edgeR-5> <counts.tsv> <griffith>
       <griffith-edgeR-5> <large-second> <new-directory>

The first five are the output directories of the two R scripts, for edgeR 4.10.7 and 5.0.1,
and the downloaded counts. The sixth is the output of combatseq_second.R. Aggregate numbers and
every differing cell are written to <new-directory>/combatseq-results-2.json. Exits 1 if any
limit in docs/combatseq-protocol.md or docs/combatseq-protocol-2.md fails. Needs pandas.
"""

import hashlib
import json
import platform
import re
import sys
import time
import warnings
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd
import scipy

import surva
from surva import _combat_seq, combat_seq

ROOT = Path(__file__).resolve().parents[1]
DISPERSION_LIMIT = 1e-6


def edger_option(packages):
    """edgeR 4.10.7 has a mistake that edgeR 5.0.1 corrected. Surva repeats it only on request."""
    return {"edger_4_10_7": packages["edgeR"].startswith("4.")}


def with_dispersions(common, dispersion, *inputs, **options):
    """Run Surva with the dispersions of R, to see whether they cause the differences."""
    given = iter(zip(common, dispersion, strict=True))
    with mock.patch.object(_combat_seq, "_batch_dispersions", lambda *_: next(given)):
        return combat_seq(*inputs, **options)


def compare(inputs, options, reference, corrected):
    """Return the metrics of one case. ``reference`` holds the estimates of R."""
    counts = inputs[0]
    started = time.perf_counter()
    fit = combat_seq(*inputs, **options, return_fit=True)
    seconds = time.perf_counter() - started
    common = np.array(reference["common_dispersion"])
    dispersion = np.array(reference["dispersion"]).T
    different = np.argwhere(fit.corrected != corrected)
    result = {
        "shape": list(counts.shape), "adjusted_genes": int(fit.adjusted.sum()),
        "cells_changed_by_correction": int(np.sum(corrected != counts)),
        "different_cells": len(different),
        "common_dispersion": float(np.max(np.abs(fit.common_dispersion / common - 1))),
        "dispersion": float(np.max(np.abs(fit.dispersion[:, fit.adjusted] / dispersion - 1))),
        "gamma": float(np.max(np.abs(fit.gamma_hat[:, fit.adjusted].T
                                     - np.array(reference["gamma_hat"])))),
        "R_reordered": reference.get("R_reordered"),
        "seconds_python": round(seconds, 2), "seconds_R": reference.get("seconds")}
    if len(different):
        repeated = with_dispersions(common, dispersion, *inputs, **options)
        result["different_cells_with_R_dispersions"] = int(np.sum(repeated != corrected))
        result["cells"] = [
            {"gene": i, "sample": j, "count": int(counts[i, j]), "R": int(corrected[i, j]),
             "surva": int(fit.corrected[i, j]),
             "surva_with_R_dispersions": int(repeated[i, j])} for i, j in different.tolist()]
    unchanged = np.array_equal(fit.corrected[~fit.adjusted], counts[~fit.adjusted])
    result["gates"] = {"integers": not len(different), "unchanged_genes": unchanged,
                       "common_dispersion": result["common_dispersion"] <= DISPERSION_LIMIT}
    result["passed"] = all(result["gates"].values())
    return result


def simulated(path, newer=None):
    reference = json.loads(path.read_text())
    others = json.loads(newer.read_text())["cases"] if newer else [None] * len(reference["cases"])
    results = []
    for case, other in zip(reference["cases"], others, strict=True):
        data, corrected = reference["datasets"][case["data"]], np.array(case["corrected"])
        covariates = data.get("covariates")
        if isinstance(covariates, str):
            covariates = reference["covariates"][covariates]
        inputs = (np.array(data["counts"])[:len(corrected)], data["batch"], data.get("group"),
                  covariates and pd.DataFrame(covariates))
        options = {key: case.get(key) for key in ("full_mod", "shrink", "shrink_disp",
                                                  "gene_subset_n")}
        # The first references used the covariates as they are.
        options["standardize"] = case.get("standardize", False)
        options |= edger_option(reference["packages"])
        result = {"data": case["data"], **options, **compare(inputs, options, case, corrected)}
        if other:
            result["R_cells_changed_by_edgeR_5"] = int(
                np.sum(np.array(other["corrected"]) != corrected))
        results.append(result)
    return reference["packages"], results


def griffith(table, folder, newer, packages):
    counts = pd.read_csv(table, sep="\t").iloc[:, 2:].to_numpy()
    batch = np.repeat(["Ribo", "Poly"], 8)
    group = np.tile(np.repeat(["UHR", "HBR"], 4), 2)
    reference = json.loads((folder / "griffith.json").read_text())
    if hashlib.sha256(table.read_bytes()).hexdigest() != reference["input_sha256"]:
        raise SystemExit("the counts are not the ones that R used")

    def read(directory, name):
        return np.fromfile(directory / f"{name}.bin", dtype="<f8").reshape(16, -1).T

    results = []
    for name, case in reference["cases"].items():
        inputs = counts, batch, None if name == "no_group" else group
        corrected = read(folder, name)
        options = {"full_mod": name != "group_ignored", **edger_option(packages)}
        result = compare(inputs, options, case, corrected)
        result["R_cells_changed_by_edgeR_5"] = int(np.sum(read(newer, name) != corrected))
        results.append({"data": name, **result})
    return results


if __name__ == "__main__":
    large, large_newer, table, public, public_newer, second, output = map(Path, sys.argv[1:])
    output.mkdir(parents=True, exist_ok=True)
    warnings.simplefilter("ignore", UserWarning)
    fixtures = [ROOT / "tests/fixtures" / name for name in ("combatseq.json",
                                                            "combatseq_second.json")]
    packages, small = simulated(fixtures[0])
    groups = {"simulated_fixture": small,
              "simulated_large": simulated(large / "simulated.json",
                                           large_newer / "simulated.json")[1],
              "griffith": griffith(table, public, public_newer, packages),
              "second_fixture": simulated(fixtures[1])[1],
              "second_large": simulated(second / "simulated.json")[1]}
    sources = [ROOT / "reference" / name for name in (
        "combatseq.R", "combatseq_record.R", "combatseq_griffith.R", "combatseq_second.R",
        "combatseq_compare.py")]
    sources += [ROOT / "src/surva/_combat_seq.py", *sorted((ROOT / "src/surva/_edger").glob("*.py"))]
    report = {
        "protocols": ["docs/combatseq-protocol.md", "docs/combatseq-protocol-2.md"],
        "common_dispersion_limit": DISPERSION_LIMIT,
        "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
        "surva": surva.__version__, "reference": {"R": "4.6.1", "packages": packages},
        "input_sha256": hashlib.sha256(table.read_bytes()).hexdigest(),
        "script_sha256": {path.relative_to(ROOT).as_posix():
                          hashlib.sha256(path.read_bytes()).hexdigest() for path in sources},
        "fixture_sha256": {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                           for path in fixtures},
        **groups, "passed": all(case["passed"] for group in groups.values() for case in group)}
    text = json.dumps(report, indent=1)
    text = re.sub(r"{\s+\"gene\"[^}]*}", lambda cell: " ".join(cell[0].split()), text)
    with (output / "combatseq-results-2.json").open("x") as stream:
        stream.write(text + "\n")
    for name, group in groups.items():
        for case in group:
            print(f"{name:18} {case['data']:29} {case.get('shrink', '')!s:5} "
                  f"different {case['different_cells']:4} of {np.prod(case['shape']):7}, common "
                  f"dispersion {case['common_dispersion']:.1e}",
                  "" if case["passed"] else "FAILED")
    raise SystemExit(0 if report["passed"] else 1)
