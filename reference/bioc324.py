"""Repeat the recorded comparisons with the R packages of Bioconductor 3.24.

Usage: python reference/bioc324.py <new-directory> <bladderbatch_1.50.0.tar.gz> <counts.tsv>

Follows docs/bioc-3.24-protocol.md. Rscript with sva 3.62.1 and edgeR 5.0.1 must be on PATH and
<counts.tsv> is the file named in docs/combatseq.md. Works in a copy of the repository inside the
new directory, so no committed fixture or report changes. The directory then holds public
expression data: keep it temporary. Writes bioc-3.24-results.json there and exits 1 if any
command failed. If the directory exists already, only that summary is written again. Needs
pandas and pytest.
"""

import csv
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest import mock

import combatseq_compare
import numpy as np
import scipy

from surva._edger import nb

ROOT = Path(__file__).resolve().parents[1]
VERSIONS = {'"3.60.0"': '"3.62.1"', '"4.10.7"': '"5.0.1"', '"2.72.0"': '"2.74.1"'}
# R needs hours for the non-parametric fit on the full matrix.
SLOW = ('case("full_single", "cancer"),\n'
        '    case("full_complete", "cancer", par = FALSE, reorder = FALSE)))')


def copy_repository(target):
    """Copy the repository and let the R scripts accept the newer versions."""
    shutil.copytree(ROOT, target, ignore=shutil.ignore_patterns(".git", "__pycache__", ".*cache"))
    for path in [*target.glob("reference/*.R"), *target.glob("reference/*.py")]:
        text = path.read_text()
        for old, new in VERSIONS.items():
            text = text.replace(old, new)
        if path.name == "combat_bladder.R":
            if text.count(SLOW) != 1:
                raise SystemExit("combat_bladder.R has changed")
            text = text.replace(SLOW, 'case("full_single", "cancer")))')
        path.write_text(text)


def commands(work, archive, counts):
    """Return two independent lists of (name, command)."""
    def r(name, *arguments):
        return ["Rscript", "--vanilla", f"reference/{name}.R", *map(str, arguments)]

    def python(name, *arguments):
        return [sys.executable, f"reference/{name}.py", *map(str, arguments)]

    fixtures = Path("tests/fixtures")
    large, second, griffith = work / "large", work / "second", work / "griffith"
    first = [
        ("base fixtures", r("generate")),
        ("automatic fixtures", r("automatic")),
        ("smoothing fixtures", r("smoothing", fixtures / "smoothing.json")),
        ("fsva fixtures", r("fsva", fixtures / "fsva.json")),
        ("combat fixtures", r("combat")),
        ("combat underflow fixture", r("combat_underflow")),
        ("combatseq fixtures", r("combatseq")),
        ("second combatseq fixtures", r("combatseq_second")),
        ("measure", python("measure")),
        ("measure automatic", python("measure_automatic")),
        ("test suite", [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider"]),
        ("combatseq large", r("combatseq", large)),
        ("combatseq second large", r("combatseq_second", second)),
        ("combatseq griffith", r("combatseq_griffith", counts, griffith)),
        # The script also counts what edgeR 5 changes; here both sides are edgeR 5.
        ("combatseq comparison", python("combatseq_compare", large, large, counts, griffith,
                                        griffith, second, work / "combatseq")),
    ]
    other = [
        ("bladder", python("bladder", archive, work / "bladder")),
        ("fsva bladder", python("fsva_bladder", archive, work / "fsva.json")),
        ("stress", python("stress", work / "stress")),
        ("spectrum", python("stress_spectrum", work / "spectrum")),
        ("ties in R", r("ties", work / "ties_raw")),
        ("ties", python("ties", work / "ties_raw", work / "ties")),
        ("false positives", python("false_positives", work / "false_positives.json", 50, 50)),
        ("combat bladder", r("combat_bladder", archive, work / "combat_raw")),
        ("combat comparison", python("combat_bladder", work / "combat_raw", work / "combat")),
    ]
    return first, other


def run(steps, repository, logs):
    environment = {**os.environ, "PYTHONPATH": str(repository / "src"),
                   "PYTHONDONTWRITEBYTECODE": "1"}
    done = {}
    for name, command in steps:
        with (logs / f"{name.replace(' ', '_')}.log").open("w") as log:
            code = subprocess.run(command, cwd=repository, env=environment, stdout=log,
                                  stderr=subprocess.STDOUT).returncode
        done[name] = code
        print(f"{name}: exit {code}", flush=True)
    return done


def largest_change(old, new):
    """Largest absolute and relative difference between the numbers of two JSON values."""
    if isinstance(old, dict) and isinstance(new, dict) and old.keys() == new.keys():
        pairs = [largest_change(old[key], new[key]) for key in old]
    elif isinstance(old, list) and isinstance(new, list) and len(old) == len(new):
        pairs = [largest_change(a, b) for a, b in zip(old, new, strict=True)]
    elif isinstance(old, (int, float)) and isinstance(new, (int, float)):
        gap = abs(old - new)
        return (gap, gap / max(abs(old), abs(new))) if gap else (0.0, 0.0)
    elif old == new or isinstance(old, str) and isinstance(new, str):
        return 0.0, 0.0  # Texts are names and versions.
    else:
        return float("inf"), float("inf")
    return tuple(max(column) for column in zip(*pairs, strict=True)) if pairs else (0.0, 0.0)


def fixture_changes(repository):
    changes = {}
    for path in sorted((ROOT / "tests/fixtures").glob("*.json")):
        old, new = (json.loads((root / "tests/fixtures" / path.name).read_text())
                    for root in (ROOT, repository))
        absolute, relative = largest_change(old, new)
        changes[path.name] = {"absolute": absolute, "relative": relative}
    return changes


def with_edger5_constant(work, repository, counts):
    """Repeat the ComBat-seq comparison with the constant that edgeR 5 corrected."""
    simulated = combatseq_compare.simulated
    griffith = work / "griffith"
    with mock.patch.object(nb, "_CUBIC", 2 / 3):
        groups = {
            "simulated_fixture": simulated(repository / "tests/fixtures/combatseq.json")[1],
            "simulated_large": simulated(work / "large/simulated.json")[1],
            "griffith": combatseq_compare.griffith(counts, griffith, griffith),
            "second_fixture": simulated(repository / "tests/fixtures/combatseq_second.json")[1],
            "second_large": simulated(work / "second/simulated.json")[1]}
    return {name: {"passed": sum(case["passed"] for case in cases),
                   "different_cells": sum(case["different_cells"] for case in cases),
                   "failed": [case for case in cases if not case["passed"]]}
            for name, cases in groups.items()}


def collect(work, repository, counts_table):
    """Gather the numbers of every comparison. Passed cases are only counted."""
    def load(path):
        return json.loads(Path(path).read_text())

    def table(path):
        with path.open(newline="") as stream:
            return list(csv.DictReader(stream))

    combat, counts = load(work / "combat/combat-results.json"), load(
        next((work / "combatseq").glob("*.json")))
    groups = ("simulated_fixture", "simulated_large", "griffith", "second_fixture", "second_large")
    cases = combat["simulated"] + combat["bladderbatch"]
    bladder = load(work / "bladder/bladder-results.json")
    stress, spectrum, ties = (table(work / name) for name in (
        "stress/stress.csv", "spectrum/stress-spectrum.csv", "ties/cases.csv"))
    false = load(work / "false_positives.json")["R_subset"]
    return {
        "fixtures": load(repository / "docs/validation-results.json")["metrics"],
        "automatic": load(repository / "docs/automatic-results.json")["metrics"],
        "bladder": [{"n_sv": fit["n_sv"], "passed": fit["passed"], **{
            key: fit["metrics"][key] for key in ("projector", "pprob_gam", "pprob_b", "f_pvalue",
                                                 "bh_0.05")}} for fit in bladder["fits"]],
        "fsva_bladder": load(work / "fsva.json")["cases"],
        "stress": {"rows": len(stress),
                   "failed": [row for row in stress if row["status"] == "failed"]},
        "spectrum": {"rows": len(spectrum),
                     "failed": [row for row in spectrum if row["status"] == "failed"]},
        "ties": {"rows": len(ties),
                 "failed": [row for row in ties if row["status"] == "failed"]},
        "false_positives": {key: false[key] for key in ("largest_p_value_difference", "limit",
                                                        "problems")},
        "combat": {"cases": len(cases), "maximum": max(case["maximum"] for case in cases),
                   "f_test_maximum": max(case["f_test"]["maximum"] for case in cases
                                         if "f_test" in case),
                   "calls_compared": sum("f_test" in case for case in cases),
                   "first_100_nonparametric": combat["bladderbatch_first_100_nonparametric"],
                   "failed": [case for case in cases if not case["passed"]]},
        "combatseq": {name: {
            "cases": len(counts[name]), "passed": sum(case["passed"] for case in counts[name]),
            "cells": sum(int(np.prod(case["shape"])) for case in counts[name]),
            "different_cells": sum(case["different_cells"] for case in counts[name]),
            "failed": [case for case in counts[name] if not case["passed"]]} for name in groups},
        "combatseq_with_edgeR_5_constant": with_edger5_constant(work, repository, counts_table),
    }


if __name__ == "__main__":
    work = Path(sys.argv[1]).resolve()
    archive, counts = (Path(name).resolve() for name in sys.argv[2:])
    repository, logs = work / "repository", work / "logs"
    warnings.simplefilter("ignore", UserWarning)
    if not work.exists():
        logs.mkdir(parents=True)
        copy_repository(repository)
        with ThreadPoolExecutor(2) as pool:
            lanes = pool.map(lambda steps: run(steps, repository, logs),
                             commands(work, archive, counts))
            status = {name: value for lane in lanes for name, value in lane.items()}
        (work / "status.json").write_text(json.dumps(status))
    status = json.loads((work / "status.json").read_text())
    names = ("sva", "edgeR", "limma", "genefilter", "Biobase", "BiocParallel", "AnnotationDbi",
             "mgcv", "matrixStats", "locfit")
    code = "for (p in commandArgs(TRUE)) cat(p, as.character(packageVersion(p)), '\\n')"
    versions = subprocess.run(["Rscript", "--vanilla", "-e", code, *names], check=True, text=True,
                              capture_output=True).stdout.split()
    report = {"protocol": "docs/bioc-3.24-protocol.md", "python": platform.python_version(),
              "numpy": np.__version__, "scipy": scipy.__version__, "R": "4.6.1",
              "packages": dict(zip(versions[::2], versions[1::2], strict=True)),
              "exit_status": status, "changes_in_R_fixtures": fixture_changes(repository),
              **collect(work, repository, counts)}
    text = json.dumps(report, indent=1)
    text = re.sub(r"{\s+\"gene\"[^}]*}", lambda cell: " ".join(cell[0].split()), text)
    (work / "bioc-3.24-results.json").write_text(text + "\n")
    raise SystemExit(int(any(status.values())))
