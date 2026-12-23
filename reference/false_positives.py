"""False positives of the surrogate workflow on simulated null data.

Usage: python reference/false_positives.py <new-file.json> [data sets] [data sets for R]

Follows docs/false-positives-protocol.md, with 1000 data sets per scenario and 50 for R unless
told otherwise. Rscript with sva 3.60.0 must be on PATH, or pass 0 as the last argument.
Exits 1 if Surva and R disagree on a data set. The rates themselves do not affect the exit.
"""

import json
import math
import platform
import subprocess
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import scipy
from scipy.stats import false_discovery_control

from surva import estimate_n_sv, f_pvalues, sva

FEATURES = 1000
# Samples per group, and how many of them are in the second batch in each group.
SCENARIOS = {
    "small_none": (6, None), "moderate_none": (20, None),
    "small_balanced": (6, (3, 3)), "moderate_balanced": (20, (10, 10)),
    "small_confounded": (6, (2, 4)), "moderate_confounded": (20, (6, 14)),
}
ANALYSES = ("unadjusted", "automatic", "one", "known")
NOMINAL = {"below_0.05": 0.05, "below_0.001": 0.001, "any_call": 0.05}
LIMIT = 1e-6  # Largest difference between p-values of Surva and R.


def simulate(scenario, i):
    """Return data without any group effect, the design and the batch (None if there is none)."""
    half, second = SCENARIOS[scenario]
    rng = np.random.default_rng([310842, list(SCENARIOS).index(scenario), i])
    group = np.repeat([0.0, 1.0], half)
    sd = np.sqrt(0.25 * 4 / rng.chisquare(4, FEATURES))
    data = rng.normal(7, 1.5, (FEATURES, 1)) + sd[:, None] * rng.normal(size=(FEATURES, 2 * half))
    batch = None
    if second is not None:
        batch = np.concatenate([np.arange(half) < k for k in second]).astype(float)
        shifted = rng.random(FEATURES) < 0.4
        data += np.outer(shifted * rng.normal(size=FEATURES), batch)
    return data, np.column_stack((np.ones(2 * half), group)), batch


def test_group(data, model, added):
    null = np.column_stack((model[:, :1], added))
    return f_pvalues(data, np.column_stack((model, added)), null)


def analyse(task):
    """Return the p-values of every analysis (or the error) and the number of surrogates."""
    scenario, i = task
    data, model, batch = simulate(scenario, i)
    pvalues, n_sv = {"unadjusted": f_pvalues(data, model, model[:, :1])}, None
    if batch is not None:
        pvalues["known"] = test_group(data, model, batch)
    for name in ("automatic", "one"):
        try:
            chosen = 1 if name == "one" else estimate_n_sv(data, model).n_sv
            if name == "automatic":
                n_sv = chosen
            pvalues[name] = test_group(data, model, sva(data, model, n_sv=chosen).sv)
        except ValueError as exc:
            pvalues[name] = str(exc)
    return pvalues, n_sv


def calls(p):
    return false_discovery_control(p) < 0.05


def rates(p):
    return [np.mean(p < 0.05), np.mean(p < 0.001), float(calls(p).any())]


def summarize(pvalues):
    """Average the rates of one analysis over data sets; errors are strings."""
    errors = Counter(p for p in pvalues if isinstance(p, str))
    table = np.array([rates(p) for p in pvalues if not isinstance(p, str)])
    found = {"data_sets": len(table), "errors": dict(errors)}
    if len(table) < 2:
        return found
    for column, (name, nominal) in enumerate(NOMINAL.items()):
        mean = table[:, column].mean()
        error = table[:, column].std(ddof=1) / math.sqrt(len(table))
        found[name] = {"mean": float(mean), "standard_error": float(error),
                       "inflated": bool(mean > nominal + 2 * error and mean > 1.1 * nominal)}
    found["below_0.05"]["percentiles_5_95"] = np.percentile(table[:, 0], [5, 95]).tolist()
    return found


def run_r(tasks, results, folder):
    """Analyse the same data in R. Return p-values by analysis for every task."""
    lines = []
    for number, ((scenario, i), (_, n_sv)) in enumerate(zip(tasks, results, strict=True)):
        data, model, _ = simulate(scenario, i)
        data.ravel(order="F").tofile(folder / f"{number}.bin")
        lines.append(f"{number} {len(model)} {-1 if n_sv is None else n_sv}\n")
    (folder / "tasks.txt").write_text("".join(lines))
    script = Path(__file__).with_suffix(".R")
    subprocess.run(["Rscript", "--vanilla", script, folder], check=True)
    chosen = np.loadtxt(folder / "chosen.txt", ndmin=1).astype(int)
    found = []
    for number in range(len(tasks)):
        table = np.fromfile(folder / f"{number}.out").reshape(4, FEATURES)
        names = ("unadjusted", "automatic", "one", "own_number")
        found.append({name: "error in R" if np.isnan(p).any() else p
                      for name, p in zip(names, table, strict=True)})
    return found, chosen


def compare(tasks, results, reference, chosen):
    """Compare p-values and calls, and summarize the rates of both tools."""
    problems, largest = [], dict.fromkeys(("unadjusted", "automatic", "one"), 0.0)
    for (scenario, i), (own, _), other in zip(tasks, results, reference, strict=True):
        for name in largest:
            a, b = own[name], other[name]
            if isinstance(a, str) or isinstance(b, str):
                if not (isinstance(a, str) and isinstance(b, str)):
                    problems.append({"scenario": scenario, "data_set": i, "analysis": name,
                                     "surva": a if isinstance(a, str) else "",
                                     "R": b if isinstance(b, str) else ""})
                continue
            difference = float(np.max(np.abs(a - b)))
            changed = int(np.sum(calls(a) != calls(b)))
            largest[name] = max(largest[name], difference)
            if difference > LIMIT or changed:
                problems.append({"scenario": scenario, "data_set": i, "analysis": name,
                                 "difference": difference, "changed_calls": changed})
    summary = {}
    for scenario in SCENARIOS:
        rows = [k for k, task in enumerate(tasks) if task[0] == scenario]
        summary[scenario] = {
            "surva": {name: summarize([results[k][0][name] for k in rows]) for name in largest},
            "R": {name: summarize([reference[k][name] for k in rows])
                  for name in (*largest, "own_number")},
            "same_number_chosen": int(sum(results[k][1] == chosen[k] for k in rows)),
            "numbers_chosen_by_R": numbers(chosen[k] for k in rows)}
    return {"largest_p_value_difference": largest, "limit": LIMIT, "problems": problems,
            "scenarios": summary}


def numbers(values):
    counted = Counter("error" if v is None or v < 0 else str(int(v)) for v in values)
    return dict(sorted(counted.items()))


def main(output, count=1000, r_count=50):
    tasks = [(scenario, i) for scenario in SCENARIOS for i in range(count)]
    with ProcessPoolExecutor(2) as pool:
        results = list(pool.map(analyse, tasks, chunksize=20))
    report = {"python": platform.python_version(), "numpy": np.__version__,
              "scipy": scipy.__version__, "data_sets": count, "features": FEATURES,
              "nominal": NOMINAL, "scenarios": {}}
    for scenario in SCENARIOS:
        rows = [k for k, task in enumerate(tasks) if task[0] == scenario]
        report["scenarios"][scenario] = {
            "numbers_chosen": numbers(results[k][1] for k in rows),
            **{name: summarize([results[k][0][name] for k in rows])
               for name in ANALYSES if name in results[rows[0]][0]}}
    if r_count:
        rows = [k for k, task in enumerate(tasks) if task[1] < r_count]
        tasks, results = [tasks[k] for k in rows], [results[k] for k in rows]
        with TemporaryDirectory() as folder:
            reference, chosen = run_r(tasks, results, Path(folder))
        report["R_subset"] = {"R": "4.6.1", "sva": "3.60.0", "data_sets": r_count,
                              **compare(tasks, results, reference, chosen)}
    with Path(output).open("x") as stream:
        stream.write(json.dumps(report, indent=1) + "\n")
    return int(bool(r_count and report["R_subset"]["problems"]))


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1], *map(int, sys.argv[2:])))
