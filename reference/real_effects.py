"""False positives of the surrogate workflow when some features do differ between groups.

Usage: python reference/real_effects.py <new-file.json> [data sets] [data sets for R]

Follows docs/real-effects-protocol.md, with 1000 data sets per scenario and 50 for R unless told
otherwise. Rscript with sva 3.60.0 must be on PATH, or pass 0 as the last argument. Exits 1 if
Surva and R disagree on a data set. The rates themselves do not affect the exit.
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
from false_positives import calls, numbers, test_group
from scipy.stats import t

from surva import estimate_n_sv, sva

BASE = {"features": 200, "half": 12, "effect": 1.5, "random": False, "correlation": 0.6}
SCENARIOS = {
    "base": {}, "no_effect": {"effect": 0.0}, "random_effects": {"random": True},
    "weak_effects": {"effect": 0.5}, "more_features": {"features": 2000},
    "more_samples": {"half": 48}, "more_of_both": {"features": 2000, "half": 48},
    "not_confounded": {"correlation": 0.0}, "neither": {"effect": 0.0, "correlation": 0.0},
}
ANALYSES = ("none", "known", "sva", "sva_50", "automatic", "no_leak", "oracle_controls")
R_LIMITS = {"none": 1e-10, "sva": 1e-6, "sva_50": 1e-6, "no_leak": 1e-6,
            "oracle_controls": 1e-10}


def simulate(scenario, i):
    """Return the data, the group effect of each feature, the design and the hidden factors."""
    options = {**BASE, **SCENARIOS[scenario]}
    features, n, r = options["features"], 2 * options["half"], options["correlation"]
    rng = np.random.default_rng([310855, list(SCENARIOS).index(scenario), i])
    group = np.repeat([0.0, 1.0], options["half"])
    model = np.column_stack((np.ones(n), group))
    # Two directions that are orthogonal to the design and to each other, with unit variance.
    q = np.linalg.qr(np.column_stack((model, rng.normal(size=(n, 2)))))[0][:, 2:] * np.sqrt(n - 1)
    centred = (group - group.mean()) / group.std(ddof=1)
    factors = np.column_stack((r * centred + math.sqrt(1 - r * r) * q[:, 0], q[:, 1]))
    effect = np.zeros(features)
    differ = features // 5
    effect[:differ] = options["effect"] * (rng.normal(size=differ) if options["random"] else 1)
    data = rng.normal(size=(features, n)) + rng.normal(size=(features, 2)) @ factors.T
    return data + np.outer(effect, group), effect, model, factors


def leftover(model, factors, added):
    """Return the group coefficients left by the surrogates and the predicted false positives."""
    design = np.column_stack((model, added))
    coefficients, _, _, _ = np.linalg.lstsq(design, factors, rcond=None)
    remaining = np.sum((factors - design @ coefficients) ** 2)
    df = len(design) - design.shape[1]
    own = np.linalg.inv(design.T @ design)[1, 1]
    left = np.sum(coefficients[1] ** 2)
    inflation = math.sqrt((own + left) / (own * (1 + remaining / df)))
    return math.sqrt(left), 2 * t.sf(t.isf(0.025, df) / inflation, df)


def analyse(task):
    """Return p-values, the leftover and the predicted rate by analysis; errors are strings."""
    scenario, i = task
    data, effect, model, factors = simulate(scenario, i)
    clean = data - np.outer(effect, model[:, 1])
    controls = np.ones(len(data))
    controls[:len(data) // 5] = 0
    n_sv = estimate_n_sv(data, model).n_sv
    fits = {
        "none": lambda: np.empty((len(model), 0)),
        "known": lambda: factors,
        "sva": lambda: sva(data, model, n_sv=2).sv,
        "sva_50": lambda: sva(data, model, n_sv=2, n_iter=50).sv,
        "automatic": lambda: sva(data, model, n_sv=n_sv).sv,
        "no_leak": lambda: sva(clean, model, n_sv=2).sv,
        "oracle_controls": lambda: sva(data, model, n_sv=2, controls=controls).sv,
    }
    found = {}
    for name, fit in fits.items():
        try:
            added = fit()
            found[name] = (test_group(data, model, added), *leftover(model, factors, added))
        except ValueError as exc:
            found[name] = str(exc)
    return found, n_sv


def mean(values):
    values = np.asarray(values)
    if len(values) < 2:
        return None
    return {"mean": float(values.mean()),
            "standard_error": float(values.std(ddof=1) / math.sqrt(len(values)))}


def rates(p):
    """False positives, power and the share of false calls. The first fifth can have effects."""
    differ = len(p) // 5
    called = calls(p)
    false = called[differ:].sum()
    return np.mean(p[differ:] < 0.05), np.mean(p[:differ] < 0.05), false / max(called.sum(), 1)


def summarize(results, scenario):
    options = {**BASE, **SCENARIOS[scenario]}
    summary = {"numbers_chosen": numbers(n_sv for _, n_sv in results)}
    for name in ANALYSES:
        good = [found[name] for found, _ in results if not isinstance(found[name], str)]
        errors = Counter(found[name] for found, _ in results if isinstance(found[name], str))
        summary[name] = {"data_sets": len(good), "errors": dict(errors)}
        if len(good) < 2:
            continue
        table = np.array([rates(p) for p, _, _ in good])
        rate = mean(table[:, 0])
        rate["inflated"] = bool(rate["mean"] > 0.05 + 2 * rate["standard_error"]
                                and rate["mean"] > 0.055)
        summary[name] |= {"below_0.05": rate,
                          "leftover": mean([left for _, left, _ in good]),
                          "predicted": mean([value for _, _, value in good])}
        if options["effect"]:
            summary[name] |= {"effects_below_0.05": mean(table[:, 1]),
                              "false_share_of_calls": mean(table[:, 2])}
    summary["sva_minus_no_leak"] = mean([
        rates(found["sva"][0])[0] - rates(found["no_leak"][0])[0] for found, _ in results
        if not isinstance(found["sva"], str) and not isinstance(found["no_leak"], str)])
    return summary


def compare_r(tasks, results, folder):
    """Analyse the same data in R and list every data set that breaks a limit."""
    lines = []
    for number, (scenario, i) in enumerate(tasks):
        data, effect, model, _ = simulate(scenario, i)
        data.ravel(order="F").tofile(folder / f"{number}.bin")
        (data - np.outer(effect, model[:, 1])).ravel(order="F").tofile(folder / f"{number}.clean")
        lines.append(f"{number} {len(data)} {len(model)}\n")
    (folder / "tasks.txt").write_text("".join(lines))
    subprocess.run(["Rscript", "--vanilla", Path(__file__).with_suffix(".R"), folder], check=True)
    problems, largest = [], dict.fromkeys(R_LIMITS, 0.0)
    r_rates = {scenario: {name: [] for name in R_LIMITS} for scenario in SCENARIOS}
    own_rates = {scenario: {name: [] for name in R_LIMITS} for scenario in SCENARIOS}
    for number, ((scenario, i), (found, _)) in enumerate(zip(tasks, results, strict=True)):
        table = np.fromfile(folder / f"{number}.out").reshape(len(R_LIMITS), -1)
        for name, r_p in zip(R_LIMITS, table, strict=True):
            own, failed = found[name], bool(np.isnan(r_p).any())
            if isinstance(own, str) or failed:
                if not (isinstance(own, str) and failed):
                    problems.append({"scenario": scenario, "data_set": i, "analysis": name,
                                     "surva": own if isinstance(own, str) else "",
                                     "R": "error" if failed else "",
                                     "R_below_0.05": None if failed else float(rates(r_p)[0])})
                continue
            difference = float(np.max(np.abs(own[0] - r_p)))
            changed = int(np.sum(calls(own[0]) != calls(r_p)))
            largest[name] = max(largest[name], difference)
            own_rates[scenario][name].append(rates(own[0])[0])
            r_rates[scenario][name].append(rates(r_p)[0])
            if difference > R_LIMITS[name] or changed:
                problems.append({"scenario": scenario, "data_set": i, "analysis": name,
                                 "difference": difference, "changed_calls": changed})
    return {"largest_p_value_difference": largest, "limits": R_LIMITS, "problems": problems,
            "below_0.05": {scenario: {name: {
                "surva": float(np.mean(own_rates[scenario][name])),
                "R": float(np.mean(r_rates[scenario][name]))} for name in R_LIMITS
                if own_rates[scenario][name]}
                for scenario in SCENARIOS}}


def main(output, count=1000, r_count=50):
    tasks = [(scenario, i) for scenario in SCENARIOS for i in range(count)]
    with ProcessPoolExecutor(2) as pool:
        results = list(pool.map(analyse, tasks, chunksize=10))
    report = {"protocol": "docs/real-effects-protocol.md", "python": platform.python_version(),
              "numpy": np.__version__, "scipy": scipy.__version__, "data_sets": count,
              "scenarios": {}}
    for scenario in SCENARIOS:
        report["scenarios"][scenario] = summarize(
            [result for task, result in zip(tasks, results, strict=True) if task[0] == scenario],
            scenario)
    if r_count:
        rows = [k for k, task in enumerate(tasks) if task[1] < r_count]
        with TemporaryDirectory() as folder:
            report["R_subset"] = {"R": "4.6.1", "sva": "3.60.0", "data_sets": r_count,
                                  **compare_r([tasks[k] for k in rows], [results[k] for k in rows],
                                              Path(folder))}
    with Path(output).open("x") as stream:
        stream.write(json.dumps(report, indent=1) + "\n")
    return int(bool(r_count and report["R_subset"]["problems"]))


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1], *map(int, sys.argv[2:])))
