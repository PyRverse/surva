"""Fits in which the smoothed density of the p-values is negative, against sva 3.60.0.

Usage: python reference/negative_density.py <new-file.json> [archived data sets] [new data sets]
       python reference/negative_density.py constructed <new-file.json>
       python reference/negative_density.py fixture

Follows docs/corrections-protocol.md, with all archived data sets and 200 new ones per scenario
unless told otherwise. Rscript with sva 3.60.0 must be on PATH. Takes hours. Exits 1 if Surva and
R disagree on a data set. The rates of false positives do not affect the exit. "constructed" runs
only the comparison on constructed p-values, and also exits 1 if a limit is broken. "fixture"
writes tests/fixtures/negative_density.json with the results of R for two data sets and for the
constructed p-values.
"""

import json
import platform
import subprocess
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

import numpy as np
import real_effects
import real_effects_96
import scipy
from false_positives import calls, test_group
from scipy.special import ndtr

from surva import _numerics, core, sva

SCENARIOS = {"more_samples": 1200, "more_of_both": 1200,
             **dict.fromkeys(real_effects_96.NEW, 400)}
FITS = {"sva": 5, "sva_50": 50, "no_leak": 5}
FIRST_NEW = 2000
LIMITS = {"p_value": 1e-6, "pprob_gam": 1e-6, "pprob_b": 1e-6}
LOCAL_FDR_LIMIT = 1e-7


def watched_fit(data, model, n_iter):
    """Return the fit, the p-values at which it used to stop, and whether R would go wrong.

    R's rule fails if the density is negative at the smallest p-value.
    """
    stops, first = [], []
    smooth, local_fdr = _numerics._smooth_density, core.local_fdr
    current = []

    def watched_smooth(grid, density, points):
        fitted = smooth(grid, density, points)
        if (fitted <= 0).any():
            stops.append(current[-1])
            first.append(bool(fitted[np.argmin(points)] <= 0))
        return fitted

    def watched_local_fdr(p):
        current.append(p)
        return local_fdr(p)

    with (mock.patch.object(_numerics, "_smooth_density", watched_smooth),
          mock.patch.object(core, "local_fdr", watched_local_fdr)):
        try:
            fit = sva(data, model, n_sv=2, n_iter=n_iter)
        except ValueError as error:
            fit = str(error)
    return fit, stops[0] if stops else None, any(first)


def fits(task):
    data, effect, model, factors = real_effects.simulate(*task)
    clean = data - np.outer(effect, model[:, 1])
    found = {"known": real_effects.rates(test_group(data, model, factors))[0]}
    for name, n_iter in FITS.items():
        fit, stopped, first = watched_fit(clean if name == "no_leak" else data, model, n_iter)
        if not isinstance(fit, str):
            fit = test_group(data, model, fit.sv), fit.pprob_gam, fit.pprob_b
        found[name] = fit, stopped, first
    return found


def write_data(tasks, folder):
    """Write the data in one list per R process. The names of the fits follow real_effects.R."""
    for process in range(2):
        lines = []
        for number, task in list(enumerate(tasks))[process::2]:
            data, effect, model, _ = real_effects.simulate(*task)
            data.ravel(order="F").tofile(folder / f"{number}.bin")
            np.outer(effect, model[:, 1]).ravel(order="F").tofile(folder / f"{number}.effect")
            lines.append(f"{number} {len(data)} {len(model)}\n")
        (folder / f"tasks{process}.txt").write_text("".join(lines))


def run_r(folder, names):
    script = Path(__file__).with_suffix(".R")

    def run(name):
        if (folder / name).stat().st_size:
            subprocess.run(["Rscript", "--vanilla", script, folder, name], check=True)

    with ThreadPoolExecutor(2) as pool:
        list(pool.map(run, names))


def compare(tasks, results, wanted):
    """Compare fits with R. Return the problems, the largest differences and R's rates."""
    problems, largest = [], {name: dict.fromkeys(LIMITS, 0.0) for name in FITS}
    outside, compared, r_rates = Counter(), Counter(), {}
    for start in range(0, len(wanted), 100):  # Few files at a time.
        rows = wanted[start:start + 100]
        with TemporaryDirectory() as folder:
            folder = Path(folder)
            write_data([tasks[k] for k in rows], folder)
            run_r(folder, ["tasks0.txt", "tasks1.txt"])
            tables = [np.fromfile(folder / f"{number}.out").reshape(len(FITS), 3, -1)
                      for number in range(len(rows))]
        for k, table in zip(rows, tables, strict=True):
            scenario, i = tasks[k]
            for (name, r_values) in zip(FITS, table, strict=True):
                own, stopped, _ = results[k][name]
                if stopped is None and i < FIRST_NEW:
                    continue  # Another fit of this data set used to stop.
                compared[name] += 1
                failed = bool(np.isnan(r_values).any())
                if not failed:
                    outside[name] += bool(r_values[1:].min() < 0 or r_values[1:].max() > 1)
                    r_rates[k, name] = float(real_effects.rates(r_values[0])[0])
                problem = {"scenario": scenario, "data_set": i, "fit": name,
                           "used_to_stop": stopped is not None}
                if isinstance(own, str) or failed:
                    if not (isinstance(own, str) and failed):
                        problems.append({**problem, "surva": own if isinstance(own, str) else "",
                                         "R": "error" if failed else "",
                                         "R_below_0.05": r_rates.get((k, name))})
                    continue
                differences = {key: float(np.max(np.abs(a - b)))
                               for key, a, b in zip(LIMITS, own, r_values, strict=True)}
                changed = int(np.sum(calls(own[0]) != calls(r_values[0])))
                for key, value in differences.items():
                    largest[name][key] = max(largest[name][key], value)
                if changed or any(value > LIMITS[key] for key, value in differences.items()):
                    problems.append({**problem, **differences, "changed_calls": changed,
                                     "below_0.05": float(real_effects.rates(own[0])[0]),
                                     "R_below_0.05": r_rates[k, name]})
    return {"fits_compared": dict(compared), "limits": LIMITS, "largest": largest,
            "R_probabilities_outside_0_1": dict(outside), "problems": problems}, r_rates


def r_local_fdr(pvalues):
    """Return R's local FDR for each set of p-values."""
    with TemporaryDirectory() as folder:
        folder = Path(folder)
        for number, p in enumerate(pvalues):
            p.tofile(folder / f"{number}.p")
        (folder / "pvalues.txt").write_text("".join(
            f"{number} {len(p)} 0\n" for number, p in enumerate(pvalues)))
        run_r(folder, ["pvalues.txt"])
        return [np.fromfile(folder / f"{number}.out") for number in range(len(pvalues))]


def compare_local_fdr(pvalues):
    """Compare the local FDR from the same p-values. Return differences and R's extremes."""
    return [(float(np.max(np.abs(core.local_fdr(p) - r))), float(r.min()), float(r.max()))
            for p, r in zip(pvalues, r_local_fdr(pvalues), strict=True)]


def constructed():
    """P-values with a sharp peak, as they are and with one smaller value beside the peak."""
    cases = {}
    for center in (-1, -1.5, -2):
        for gap in (None, 3, 3.5, 4, 4.5, 10):
            rng = np.random.default_rng(1)
            x = np.r_[rng.normal(center, 0.01, 270), rng.uniform(center + 0.1, 3, 30)]
            if gap is not None:
                x[-1] = center - gap * 0.01
            cases[f"{center}, {gap}"] = np.round(ndtr(x), 12)
    return cases


def compare_constructed():
    """Compare every local FDR of the constructed p-values with that of R, limited to 0 to 1."""
    cases, rows = constructed(), {}
    for (name, p), r in zip(cases.items(), r_local_fdr(cases.values()), strict=True):
        own = core.local_fdr(p)
        difference = float(np.max(np.abs(own - np.clip(r, 0, 1))))
        rows[name] = {"passed": difference <= LOCAL_FDR_LIMIT, "largest_difference": difference,
                      "R_negative": int(np.sum(r < 0)), "R_smallest": float(r.min()),
                      "R_median": float(np.median(r)), "surva_median": float(np.median(own))}
    return rows


def summarize(tasks, results, r_rates, new):
    """Rates of false positives by scenario, for fits that used to stop and for the others."""
    summary = {}
    for scenario in SCENARIOS:
        rows = [k for k, (name, i) in enumerate(tasks)
                if name == scenario and (i >= FIRST_NEW) == new]
        summary[scenario] = {"data_sets": len(rows)}
        for name in FITS:
            groups = {"used_to_stop": [k for k in rows if results[k][name][1] is not None],
                      "others": [k for k in rows if results[k][name][1] is None]}
            part = {"negative_at_smallest_p": sum(results[k][name][2] for k in rows)}
            for group, chosen in groups.items():
                good = [k for k in chosen if not isinstance(results[k][name][0], str)]
                errors = Counter(results[k][name][0] for k in chosen
                                 if isinstance(results[k][name][0], str))
                tables = [real_effects.rates(results[k][name][0][0]) for k in good]
                rate = real_effects.mean([row[0] for row in tables])
                if rate:
                    rate["inflated"] = bool(rate["mean"] > 0.05 + 2 * rate["standard_error"]
                                            and rate["mean"] > 0.055)
                part[group] = {
                    "data_sets": len(chosen), "errors": dict(errors), "below_0.05": rate,
                    "effects_below_0.05": real_effects.mean([row[1] for row in tables]),
                    "known_factors_below_0.05": real_effects.mean(
                        [results[k]["known"] for k in good]),
                    "R_below_0.05": real_effects.mean(
                        [r_rates[k, name] for k in chosen if (k, name) in r_rates])}
            summary[scenario][name] = part
    return summary


def write_fixture():
    """Store what R returns for two data sets that used to stop, and for constructed p-values."""
    tasks = [("unrelated", 11), ("weakly_related", 5)]
    with TemporaryDirectory() as folder:
        folder = Path(folder)
        write_data(tasks, folder)
        run_r(folder, ["tasks0.txt", "tasks1.txt"])
        tables = [np.fromfile(folder / f"{number}.out").reshape(len(FITS), 3, -1)
                  for number in range(len(tasks))]
    content = {
        "R": "4.6.1", "sva": "3.60.0",
        "fits": [{"scenario": scenario, "data_set": i,
                  **dict(zip(LIMITS, table[0].tolist(), strict=True))}
                 for (scenario, i), table in zip(tasks, tables, strict=True)],
        "constructed": {name: r.tolist() for name, r in zip(
            constructed(), r_local_fdr(constructed().values()), strict=True)}}
    path = Path(__file__).resolve().parents[1] / "tests/fixtures/negative_density.json"
    path.write_text(json.dumps(content) + "\n")


def write_constructed(output):
    """Write only the comparison on constructed p-values."""
    rows = compare_constructed()
    with Path(output).open("x") as stream:
        stream.write(json.dumps({
            "protocol": "docs/corrections-protocol.md", "python": platform.python_version(),
            "numpy": np.__version__, "scipy": scipy.__version__, "R": "4.6.1", "sva": "3.60.0",
            "limit": LOCAL_FDR_LIMIT, "cases": rows}, indent=1) + "\n")
    return int(not all(row["passed"] for row in rows.values()))


def main(output, archived=None, new=200):
    numbers = {scenario: [*range(count if archived is None else min(archived, count)),
                          *range(FIRST_NEW, FIRST_NEW + new)]
               for scenario, count in SCENARIOS.items()}
    tasks = [(scenario, i) for scenario, chosen in numbers.items() for i in chosen]
    with ProcessPoolExecutor(2) as pool:
        results = list(pool.map(fits, tasks, chunksize=5))
    wanted = [k for k, (_, i) in enumerate(tasks)
              if i >= FIRST_NEW or any(results[k][name][1] is not None for name in FITS)]
    compared, r_rates = compare(tasks, results, wanted)
    stopped = [k for k in wanted if tasks[k][1] < FIRST_NEW and results[k]["sva"][1] is not None]
    alone = compare_local_fdr([results[k]["sva"][1] for k in stopped])
    report = {
        "protocol": "docs/corrections-protocol.md", "python": platform.python_version(),
        "numpy": np.__version__, "scipy": scipy.__version__, "R": "4.6.1", "sva": "3.60.0",
        "comparison": compared,
        "local_fdr": {
            "compared": len(alone), "limit": LOCAL_FDR_LIMIT,
            "largest": max((row[0] for row in alone), default=None),
            "R_outside_0_1": sum(low < 0 or high > 1 for _, low, high in alone),
            "problems": [{"scenario": tasks[k][0], "data_set": tasks[k][1], "difference": row[0]}
                         for k, row in zip(stopped, alone, strict=True)
                         if row[0] > LOCAL_FDR_LIMIT]},
        "constructed": compare_constructed(),
        "archived_data": summarize(tasks, results, r_rates, False),
        "new_data": summarize(tasks, results, r_rates, True)}
    with Path(output).open("x") as stream:
        stream.write(json.dumps(report, indent=1) + "\n")
    return int(bool(compared["problems"] or report["local_fdr"]["problems"]))


if __name__ == "__main__":
    if sys.argv[1:] == ["fixture"]:
        raise SystemExit(write_fixture())
    if sys.argv[1:2] == ["constructed"]:
        raise SystemExit(write_constructed(sys.argv[2]))
    raise SystemExit(main(sys.argv[1], *map(int, sys.argv[2:])))
