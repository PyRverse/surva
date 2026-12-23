"""False positives with 96 samples when the hidden factor is unrelated or less related to groups.

Usage: python reference/real_effects_96.py <new-file.json> [data sets] [data sets for R]

Follows the second addition to docs/real-effects-protocol.md, with 400 data sets per scenario and
100 for R unless told otherwise. Rscript with sva 3.60.0 must be on PATH. Exits 1 if Surva and R
disagree on a data set, which includes data sets on which Surva stops.
"""

import json
import platform
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

import numpy as np
import real_effects
import scipy

from surva import core

NEW = {
    "unrelated": {"half": 48, "correlation": 0.0},
    "unrelated_no_effect": {"half": 48, "correlation": 0.0, "effect": 0.0},
    "unrelated_more_features": {"half": 48, "correlation": 0.0, "features": 2000},
    "weakly_related": {"half": 48, "correlation": 0.2},
    "more_related": {"half": 48, "correlation": 0.4},
}
real_effects.SCENARIOS.update(NEW)  # Added at the end, which keeps the seeds of the others.
SCENARIOS = (*NEW, "more_samples")
SETTINGS = {"sva": 5, "sva_50": 50}


def failing_test(data, model, n_iter):
    """Name the test whose density fails. Each iteration tests the group, then the surrogates."""
    done = []

    def counted(p):
        value = real(p)
        done.append(p)
        return value

    real = core.local_fdr
    with mock.patch.object(core, "local_fdr", counted):
        try:
            core.sva(data, model, n_sv=2, n_iter=n_iter)
        except ValueError as error:
            if "density" in str(error):
                return "surrogates" if len(done) % 2 else "group"
            return str(error)
    raise RuntimeError("the fit did not fail again")


def analyse(task):
    """Return the analyses of real_effects.py, and the failing test by setting."""
    data, _, model, _ = real_effects.simulate(*task)
    result = real_effects.analyse(task)
    return result, {name: failing_test(data, model, n_iter) for name, n_iter in SETTINGS.items()
                    if isinstance(result[0][name], str)}


def agreement(results):
    """Count fits that are badly wrong with 50 iterations and how many look the same with 5."""
    rates = np.array([[real_effects.rates(found[name][0])[0] for name in SETTINGS]
                      for found, _ in results
                      if not any(isinstance(found[name], str) for name in SETTINGS)])
    wrong = rates[:, 1] > 0.3
    return {"both_fitted": len(rates), "above_0.3_with_50": int(wrong.sum()),
            "of_these_within_0.05": int(np.sum(np.abs(np.diff(rates[wrong], axis=1)) < 0.05))}


def main(output, count=400, r_count=100):
    tasks = [(scenario, i) for scenario in SCENARIOS for i in range(count)]
    with ProcessPoolExecutor(2) as pool:
        analysed = list(pool.map(analyse, tasks, chunksize=5))
    results = [result for result, _ in analysed]
    report = {"protocol": "docs/real-effects-protocol.md", "python": platform.python_version(),
              "numpy": np.__version__, "scipy": scipy.__version__, "data_sets": count,
              "scenarios": {}}
    for scenario in SCENARIOS:
        rows = [k for k, task in enumerate(tasks) if task[0] == scenario]
        own = [results[k] for k in rows]
        report["scenarios"][scenario] = {
            **real_effects.summarize(own, scenario),
            "failing_test": {name: dict(Counter(analysed[k][1][name] for k in rows
                                                if name in analysed[k][1])) for name in SETTINGS},
            "agreement": agreement(own)}
    rows = [k for k, task in enumerate(tasks) if task[1] < r_count]
    with TemporaryDirectory() as folder:
        compared = real_effects.compare_r([tasks[k] for k in rows], [results[k] for k in rows],
                                          Path(folder))
    stopped = {scenario: {name: real_effects.mean([
        row["R_below_0.05"] for row in compared["problems"] if row["scenario"] == scenario
        and row["analysis"] == name and row.get("surva") and not row["R"]])
        for name in SETTINGS} for scenario in SCENARIOS}
    report["R_subset"] = {"R": "4.6.1", "sva": "3.60.0", "data_sets": r_count,
                          "R_rate_where_surva_stops": stopped, **compared}
    with Path(output).open("x") as stream:
        stream.write(json.dumps(report, indent=1) + "\n")
    return int(bool(compared["problems"]))


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1], *map(int, sys.argv[2:])))
