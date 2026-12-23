"""False positives of the surrogate workflow with more iterations.

Usage: python reference/real_effects_iterations.py <new-file.json> [data sets]

Follows the addition to docs/real-effects-protocol.md, with 200 data sets per scenario unless
told otherwise. Needs no R.
"""

import json
import platform
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import false_positives
import numpy as np
import real_effects
import scipy

from surva import sva

ITERATIONS = (5, 10, 20, 50, 100, 200)
NULL = ("small_confounded", "moderate_confounded")
FIRST = 1000


def analyse(task):
    """Return the share of unaffected features with p < 0.05 for every number of iterations."""
    scenario, i = task
    if scenario in NULL:
        data, model, _ = false_positives.simulate(scenario, i)
        unaffected, n_sv = slice(None), 1
    else:
        data, _, model, _ = real_effects.simulate(scenario, i)
        unaffected, n_sv = slice(len(data) // 5, None), 2
    rates = []
    for count in ITERATIONS:
        try:
            p = false_positives.test_group(data, model, sva(data, model, n_sv=n_sv,
                                                            n_iter=count).sv)
            rates.append(float(np.mean(p[unaffected] < 0.05)))
        except ValueError as exc:
            rates.append(str(exc))
    return rates


def main(output, count=200):
    scenarios = (*real_effects.SCENARIOS, *NULL)
    tasks = [(scenario, i) for scenario in scenarios for i in range(FIRST, FIRST + count)]
    with ProcessPoolExecutor(2) as pool:
        results = list(pool.map(analyse, tasks, chunksize=5))
    report = {"protocol": "docs/real-effects-protocol.md", "python": platform.python_version(),
              "numpy": np.__version__, "scipy": scipy.__version__, "data_sets": count,
              "first_data_set": FIRST, "scenarios": {}}
    for scenario in scenarios:
        rows = [rates for task, rates in zip(tasks, results, strict=True) if task[0] == scenario]
        report["scenarios"][scenario] = {}
        for number, column in zip(ITERATIONS, zip(*rows, strict=True), strict=True):
            good = [rate for rate in column if not isinstance(rate, str)]
            report["scenarios"][scenario][str(number)] = {
                "errors": dict(Counter(rate for rate in column if isinstance(rate, str))),
                "below_0.05": real_effects.mean(good)}
    with Path(output).open("x") as stream:
        stream.write(json.dumps(report, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], *map(int, sys.argv[2:]))
