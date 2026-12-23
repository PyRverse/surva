"""Largest differences from R in the smoothing step, for the installed version of Surva.

Usage: python reference/smoothing.py (reads tests/fixtures/smoothing.json, does not need R).
Run it with an older version on PYTHONPATH to compare the two. Exits 1 above the limits of
docs/speed-protocol.md.
"""

import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

import surva
from surva import _numerics

LIMIT = 1e-7


def differences(case):
    """Return the absolute differences in the smoothing parameter and the local FDR."""
    found, minimize = [], _numerics.optimize.minimize_scalar

    def keep(*args, **kwargs):
        found.append(minimize(*args, **kwargs))
        return found[-1]

    with patch.object(_numerics.optimize, "minimize_scalar", keep):
        lfdr = _numerics.local_fdr(case["pvalues"])
    return abs(found[-1].x - case["spar"]), float(np.max(np.abs(lfdr - case["lfdr"])))


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1] / "tests/fixtures/smoothing.json"
    print("surva", surva.__version__)
    failed = False
    for case in json.loads(path.read_text())["cases"]:
        spar, lfdr = differences(case)
        failed |= max(spar, lfdr) > LIMIT
        print(f"{case['name']:14s} spar {spar:.2e}  local FDR {lfdr:.2e}")
    raise SystemExit(int(failed))
