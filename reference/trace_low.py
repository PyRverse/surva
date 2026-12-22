"""Replay low-count projector errors with a single shared first-round p-value."""

import csv
import json
import math
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy import stats
from stress import compare

from surva import core


def projection_pvalues(data, model, null):
    """Diagnostic for nested designs. Avoid subtracting nearly equal sums of squares."""
    residual = core._residual(data, model)
    added = core._residual(data, null) - residual
    gain = np.sum(added**2, axis=1)
    rss = np.sum(residual**2, axis=1)
    df1 = model.shape[1] - null.shape[1]
    df2 = data.shape[1] - model.shape[1]
    return 1 - stats.f.cdf((gain / df1) / (rss / df2), df1, df2)


def direct_pvalues(data, model, null):
    """The F test of 0.1.0rc1, which subtracts the two residual sums of squares."""
    rss, rss0 = (np.sum(core._residual(data, d) ** 2, axis=1) for d in (model, null))
    df1 = model.shape[1] - null.shape[1]
    df2 = data.shape[1] - model.shape[1]
    return 1 - stats.f.cdf(np.maximum(rss0 - rss, 0) / df1 / (rss / df2), df1, df2)


def inspect(ref):
    original = direct_pvalues
    first = None

    def capture(*args):
        nonlocal first
        p = original(*args)
        if first is None:
            first = p.copy()
        return p

    with patch.object(core, "_f_pvalues", capture):
        observed = compare(ref)
    if observed["error"] is None:
        raise ValueError(f"Unavailable comparison for {ref['seed']}")
    target = np.array(ref["first"])
    index = np.argmax(np.abs(first - target))
    counts = ref["x"][index]
    # Equality of integer products proves equality of group sums of log(1+x).
    tied = math.prod(1 + x for x in counts[:12]) == math.prod(1 + x for x in counts[12:])
    replaced = False

    def share(*args):
        nonlocal replaced
        p = original(*args)
        if not replaced:
            p[index] = target[index]
            replaced = True
        return p

    with patch.object(core, "_f_pvalues", share):
        replay = compare(ref)
    with patch.object(core, "_f_pvalues", projection_pvalues):
        stable = compare(ref)
    return dict(seed=ref["seed"], feature=index + 1, tied=tied, python_p=first[index],
                r_p=target[index], original=observed["error"], shared=replay["error"],
                projection=stable["error"])


if __name__ == "__main__":
    folder, output = map(Path, sys.argv[1:])
    rows = [inspect(json.loads((folder / f"low{seed}.json").read_text()))
            for seed in range(75101, 75121)]
    with output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    raise SystemExit(int(any(row["original"] > 1e-7 for row in rows)))
