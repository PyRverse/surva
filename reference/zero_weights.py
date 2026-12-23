"""How often sva stops because every feature has a weight of zero, and what R returns there.

Usage: python reference/zero_weights.py <new-file.json> [data sets per setting]

Follows the addition to docs/corrections-protocol.md, with 300 data sets per setting unless told
otherwise. Rscript with sva 3.60.0 must be on PATH. Takes a few minutes. There is no limit to
pass, so the exit status is 0.
"""

import json
import platform
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

import numpy as np
import scipy

from surva import core, sva

SETTINGS = ((200, 24), (200, 96), (500, 24), (1000, 24))
SEED = 20261223


def simulate(features, samples, i):
    """One hidden factor drawn without regard to the groups, and effects in 10% of the features."""
    rng = np.random.default_rng([SEED, features, samples, i])
    group = np.repeat([0.0, 1.0], samples // 2)
    factor, loadings = rng.normal(size=samples), rng.normal(0, 10, features)
    data = np.outer(loadings, factor) + rng.normal(size=(features, samples))
    affected = features // 10
    data[:affected] += rng.normal(size=(affected, 1)) * group
    return data, np.column_stack((np.ones(samples), group))


def stop(data, model):
    """Return how the fit stopped, or None if it did not."""
    pvalues, local_fdr = [], core.local_fdr

    def watched(p):
        pvalues.append(p)
        return local_fdr(p)

    with mock.patch.object(core, "local_fdr", watched):
        try:
            sva(data, model, n_sv=1)
        except ValueError as error:
            group, hidden = pvalues[-2:]  # Each iteration tests the group and then the surrogates.
            weights = (1 - local_fdr(hidden)) * local_fdr(group)
            return {"error": str(error), "iteration": len(pvalues) // 2,
                    "largest_group_p": float(group.max()),
                    "group_p_below_0.05": float(np.mean(group < 0.05)),
                    "nonzero_weights": int(np.count_nonzero(weights))}
    return None


def main(output, count=300):
    settings = []
    for features, samples in SETTINGS:
        found = []
        with TemporaryDirectory() as folder:
            folder = Path(folder)
            for i in range(count):
                data, model = simulate(features, samples, i)
                if (stopped := stop(data, model)) is not None:
                    found.append({"data_set": i, **stopped})
                    data.ravel(order="F").tofile(folder / f"{i}.bin")
            if found:
                (folder / "tasks.txt").write_text("".join(
                    f"{row['data_set']} {features} {samples}\n" for row in found))
                subprocess.run(["Rscript", "--vanilla", Path(__file__).with_suffix(".R"), folder],
                               check=True)
            for row in found:
                p = np.fromfile(folder / f"{row['data_set']}.out")[features // 10:]
                row["R_below_0.05"] = None if np.isnan(p).any() else float(np.mean(p < 0.05))
        settings.append({"features": features, "samples": samples, "data_sets": count,
                         "stopped": found})
        print(features, samples, len(found), "stopped", flush=True)
    with Path(output).open("x") as stream:
        stream.write(json.dumps({
            "protocol": "docs/corrections-protocol.md", "python": platform.python_version(),
            "numpy": np.__version__, "scipy": scipy.__version__, "R": "4.6.1", "sva": "3.60.0",
            "settings": settings}, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], *map(int, sys.argv[2:]))
