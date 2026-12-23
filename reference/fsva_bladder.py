"""Compare frozen SVA with sva 3.60.0 on a split of bladderbatch 1.50.0.

Usage: python reference/fsva_bladder.py <bladderbatch_1.50.0.tar.gz> <new-file.json>

Samples in odd positions train and the others are new. Expression values stay in a temporary
directory; the file has only largest differences. Exits 1 if a limit of docs/speed-protocol.md
is exceeded.
"""

import json
import platform
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import scipy

from surva import SVAResult, fsva, sva

SHARED, WHOLE = 1e-10, 1e-6


def largest(a, b):
    return float(np.max(np.abs(a - b)))


def run(archive, folder):
    script = Path(__file__).with_suffix(".R")
    subprocess.run(["Rscript", "--vanilla", script, archive, folder], check=True)

    def read(name, rows):
        return np.fromfile(folder / f"{name}.bin", dtype="<f8").reshape(-1, rows).T

    x, model = read("x", 22283), read("model", 29)
    train, new = x[:, ::2], x[:, 1::2]
    cases = []
    for k in (1, 2, 3):
        gam, b = read(f"gam{k}", 22283)[:, 0], read(f"b{k}", 22283)[:, 0]
        fits = {"shared": SVAResult(read(f"sv{k}", 29), gam, b, k, "irw", 5),
                "own": sva(train, model, n_sv=k)}
        for method in ("fast", "exact"):
            case = {"n_sv": k, "method": method}
            for start, fit in fits.items():
                result = fsva(train, model, fit, new, method=method)
                case[f"{start}_corrected"] = largest(
                    result.corrected, read(f"corrected{k}{method}", 22283))
                case[f"{start}_new"] = largest(result.new, read(f"new{k}{method}", 22283))
                if start == "shared":
                    case["shared_new_sv"] = largest(result.new_sv, read(f"new_sv{k}{method}", 28))
            case["passed"] = all(value <= (SHARED if key.startswith("shared") else WHOLE)
                                 for key, value in case.items() if "_" in key and key != "n_sv")
            cases.append(case)
    return cases


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        cases = run(Path(sys.argv[1]).resolve(), Path(folder))
    report = {"python": platform.python_version(), "numpy": np.__version__,
              "scipy": scipy.__version__, "R": "4.6.1", "sva": "3.60.0",
              "limits": {"shared": SHARED, "own": WHOLE}, "cases": cases}
    with Path(sys.argv[2]).open("x") as stream:
        stream.write(json.dumps(report, indent=2) + "\n")
    print(json.dumps(cases, indent=1))
    raise SystemExit(int(not all(case["passed"] for case in cases)))
