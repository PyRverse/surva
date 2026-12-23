"""Compare results and time of two versions of Surva on the same data.

Usage:
    PYTHONPATH=<old source> python reference/speed.py results <file.npz>
    python reference/speed.py compare <file.npz>
    python reference/speed.py time

``results`` writes what the version on PYTHONPATH gives and ``compare`` checks another version
against it with the limits of docs/speed-protocol.md (exit status 1 if one is exceeded).
``time`` measures CPU time and the largest extra memory of arrays at 20,000 features by 100 samples.
"""

import json
import sys
import time
import tracemalloc
import warnings
from pathlib import Path

import numpy as np

import surva

FIXTURES = Path(__file__).resolve().parents[1] / "tests/fixtures"
LIMITS = {"projector": 1e-10, "pprob": 1e-8, "pvalues": 1e-12, "shares": 1e-12, "exact": 0.0}


def simulate(m, n, seed):
    """Log-scale values with a group effect, a batch in four parts and two hidden factors."""
    rng = np.random.default_rng([310843, m, n, seed])
    group = np.arange(n) % 2.0
    data = rng.normal(size=(m, n)) * 0.7
    data += (rng.normal(size=(m, 2)) * (rng.random((m, 2)) < 0.4)) @ rng.normal(size=(2, n))
    data += (rng.normal(0, 0.8, (m, 4)) * (rng.random((m, 1)) < 0.5))[:, np.arange(n) * 4 // n]
    data += np.outer(1.2 * rng.normal(size=m) * (rng.random(m) < 0.15), group)
    data += rng.normal(7, 1.5, (m, 1))
    return data, np.column_stack((np.ones(n), group))


def fit_all(name, data, model, null, n_sv, **options):
    """Return the arrays to compare, named case/part/kind of limit."""
    fit = surva.sva(data, model, null, n_sv=n_sv, **options)
    found = {"fit/projector": fit.sv @ fit.sv.T, "gam/pprob": fit.pprob_gam,
             "f/pvalues": surva.f_pvalues(data, model, null)}
    if fit.pprob_b is not None:
        found["b/pprob"] = fit.pprob_b
    after = surva.f_pvalues(data, np.column_stack((model, fit.sv)), np.column_stack((null, fit.sv)))
    # The surrogates may differ within their limit, and the p-values change with them.
    found["after/projector"] = after
    estimate = surva.estimate_n_sv(data, model, n_permutations=10, seed=5)
    found["observed/shares"], found["permuted/shares"] = estimate.observed, estimate.permuted
    found["dimension/exact"], found["be/exact"] = np.array(estimate.n_sv), estimate.pvalues
    return {f"{name}/{key}": value for key, value in found.items()}


def results():
    found = {}
    for name in ("irw_one", "irw_two", "supervised", "svaseq"):
        ref = json.loads((FIXTURES / f"{name}.json").read_text())
        data = np.log(np.array(ref["data"]) + 1) if ref["seq"] else np.array(ref["data"])
        found |= fit_all(name, data, np.array(ref["model"]), np.array(ref["null_model"]),
                         ref["n_sv"], controls=ref["controls"])
    # The last two sizes have fewer features than samples, or many surrogates.
    for m, n, n_sv in ((1000, 12, 1), (500, 24, 2), (5000, 50, 3), (20000, 100, 3),
                       (150, 200, 2), (3000, 120, 40)):
        for seed in range(1 if m == 20000 else 5):
            data, model = simulate(m, n, seed)
            found |= fit_all(f"{m}x{n} seed {seed}", data, model, model[:, :1], n_sv)
    return found


def compare(old, new):
    if old.keys() != new.keys():
        raise ValueError("the two runs have different cases")
    failed, largest = False, {}
    for key, value in new.items():
        case, _, kind = key.split("/")
        difference = float(np.max(np.abs(value - old[key])))
        failed |= difference > LIMITS[kind]
        largest[kind] = max(largest.get(kind, (-1, "")), (difference, key))
    for kind, (difference, key) in largest.items():
        print(f"{kind:10s} largest {difference:.2e} (limit {LIMITS[kind]:g}) in {key}")
    return failed


def measure():
    data, model = simulate(20000, 100, 0)
    calls = {
        "sva, 3 surrogates": lambda: surva.sva(data, model, n_sv=3),
        "estimate_n_sv, 20 permutations": lambda: surva.estimate_n_sv(data, model),
        "supervised, 3 surrogates": lambda: surva.sva(
            data, model, n_sv=3, controls=np.ones(len(data))),
        "f_pvalues": lambda: surva.f_pvalues(data, model, model[:, :1]),
    }
    for call in calls.values():  # Warm up imports and thread pools.
        call()
    for name, call in calls.items():
        seconds = []
        for _ in range(3):
            started = time.process_time()
            call()
            seconds.append(time.process_time() - started)
        tracemalloc.start()
        call()
        peak = tracemalloc.get_traced_memory()[1] / 1e6
        tracemalloc.stop()
        print(f"{name:32s} CPU seconds {min(seconds):.2f} to {max(seconds):.2f}, "
              f"largest extra MB {peak:.0f}", flush=True)


if __name__ == "__main__":
    warnings.simplefilter("ignore", RuntimeWarning)
    print("surva from", "checkout" if "site-packages" not in surva.__file__ else "installation")
    if sys.argv[1] == "time":
        measure()
    elif sys.argv[1] == "results":
        np.savez(sys.argv[2], **results())
    else:
        raise SystemExit(int(compare(np.load(sys.argv[2]), results())))
