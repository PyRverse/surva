"""Compare Surva with R on public data, from the outputs of public_data.R.

Usage: python reference/public_data.py <raw-3.23> <raw-3.24> <new-file.json>

The two directories come from reference/public_data.R with sva 3.60.0 and 3.62.1. Aggregate
numbers and every differing ComBat-seq cell are written; no expression data. Exits 1 if any limit
in docs/public-data-protocol.md fails. Needs pandas.
"""

import json
import platform
import re
import sys
import time
import warnings
from pathlib import Path
from unittest import mock

import numpy as np
import scipy
from bladder import bh
from combat_bladder import distances, unchanged
from combatseq_compare import compare as compare_counts

import surva
from surva import combat, combat_seq, estimate_n_sv, f_pvalues, sva, svaseq
from surva._edger import nb

LIMITS = {"projector": 1e-7, "pprob_gam": 1e-6, "pprob_b": 1e-6, "p_value": 1e-6,
          "p_value_same_surrogates": 1e-10}
COMBAT_LIMIT = 1e-10


def largest(a, b):
    return float(np.max(np.abs(a - b)))


def changed_calls(p, r_p):
    calls, r_calls = bh(p) < 0.05, bh(r_p) < 0.05
    return {"python": int(calls.sum()), "R": int(r_calls.sum()),
            "different_rows": np.flatnonzero(calls != r_calls).tolist()}


class Raw:
    """The raw outputs of one R run."""

    def __init__(self, folder):
        self.folder = Path(folder)
        self.results = json.loads((self.folder / "results.json").read_text())

    def read(self, name, columns=1):
        values = np.fromfile(self.folder / f"{name}.bin", dtype="<f8")
        return values if columns == 1 else values.reshape(columns, -1).T


def compare_svaseq(raw):
    results = []
    for name, case in raw.results["svaseq"].items():
        n, k = case["samples"], case["n_sv"]
        counts = raw.read(f"counts_{case['data']}", n)
        model = raw.read(f"model_{case['data']}", 2)
        null, logged = model[:, :1], np.log(counts + 1)
        r_sv = raw.read(f"sv_{name}").reshape(k, n).T
        r_p = raw.read(f"p_{name}")

        def test(sv):
            return f_pvalues(logged, np.column_stack((model, sv)), np.column_stack((null, sv)))

        result = {**case, "error": ""}
        started = time.perf_counter()
        try:
            fit = svaseq(counts, model, null, n_sv=k)
            seconds = time.perf_counter() - started
            p, p_same = test(fit.sv), test(r_sv)
        except ValueError as exc:
            results.append({**result, "error": str(exc), "passed": False})
            continue
        projector = fit.sv @ fit.sv.T

        def differences(prefix, same):
            other = raw.read(f"{prefix}sv_{name}").reshape(k, n).T
            return {"projector": largest(projector, other @ other.T),
                    "pprob_gam": largest(fit.pprob_gam, raw.read(f"{prefix}gam_{name}")),
                    "pprob_b": largest(fit.pprob_b, raw.read(f"{prefix}b_{name}")),
                    "p_value": largest(p, raw.read(f"{prefix}p_{name}")),
                    "p_value_same_surrogates": largest(p_same, raw.read(same))}

        metrics = differences("", f"p_{name}")
        residuals = differences("residuals_", f"residuals_same_{name}")
        calls = changed_calls(p, r_p)
        gates = {key: metrics[key] <= limit for key, limit in LIMITS.items()}
        gates["calls"] = not calls["different_rows"]
        results.append({**result, "seconds_python": round(seconds, 2), **metrics,
                        "if_R_uses_residuals": {**residuals, "within_limits": all(
                            residuals[key] <= limit for key, limit in LIMITS.items())},
                        "calls": calls, "gates": gates, "passed": all(gates.values())})
    return results


def compare_num_sv(raw):
    results = []
    for name, case in raw.results["num_sv"].items():
        model = raw.read(f"model_{name}", 2)
        counts = raw.read(f"counts_{name}", len(model))
        schedule = np.fromfile(raw.folder / f"schedule_{name}.bin", dtype="<i4")
        logged = np.log(counts + 1)
        found = estimate_n_sv(logged, model, permutations=schedule.reshape(20, *counts.shape))
        results.append({"data": name, "python": found.n_sv, "R": case["n_sv"],
                        "pvalues": found.pvalues.tolist(), "passed": found.n_sv == case["n_sv"]})
        if name == "zebrafish" and found.n_sv > 0:  # The number may exceed what sva accepts.
            try:
                sva(logged, model, n_sv=found.n_sv)
            except ValueError as exc:
                results[-1]["sva_with_this_number"] = str(exc)
    return results


def compare_combat(raw):
    results = []
    for name, case in raw.results["combat"].items():
        batch = np.array(case["batch"])
        model = np.fromfile(raw.folder / f"groups_{case['data']}.bin", dtype="<f8")
        model = model.reshape(-1, len(batch)).T
        data = raw.read(f"expression_{case['data']}", len(batch))
        if case["rows"] is not None:
            data = data[case["rows"]]
        reference = 1 if case["option"] == "ref_batch" else None
        started = time.perf_counter()
        corrected = combat(data, batch, model if case["groups"] else None,
                           par_prior=case["option"] != "nonparametric",
                           mean_only=case["option"] == "mean_only", ref_batch=reference)
        seconds = time.perf_counter() - started
        change = raw.folder / f"combat_change_{name}.bin"
        expected = raw.read(f"combat_{name}", len(batch))
        p = f_pvalues(corrected, model, model[:, :1])
        r_p = raw.read(f"combat_p_{name}")
        same, constant = unchanged(data, corrected, batch, reference)
        result = {key: case[key] for key in ("data", "option", "groups", "features")}
        result |= {**distances(corrected, expected,
                               np.fromfile(change, dtype="<f8") if change.exists() else None),
                   "constant_features": constant, "p_value": largest(p, r_p),
                   "calls": changed_calls(p, r_p), "seconds_python": round(seconds, 2),
                   "seconds_R": case["seconds"]}
        gates = {"values": result["maximum"] <= COMBAT_LIMIT, "unchanged": same,
                 "p_values": result["p_value"] <= COMBAT_LIMIT,
                 "calls": not result["calls"]["different_rows"]}
        results.append({**result, "gates": gates, "passed": all(gates.values())})
    return results


def compare_combatseq(raw):
    results = []
    for name, case in raw.results["combatseq"].items():
        counts = raw.read(f"all_counts_{case['data']}", len(case["batch"])).astype(np.int64)
        if case["rows"] is not None:
            counts = counts[case["rows"]]
        options = {"full_mod": case["full_mod"], "shrink": case["shrink"],
                   "shrink_disp": case["shrink"]}
        group = None if case["kind"] == "no_group" else case["group"]
        inputs = counts, case["batch"], group
        corrected = raw.read(f"combatseq_{name}", len(case["batch"])).astype(np.int64)
        result = {"data": case["data"], "kind": case["kind"],
                  **compare_counts(inputs, options, case, corrected)}
        if not result["passed"] and raw.results["packages"]["edgeR"] == "5.0.1":
            # edgeR 5 corrected a constant that Surva keeps as in the pinned edgeR 4.10.7.
            with mock.patch.object(nb, "_CUBIC", 2 / 3):
                repeated = combat_seq(*inputs, **options)
            result["different_cells_with_edgeR_5_constant"] = int(np.sum(repeated != corrected))
        results.append(result)
    return results


def changes_in_r(old, new):
    """How much the outputs of R differ between the two releases."""
    changes = {}
    for path in sorted(old.folder.glob("*.bin")):
        if not path.name.startswith(("sv_", "p_", "combat_", "combatseq_")) or (
                path.name.startswith("combat_change")):
            continue
        a, b = np.fromfile(path, dtype="<f8"), np.fromfile(new.folder / path.name, dtype="<f8")
        if not np.array_equal(a, b):
            changes[path.stem] = {"values": int(np.sum(a != b)), "largest": largest(a, b)}
    return changes


def main(old, new, output):
    warnings.simplefilter("ignore", UserWarning)
    runs = {"3.23": Raw(old), "3.24": Raw(new)}
    report = {"protocol": "docs/public-data-protocol.md", "python": platform.python_version(),
              "numpy": np.__version__, "scipy": scipy.__version__, "surva": surva.__version__,
              "limits": {**LIMITS, "combat": COMBAT_LIMIT},
              "input_sha256": runs["3.23"].results["input_sha256"], "bioconductor": {}}
    passed = True
    for release, raw in runs.items():
        found = {"packages": raw.results["packages"], "svaseq": compare_svaseq(raw),
                 "num_sv": compare_num_sv(raw), "combat": compare_combat(raw),
                 "combatseq": compare_combatseq(raw)}
        report["bioconductor"][release] = found
        for part in ("svaseq", "num_sv", "combat", "combatseq"):
            failed = [case for case in found[part] if not case["passed"]]
            passed &= not failed
            print(release, part, len(found[part]), "cases,", len(failed), "failed")
    report["values_changed_in_R"] = changes_in_r(*runs.values())
    text = json.dumps({**report, "passed": passed}, indent=1)
    text = re.sub(r"{\s+\"gene\"[^}]*}", lambda cell: " ".join(cell[0].split()), text)
    with Path(output).open("x") as stream:
        stream.write(text + "\n")
    return int(not passed)


if __name__ == "__main__":
    raise SystemExit(main(*sys.argv[1:]))
