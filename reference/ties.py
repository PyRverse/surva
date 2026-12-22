"""Measure how exact and near ties move low-count svaseq subspaces.

Usage: python reference/ties.py TRACE_DIRECTORY NEW_OUTPUT_DIRECTORY

TRACE_DIRECTORY comes from reference/ties.R. Writes cases.csv with one row per
input, rounds.csv with one row per input and iteration, and fixture.json with
the two archived failures for the regression test. Exits 1 if any
ordinary comparison exceeds the original 1e-7 projector gate. "direct" is
the F test of 0.1.0rc1 and "projection" the one used since 0.1.0rc2.
"""

import csv
import json
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy import special
from trace_low import direct_pvalues, projection_pvalues

from surva import core

GATE = 1e-7
MODEL = np.column_stack((np.ones(24), np.repeat([0, 1], 12)))
VARIANTS = ("direct", "projection", "shared", "exact")


def fit(counts, test=direct_pvalues, ties=(), values=None):
    """Run svaseq with ``test``, optionally fixing the first group p-value of ``ties``."""
    tests, densities = [], []
    estimate = core.local_fdr

    def observe(data, model, null):
        p = test(data, model, null)
        if not tests and values is not None:
            p[list(ties)] = values
        tests.append((p.copy(), model[:, -2:] @ model[:, -2:].T))
        return p

    def density(p):
        densities.append(estimate(p))
        return densities[-1]

    with patch.object(core, "_f_pvalues", observe), patch.object(core, "local_fdr", density):
        result = core.svaseq(counts, MODEL, MODEL[:, :1], n_sv=2, n_iter=5)
    return result.sv @ result.sv.T, tests, densities


def distance(a, b):
    return float(np.max(np.abs(np.asarray(a) - b), initial=0))


def probit(p):
    return special.ndtri(np.clip(p, 1e-8, 1 - 1e-8))


def sums(data, model, null, ties):
    """Direct and projected reductions in residual sum of squares for the tied rows.

    Fit all rows, because a matrix product can round one row differently when the
    other rows are absent.
    """
    residual, reduced = (core._residual(data, d) for d in (model, null))
    rss = np.sum(residual**2, axis=1)
    direct = np.sum(reduced**2, axis=1) - rss
    projected = np.sum((reduced - residual) ** 2, axis=1)
    return direct[ties], projected[ties], rss[ties]


def bandwidth_scale(p):
    """Which spread sets the density bandwidth. Only the standard deviation feels one outlier."""
    x = probit(p)
    iqr = np.subtract(*np.quantile(x, [0.75, 0.25])) / 1.34
    return "sd" if np.std(x, ddof=1) < iqr else "iqr"


def joined(values):
    return " ".join(repr(float(v)) for v in values)


def inspect(ref):
    counts = np.array(ref["counts"], dtype=float)
    ties = [i - 1 for i in ref["ties"]]
    r = ref["ordinary"]
    r_first = np.array(r["rounds"][0]["group"]["p"])
    fits = {
        "direct": fit(counts),
        "projection": fit(counts, projection_pvalues),
        "shared": fit(counts, ties=ties, values=r_first[ties]),
        "exact": fit(counts, ties=ties, values=1.0),
    }
    projector, tests, densities = fits["direct"]
    first = tests[0][0]
    others = np.setdiff1d(np.arange(len(counts)), ties)
    data = np.log(counts + 1)
    start = core._right_vectors(core._residual(data, MODEL), 2)
    direct, projected, rss = sums(
        data, np.column_stack((MODEL, start)), np.column_stack((MODEL[:, :1], start)), ties
    )
    top = np.sort(1 - r_first[others])
    row = {
        "seed": ref["seed"],
        "case": ref["case"],
        "changed_feature": ref["row"] or "",
        "tied_features": " ".join(str(i + 1) for i in ties),
        "python_one_minus_p": joined(1 - first[ties]),
        "r_one_minus_p": joined(1 - r_first[ties]),
        "python_direct_gain": joined(direct),
        "python_projected_gain": joined(projected),
        "r_direct_gain": joined(r["rounds"][0]["group"]["gain"]),
        "python_rss": joined(rss),
        "smallest_untied_one_minus_p": float(top[0]),
        "untied_p_difference": distance(first[others], r_first[others]),
        "largest_probit_python": float(probit(first).max()),
        "largest_probit_r": float(probit(r_first).max()),
        "bandwidth_from": bandwidth_scale(r_first),
        "untied_lfdr_difference": distance(
            densities[0][others], np.array(r["rounds"][0]["lfdr_group"])[others]
        ),
        "untied_lfdr_difference_shared": distance(
            fits["shared"][2][0][others], np.array(r["rounds"][0]["lfdr_group"])[others]
        ),
        **{name: distance(r["projector"], fits[name][0]) for name in VARIANTS},
        "exact_in_both": distance(ref["exact"]["projector"], fits["exact"][0]),
        "r_shift_to_exact": distance(ref["exact"]["projector"], np.array(r["projector"])),
        "warnings": " | ".join(r["warnings"]),
    }
    row["status"] = "matched" if row["direct"] <= GATE else "failed"
    rounds = []
    for i, reference in enumerate(r["rounds"]):
        weights = (1 - densities[2 * i + 1]) * densities[2 * i]
        r_weights = (1 - np.array(reference["lfdr_latent"])) * reference["lfdr_group"]
        after = tests[2 * i + 2][1] if i < 4 else projector
        r_after = r["rounds"][i + 1]["group"]["projector"] if i < 4 else r["projector"]
        rounds.append({
            "seed": ref["seed"],
            "case": ref["case"],
            "changed_feature": ref["row"] or "",
            "round": i + 1,
            "group_p_difference": distance(reference["group"]["p"], tests[2 * i][0]),
            "group_probit_difference": distance(
                probit(np.array(reference["group"]["p"])), probit(tests[2 * i][0])
            ),
            "latent_p_difference": distance(reference["latent_p"], tests[2 * i + 1][0]),
            "weight_difference": distance(r_weights, weights),
            "projector_after": distance(r_after, after),
        })
    return row, rounds


def write(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def fixture(source):
    """Counts and R results for the two archived failures."""
    cases = []
    for seed in (75108, 75111):
        ref = json.loads((source / f"{seed}-original.json").read_text())
        ordinary, exact = ref["ordinary"], ref["exact"]
        cases.append({
            "seed": seed,
            "ties": ref["ties"],
            "counts": ref["counts"],
            "first_p": [ordinary["rounds"][0]["group"]["p"][i - 1] for i in ref["ties"]],
            "projector": ordinary["projector"],
            "exact_projector": exact["projector"],
        })
    return cases


def main(source, output):
    paths = sorted(source.glob("*.json"))
    results = [inspect(json.loads(path.read_text())) for path in paths]
    if sum(row["case"] == "original" for row, _ in results) != 20:
        raise RuntimeError("Expected the 20 original low-count seeds")
    output.mkdir(parents=True, exist_ok=True)
    write(output / "cases.csv", [row for row, _ in results])
    write(output / "rounds.csv", [r for _, rounds in results for r in rounds])
    with (output / "fixture.json").open("x") as stream:
        stream.write(json.dumps(fixture(source)) + "\n")
    return int(any(row["status"] == "failed" for row, _ in results))


if __name__ == "__main__":
    raise SystemExit(main(*map(Path, sys.argv[1:])))
