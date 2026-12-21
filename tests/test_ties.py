"""Tie sensitivity against recorded R results, independent of local rounding."""

import csv
import json
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).parents[1]
CASES = json.loads((ROOT / "tests/fixtures/ties.json").read_text())


@pytest.fixture
def ties(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "reference"))
    import ties

    return ties


@pytest.mark.parametrize("case", CASES, ids=lambda c: str(c["seed"]))
def test_one_tied_probability_moves_the_subspace(ties, case):
    counts, rows = np.array(case["counts"], dtype=float), np.array(case["ties"]) - 1
    logged = np.log(counts[rows] + 1)
    np.testing.assert_allclose(logged[:, :12].sum(axis=1), logged[:, 12:].sum(axis=1), rtol=1e-14)
    shared = ties.fit(counts, ties=rows, values=case["first_p"])[0]
    exact = ties.fit(counts, ties=rows, values=1.0)[0]
    below = ties.fit(counts, ties=rows, values=1 - 5e-8)[0]
    # The same first-round value in both tools restores agreement.
    assert ties.distance(case["projector"], shared) < ties.GATE
    assert ties.distance(case["exact_projector"], exact) < ties.GATE
    # A change of 5e-8 in one probability is enough to exceed the gate.
    assert ties.distance(exact, below) > ties.GATE


def test_projection_gives_one_for_exact_ties(ties):
    for case in CASES:
        rows = np.array(case["ties"]) - 1
        _, tests, _ = ties.fit(np.array(case["counts"], dtype=float), ties.projection_pvalues)
        np.testing.assert_allclose(tests[0][0][rows], 1, rtol=0, atol=1e-13)


def test_archived_failures_are_retained():
    with (ROOT / "docs/ties.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 48
    failed = {(r["seed"], r["case"]) for r in rows if r["status"] == "failed"}
    assert failed == {("75108", "original"), ("75111", "original"), ("75110", "group1_plus_one")}
    assert all(float(r["exact_in_both"]) < 1e-7 for r in rows)
