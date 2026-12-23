"""The smoothing step against sva 3.60.0 from identical p-values."""

import json
from pathlib import Path

import pytest

ROOT = Path(__file__).parents[1]
CASES = json.loads((ROOT / "tests/fixtures/smoothing.json").read_text())["cases"]


@pytest.mark.parametrize("case", CASES, ids=lambda case: case["name"])
def test_smoothing_parameter_and_local_fdr(case, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "reference"))
    from smoothing import LIMIT, differences

    # With the constants used until 0.1.0rc2, the smoothing parameter was off by 0.003.
    assert max(differences(case)) < LIMIT
