"""Run every code block of the tutorial and check the numbers in its text."""

import re
import subprocess
import sys
from pathlib import Path

import pytest

CHECKS = """
assert estimate.n_sv == 1
assert abs(hidden) > 0.99
assert abs(without[:100].sum() - 75) <= 2 and without[100:].sum() <= 5
assert abs(with_sv[:100].sum() - 86) <= 2 and with_sv[100:].sum() <= 6
assert abs(with_batch[:100].sum() - 87) <= 2 and with_batch[100:].sum() <= 7
assert corrected.shape == expression.shape and list(corrected.index) == genes
assert count_model.shape == (24, 3)
assert abs(np.corrcoef(count_fit.sv[:, 0], batch == "B")[0, 1]) > 0.9
assert frozen.new.shape == (1000, 12) and list(frozen.new.columns) == new


def gap(table):
    part = table.loc[np.abs(shift) > 1]
    second = [name for name in new if batch[name] == "B"]
    first = [name for name in new if batch[name] == "A"]
    return np.abs(part[second].mean(axis=1) - part[first].mean(axis=1)).mean()


assert gap(frozen.new) < 0.5 * gap(expression)
"""


def test_tutorial_runs_as_written(tmp_path):
    pytest.importorskip("pandas")
    tutorial = Path(__file__).resolve().parents[1] / "docs/tutorial.md"
    blocks = re.findall(r"```python\n(.*?)```", tutorial.read_text(encoding="utf-8"), re.S)
    assert len(blocks) == 11
    script = tmp_path / "tutorial.py"
    script.write_text("\n".join(blocks) + CHECKS, encoding="utf-8")
    subprocess.run([sys.executable, script], cwd=tmp_path, check=True)
