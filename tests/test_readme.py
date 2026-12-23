"""Run the first Python example in the README as a user would."""

import re
import subprocess
import sys
from pathlib import Path


def test_first_readme_example_runs(tmp_path):
    readme = Path(__file__).resolve().parents[1] / "README.md"
    code = re.search(r"```python\n(.*?)```", readme.read_text(encoding="utf-8"), re.S)[1]
    script = tmp_path / "example.py"
    script.write_text(code, encoding="utf-8")
    subprocess.run([sys.executable, script], cwd=tmp_path, check=True)


def test_all_readme_examples_run_in_order(tmp_path):
    readme = Path(__file__).resolve().parents[1] / "README.md"
    blocks = re.findall(r"```python\n(.*?)```", readme.read_text(encoding="utf-8"), re.S)
    assert any("combat(expression, batch, condition)" in block for block in blocks)
    assert any("combat_seq(counts, batch, condition)" in block for block in blocks)
    script = tmp_path / "example.py"
    script.write_text("\n".join(blocks) + "\nassert corrected.shape == expression.shape\n",
                      encoding="utf-8")
    subprocess.run([sys.executable, script], cwd=tmp_path, check=True)
