"""Run with the isolated environment's Python, outside the checkout."""

import runpy
import sys
import sysconfig
from importlib.metadata import version
from pathlib import Path

import numpy as np

import surva


def check_install(location: Path, checkout: Path, site: Path) -> None:
    resolved = location.resolve()
    if resolved.is_relative_to(checkout) or not resolved.is_relative_to(site):
        raise RuntimeError("Surva must import from the clean environment outside the checkout")


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    if Path.cwd().is_relative_to(root):
        raise RuntimeError("Run the smoke test outside the checkout")
    check_install(Path(surva.__file__), root, Path(sysconfig.get_path("purelib")).resolve())
    if not surva.__version__ == version("surva") == sys.argv[1]:
        raise RuntimeError("Installed version differs from the project metadata")
    print(f"surva {surva.__version__}, numpy {np.__version__}, scipy {version('scipy')}")
    example = runpy.run_path(str(root / "examples/quickstart.py"))
    sv = example["fit"].sv
    np.testing.assert_equal(sv.shape, (32, 1))
    np.testing.assert_allclose(sv.T @ sv, np.eye(1), rtol=0, atol=1e-12)
