"""Time ComBat in Surva and sva on simulated data of 20,000 features by 200 samples.

Usage: python reference/combat_speed.py (Rscript with sva must be on PATH). Linux only.
"""

import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

from surva import combat


def memory_mb(field):
    status = Path("/proc/self/status").read_text()
    return int(status.split(field + ":")[1].split()[0]) / 1024


rng = np.random.default_rng(310836)
batch, group = np.tile([1, 2, 3, 4], 50), np.repeat([0.0, 1.0], 100)
data = np.asfortranarray(rng.normal(8, 1, size=(20000, 200)))
data += rng.normal(0, 0.5, size=(20000, 4))[:, batch - 1]
with tempfile.TemporaryDirectory() as folder:
    data.ravel(order="F").tofile(Path(folder) / "data.bin")
    Path("/proc/self/clear_refs").write_text("5")  # Forget the peak of making the data.
    before, seconds = memory_mb("VmRSS"), []
    for _ in range(3):
        started = time.perf_counter()
        corrected = combat(data, batch, group)
        seconds.append(round(time.perf_counter() - started, 2))
    print("Surva seconds", *seconds, "extra peak MB", round(memory_mb("VmHWM") - before),
          flush=True)
    script = Path(__file__).with_suffix(".R")
    subprocess.run(["Rscript", "--vanilla", script, folder], check=True)
    expected = np.fromfile(Path(folder) / "corrected.bin").reshape(200, -1).T
print("largest difference", np.max(np.abs(corrected - expected)))
