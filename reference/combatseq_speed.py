"""Time ComBat-seq in Surva and sva on simulated counts of 20,000 genes by 100 samples.

Usage: python reference/combatseq_speed.py (Rscript with sva must be on PATH). Linux only.
"""

import subprocess
import tempfile
import time
import warnings
from pathlib import Path

import numpy as np

from surva import combat_seq


def memory_mb(field):
    status = Path("/proc/self/status").read_text()
    return int(status.split(field + ":")[1].split()[0]) / 1024


rng = np.random.default_rng(310842)
batch, group = np.tile([1, 2, 3, 4], 25), np.repeat([0, 1], 50)
mean = rng.normal(3, 2, size=(20000, 1)) + rng.normal(0, 0.6, size=(20000, 4))[:, batch - 1]
mean += np.where(rng.random((20000, 1)) < 0.2, rng.normal(size=(20000, 1)), 0) * group
mean = np.exp(mean + rng.normal(0, 0.4, size=100))
size = 1 / rng.uniform(0.02, 0.8, size=(20000, 4))[:, batch - 1]
counts = np.asfortranarray(rng.negative_binomial(size, size / (size + mean)))
del mean, size
warnings.simplefilter("ignore", UserWarning)
with tempfile.TemporaryDirectory() as folder:
    counts.astype(np.int32).ravel(order="F").tofile(Path(folder) / "counts.bin")
    Path("/proc/self/clear_refs").write_text("5")  # Forget the peak of making the counts.
    before, seconds = memory_mb("VmRSS"), []
    for _ in range(3):
        started = time.perf_counter()
        corrected = combat_seq(counts, batch, group, edger_4_10_7=True)
        seconds.append(round(time.perf_counter() - started, 1))
    print("Surva seconds", *seconds, "extra peak MB", round(memory_mb("VmHWM") - before),
          flush=True)
    script = Path(__file__).with_suffix(".R")
    subprocess.run(["Rscript", "--vanilla", script, folder], check=True)
    expected = np.fromfile(Path(folder) / "corrected.bin").reshape(100, -1).T
print("different cells", int(np.sum(corrected != expected)), "of", expected.size)
