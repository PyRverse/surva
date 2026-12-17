"""Reference-side input check matching reference/check_bladder.R.

Not part of the package. Feature and sample names must be unique, values
finite and features nonconstant. Row names alone do not detect values moved
under fixed names, so the packaged sample index must follow column order,
each detailed outcome must map to its phenotype and the ordered phenotype and
batch labels must match a pinned digest. The labels themselves stay outside Git.
"""

import hashlib

import numpy as np

OUTCOMES = ("Normal", "Biopsy", "mTCC", "sTCC-CIS", "sTCC+CIS")
PHENOTYPES = ("Normal", "Biopsy", "Cancer")
# Same digest as check_bladder.R, over "cancer:batch" lines as written by R's writeLines.
BLADDER_DIGEST = "731cf1bc6d18484eacfb172701a6119002179ceaddede3653f5c1c40f498d27b"
BLADDER_BATCHES = ("1", "2", "3", "4", "5")


def label_digest(cancer, batch):
    """SHA-256 of newline-terminated ``cancer:batch`` lines, as in check_bladder.R."""
    text = "".join(f"{c}:{b}\n" for c, b in zip(cancer, batch, strict=True))
    return hashlib.sha256(text.encode()).hexdigest()


def _indicators(labels, levels):
    return np.column_stack([[label == level for label in labels] for level in levels[1:]])


def check_inputs(expression, features, samples, pdata, *, digest=BLADDER_DIGEST,
                 batches=BLADDER_BATCHES, combined_rank=7):
    """Return checked expression, nested designs and batch labels or raise ValueError.

    ``expression`` is features x samples with ``features`` and ``samples``
    names. ``pdata`` maps ``names`` (row names), ``sample``, ``outcome``,
    ``cancer`` and ``batch`` to sequences in row order.
    """
    x = np.asarray(expression, dtype=float)
    features, samples = list(features), list(samples)
    if x.shape != (len(features), len(samples)):
        raise ValueError("expression dimensions do not match feature and sample names")
    if len(set(features)) != len(features) or len(set(samples)) != len(samples):
        raise ValueError("duplicate feature or sample names")
    names = list(pdata["names"])
    if names != samples:
        raise ValueError("sample names differ from metadata row names")
    if not np.isfinite(x).all():
        raise ValueError("expression contains nonfinite values")
    if np.any(np.ptp(x, axis=1) == 0):
        raise ValueError("expression contains constant features")
    columns = {key: list(pdata[key]) for key in ("sample", "outcome", "cancer", "batch")}
    if any(len(v) != len(names) or any(e is None or e != e for e in v)
           for v in columns.values()):
        raise ValueError("metadata columns are missing values")
    if [int(s) for s in columns["sample"]] != list(range(1, len(names) + 1)):
        raise ValueError("sample index does not follow column order")
    outcome = [str(v) for v in columns["outcome"]]
    cancer = [str(v) for v in columns["cancer"]]
    batch = [str(v) for v in columns["batch"]]
    if not set(outcome) <= set(OUTCOMES):
        raise ValueError("unexpected detailed outcome")
    if cancer != [o if o in ("Normal", "Biopsy") else "Cancer" for o in outcome]:
        raise ValueError("detailed outcome does not map to phenotype")
    if label_digest(cancer, batch) != digest:
        raise ValueError("ordered phenotype and batch labels differ from the pinned digest")
    if not set(batch) <= set(batches):
        raise ValueError("unexpected batch label")
    full = np.column_stack((np.ones(len(names)), _indicators(cancer, PHENOTYPES)))
    null = full[:, :1]
    combined = np.column_stack((full, _indicators(batch, batches)))
    if (np.linalg.matrix_rank(full) != 3 or np.linalg.matrix_rank(combined) != combined_rank
            or np.linalg.matrix_rank(np.column_stack((full, null))) != 3):
        raise ValueError("unexpected design rank")
    return {"expression": x, "full": full, "null": null, "batch": batch}
