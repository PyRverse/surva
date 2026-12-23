"""Frozen SVA adapted from sva 3.60.0 (R/fsva.R).

Method: Hilary S. Parker, Hector Corrada Bravo and Jeffrey T. Leek (2014),
https://doi.org/10.7717/peerj.561. Original implementation: the sva authors, Artistic-2.0.
Modified native implementation: PyRverse contributors, GPL-3.0-or-later.
"""

import warnings
from dataclasses import dataclass

import numpy as np
from scipy import linalg

from ._labels import _labels, _match, align
from .core import (
    SVAResult,
    _blocks,
    _centred,
    _design,
    _gram_vectors,
    _matrix,
    _right_vectors,
    _weighted_vectors,
)

_BELONGS = 1e-3  # A fit further than this from the surrogates of the data is not its own.


@dataclass(frozen=True)
class FSVAResult:
    """Training and new data without the surrogate effects, and the new samples' surrogates.

    ``corrected`` and ``new`` are DataFrames with the original labels if the input was one.
    ``new_sv`` is an array with one row per new sample and one column per surrogate.
    """

    corrected: object
    new: object
    new_sv: np.ndarray


def fsva(data, model, fit, new_data, *, method="fast"):
    """Remove the surrogate effects found in training data from new samples.

    ``data`` and ``model`` are the training data and design that were given to :func:`sva`, and
    ``fit`` is its result from the iterative method. After :func:`svaseq` pass the logged
    values, ``log(data + constant)``. ``new_data`` has the same features in rows and the new
    samples in columns. Its groups are not needed. The effect of each surrogate on each feature
    is estimated from the training samples only.

    ``method="fast"`` projects the new samples on the training decomposition and then scales
    each surrogate to mean 0 and a sum of squares of (n - 1) / n over the n new samples.
    The result for a sample therefore depends on the other new samples, and one sample alone
    is an error. ``method="exact"`` adds one new sample at a time to the training data and
    decomposes both together, so the samples do not affect each other. It is slower.

    Designs are matched by sample name as in :func:`sva`. If ``data`` and ``new_data`` are both
    DataFrames, the rows of ``new_data`` are matched by feature name, by the same rules.
    """
    model, _, _ = align(data, model)
    new_data = _match(new_data, _labels(data, "index"), "new_data", "data", "feature")
    if method not in ("fast", "exact"):
        raise ValueError("supported methods are 'fast' and 'exact'")
    values, new = _matrix(data, "data"), _matrix(new_data, "new_data")
    m, n = values.shape
    model = _design(model, n, "model")
    if len(new) != m:
        raise ValueError(f"new_data must have the {m} features of data in its rows, not {len(new)}")
    if not isinstance(fit, SVAResult):
        raise ValueError("fit must be the result of sva or svaseq")
    if fit.sv.shape != (n, fit.n_sv) or np.shape(fit.pprob_gam) != (m,):
        raise ValueError("fit belongs to data with other dimensions")
    if fit.n_sv == 0:
        warnings.warn("the fit has no surrogates, so the data are returned unchanged",
                      RuntimeWarning, stacklevel=2)
        return FSVAResult(_like(data, values.copy()), _like(new_data, new.copy()),
                          np.empty((new.shape[1], 0)))
    if fit.pprob_b is None:
        raise ValueError("fsva needs a fit of the iterative method, not a supervised one")
    if method == "fast" and new.shape[1] < 2:
        raise ValueError("method 'fast' scales over the new samples and needs at least two; "
                         "use method='exact' for one sample")

    design = np.column_stack((model, fit.sv))
    if np.linalg.matrix_rank(design) != design.shape[1]:
        raise ValueError("surrogates are confounded with model")
    weights = (1 - fit.pprob_b) * fit.pprob_gam
    vectors = _weighted_vectors(values, weights, fit.n_sv)
    if vectors is None or np.max(np.abs(fit.sv - vectors @ (vectors.T @ fit.sv))) > _BELONGS:
        raise ValueError("fit was not computed from these data; pass the data given to sva, "
                         "after svaseq as log(data + constant)")

    if method == "fast":
        new_sv = _fast(values, new, weights, vectors)
        if new_sv is None:
            raise ValueError("a surrogate is the same in all new samples; use method='exact'")
        new_sv = new_sv * np.sign(np.sum(_centred(vectors.T) * _centred(fit.sv.T), axis=1))
    else:
        new_sv = _exact(values, new, weights, fit.sv)

    basis, triangle = linalg.qr(design, mode="economic")
    solution = linalg.solve_triangular(triangle, basis.T).T[:, -fit.n_sv:]
    corrected, adjusted = np.empty(values.shape), np.empty(new.shape)
    for rows, block in _blocks(values):
        effects = block @ solution
        corrected[rows] = block - effects @ fit.sv.T
        adjusted[rows] = new[rows] - effects @ new_sv.T
    return FSVAResult(_like(data, corrected), _like(new_data, adjusted), new_sv)


def _like(original, values):
    if _labels(original, "index") is None or not hasattr(original, "columns"):
        return values
    return type(original)(values, index=original.index, columns=original.columns)


def _fast(data, new, weights, vectors):
    """Scores of the new samples on the training decomposition, scaled over the new samples.

    R multiplies by the left singular vectors divided by the singular values. The product
    below differs from that by a factor per surrogate, which the scaling removes.
    """
    scores = np.zeros((new.shape[1], vectors.shape[1]))
    size = np.zeros(vectors.shape[1])
    for rows, block in _blocks(data):
        left = (_centred(block) * weights[rows, None]) @ vectors
        added = new[rows] * weights[rows, None]
        scores += added.T @ left
        size += np.abs(added).max(axis=1) @ np.abs(left)
    scores -= scores.mean(axis=0)
    spread = scores.std(axis=0, ddof=1)
    if np.any(spread <= 1e-13 * size):  # Nothing but rounding.
        return None
    return scores / spread / np.sqrt(len(scores))


def _exact(data, new, weights, sv):
    """Scores of each new sample in the decomposition of the training data with that sample."""
    n, count = data.shape[1], new.shape[1]
    gram, cross, square = np.zeros((n, n)), np.zeros((n, count)), np.zeros(count)
    # Subtracting the training means first loses fewer digits and does not change the result.
    for rows, block in _blocks(data):
        mean = block.mean(axis=1, keepdims=True)
        block = (block - mean) * weights[rows, None]
        added = (new[rows] - mean) * weights[rows, None]
        gram += block.T @ block
        cross += block.T @ added
        square += np.einsum("ij,ij->j", added, added)
    new_sv = np.empty((count, sv.shape[1]))
    centred = _centred(sv.T)
    for i in range(count):
        joint = np.empty((n + 1, n + 1))
        joint[:n, :n], joint[:n, n], joint[n, :n] = gram, cross[:, i], cross[:, i]
        joint[n, n] = square[i]
        joint -= joint.mean(axis=0)
        joint -= joint.mean(axis=1, keepdims=True)
        vectors = _gram_vectors(joint, sv.shape[1])
        if vectors is None:
            both = np.column_stack((data, new[:, i])) * weights[:, None]
            vectors = _right_vectors(_centred(both), sv.shape[1])
        new_sv[i] = vectors[n] * np.sign(np.sum(centred * vectors[:n].T, axis=1))
    return new_sv
