"""Surrogate-variable algorithms adapted from sva 3.60.0.

Original algorithms: Jeffrey T. Leek and the sva authors, Artistic-2.0.
Modified native implementation: PyRverse contributors, GPL-3.0-or-later.
"""

import warnings
from dataclasses import dataclass

import numpy as np
from scipy import linalg, stats

from ._combat import _is_categorical
from ._labels import align
from ._numerics import local_fdr

_ROWS = 2048  # Features handled at a time, which bounds the size of temporary arrays.
_SEPARATE = 1e-6  # Smallest ratio of eigenvalues for which the cross-product is accurate enough.
_ROUNDING = 1e-13  # A residual this small next to its feature has no reliable digits.


@dataclass(frozen=True)
class SVAResult:
    """Surrogate covariates (samples x n_sv) and feature-wise probabilities.

    ``sv`` columns are orthonormal. Their signs are arbitrary; a rotated basis
    describes the same surrogate subspace. Append them to the downstream model.
    Rows of ``sv`` follow the samples of ``data`` and the probabilities follow its
    features, also when a labelled design or labelled controls came in another order.
    """

    sv: np.ndarray
    pprob_gam: np.ndarray
    pprob_b: np.ndarray | None
    n_sv: int
    method: str
    n_iter: int


@dataclass(frozen=True)
class DimensionEstimate:
    """Buja-Eyuboglu permutation dimension estimate and audit statistics."""

    n_sv: int
    pvalues: np.ndarray
    observed: np.ndarray
    permuted: np.ndarray
    n_permutations: int


def _matrix(value, name):
    try:
        result = np.asarray(value, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a finite numeric matrix") from exc
    if result.ndim != 2 or min(result.shape) < 1 or not np.isfinite(result).all():
        raise ValueError(f"{name} must be a nonempty finite two-dimensional matrix")
    return result


def _integer(value, name, minimum=0):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise ValueError(f"{name} must be an integer >= {minimum}")
    if value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return int(value)


def _design(value, n, name):
    if _is_categorical(value):  # Text such as "1" and "2" would otherwise be read as numbers.
        raise ValueError(f"{name} must be numeric; turn categories into 0/1 columns first, "
                         "leaving out one category")
    result = _matrix(value, name)
    if result.shape[0] != n:
        raise ValueError(f"{name} must have one row per sample ({n})")
    if np.linalg.matrix_rank(result) != result.shape[1]:
        raise ValueError(f"{name} must have full column rank")
    if result.shape[1] >= n:
        raise ValueError(f"{name} must leave positive residual degrees of freedom")
    return result


def _models(data, model, null_model):
    model = _design(model, data.shape[1], "model")
    null = model[:, :1] if null_model is None else _design(
        null_model, data.shape[1], "null_model"
    )
    if null.shape[1] >= model.shape[1]:
        raise ValueError("model must have more columns than null_model")
    q = linalg.qr(model, mode="economic")[0]
    if not np.allclose(null - q @ (q.T @ null), 0, atol=1e-9, rtol=1e-9):
        raise ValueError("null_model must be nested within model")
    q0 = linalg.qr(null, mode="economic")[0]
    if not np.allclose(q0 @ (q0.T @ np.ones(data.shape[1])), 1, atol=1e-9):
        raise ValueError("null_model must contain an intercept in its column space")
    return model, null


def _basis(model):
    return linalg.qr(model, mode="economic")[0]


def _residual(data, model):
    q = _basis(model)
    return data - (data @ q) @ q.T


def _blocks(data):
    """Yield a few thousand rows at a time. Do not change them; they can be a view of the input.

    They are always in row order in memory, so tables and arrays round in the same way.
    """
    for start in range(0, len(data), _ROWS):
        rows = slice(start, start + _ROWS)
        yield rows, np.ascontiguousarray(data[rows])


def _centred(block):
    return block - block.mean(axis=1, keepdims=True)


def _f_pvalues(data, model, null):
    """F test of nested designs whose null contains an intercept."""
    numerator_df = model.shape[1] - null.shape[1]
    denominator_df = data.shape[1] - model.shape[1]
    # A basis of the null space, followed by the directions that the model adds to it.
    # The squared projection on the added directions is the drop in residual sum of
    # squares. Subtracting two sums instead loses all accuracy when a feature is tied.
    basis = _basis(null)
    added = model / np.linalg.norm(model, axis=0)  # The units of a column do not matter.
    for _ in range(2):  # The second round removes the rounding left by the first.
        added = added - basis @ (basis.T @ added)
    added = linalg.svd(added, full_matrices=False)[0][:, :numerator_df]
    basis = np.column_stack((basis, added))
    rss, gain, total = np.empty(len(data)), np.empty(len(data)), np.empty(len(data))
    for rows, block in _blocks(data):
        residual = _centred(block)
        total[rows] = np.einsum("ij,ij->i", residual, residual)
        coefficients = residual @ basis
        residual -= coefficients @ basis.T
        rss[rows] = np.einsum("ij,ij->i", residual, residual)
        gain[rows] = np.sum(coefficients[:, null.shape[1]:] ** 2, axis=1)
    # The null model can explain a feature completely, for example if a surrogate copies it.
    # Then nothing is left to test, and the ratio of two rounding errors would be random.
    explained = (rss + gain <= _ROUNDING**2 * total) & (total > np.finfo(float).tiny)
    if np.any((rss <= np.finfo(float).tiny) & ~explained):
        raise ValueError("a feature has zero residual variance; remove degenerate features")
    f_stat = np.zeros(len(data))
    np.divide(gain / numerator_df, rss / denominator_df, out=f_stat, where=~explained)
    # R reference uses 1-pf, including cancellation at extreme upper tails.
    return 1 - stats.f.cdf(f_stat, numerator_df, denominator_df)


def f_pvalues(data, model, null_model):
    """Feature-wise nested-model F-test p-values; features x samples input.

    Both designs must be full rank, nested, and leave residual degrees of
    freedom. The null must contain an intercept. Constant features are rejected.
    The p-value is 1 if the null model explains a feature up to rounding.
    Labelled designs are matched to labelled data as in :func:`sva`. The p-values
    are an array in the feature order of ``data``.
    """
    model, null_model, _ = align(data, model, null_model)
    data = _matrix(data, "data")
    model, null = _models(data, model, null_model)
    if np.any(np.ptp(data, axis=1) == 0):
        raise ValueError("constant features are unsupported; filter them before fitting")
    return _f_pvalues(data, model, null)


def estimate_n_sv(data, model, *, n_permutations=20, seed=0, permutations=None):
    """Estimate the number of variables using the reference BE algorithm.

    Independently permute residuals within each feature and project out model
    effects again. The R threshold is 0.1 and component p-values are made
    nondecreasing. A fixed NumPy seed is reproducible, but does not reproduce R's
    RNG. For cross-language comparisons supply integer ``permutations`` with
    shape (replicates, features, samples), each final axis a permutation of
    ``range(n_samples)``. The supplied schedule determines the replicate count.
    Its indices are sample positions in ``data``. A labelled ``model`` is matched to
    labelled ``data`` as in :func:`sva`.
    """
    model, _, _ = align(data, model)
    data = _matrix(data, "data")
    model = _design(model, data.shape[1], "model")
    m, n = data.shape
    ndf = min(m, n) - model.shape[1]
    if ndf < 1:
        raise ValueError("insufficient dimensions after accounting for the model")
    basis = _basis(model)
    residual, gram = np.empty((m, n)), np.zeros((n, n))
    for rows, block in _blocks(data):
        block = block - (block @ basis) @ basis.T
        residual[rows] = block
        gram += block.T @ block
    observed = _squared_singular_values(gram, ndf)
    if observed is None:
        observed = linalg.svdvals(residual)[:ndf] ** 2
    if observed.sum() <= np.finfo(float).eps * np.einsum("ij,ij->", data, data):
        raise ValueError("data have no residual variation after the model")
    observed /= observed.sum()
    if permutations is not None:
        schedule = np.asarray(permutations)
        if schedule.ndim != 3 or schedule.shape[1:] != (m, n) or schedule.shape[0] < 1:
            raise ValueError("permutations must have shape (replicates, features, samples)")
        if not np.issubdtype(schedule.dtype, np.integer):
            raise ValueError("permutations must contain integer indices")
        if not all(np.all(np.sort(replicate, axis=-1) == np.arange(n)) for replicate in schedule):
            raise ValueError("each permutation must contain every sample index exactly once")
        n_permutations = schedule.shape[0]
    else:
        n_permutations = _integer(n_permutations, "n_permutations", 1)
        schedule = None
    rng = np.random.default_rng(seed)
    permuted = np.empty((n_permutations, ndf))

    def shuffled(b):
        for rows, block in _blocks(residual):
            indices = (schedule[b, rows] if schedule is not None
                       else np.argsort(rng.random(block.shape), axis=1))
            yield np.take_along_axis(block, indices, axis=1)

    for b in range(n_permutations):
        state = rng.bit_generator.state
        gram = np.zeros((n, n))
        for block in shuffled(b):
            gram += block.T @ block
        # Removing the model from the cross-product is the same as removing it from the data.
        gram -= basis @ (basis.T @ gram)
        gram -= (gram @ basis) @ basis.T
        values = _squared_singular_values(gram, ndf)
        if values is None:
            rng.bit_generator.state = state  # Draw the same permutations again.
            values = linalg.svdvals(_residual(np.concatenate(list(shuffled(b))), model))[:ndf] ** 2
        permuted[b] = values / values.sum()
    pvalues = np.maximum.accumulate(np.mean(permuted >= observed, axis=0))
    return DimensionEstimate(int(np.sum(pvalues <= 0.1)), pvalues, observed, permuted,
                             n_permutations)


def _squared_singular_values(gram, count):
    """Largest squared singular values of a matrix from its cross-product.

    None if rounding could affect the smallest of them, as in :func:`_gram_vectors`.
    """
    values = linalg.eigvalsh(gram)[::-1][:count]
    return values if values[-1] > _SEPARATE * values[0] else None


def _right_vectors(data, n_sv):
    return linalg.svd(data, full_matrices=False, check_finite=False)[2][:n_sv].T


def _gram_vectors(gram, n_sv):
    """Leading eigenvectors of a cross-product, or None if rounding could affect them.

    Squaring the data also squares the ratio of its singular values. If the last one that is
    needed is small, the caller has to decompose the data itself.
    """
    n = len(gram)
    values, vectors = linalg.eigh(gram, subset_by_index=[n - n_sv, n - 1])
    return vectors[:, ::-1] if values[0] > _SEPARATE * values[-1] else None


def _weighted_vectors(data, weights, n_sv):
    """Leading right singular vectors of the centred, weighted data, or None if too few exist.

    ``irwsva.build`` uses the eigenvectors of the samples x samples cross-product as well.
    """
    m, n = data.shape
    if m >= n:
        gram = np.zeros((n, n))
        for rows, block in _blocks(data):
            block = _centred(block) * weights[rows, None]
            gram += block.T @ block
        vectors = _gram_vectors(gram, n_sv)
        if vectors is not None:
            return vectors
    weighted = _centred(data * weights[:, None])
    if np.linalg.matrix_rank(weighted) < n_sv:
        return None
    return _right_vectors(weighted, n_sv)


def _zero_weights(pprob_gam, pprob_b):
    """Say why every weight is zero, if that is the reason for too few directions."""
    if not pprob_gam.any():
        return ("; every feature has a weight of zero, because none seems to depend on the "
                "surrogates; there may be no hidden factor")
    if (pprob_b == 1).all():
        return ("; every feature has a weight of zero, because no p-value of the group is 0.8 or "
                "more, and every feature then counts as affected by the group; this can happen "
                "with a strong hidden factor, mostly with few features")
    return ""


def _residual_vectors(data, model, n_sv):
    """Leading right singular vectors of the data after removing the model."""
    m, n = data.shape
    if m >= n:
        basis, gram = _basis(model), np.zeros((n, n))
        for _, block in _blocks(data):
            block = _centred(block)
            block -= (block @ basis) @ basis.T
            gram += block.T @ block
        vectors = _gram_vectors(gram, n_sv)
        if vectors is not None:
            return vectors
    return _right_vectors(_residual(data, model), n_sv)


def sva(data, model, null_model=None, *, n_sv=None, method="irw", controls=None,
        n_iter=5, seed=0, n_permutations=20, permutations=None):
    """Estimate surrogate covariates using iterative reweighting or controls.

    ``data`` is features x samples. ``model`` protects the biological effects
    of interest; ``null_model`` omits them. Both include an intercept, and the
    null defaults to the first model column. Supply ``n_sv`` to avoid dimension
    estimation. ``method='irw'`` performs the actual sva iterative posterior
    reweighting, not unweighted PCA. ``controls`` selects supervised SVA and
    contains one probability in [0,1] per feature; 1 marks a negative control.
    Control weights multiply data directly, matching upstream. For automatic
    selection supply a row-wise schedule as in :func:`estimate_n_sv`. Its
    length overrides ``n_permutations`` and it takes precedence over ``seed``.

    If ``data`` and a design are both pandas DataFrames, the rows of the design are
    matched by name to the columns of ``data``. A ``controls`` Series is matched to its
    rows. A different order is corrected; different, duplicate or missing labels raise
    ``ValueError``, and so do default integer labels (0, 1, 2, ...) next to names or
    next to the same integers in another order. Plain arrays are positional. Two
    labelled designs must agree even if ``data`` is an array. Results are arrays in the
    order of ``data``.

    No covariates are removed from the input matrix. Include the returned
    sample covariates in a downstream model appropriate to the assay.
    """
    model, null_model, controls = align(data, model, null_model, controls)
    data = _matrix(data, "data")
    model, null = _models(data, model, null_model)
    if method not in ("irw", "supervised"):
        raise ValueError("supported methods are 'irw' and 'supervised'")
    if controls is not None:
        method = "supervised"
    if method == "supervised":
        if controls is None:
            raise ValueError("supervised SVA requires controls")
        weights = np.asarray(controls, dtype=float)
        if weights.shape != (data.shape[0],) or not np.isfinite(weights).all():
            raise ValueError("controls must have one finite probability per feature")
        if np.any((weights < 0) | (weights > 1)):
            raise ValueError("controls must be probabilities between 0 and 1")
    else:
        if data.shape[0] < 2 or np.any(np.ptp(data, axis=1) == 0):
            raise ValueError("IRW needs at least two nonconstant features; filter constant rows")
        n_iter = _integer(n_iter, "n_iter", 1)
    if n_sv is None:
        n_sv = estimate_n_sv(data, model, n_permutations=n_permutations, seed=seed,
                             permutations=permutations).n_sv
    elif permutations is not None:
        raise ValueError("permutations require automatic dimension selection")
    n_sv = _integer(n_sv, "n_sv")
    if n_sv == 0:
        return SVAResult(np.empty((data.shape[1], 0)),
                         weights.copy() if method == "supervised" else np.zeros(data.shape[0]),
                         None, 0, method, 0)
    maximum = min(data.shape[0], data.shape[1] - model.shape[1] - 1)
    if n_sv > maximum:
        raise ValueError(f"n_sv must be <= {maximum} to retain residual degrees of freedom")
    if method == "supervised":
        used = (weights != 0) & np.any(data != 0, axis=1)
        vectors = None
        if used.all():  # Do not copy the data.
            vectors = _weighted_vectors(data, weights, n_sv)
        elif used.sum() >= n_sv:
            vectors = _weighted_vectors(data[used], weights[used], n_sv)
        if vectors is None:
            raise ValueError("controls provide fewer independent surrogate directions than n_sv")
        return SVAResult(vectors, weights.copy(), None, n_sv, method, 0)
    if data.shape[0] < 100:
        warnings.warn("local-FDR density estimation is unstable with fewer than 100 features",
                      RuntimeWarning, stacklevel=2)
    vectors = _residual_vectors(data, model, n_sv)
    for _ in range(n_iter):
        augmented_full = np.column_stack((model, vectors))
        augmented_null = np.column_stack((null, vectors))
        if np.linalg.matrix_rank(augmented_full) != augmented_full.shape[1]:
            raise ValueError("surrogates are confounded with model; augmented design is rank deficient")
        pprob_b = 1 - local_fdr(_f_pvalues(data, augmented_full, augmented_null))
        pprob_gam = 1 - local_fdr(_f_pvalues(data, augmented_null, null))
        vectors = _weighted_vectors(data, pprob_gam * (1 - pprob_b), n_sv)
        if vectors is None:
            raise ValueError("posterior weights support fewer surrogate directions than n_sv"
                             + _zero_weights(pprob_gam, pprob_b))
    return SVAResult(vectors, pprob_gam, pprob_b, n_sv, method, n_iter)


def svaseq(data, model, null_model=None, *, constant=1.0, controls=None, **kwargs):
    """Run SVA on ``log(data + constant)`` for a nonnegative assay matrix.

    This is the upstream moderated-log svaseq transform; it does not perform
    library-size normalization or count-model fitting. ``constant`` must be
    positive. All SVA options are passed to :func:`sva`. Labels are matched as there.
    """
    model, null_model, controls = align(data, model, null_model, controls)
    data = _matrix(data, "data")
    if np.any(data < 0):
        raise ValueError("svaseq requires nonnegative data")
    if not np.isscalar(constant) or not np.isfinite(constant) or constant <= 0:
        raise ValueError("constant must be finite and positive")
    return sva(np.log(data + constant), model, null_model, controls=controls, **kwargs)
