# SPDX-License-Identifier: GPL-3.0-or-later
"""Negative-binomial log-linear models, one for each row, fitted together.

From PyRverse/csawpy, GPL-3.0-or-later, adapted from edgeR 4.10.7 (GPL >= 2): glm.c,
compute_nbdev.c, compute_apl.c, add_prior_count.c and dispCoxReid.R. ``genewise_dispersions``
was added in Surva after dispCoxReidInterpolateTagwise.R. The solvers keep edgeR's starting
values, damping and stopping rules, because results near a boundary depend on them.
"""

import numpy as np
from scipy import special

from .numerics import CubicSpline, brent_minimum

# Counts handled at once. Larger blocks are faster and need more memory.
BLOCK = 800_000
_GRID = np.linspace(-6, 6, 11)
_MIN_ROW_SUM = 5  # Rows with fewer counts do not take part in estimating dispersions.


def blocks(rows, samples):
    """Split rows into slices, which bounds the memory for temporary arrays."""
    size = -(-BLOCK // samples)
    return [slice(i, min(i + size, rows)) for i in range(0, rows, size)]


def _offsets(offset, shape):
    return np.broadcast_to(np.asarray(offset, dtype=float), shape)


def _dispersions(dispersion, shape):
    dispersion = np.asarray(dispersion, dtype=float)
    if dispersion.ndim == 1:
        dispersion = dispersion[:, None]
    return np.broadcast_to(dispersion, shape)


# The expansion in _deviance has a cubic term with 2/3. edgeR 4.10.7 writes 2/3 in integers, which
# is 0, and a fit can then stop far from the maximum. edgeR 5.0.1 corrected this. Pass 0 as
# ``cubic`` to the functions below for the fits of edgeR 4.10.7.
CUBIC = 2 / 3


def _deviance(y, mean, phi, cubic=CUBIC):
    """Return the deviance of each row.

    edgeR uses an expansion near the Poisson limit and a gamma limit for large
    dispersed means, where the exact formula loses all its digits.
    """
    y = y + 1e-8
    mean = mean + 1e-8
    with np.errstate(all="ignore"):
        ratio = np.log(y / mean)
        poisson = phi < 1e-4
        size = 1 / np.where(poisson, 1, phi)
        out = 2 * (y * ratio + (y + size) * np.log((mean + size) / (y + size)))
        gamma = mean * phi > 1e6
        if gamma.any():
            m = mean[gamma]
            out[gamma] = 2 * ((y[gamma] - m) / m - ratio[gamma]) * m / (1 + m * phi[gamma])
        if poisson.any():
            a, m, f = y[poisson], mean[poisson], phi[poisson]
            r = a - m
            out[poisson] = 2 * (a * ratio[poisson] - r
                                - 0.5 * r * r * f * (1 + f * (cubic * r - a)))
        return np.maximum(out, 0).sum(axis=1)


def _one_way_groups(design):
    """Return a representative row and the group of each sample, or (None, None).

    This applies when the design has as many distinct rows as columns. Each group then
    has its own mean and can be fitted on its own.
    """
    size = np.abs(design).max(axis=0)
    rounded = np.round(design / np.where(size > 0, size, 1), 12) + 0.0
    unique, first, group = np.unique(rounded, axis=0, return_index=True, return_inverse=True)
    if len(unique) != design.shape[1]:
        return None, None
    return first, np.ravel(group)


def _bisect_mean(y, size, phi):
    """Find the log means at which the score is zero. The score falls as the mean grows."""

    def too_high(beta):
        mean = np.exp(beta)[:, None] * size
        return np.sum((y - mean) / (1 + phi * mean), axis=1) < 0

    high = np.log((y / size).max(axis=1))
    width = np.ones(len(y))
    while (wrong := too_high(high - width)).any():
        width[wrong] *= 2
    low = high - width
    for _ in range(60):
        middle = (low + high) / 2
        above = too_high(middle)
        low, high = np.where(above, low, middle), np.where(above, middle, high)
    return (low + high) / 2


def _fit_mean(y, offset, phi):
    """Fit one log mean to each row by Fisher scoring, as mglmOneGroup.

    Rows without counts give minus infinity. Scoring can swing around the maximum when
    counts are very dispersed. edgeR gives up after 50 steps and then returns a value that
    was never set; those rows are solved by bisection here.
    """
    size = np.exp(offset)
    with np.errstate(divide="ignore"):
        beta = np.log((y / size).mean(axis=1))
    active = np.flatnonzero(np.isfinite(beta))
    current = beta[active]
    y, size, phi = y[active], size[active], phi[active]
    for _ in range(50):
        if not len(active):
            return beta
        with np.errstate(all="ignore"):  # Rows that overflow are left for bisection.
            mean = np.exp(current)[:, None] * size
            variance = 1 + mean * phi
            step = ((y - mean) / variance).sum(axis=1) / (mean / variance).sum(axis=1)
        current = current + step
        beta[active] = current
        more = ~(np.abs(step) < 1e-10)
        if not more.all():
            active, current = active[more], current[more]
            y, size, phi = y[more], size[more], phi[more]
    if len(active):
        beta[active] = _bisect_mean(y, size, phi)
    return beta


def _solve_damped(information, score, damping):
    """Solve for a scoring step in each row by Cholesky factors.

    ``damping`` is added to the diagonals and raised in place, tenfold at a time, where
    a matrix is not positive definite.
    """
    n, p = score.shape
    lower = np.zeros((n, p, p))
    rows = np.arange(n)
    while len(rows):
        failed = np.zeros(len(rows), dtype=bool)
        a, factor = information[rows], np.zeros((len(rows), p, p))
        for j in range(p):
            head = factor[:, j, :j]
            pivot = a[:, j, j] + damping[rows] - np.sum(head**2, axis=1)
            failed |= ~(pivot > 0)
            factor[:, j, j] = np.sqrt(np.where(failed, 1, pivot))
            below = a[:, j + 1:, j] - np.einsum("nik,nk->ni", factor[:, j + 1:, :j], head)
            factor[:, j + 1:, j] = below / factor[:, j, j][:, None]
        lower[rows[~failed]] = factor[~failed]
        rows = rows[failed]
        # A matrix with missing values can never be factored.
        if len(rows) and not np.isfinite(information[rows]).all():
            raise FloatingPointError("negative-binomial fit overflowed")
        damping[rows] *= 10
    step = score.copy()
    for j in range(p):
        step[:, j] -= np.sum(lower[:, j, :j] * step[:, :j], axis=1)
        step[:, j] /= lower[:, j, j]
    for j in reversed(range(p)):
        step[:, j] -= np.sum(lower[:, j + 1:, j] * step[:, j + 1:], axis=1)
        step[:, j] /= lower[:, j, j]
    return step


def _null_start(y, offset, phi, design):
    """Start from equal expression in all samples, as mglmLevenberg."""
    size = np.exp(offset)
    weight = size / (1 + phi * size)
    level = np.log((y * weight / size).sum(axis=1) / weight.sum(axis=1))
    ones = np.linalg.lstsq(design, np.ones(len(design)), rcond=None)[0]
    return level[:, None] * ones


def _fit_levenberg(y, offset, phi, design, cubic=CUBIC):
    """Fisher scoring with Levenberg damping, as fit_leven_vec in glm.c.

    Like edgeR, this returns the current state of the few rows that are not finished after
    250 steps. They are near the maximum.
    """
    n, p = len(y), design.shape[1]
    coefficients = np.full((n, p), np.nan)
    means = np.zeros(y.shape)
    # Rows without counts keep missing coefficients and means of zero.
    active = np.flatnonzero(y.max(axis=1) >= 1e-10)
    if not len(active):
        return coefficients, means
    y, offset, phi = y[active], offset[active], phi[active]
    beta = _null_start(y, offset, phi, design)
    products = (design[:, :, None] * design[:, None, :]).reshape(len(design), -1)
    top = y.max(axis=1)
    mean = np.exp(offset + beta @ design.T)
    dev = _deviance(y, mean, phi, cubic)
    damping = np.zeros(len(active))
    largest = np.full(len(active), -1.0)
    for iteration in range(250):
        variance = 1 + mean * phi
        score = ((y - mean) / variance) @ design
        information = ((mean / variance) @ products).reshape(-1, p, p)
        largest = np.maximum(largest, np.einsum("nii->ni", information).max(axis=1))
        if iteration == 0:
            damping = np.maximum(largest * 1e-6, 1e-13)
        step = np.empty(beta.shape)
        done = np.zeros(len(y), dtype=bool)
        first = np.zeros(len(y), dtype=bool)
        pending, attempt = np.arange(len(y)), 0
        while len(pending):
            attempt += 1
            i = pending
            lam = damping[i]
            step[i] = _solve_damped(information[i], score[i], lam)
            damping[i] = lam
            new_beta = beta[i] + step[i]
            with np.errstate(over="ignore"):
                new_mean = np.exp(offset[i] + new_beta @ design.T)
            new_dev = _deviance(y[i], new_mean, phi[i], cubic)
            negligible = new_dev / top[i] < 1e-13
            done[i] |= negligible
            better = (new_dev <= dev[i]) | negligible
            j = i[better]
            beta[j], mean[j], dev[j] = new_beta[better], new_mean[better], new_dev[better]
            first[j] = attempt == 1
            worse = i[~better]
            damping[worse] *= 2
            stuck = damping[worse] / largest[worse] > 1e13
            done[worse[stuck]] = True
            pending = worse[~stuck]
        done |= np.sum(score * step, axis=1) < 1e-6
        coefficients[active], means[active] = beta, mean
        if done.all():
            break
        damping[first] /= 10
        go = ~done
        active, y, offset, phi, top = (v[go] for v in (active, y, offset, phi, top))
        beta, mean, dev, damping, largest = (
            v[go] for v in (beta, mean, dev, damping, largest))
    return coefficients, means


def fit(y, offset, dispersion, design, cubic=CUBIC):
    """Fit each row and return its coefficients, on the natural log scale, and means.

    Groups without counts get very negative coefficients and means of zero.
    """
    offset = _offsets(offset, y.shape)
    phi = _dispersions(dispersion, y.shape)
    first, group = _one_way_groups(design)
    if group is None:
        return _fit_levenberg(y, offset, phi, design, cubic)
    levels = np.empty((len(y), design.shape[1]))
    for k in range(design.shape[1]):
        j = group == k
        levels[:, k] = _fit_mean(y[:, j], offset[:, j], phi[:, j])
    levels = np.maximum(levels, -1e8)
    coefficients = np.linalg.solve(design[first], levels.T).T
    return coefficients, np.exp(offset + levels[:, group])


def distance_from_maximum(y, mean, dispersion, design):
    """Return the largest score of each fit in units of its standard error.

    The score is zero at the maximum of the likelihood. A finished fit stays far below 1.
    """
    with np.errstate(over="ignore", invalid="ignore"):  # Means that overflow give NaN.
        variance = 1 + mean * _dispersions(dispersion, y.shape)
        score = np.abs(((y - mean) / variance) @ design)
        information = (mean / variance) @ design**2
        return np.max(score / np.sqrt(np.where(information > 0, information, 1)), axis=1)


def _log_gamma(y, size):
    """Return the log gamma function of ``y + size``, by table for a common size."""
    top = int(y.max(initial=0))
    if size.strides == (0, 0) and top < y.size:
        return special.gammaln(np.arange(top + 1) + size[0, 0])[y.astype(np.intp)]
    return special.gammaln(y + size)


def _log_likelihood(y, mean, phi):
    """Return the log-likelihood of each row. Counts must be whole numbers.

    Means of exactly zero belong to groups without counts and contribute nothing.
    """
    seen = mean > 0
    m = np.where(seen, mean, 1)
    size = 1 / phi if phi.strides != (0, 0) else np.broadcast_to(1 / phi[0, 0], y.shape)
    both = np.log(m + size)
    out = (y * np.log(m) - y * both + size * np.log(size) - size * both
           + _log_gamma(y, size) - special.gammaln(size)
           - _log_gamma(y, np.broadcast_to(1.0, y.shape)))
    return np.where(seen, out, 0).sum(axis=1)


def _half_log_determinant(matrix):
    """Return half the log determinant of each information matrix.

    edgeR replaces the half log of a pivot below 1e-10 by log(1e-10). Pivots that are
    only rounding error of a large diagonal are treated in the same way here.
    """
    a = matrix.copy()
    out = np.zeros(len(a))
    floor = np.maximum(1e-10, 1e-14 * np.einsum("nii->ni", a))
    for k in reversed(range(a.shape[1])):
        pivot = a[:, k, k].copy()
        ok = pivot >= floor[:, k]
        safe = np.where(ok, pivot, 1)
        out += np.where(ok, 0.5 * np.log(safe), np.log(1e-10))
        column = np.where(ok[:, None], a[:, :k, k], 0)
        a[:, :k, :k] -= column[:, :, None] * column[:, None, :] / safe[:, None, None]
    return out


def adjusted_profile_likelihood(y, offset, dispersion, design, cubic=CUBIC):
    """Return the Cox-Reid adjusted log-likelihood of each row, as adjustedProfileLik."""
    phi = _dispersions(dispersion, y.shape)
    mean = fit(y, offset, dispersion, design, cubic)[1]
    value = _log_likelihood(y, mean, phi)
    weight = mean / (1 + phi * mean)
    p = design.shape[1]
    if p == 1:
        # Like edgeR, leave out the constant that depends on the design.
        return value - 0.5 * np.log(weight.sum(axis=1))
    products = (design[:, :, None] * design[:, None, :]).reshape(len(design), -1)
    return value - _half_log_determinant((weight @ products).reshape(-1, p, p))


def add_prior(y, offset, prior):
    """Add a prior count in proportion to each library, and twice that to its size."""
    size = np.exp(_offsets(offset, y.shape))
    added = prior * size / size.mean(axis=1, keepdims=True)
    return y + added, np.log(size + 2 * added)


def common_dispersion(y, offset, design, cubic=CUBIC):
    """Return the dispersion between 0 and 4 shared by all rows, as dispCoxReid.

    All rows with at least five counts are used, without edgeR's subset of 10,000. The
    result is NaN if there are none.
    """
    y = y[y.sum(axis=1) >= _MIN_ROW_SUM]
    if not len(y):
        return np.nan

    def objective(root):
        return -sum(adjusted_profile_likelihood(y[i], offset, root**4, design, cubic).sum()
                    for i in blocks(*y.shape))

    return float(brent_minimum(objective, 0.0, 4**0.25, 1e-5) ** 4)


def genewise_dispersions(y, offset, design, common, cubic=CUBIC):
    """Return a dispersion for each row, as estimateGLMTagwiseDisp with ``prior.df=0``.

    The likelihood is computed at eleven values around the common dispersion, and the peak
    is read from a spline. Rows with fewer than five counts get the common dispersion.
    """
    out = np.full(len(y), common)
    used = np.flatnonzero(y.sum(axis=1) >= _MIN_ROW_SUM)
    for i in blocks(len(used), y.shape[1]):
        counts = y[used[i]]
        grid = np.column_stack([
            adjusted_profile_likelihood(counts, offset, common * 2**value, design, cubic)
            for value in _GRID])
        out[used[i]] = common * 2 ** CubicSpline(_GRID, grid).argmax()
    return out
