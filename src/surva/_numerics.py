"""Numerical helpers for the sva local-FDR estimator.

Adapted from sva 3.60.0 (Artistic-2.0) and R 4.6.1 stats (GPL-2.0-or-later).
See NOTICE.md and docs/provenance.md. Surva changes are GPL-3.0-or-later.
"""

from functools import lru_cache

import numpy as np
from scipy import linalg, optimize, special, stats
from scipy.interpolate import BSpline


def _density(x):
    """R 4.6.1 density defaults: Gaussian, nrd0, adjust=1.5, 512 grid points."""
    n = 512
    sd = np.std(x, ddof=1)
    iqr = np.subtract(*np.quantile(x, [0.75, 0.25])) / 1.34
    scale = min(sd, iqr)
    if scale == 0:
        scale = sd or abs(x[0]) or 1.0
    bandwidth = 1.5 * 0.9 * scale * len(x) ** -0.2
    start, end = x.min() - 3 * bandwidth, x.max() + 3 * bandwidth
    lo, hi = start - 4 * bandwidth, end + 4 * bandwidth
    delta = (hi - lo) / (n - 1)
    positions = (x - lo) / delta
    left = positions.astype(int)
    fractions = positions - left
    mass = np.zeros(2 * n)
    np.add.at(mass, left, (1 - fractions) / len(x))
    np.add.at(mass, left + 1, fractions / len(x))
    offsets = np.arange(2 * n, dtype=float) * delta
    offsets[n + 1 :] = -offsets[n - 1 : 0 : -1]
    kernel = stats.norm.pdf(offsets, scale=bandwidth)
    estimated = np.fft.ifft(np.fft.fft(mass) * np.conj(np.fft.fft(kernel))).real[:n]
    estimated = np.maximum(estimated, 0)
    grid = np.linspace(start, end, n)
    return grid, np.interp(grid, np.linspace(lo, hi, n), estimated)


@lru_cache(maxsize=1)
def _spline_setup():
    """Reduced cubic spline basis and second-derivative penalty on [0, 1]."""
    n = 512
    nknots = int(2 ** (np.log2(100) + (np.log2(140) - np.log2(100)) * (n - 200) / 600))
    x = np.linspace(0, 1, n)
    # R uses truncated numeric indices from seq(1, nx, length.out=nknots).
    knot_points = x[np.linspace(0, n - 1, nknots).astype(int)]
    knots = np.r_[np.zeros(3), knot_points, np.ones(3)]
    basis = BSpline.design_matrix(x, knots, 3).toarray()
    n_basis = basis.shape[1]
    # Second derivatives are linear between knots. R integrates the product of two such
    # lines, but writes 0.3330 for 1/3 (sgram.f). This changes the smoothing slightly, so
    # the same constant is used here.
    width = np.diff(knot_points)[:, None]
    at_knots = BSpline(knots, np.eye(n_basis), 3).derivative(2)(knot_points)
    start, change = at_knots[:-1], np.diff(at_knots, axis=0)
    cross = start.T @ (width * change)
    penalty = (start.T @ (width * start) + (cross + cross.T) / 2
               + 0.3330 * change.T @ (width * change))
    gram = basis.T @ basis
    # Diagonalize once to make the scalar GCV optimization inexpensive.
    values, vectors = linalg.eigh(penalty, gram)
    values = np.maximum(values, 0)
    # The penalty null space is the two-dimensional space of linear functions.
    values[:2] = 0
    design = basis @ vectors
    # The traces leave out two terms at the start and three at the end, as sbart.c does.
    ratio = np.trace(gram[2:-3, 2:-3]) / np.trace(penalty[2:-3, 2:-3])
    return knots, design, values, vectors, ratio


def _smooth_density(grid, density, points):
    """Cubic penalized least-squares density fit, smoothing chosen by GCV."""
    knots, design, values, vectors, ratio = _spline_setup()
    projected = design.T @ density
    residual = density - design @ projected
    residual_ss = residual @ residual
    n = len(density)

    def score(spar):
        lam = ratio * 256 ** (3 * spar - 1)
        shrink = 1 / (1 + lam * values)
        rss = residual_ss + np.sum(((1 - shrink) * projected) ** 2)
        return n * rss / (n - np.sum(shrink)) ** 2

    optimum = optimize.minimize_scalar(
        score, method="bounded", bounds=(-1.5, 1.5), options={"xatol": 1e-4}
    )
    lam = ratio * 256 ** (3 * optimum.x - 1)
    coefficients = vectors @ (projected / (1 + lam * values))
    scaled = (points - grid[0]) / (grid[-1] - grid[0])
    return BSpline(knots, coefficients, 3)(scaled)


def local_fdr(pvalues):
    """Probit density/spline estimator matching sva::edge.lfdr defaults.

    This private helper requires finite probabilities and at least two rows.
    Ties reproduce R's average-rank indexing, including truncation to integers.

    The smoothing spline can swing below zero next to a sharp peak of the density, for
    example if most p-values are tiny. R then divides by the negative density. Its next step,
    which makes the values nondecreasing in p, replaces the negative ratio by the value of the
    next smaller p-value, and so does this function. That fails if the density is negative at
    the smallest p-values, where R returns a negative local FDR and thus a weight above 1.
    There the density before smoothing is used instead.
    """
    pvalues = np.asarray(pvalues, dtype=float)
    if len(pvalues) < 2 or not np.isfinite(pvalues).all():
        raise ValueError("local FDR needs at least two finite feature p-values")
    pi0 = min(np.mean(pvalues >= 0.8) / 0.2, 1.0)
    p = np.clip(pvalues, 1e-8, 1 - 1e-8)
    x = special.ndtri(p)
    grid, density = _density(x)
    fitted = _smooth_density(grid, density, x)
    order = np.argsort(p, kind="stable")
    positive = np.logical_or.accumulate(fitted[order] > 0)
    first = order[~positive]  # No smaller p-value has a usable density.
    direct = np.interp(x[first], grid, density)
    if not np.isfinite(fitted).all() or np.any(direct <= 0):
        raise ValueError("the density of the p-values could not be estimated, so there is no "
                         "local FDR; look for extreme or repeated values in the data")
    fitted[first] = direct
    lfdr = np.zeros(len(p))
    np.divide(pi0 * stats.norm.pdf(x), fitted, out=lfdr, where=fitted > 0)
    lfdr = np.minimum(lfdr, 1)
    ordered = np.maximum.accumulate(lfdr[order])
    ranks = stats.rankdata(p, method="average").astype(int) - 1
    return ordered[ranks]

