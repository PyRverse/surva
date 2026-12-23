"""ComBat batch adjustment adapted from sva 3.60.0 (R/ComBat.R and R/helper.R).

Method: W. Evan Johnson, Cheng Li and Ariel Rabinovic (2007),
https://doi.org/10.1093/biostatistics/kxj037. Original implementation: the sva authors,
Artistic-2.0. Modified native implementation: PyRverse contributors, GPL-3.0-or-later.
"""

import warnings
from dataclasses import dataclass

import numpy as np
from scipy import linalg

from ._labels import _is_missing, _labels, _show, align_batch

_TOLERANCE = 1e-4  # Convergence limit of the reference implementation.
_MAX_ITERATIONS = 100_000  # A guard only; the reference has no limit.
_BLOCK = 2**21  # Largest number of elements in a temporary feature-by-feature block.


@dataclass(frozen=True)
class ComBatFit:
    """Corrected data with the batch estimates and priors behind it.

    ``gamma`` arrays describe the mean and ``delta`` arrays the variance of each batch, as
    batches x features, in units of each feature's pooled standard deviation. ``hat`` is the
    estimate from the feature alone and ``star`` the value that was used. Rows follow
    ``batches`` and columns the features of ``data``; features that were left unchanged have
    NaN. The prior parameters have one value per batch. ``a_prior`` and ``b_prior`` are NaN
    where no parametric variance prior was used. The estimates of a reference batch are
    relative to itself, so its adjustment is always 0 and 1.
    """

    corrected: object
    batches: list
    adjusted: np.ndarray
    mean_only: bool
    gamma_hat: np.ndarray
    delta_hat: np.ndarray
    gamma_star: np.ndarray
    delta_star: np.ndarray
    gamma_bar: np.ndarray
    t2: np.ndarray
    a_prior: np.ndarray
    b_prior: np.ndarray


def _numbers(value, name, hint=""):
    """Return a float array in which every kind of missing value is NaN."""
    try:
        if hasattr(value, "iloc"):
            result = value.to_numpy(dtype=float, na_value=np.nan)
        elif isinstance(value, np.ma.MaskedArray):
            result = value.astype(float).filled(np.nan)
        else:
            result = np.asarray(value, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be numeric{hint}") from exc
    if np.isinf(result).any():
        raise ValueError(f"{name} contains infinite values")
    # R's own NA, as found in binary files, is a NaN that sets off floating-point warnings.
    missing = np.isnan(result)
    return np.where(missing, np.nan, result) if missing.any() else result


def _is_categorical(value):
    """Tell text and pandas categories, whose codes could pass as numbers, from numbers."""
    dtypes = value.dtypes if hasattr(value, "columns") else [getattr(value, "dtype", None)]
    if any(hasattr(dtype, "categories") for dtype in dtypes):
        return True
    try:
        array = np.asarray(value)
    except ValueError:  # Rows of different lengths. The conversion to numbers reports them.
        return False
    return array.dtype.kind in "US" or array.dtype.kind == "O" and any(
        isinstance(item, (str, bytes)) for item in array.flat)


def _categories(values, n, name):
    """Return the sorted labels of ``values`` and the sample positions of each."""
    if isinstance(values, (str, bytes)) or getattr(values, "ndim", 1) != 1:
        raise ValueError(f"{name} must be one-dimensional, with one label per sample")
    try:
        labels = values.tolist() if hasattr(values, "tolist") else list(values)
        distinct = set(labels)
    except TypeError as exc:
        raise ValueError(f"{name} must be one-dimensional, with one label per sample") from exc
    if len(labels) != n:
        raise ValueError(f"{name} must have one label per sample ({n}), not {len(labels)}")
    missing = [i for i, label in enumerate(labels) if _is_missing(label)]
    if missing:
        raise ValueError(f"{name} has missing labels at positions {_show(missing)}")
    if len({isinstance(label, str) for label in distinct}) > 1:
        raise ValueError(
            f"{name} mixes text and other labels, so 1 and '1' would be two labels")
    try:
        levels = sorted(distinct)
    except TypeError:
        levels = list(dict.fromkeys(labels))
    positions = {level: [] for level in levels}
    for i, label in enumerate(labels):
        positions[label].append(i)
    return levels, [np.array(positions[level]) for level in levels]


def _covariates(model, samples):
    """Return the covariates of ``model`` in a basis that is orthonormal within batches.

    The first array holds the covariates and the second the same without batch means.
    Constant columns of ones are dropped, as in the reference.
    """
    n = sum(len(index) for index in samples)
    if model is None:
        return np.empty((n, 0)), np.empty((n, 0))
    hint = "; turn categories into 0/1 columns first, leaving out one category"
    if _is_categorical(model):  # Text such as "1" and "2" would otherwise be read as numbers.
        raise ValueError(f"model must be numeric{hint}")
    values = _numbers(model, "model", hint)
    names = _labels(model, "columns")
    if values.ndim == 1:
        values = values[:, None]
    if values.ndim != 2 or len(values) != n:
        raise ValueError(f"model must have one row per sample ({n})")
    if np.isnan(values).any():
        raise ValueError(f"model has missing values at sample positions "
                         f"{_show(np.flatnonzero(np.isnan(values).any(axis=1)).tolist())}")
    names = list(range(values.shape[1])) if names is None else names
    kept = np.flatnonzero(~np.all(values == 1, axis=0))
    values, names = values[:, kept], [names[i] for i in kept]

    within = values.copy()
    for index in samples:
        within[index] -= within[index].mean(axis=0)
    redundant = _redundant(within, values)
    if redundant:
        shown = _show([names[i] for i in redundant])
        if len(names) == 1:
            problem = "the covariate is confounded with batch; remove it"
        elif _redundant(values, values):
            problem = "the covariates are confounded with each other; remove one or more"
        else:
            problem = "at least one covariate is confounded with batch; remove it"
        raise ValueError(f"{problem} (model columns that add nothing new: {shown})")
    q, r = linalg.qr(within, mode="economic")
    centered = values - values.mean(axis=0)
    return linalg.solve_triangular(r, centered.T, trans="T").T, q


def _redundant(columns, original):
    """Find columns explained by earlier ones, with the relative limit 1e-7 of R's qr."""
    basis, redundant = np.empty((len(columns), 0)), []
    for i, column in enumerate(columns.T):
        rest = column - basis @ (basis.T @ column)
        rest -= basis @ (basis.T @ rest)
        size = linalg.norm(rest)
        if size <= 1e-7 * linalg.norm(original[:, i]):
            redundant.append(i)
        else:
            basis = np.column_stack((basis, rest / size))
    return redundant


@np.errstate(over="ignore", invalid="ignore")  # The caller checks for overflow.
def _moments(values, missing):
    """Return the count, mean and centred sum of squares of each row."""
    if not missing:
        mean = values.mean(axis=1)
        count = np.full(len(values), values.shape[1])
        return count, mean, np.sum((values - mean[:, None]) ** 2, axis=1)
    seen = ~np.isnan(values)
    count = seen.sum(axis=1)
    mean = np.where(seen, values, 0).sum(axis=1) / count
    return count, mean, np.sum(np.where(seen, values - mean[:, None], 0) ** 2, axis=1)


def _coefficients(data, rows, samples, q, missing, name):
    """Least-squares covariate effects per feature, given the batches."""
    effects = np.zeros((len(rows), q.shape[1]))
    if not q.shape[1]:
        return effects
    # With missing values the cross-products of q differ between features.
    cross = np.zeros((len(rows), q.shape[1], q.shape[1])) if missing else None
    for index in samples:
        values, part = data[np.ix_(rows, index)], q[index]
        count, mean, _ = _moments(values, missing)
        values -= mean[:, None]
        if missing:
            seen = ~np.isnan(values)
            values[~seen] = 0
            total = seen @ part
            products = (part[:, :, None] * part[:, None, :]).reshape(len(index), -1)
            cross += (seen @ products).reshape(cross.shape)
            cross -= total[:, :, None] * total[:, None, :] / count[:, None, None]
        effects += values @ part
    if not missing:
        return effects
    lost = np.linalg.eigvalsh(cross)[:, 0] < 1e-10
    if lost.any():
        raise ValueError(
            f"missing values leave a covariate confounded with batch in {name(rows[lost])}; "
            "remove these features or the covariate"
        )
    return np.linalg.solve(cross, effects[:, :, None])[:, :, 0]


def _parametric(count, total, gamma_hat, delta_hat, gamma_bar, t2, a, b, delta_bar):
    """Iterate the posterior mean and variance of one batch.

    ``total`` is the sum of squares around ``gamma_hat``. All features take the same number
    of steps. The change is divided by the signed old value, so a negative ``gamma`` never
    delays convergence. This is what R does, and the result depends on it.
    """
    gamma, delta = gamma_hat, delta_hat
    for _ in range(_MAX_ITERATIONS):
        new_gamma = (t2 * count * gamma_hat + delta * gamma_bar) / (t2 * count + delta)
        squares = total + count * (gamma_hat - new_gamma) ** 2
        if np.isfinite(a):
            new_delta = (squares / 2 + b) / (count / 2 + a - 1)
        else:  # Equal variances in every feature: the prior is a single point.
            new_delta = np.full(len(delta), delta_bar)
        change = 0.0
        for new, old in ((new_gamma, gamma), (new_delta, delta)):
            step = np.abs(new - old)
            change = max(change, np.max(np.divide(step, old, out=np.zeros_like(step),
                                                  where=step != 0)))
        gamma, delta = new_gamma, new_delta
        if not change > _TOLERANCE:
            return gamma, delta
    raise RuntimeError("the parametric adjustment did not converge")


def _nonparametric(count, total, gamma_hat, delta_hat):
    """Average the estimates of all other features, weighted by their likelihood.

    Works on blocks of features to bound memory, and with logarithms because the likelihood
    itself underflows for large batches, and in small ones for a feature whose batch effect or
    variance is far from that of all others. The reference returns NaN there.
    """
    m = len(gamma_hat)
    gamma, delta = np.empty(m), np.empty(m)
    size = max(1, _BLOCK // m)
    log_delta = np.log(delta_hat)
    for start in range(0, m, size):
        rows = np.arange(start, min(m, start + size))
        weight = gamma_hat[rows, None] - gamma_hat
        weight *= weight
        weight *= count[rows, None]
        weight += total[rows, None]
        weight /= delta_hat
        weight += count[rows, None] * log_delta
        weight *= -0.5
        weight[:, delta_hat == 0] = -np.inf  # R gives these features no weight.
        weight[np.arange(len(rows)), rows] = -np.inf
        weight -= weight.max(axis=1, keepdims=True)
        np.exp(weight, out=weight)
        scale = weight.sum(axis=1)
        gamma[rows] = weight @ gamma_hat / scale
        delta[rows] = weight @ delta_hat / scale
    return gamma, delta


def combat(data, batch, model=None, *, par_prior=True, mean_only=False, ref_batch=None,
           return_fit=False):
    """Remove known batch effects with the empirical Bayes method ComBat.

    ``data`` is features x samples on a log-like scale, already normalised; it is not meant
    for counts. NaN marks missing values. ``batch`` has one label per sample. ``model`` holds
    numeric covariates whose effects should be kept, one row per sample; an intercept is
    optional. Include known biology here if it is spread unevenly over the batches.

    Batch means and variances are shrunk towards a common prior: a parametric one, or with
    ``par_prior=False`` an average over all other features, which takes much longer.
    ``mean_only=True`` leaves the variances alone. This also happens, with a warning, if a
    batch has a single sample. The samples of ``ref_batch`` are returned unchanged and the
    others are moved to them.

    Features that are constant within any complete batch of two or more samples are returned
    unchanged, with a warning. A feature needs two values in every batch, or one with
    ``mean_only=True``; the reference batch always needs two.

    Returns the corrected matrix, or a :class:`ComBatFit` with ``return_fit=True``. A
    DataFrame gives a DataFrame with the same labels, and anything else an array. If ``data``
    is a DataFrame, a ``batch`` Series and a ``model`` DataFrame are matched to its columns by
    name; see :func:`sva`.

    Do not treat corrected values as raw data in later tests. Groups that are spread
    unevenly over the batches can then look more different than they are.
    """
    for value, name in ((par_prior, "par_prior"), (mean_only, "mean_only")):
        if not isinstance(value, (bool, np.bool_)):
            raise ValueError(f"{name} must be True or False")
    if getattr(batch, "ndim", 1) == 1:
        batch, model = align_batch(data, batch, model)
    values = _numbers(data, "data")
    if values.ndim != 2 or min(values.shape) < 1:
        raise ValueError("data must be a nonempty two-dimensional matrix")
    levels, samples = _categories(batch, values.shape[1], "batch")
    if len(levels) < 2:
        raise ValueError("combat needs at least two batches")
    sizes = np.array([len(index) for index in samples])
    ref = None
    if ref_batch is not None:
        if _is_missing(ref_batch) or ref_batch not in levels:
            raise ValueError(f"ref_batch {ref_batch!r} is not a batch; found {_show(levels)}")
        ref = levels.index(ref_batch)
        if sizes[ref] == 1:
            raise ValueError("the reference batch has one sample, so its variance is unknown")
    basis, within = _covariates(model, samples)
    if values.shape[1] <= len(levels) + basis.shape[1]:
        raise ValueError("batches and covariates leave no residual degrees of freedom")
    single = [level for level, size in zip(levels, sizes, strict=True) if size == 1]
    if single and not mean_only:
        warnings.warn(
            f"only batch means are adjusted, as with mean_only=True, because these batches have "
            f"one sample: {_show(single)}", UserWarning, stacklevel=2)
        mean_only = True

    feature_names = _labels(data, "index")

    def name(rows):
        rows = rows.tolist()
        shown = _show(rows if feature_names is None else [feature_names[i] for i in rows])
        return f"{len(rows)} feature{'s' if len(rows) > 1 else ''} ({shown})"

    # A batch with missing values never counts as constant here, as in the reference.
    constant = np.zeros(len(values), dtype=bool)
    for index in samples:
        if len(index) > 1:
            part = values[:, index]
            constant |= part.max(axis=1) == part.min(axis=1)
    rows = np.flatnonzero(~constant)
    if len(rows) < 2:
        raise ValueError(
            "combat needs at least two features that are not constant within a batch")
    # Missing values in unchanged features do not count: they decide the variance divisor.
    missing = bool(np.isnan(values).any(axis=1)[rows].any())
    if missing:
        for k, index in enumerate(samples):
            needed = 2 if k == ref or not mean_only else 1
            few = np.sum(~np.isnan(values[np.ix_(rows, index)]), axis=1) < needed
            if few.any():
                hint = "" if mean_only or k == ref else ", or use mean_only=True if one is enough"
                raise ValueError(
                    f"{name(rows[few])} with fewer than {needed} values in batch {levels[k]!r}; "
                    f"remove them{hint}")

    effects = _coefficients(values, rows, samples, within, missing, name)
    shape = (len(levels), len(rows))
    count, mean, squares = np.empty(shape), np.empty(shape), np.empty(shape)
    for k, index in enumerate(samples):
        residual = values[np.ix_(rows, index)]
        residual -= effects @ basis[index].T
        count[k], mean[k], squares[k] = _moments(residual, missing)
    if not np.isfinite(squares.sum(axis=0)).all():
        raise ValueError("data has values too large to compute variances; ComBat expects values "
                         "on a log-like scale")
    if ref is None:
        grand_mean = sizes / sizes.sum() @ mean
        variance, divisor = squares.sum(axis=0), count.sum(axis=0)
    else:
        grand_mean = mean[ref]
        variance, divisor = squares[ref], count[ref]
    # The reference divides by n, but by n - 1 as soon as any adjusted feature has a gap.
    variance = variance / (divisor - missing)
    largest = np.maximum(np.abs(np.fmax.reduce(values, axis=1)),
                         np.abs(np.fmin.reduce(values, axis=1)))[rows]
    exact = variance <= (1e-13 * largest) ** 2
    if exact.any():
        where = "" if ref is None else " in the reference batch"
        raise ValueError(f"batch and covariates explain {name(rows[exact])} completely{where}, "
                         "so no variance is left; remove them")
    scale = np.sqrt(variance)

    gamma_hat = (mean - grand_mean) / scale
    squares /= variance
    delta_hat = np.ones(shape) if mean_only else squares / (count - 1)
    gamma_bar, t2 = gamma_hat.mean(axis=1), gamma_hat.var(axis=1, ddof=1)
    a_prior, b_prior = np.full(len(levels), np.nan), np.full(len(levels), np.nan)
    gamma_star, delta_star = np.zeros(shape), np.ones(shape)
    corrected = np.array(values)
    for k, index in enumerate(samples):
        if k == ref:
            continue
        with np.errstate(divide="ignore", invalid="ignore"):
            if not par_prior:
                gamma_star[k], delta_star[k] = _nonparametric(
                    count[k], squares[k], gamma_hat[k], delta_hat[k])
            elif mean_only:
                gamma_star[k] = (t2[k] * gamma_hat[k] + gamma_bar[k]) / (t2[k] + 1)
            else:
                m, v = delta_hat[k].mean(), delta_hat[k].var(ddof=1)
                a_prior[k], b_prior[k] = 2 + m**2 / v, m + m**3 / v
                gamma_star[k], delta_star[k] = _parametric(
                    count[k], squares[k], gamma_hat[k], delta_hat[k], gamma_bar[k], t2[k],
                    a_prior[k], b_prior[k], m)
        if not (np.isfinite(gamma_star[k]).all() and np.all(delta_star[k] > 0)):
            raise ValueError(f"no adjustment could be computed for batch {levels[k]!r}")
        center = effects @ basis[index].T
        center += grand_mean[:, None]
        part = values[np.ix_(rows, index)]
        part -= center
        part -= (gamma_star[k] * scale)[:, None]
        part /= np.sqrt(delta_star[k])[:, None]
        part += center
        corrected[np.ix_(rows, index)] = part

    if constant.any():
        warnings.warn(
            f"{name(np.flatnonzero(constant))} constant within a batch: returned unchanged",
            UserWarning, stacklevel=2)
    if feature_names is not None and hasattr(data, "columns"):
        corrected = type(data)(corrected, index=data.index, columns=data.columns)
    if not return_fit:
        return corrected

    def spread(estimates):
        full = np.full((len(levels), len(values)), np.nan)
        full[:, rows] = estimates
        return full

    return ComBatFit(corrected, levels, ~constant, bool(mean_only), spread(gamma_hat),
                     spread(delta_hat), spread(gamma_star), spread(delta_star), gamma_bar, t2,
                     a_prior, b_prior)
