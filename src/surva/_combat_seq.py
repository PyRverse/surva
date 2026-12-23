"""ComBat-seq batch adjustment of counts adapted from sva 3.60.0 (R/ComBat_seq.R, R/helper_seq.R).

Method: Yuqing Zhang, Giovanni Parmigiani and W. Evan Johnson (2020),
https://doi.org/10.1093/nargab/lqaa078. Original implementation: the sva authors, Artistic-2.0.
Modified native implementation: PyRverse contributors, GPL-3.0-or-later. The model fits in
``_edger`` are adapted from edgeR. Counts are mapped with the rules of qnbinom in R 4.6.1
(GPL >= 2).
"""

import warnings
from dataclasses import dataclass

import numpy as np
from scipy import special

from ._combat import _categories, _is_categorical, _numbers, _redundant
from ._edger import nb
from ._labels import _labels, _match, _order, _show

_PRIOR = 1e-4  # Prior count of the reference implementation.
_BLOCK = 2**21  # Largest number of elements in a temporary gene-by-gene block.
_LARGEST = 2.0**53  # Larger whole numbers are not exact in double precision.
_SUSPICIOUS = 100  # Warn if a corrected count is this many times the largest count of its gene.
_UNFINISHED = 1  # Warn if a fit ends this far from the maximum, in standard errors of the score.


@dataclass(frozen=True)
class ComBatSeqFit:
    """Corrected counts with the estimates behind them.

    ``gamma`` arrays hold the effect of each batch on the natural log scale and ``dispersion``
    arrays the negative-binomial dispersion, as batches x genes. ``gamma_star`` and
    ``dispersion_star`` are the values after shrinkage, and equal to the others without it.
    The corrected counts follow a dispersion that is the mean of ``dispersion_star`` over
    batches. Rows follow ``batches`` and columns the genes of ``counts``; genes that were left
    unchanged have NaN, and are False in ``adjusted``. ``common_dispersion`` has one value per
    batch.
    """

    corrected: object
    batches: list
    adjusted: np.ndarray
    common_dispersion: np.ndarray
    dispersion: np.ndarray
    dispersion_star: np.ndarray
    gamma_hat: np.ndarray
    gamma_star: np.ndarray


def _align(counts, batch, group, covariates):
    """Return the sample tables in the sample order of ``counts``, as ``_labels.align``."""
    names, tables = ("batch", "group", "covariates"), [batch, group, covariates]
    samples = _labels(counts, "columns")
    if samples is not None:
        return [_match(table, samples, name, "counts", "sample")
                for name, table in zip(names, tables, strict=True)]
    # Unlabelled counts cannot say which of two orders is right, so do not choose one.
    labelled = [(name, labels) for name, table in zip(names, tables, strict=True)
                if (labels := _labels(table, "index")) is not None]
    for name, labels in labelled[1:]:
        if _order(labels, labelled[0][1], name, labelled[0][0], "sample") is not None:
            raise ValueError(f"{labelled[0][0]} and {name} list the same samples in a different "
                             "order, and counts has no sample labels to decide which is right")
    return tables


def _checked_counts(counts):
    values = _numbers(counts, "counts")
    if values.ndim != 2 or min(values.shape) < 1:
        raise ValueError("counts must be a nonempty two-dimensional matrix")
    if np.isnan(values).any():
        raise ValueError("counts contains missing values; remove those genes or samples")
    if values.min() < 0:
        raise ValueError("counts contains negative values; combat_seq needs raw counts")
    if (values != np.rint(values)).any():
        raise ValueError("counts must be whole numbers; round estimated counts first, and use "
                         "combat for normalised values on a log scale")
    if values.max() >= _LARGEST:
        raise ValueError("counts contains values that are too large to be exact")
    return values


def _indicators(values, n, name):
    """Turn categories into 0/1 columns without the first category, as R does with factors."""
    levels, samples = _categories(values, n, name)
    order = getattr(getattr(values, "dtype", None), "categories", None)
    if order is not None:
        position = {level: i for i, level in enumerate(order.tolist())}
        samples = [samples[i] for i in sorted(
            range(len(levels)), key=lambda i: position[levels[i]])]
        levels = sorted(levels, key=position.get)
    columns = np.zeros((n, len(levels)))
    for k, index in enumerate(samples):
        columns[index, k] = 1
    return columns[:, 1:], [f"{name} {level!r}" for level in levels[1:]]


def _covariate_columns(covariates, n):
    """Return numeric covariates and expanded categories, without constant columns of ones."""
    if covariates is None:
        return np.empty((n, 0)), []
    if hasattr(covariates, "iloc"):
        table = covariates if hasattr(covariates, "columns") else covariates.to_frame()
        if len(table) != n:
            raise ValueError(f"covariates must have one row per sample ({n})")
        parts, names = [np.empty((n, 0))], []
        for j, label in enumerate(table.columns.tolist()):
            column = table.iloc[:, j]
            if _is_categorical(column):
                columns, labels = _indicators(column, n, f"covariate {label!r}")
            else:
                columns, labels = _numbers(column, "covariates")[:, None], [repr(label)]
            parts.append(columns)
            names += labels
        values = np.hstack(parts)
    else:
        if _is_categorical(covariates):
            raise ValueError("an array of covariates must be numeric; put text and other "
                             "categories in a DataFrame, or turn them into 0/1 columns")
        values = _numbers(covariates, "covariates")
        if values.ndim == 1:
            values = values[:, None]
        if values.ndim != 2 or len(values) != n:
            raise ValueError(f"covariates must have one row per sample ({n})")
        names = [str(j) for j in range(values.shape[1])]
    if np.isnan(values).any():
        raise ValueError(f"covariates has missing values at sample positions "
                         f"{_show(np.flatnonzero(np.isnan(values).any(axis=1)).tolist())}")
    kept = np.flatnonzero(~np.all(values == 1, axis=0))
    constant = [names[j] for j in kept if np.ptp(values[:, j]) == 0]
    if constant:
        raise ValueError(f"covariates that are the same in all samples: {', '.join(constant)}")
    return values[:, kept], [names[j] for j in kept]


def _standardized(covariates):
    """Centre and scale numeric covariates. Columns of 0 and 1 are categories and stay."""
    out = covariates.copy()
    numeric = ~np.isin(covariates, (0, 1)).all(axis=0)
    out[:, numeric] -= out[:, numeric].mean(axis=0)
    out[:, numeric] /= out[:, numeric].std(axis=0, ddof=1)
    return out


def _check_confounding(batches, group, covariates, names):
    """Raise an error unless batch, group and covariate effects can be told apart."""
    if _redundant(both := np.hstack([batches, group]), both):
        raise ValueError("group is confounded with batch, so no method can tell their effects "
                         "apart")
    design = np.hstack([both, covariates])
    if redundant := _redundant(design, design):
        shown = ", ".join(names[j - both.shape[1]] for j in redundant)
        wanted = np.hstack([group, covariates])
        if _redundant(wanted, wanted):
            problem = "the covariates are confounded with each other or with group"
        else:
            problem = "at least one covariate is confounded with batch"
        raise ValueError(f"{problem}; remove one or more (columns that add nothing new: {shown})")


def _batch_dispersions(y, offset, model, level, cubic=nb.CUBIC):
    """Return the common and the gene-wise dispersions of one batch.

    If the batch is too small for ``model``, or cannot separate its effects, every gene gets
    a common dispersion that ignores the model.
    """
    n, p = model.shape
    simple = n <= p or bool(_redundant(model, model))
    if simple:
        model = np.ones((n, 1))
    else:
        values = np.linalg.eigvalsh(model.T @ model)
        if values[0] <= 1e-13 * values[-1]:
            raise ValueError(f"the covariates cannot be told apart numerically in batch {level!r}, "
                             "because their scales are too different or they hardly vary there; "
                             "use standardize=True, or remove a covariate")
    common = nb.common_dispersion(y, offset, model, cubic)
    if np.isnan(common):
        raise ValueError(f"no gene has five or more counts in batch {level!r}, so its dispersion "
                         "cannot be estimated")
    if simple:
        return common, np.full(len(y), common)
    return common, nb.genewise_dispersions(y, offset, model, common, cubic)


def _log_probability(x, mean, size):
    """Return the log probability of counts, also for very large ``size``."""
    return (special.xlogy(x, mean) - (x + size) * np.log1p(mean / size)
            + _log_rising(x, size) - special.gammaln(x + 1))


def _log_rising(x, size):
    """Return log(gamma(x + size) / gamma(size) / size**x) without cancellation."""
    large = size > 1e3
    near = np.where(large, 1, size)
    far = np.where(large, size, 1e3)
    return np.where(
        large,
        (x + far - 0.5) * np.log1p(x / far) - x + 1 / (12 * (x + far)) - 1 / (12 * far),
        special.gammaln(x + near) - special.gammaln(near) - x * np.log(near))


def _shrink(y, mean, dispersion, gamma):
    """Average the estimates of all other genes, weighted by their likelihood in one batch.

    A gene keeps its own estimates if all likelihoods are zero, as in R. They are products over
    samples, so this can happen with about a hundred samples or more in a batch.
    """
    m, size = len(y), 1 / dispersion
    values, code = np.unique(y, return_inverse=True)
    code = code.reshape(y.shape)
    constant = special.gammaln(y + 1).sum(axis=1)
    total, gamma_sum, dispersion_sum = np.zeros((3, m))
    step = max(1, _BLOCK // m)
    for start in range(0, m, step):
        j = slice(start, start + step)
        means, sizes = mean[j], size[j, None]
        empty = means == 0  # A group without counts: only zeros are possible.
        ratio = np.log1p(means / sizes)
        weight = y @ (np.log(np.where(empty, 1, means)) - ratio).T
        weight -= (sizes * ratio).sum(axis=1)
        weight -= constant[:, None]
        # The rest depends on count and dispersion only, so compute it once per count.
        table = _log_rising(values[:, None], size[:1] if np.ptp(size) == 0 else size[j])
        for column in code.T:
            weight += table[column]
        if empty.any():
            weight[(y > 0).astype(float) @ empty.T > 0] = -np.inf
        np.exp(weight, out=weight)
        own = np.arange(m)[j]
        weight[own, own - start] = 0
        total += weight.sum(axis=1)
        gamma_sum += (weight * gamma[j]).sum(axis=1)
        dispersion_sum += (weight * dispersion[j]).sum(axis=1)
    return _averages(total, gamma_sum, dispersion_sum, gamma, dispersion)


def _shrink_subset(y, mean, dispersion, gamma, subset, rng):
    """As :func:`_shrink`, with ``subset`` other genes drawn at random for each gene."""
    m = len(y)
    total, gamma_sum, dispersion_sum = np.zeros((3, m))
    for i in range(m):
        j = rng.choice(m - 1, subset, replace=False, shuffle=False)
        j += j >= i
        weight = np.exp(_log_probability(y[i], mean[j], 1 / dispersion[j, None]).sum(axis=1))
        total[i] = weight.sum()
        gamma_sum[i] = (weight * gamma[j]).sum()
        dispersion_sum[i] = (weight * dispersion[j]).sum()
    return _averages(total, gamma_sum, dispersion_sum, gamma, dispersion)


def _averages(total, gamma_sum, dispersion_sum, gamma, dispersion):
    found = total > 0
    scale = np.where(found, total, 1)
    return (np.where(found, gamma_sum / scale, gamma),
            np.where(found, dispersion_sum / scale, dispersion))


def _cumulative(x, mean, size):
    """Return the probability of ``x`` or fewer counts."""
    # The two probabilities add up to one. Pass the smaller one, to keep its digits.
    q, p = mean / (size + mean), size / (size + mean)
    out, upper = np.empty(len(x)), q < p
    out[upper] = special.betaincc(x[upper] + 1, size[upper], q[upper])
    upper = ~upper
    out[upper] = special.betainc(size[upper], x[upper] + 1, p[upper])
    return out


def _quantile(probability, mean, size):
    """Return the smallest count with at least this cumulative probability, as qnbinom.

    Like R, start from a Cornish-Fisher approximation and allow for rounding with a factor of
    1 - 8 eps. Here the count is then found by Newton steps inside a bracket. The result is
    infinite if the count would not be an exact whole number in double precision.
    """
    result = np.where(np.isfinite(mean), 0, np.inf)
    active = np.flatnonzero((probability > 0) & np.isfinite(mean))
    p, mean, size = probability[active], mean[active], size[active]
    with np.errstate(over="ignore"):
        sigma = np.sqrt(mean * (1 + mean / size))
    z = special.ndtri(p)
    with np.errstate(over="ignore", invalid="ignore"):
        x = np.rint(mean + sigma * z + (1 + 2 * mean / size) * (z * z - 1) / 6)
    x = np.clip(np.where(np.isnan(x), _LARGEST, x), 0, _LARGEST)
    p = p * (1 - 8 * np.finfo(float).eps)
    low, high = np.full(len(p), -1.0), np.full(len(p), np.inf)
    for iteration in range(2000):
        if not len(active):
            return result
        value = _cumulative(x, mean, size)
        enough = value >= p
        high = np.where(enough, x, high)
        low = np.where(enough, low, x)
        with np.errstate(divide="ignore", over="ignore"):
            step = np.abs(value - p) / np.exp(_log_probability(x, mean, size))
        step = np.clip(step, 1, 4 * sigma + 1)
        x = np.where(enough, x - np.floor(step), x + np.ceil(step))
        bounded = np.isfinite(high)
        middle = np.floor((low + np.where(bounded, high, 0)) / 2)
        # Newton steps can be poor far from the target, so take the middle now and then.
        x = np.where(bounded & ((x <= low) | (x >= high) | (iteration % 4 == 3)), middle, x)
        x = np.minimum(x, _LARGEST)
        more = (high - low > 1) & (low < _LARGEST)
        if not more.all():
            result[active[~more]] = high[~more]
            active, p, mean, size, sigma, x, low, high = (
                v[more] for v in (active, p, mean, size, sigma, x, low, high))
    raise RuntimeError("no corrected count could be found")


def _match_quantiles(y, mean, dispersion, new_mean, new_dispersion):
    """Move counts to the same quantile of the batch-free distribution.

    As in R, counts of 0 and 1 are kept, and so are counts in the upper 0.01% of their
    distribution. ``dispersion`` arrays have one value per gene. Counts that are too large to
    be exact are infinite.
    """
    out = y.copy()
    row, column = np.nonzero(y > 1)
    counts = y[row, column] - 1
    probability = _cumulative(counts, mean[row, column], 1 / dispersion[row])
    kept = ~(np.abs(probability - 1) < 1e-4)
    row, column = row[kept], column[kept]
    out[row, column] = 1 + _quantile(
        probability[kept], new_mean[row, column], 1 / new_dispersion[row])
    return out


def _warn_genes(counts, rows, message, advice):
    """Warn about some genes, by label if ``counts`` has labels and by position otherwise."""
    if not len(rows):
        return
    labels = _labels(counts, "index")
    shown = _show(rows.tolist() if labels is None else [labels[i] for i in rows])
    where = "row positions " if labels is None else ""
    warnings.warn(f"{len(rows)} gene{'s' if len(rows) > 1 else ''} {message} ({where}{shown}). "
                  f"{advice}", UserWarning, stacklevel=3)


def combat_seq(counts, batch, group=None, covariates=None, *, standardize=True, full_mod=True,
               shrink=False, shrink_disp=False, gene_subset_n=None, seed=0, edger_4_10_7=False,
               return_fit=False):
    """Remove known batch effects from raw counts with ComBat-seq.

    ``counts`` is genes x samples and holds whole numbers that were not normalised. ``batch``
    has one label per sample, and every batch needs two samples or more. ``group`` is the
    biological condition of interest. Its values are categories, also if they are numbers.
    ``covariates`` holds other effects to keep, one row per sample: numeric columns, or a
    DataFrame in which text and categories are expanded as R does with factors.
    ``full_mod=False`` ignores ``group``.

    Numeric covariates are centred and scaled, except for columns of 0 and 1. R does not do
    this, and can then return absurd counts for a covariate that is far from zero, such as
    height or a calendar year. ``standardize=False`` uses the values as they are, as R does.

    A negative-binomial model is fitted to each gene, with a dispersion for each batch, and
    every count is moved to the same quantile of the distribution without the batch effect. The
    result is again whole numbers. Genes with only zeros in a batch are returned unchanged, and
    so are genes for which a corrected count would be too large to be a whole number. Warnings
    name the latter, genes with a corrected count far above all their counts, and genes whose
    model fit stopped far from the best one.

    ``shrink=True`` replaces the batch effects of each gene by an average over the other genes,
    weighted by their likelihood, and ``shrink_disp=True`` does the same with the dispersions.
    This takes time that grows with the square of the number of genes. ``gene_subset_n`` uses
    that many other genes, drawn at random for each gene with ``seed``. R draws other genes.

    ``edger_4_10_7=True`` repeats a mistake in the model fits of edgeR 4.10.7, which edgeR 5.0.1
    corrected. It is meant for comparisons with results of that version. In rare genes with very
    little variation it can make every corrected count several times too large.

    Returns the corrected counts, or a :class:`ComBatSeqFit` with ``return_fit=True``. A
    DataFrame gives a DataFrame with the same labels, and anything else an array. If ``counts``
    is a DataFrame, ``batch``, ``group`` and ``covariates`` from pandas are matched to its
    columns by name; see :func:`sva`.

    Do not treat corrected counts as raw data in later tests, least of all if ``group`` was
    given. Differences between groups can then look more certain than they are.
    """
    for value, name in ((standardize, "standardize"), (full_mod, "full_mod"), (shrink, "shrink"),
                        (shrink_disp, "shrink_disp"), (edger_4_10_7, "edger_4_10_7"),
                        (return_fit, "return_fit")):
        if not isinstance(value, (bool, np.bool_)):
            raise ValueError(f"{name} must be True or False")
    if not shrink and (shrink_disp or gene_subset_n is not None):
        raise ValueError("shrink_disp and gene_subset_n have no effect without shrink=True")
    for value, name in ((batch, "batch"), (group, "group")):
        if value is not None and getattr(value, "ndim", 1) != 1:
            raise ValueError(f"{name} must be one-dimensional, with one label per sample")
    batch, group, covariates = _align(counts, batch, group, covariates)
    values = _checked_counts(counts)
    n = values.shape[1]
    levels, samples = _categories(batch, n, "batch")
    if len(levels) < 2:
        raise ValueError("combat_seq needs at least two batches")
    single = [level for level, index in zip(levels, samples, strict=True) if len(index) == 1]
    if single:
        raise ValueError(f"combat_seq needs two or more samples in every batch; one sample in: "
                         f"{_show(single)}")
    sizes = np.array([len(index) for index in samples])
    member = np.empty(n, dtype=int)
    for k, index in enumerate(samples):
        member[index] = k
    batches = np.eye(len(levels))[member]
    groups = np.empty((n, 0)) if group is None else _indicators(group, n, "group")[0]
    if not full_mod:
        groups = groups[:, :0]
    others, names = _covariate_columns(covariates, n)
    _check_confounding(batches, groups, others, names)
    if standardize:
        others = _standardized(others)
    wanted = np.hstack([groups, others])
    design, model = np.hstack([batches, wanted]), np.hstack([np.ones((n, 1)), wanted])

    seen = np.column_stack([(values[:, index] > 0).any(axis=1) for index in samples])
    adjusted = seen.all(axis=1)
    rows = np.flatnonzero(adjusted)
    if len(rows) < 2:
        raise ValueError("combat_seq needs at least two genes with counts in every batch")
    if gene_subset_n is not None:
        if isinstance(gene_subset_n, (bool, np.bool_)) or not isinstance(
                gene_subset_n, (int, np.integer)) or not 1 <= gene_subset_n < len(rows):
            raise ValueError(f"gene_subset_n must be a whole number from 1 to {len(rows) - 1}, the "
                             "number of other genes with counts in every batch")
        rng = np.random.default_rng(seed)
    y = values[rows]
    library = y.sum(axis=0)
    if not library.all():
        raise ValueError(f"samples at positions {_show(np.flatnonzero(library == 0).tolist())} have "
                         "no counts in the genes that can be adjusted; remove them")
    offset = np.log(library)

    shape = (len(levels), len(rows))
    common, dispersion, gamma = np.empty(len(levels)), np.empty(shape), np.empty(shape)
    unfinished = np.zeros(len(rows), dtype=bool)
    cubic = 0.0 if edger_4_10_7 else nb.CUBIC

    def fit(block, y, offset, phi):
        coefficients, mean = nb.fit(y, offset, phi, design, cubic)
        unfinished[block] |= nb.distance_from_maximum(y, mean, phi, design) > _UNFINISHED
        return coefficients, mean

    try:
        for k, index in enumerate(samples):
            common[k], dispersion[k] = _batch_dispersions(
                y[:, index], offset[index], model[index], levels[k], cubic)
        mean = np.empty(y.shape)
        for block in nb.blocks(*y.shape):
            part, phi = y[block], dispersion[:, block].T[:, member]
            coefficients = fit(block, *nb.add_prior(part, offset, _PRIOR), phi)[0]
            level = coefficients[:, :len(levels)] @ (sizes / n)
            shifted = offset + level[:, None]
            mean[block] = fit(block, part, shifted, phi)[1]
            coefficients = fit(block, *nb.add_prior(part, shifted, _PRIOR), phi)[0]
            gamma[:, block] = coefficients[:, :len(levels)].T
    except FloatingPointError as error:
        advice = ("remove genes with extreme counts" if standardize or not others.size else
                  "use standardize=True")
        raise ValueError(f"the model could not be fitted because a mean overflowed; {advice}"
                         ) from error

    gamma_star, dispersion_star = gamma, dispersion
    if shrink:
        gamma_star, dispersion_star = np.empty(shape), np.empty(shape)
        for k, index in enumerate(samples):
            parts = y[:, index], mean[:, index], dispersion[k], gamma[k]
            if gene_subset_n is None or gene_subset_n == len(rows) - 1:
                gamma_star[k], dispersion_star[k] = _shrink(*parts)
            else:
                gamma_star[k], dispersion_star[k] = _shrink_subset(*parts, gene_subset_n, rng)
        if not shrink_disp:
            dispersion_star = dispersion
    target = dispersion_star.mean(axis=0)
    moved = np.empty(y.shape)
    for k, index in enumerate(samples):
        for block in nb.blocks(len(rows), len(index)):
            part = np.ix_(np.arange(len(rows))[block], index)
            with np.errstate(over="ignore", invalid="ignore"):
                target_mean = mean[part] * np.exp(-gamma_star[k, block])[:, None]
            moved[part] = _match_quantiles(
                y[part], mean[part], dispersion[k, block], target_mean, target[block])
    top = moved.max(axis=1)
    usable = top < _LARGEST
    suspicious = rows[usable & (top > _SUSPICIOUS * y.max(axis=1))]
    unusable = rows[~usable]
    adjusted[unusable] = False
    corrected = values.astype(np.int64)
    corrected[rows[usable]] = moved[usable]

    partly = int(np.sum(seen.any(axis=1) & ~seen.all(axis=1)))
    if partly:
        warnings.warn(f"{partly} gene{'s' if partly > 1 else ''} with counts in some batches but "
                      "only zeros in others: returned unchanged", UserWarning, stacklevel=2)
    _warn_genes(counts, unusable, "returned unchanged because a corrected count would be too "
                "large to be exact", "Look for extreme counts in such genes")
    _warn_genes(counts, rows[usable & unfinished], "whose model fit stopped far from the best "
                "one", "All corrected counts of such genes can be "
                "wrong; leave them out")
    _warn_genes(counts, suspicious, f"with a corrected count more than {_SUSPICIOUS} times the "
                "largest count of the gene", "The model does not fit such genes; leave them out")
    if hasattr(counts, "columns") and hasattr(counts, "iloc"):
        corrected = type(counts)(corrected, index=counts.index, columns=counts.columns)
    if not return_fit:
        return corrected

    def spread(estimates):
        full = np.full((len(levels), len(values)), np.nan)
        full[:, rows[usable]] = estimates[:, usable]
        return full

    return ComBatSeqFit(corrected, levels, adjusted, common, spread(dispersion),
                        spread(dispersion_star), spread(gamma), spread(gamma_star))
