"""Match labelled designs and controls to the data before they become plain arrays.

pandas is not a dependency. Tables are recognised by their pandas-style ``iloc``.
"""

_SHOWN = 5


def _labels(value, axis):
    """Return the labels of a pandas-style object, or None for positional input."""
    if not hasattr(value, "iloc") or not hasattr(value, axis):
        return None
    return getattr(value, axis).tolist()


def _is_missing(label):
    if isinstance(label, tuple):
        return any(_is_missing(part) for part in label)
    if label is None:
        return True
    try:
        return bool(label != label)
    except TypeError:  # pandas.NA has no truth value.
        return True


def _show(labels):
    shown = ", ".join(repr(label) for label in labels[:_SHOWN])
    extra = len(labels) - _SHOWN
    return f"{shown} and {extra} more" if extra > 0 else shown


def _check(labels, name, kind):
    missing = [i for i, label in enumerate(labels) if _is_missing(label)]
    if missing:
        raise ValueError(f"{name} has missing {kind} labels at positions {_show(missing)}")
    seen, repeated = set(), {}
    for label in labels:
        if label in seen:
            repeated[label] = None
        seen.add(label)
    if repeated:
        raise ValueError(f"{name} has duplicate {kind} labels: {_show(list(repeated))}")


def _order(labels, reference, name, reference_name, kind):
    """Return the positions that put ``labels`` in reference order; None if they already are.

    Labels 0, 1, 2, ... are what pandas assigns when none are given, so they may be row
    numbers and not names. They are accepted only next to the same labels in the same order.
    """
    _check(reference, reference_name, kind)
    _check(labels, name, kind)
    if labels == reference:
        return None
    position = {label: i for i, label in enumerate(labels)}
    known = set(reference)
    absent = [label for label in reference if label not in position]
    unknown = [label for label in labels if label not in known]
    default = [
        table
        for table, values in ((name, labels), (reference_name, reference))
        if values == list(range(len(values)))
    ]
    if not absent and not unknown:
        if default:
            raise ValueError(
                f"{default[0]} has default integer labels, and {name} and {reference_name} have "
                f"them in a different order, so they may be positions or {kind} names; give both "
                "the same labels in the same order, or pass plain arrays if the order is already "
                "the same"
            )
        return [position[label] for label in reference]
    parts = [f"{name} and {reference_name} have different {kind} labels"]
    if absent:
        parts.append(f"only in {reference_name}: {_show(absent)}")
    if unknown:
        parts.append(f"only in {name}: {_show(unknown)}")
    for table in default:
        parts.append(
            f"{table} has default integer labels; give it the {kind} labels of the other "
            "table, or pass plain arrays if the order is already the same"
        )
    raise ValueError("; ".join(parts))


def _match(value, reference, name, reference_name, kind):
    labels = _labels(value, "index")
    if labels is None or reference is None:
        return value
    order = _order(labels, reference, name, reference_name, kind)
    return value if order is None else value.iloc[order]


def _match_or_agree(data, first, second, first_name, second_name):
    """Match two sample tables to the columns of ``data``, or to each other if it has none."""
    samples = _labels(data, "columns")
    if samples is not None:
        first = _match(first, samples, first_name, "data", "sample")
        second = _match(second, samples, second_name, "data", "sample")
        return first, second
    # Unlabelled data cannot say which of two orders is right, so do not choose one.
    left, right = _labels(first, "index"), _labels(second, "index")
    if left is not None and right is not None:
        if _order(right, left, second_name, first_name, "sample") is not None:
            raise ValueError(
                f"{first_name} and {second_name} list the same samples in a different order, "
                "and data has no sample labels to decide which order is right"
            )
    return first, second


def align(data, model, null_model=None, controls=None):
    """Return the designs and controls in the sample and feature order of ``data``.

    Labels are compared only between labelled inputs. Everything else stays positional,
    and inputs that are already in order are returned unchanged.
    """
    model, null_model = _match_or_agree(data, model, null_model, "model", "null_model")
    controls = _match(controls, _labels(data, "index"), "controls", "data", "feature")
    return model, null_model, controls


def align_batch(data, batch, model=None):
    """Return the batch labels and the design in the sample order of ``data``, as :func:`align`."""
    return _match_or_agree(data, batch, model, "batch", "model")
