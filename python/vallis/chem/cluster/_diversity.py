"""Diverse subsets and the diversity of a set.

:func:`maxmin_select` picks a diverse subset farthest-first, and
:func:`circles` counts the #Circles packing at a distance threshold.
:func:`vendi_score` and :func:`logdet_diversity` score a whole set through
the similarity kernel built from its distances. Each takes the distances in
any of the three input forms the clustering functions take, and every
position it takes or returns refers to the caller's items, even when
normalization dropped some of them. The native functions are looked up on
:mod:`vallis.chem._cluster` at each call.
"""

import math
import operator

import numpy as np

from vallis.chem import _cluster
from vallis.chem._cluster import CirclesResult, LogDetResult, MaxMinSelection, VendiResult
from vallis.chem.cluster import _input
from vallis.chem.distance import _facts

# Stands for the default seed=0 while letting maxmin_select() tell an explicit
# seed apart from none: an explicit seed together with initial is a conflict to
# report, not one to resolve silently in either argument's favour.
_SEED_UNSET = object()

_MAXMIN_STOP_NAMES = {
    _cluster.MaxMinStop_COUNT: "count",
    _cluster.MaxMinStop_THRESHOLD: "threshold",
    _cluster.MaxMinStop_EXHAUSTED: "exhausted",
}

_CIRCLES_METHODS = {
    "maxmin": _cluster.CirclesMethod_MAX_MIN,
    "sequential": _cluster.CirclesMethod_SEQUENTIAL,
}

_DIVERSITY_KERNELS = {
    "complement": _cluster.DiversityKernel_COMPLEMENT,
    "laplacian": _cluster.DiversityKernel_LAPLACIAN,
}


def _maxmin_seed(seed):
    """
    Resolve maxmin_select()'s seed argument.

    :param seed: ``_SEED_UNSET``, a non-negative int, ``"medoid"`` or
        ``"farthest"``.
    :returns: ``(seed_mode, position)``; position is None unless the mode is
        Index with an explicit seed.
    :raises ValueError: If the seed is none of those.
    """
    if seed is _SEED_UNSET:
        return _cluster.MaxMinSeed_INDEX, None
    if isinstance(seed, str):
        modes = {"medoid": _cluster.MaxMinSeed_MEDOID,
                 "farthest": _cluster.MaxMinSeed_FARTHEST}
        mode = modes.get(seed.lower())
        if mode is None:
            raise ValueError(
                f"Unknown seed: {seed!r}; expected a non-negative int, "
                "'medoid' or 'farthest'")
        return mode, None
    return _cluster.MaxMinSeed_INDEX, _input.diversity_int(seed, "seed", 0)


def maxmin_select(items, *, count=None, threshold=None, seed=_SEED_UNSET, initial=None,
                  comparison=None, similarity=False, num_threads=0, chunk_size=256,
                  **kwargs) -> MaxMinSelection:
    """
    Select a diverse subset by farthest-first (MaxMin) picking.

    Each pick is the unselected item farthest from everything already
    selected, ties to the smaller index, so the result depends only on the
    distances and the arguments. With a threshold, a candidate at or within
    that distance of the selection is not added, and every pick after the
    seed and ``initial`` is strictly farther than the threshold from all
    earlier picks.

    ``items`` selects the path: a :class:`vallis.chem.distance.Matrix` reads a
    precomputed matrix; a built comparison (for example a
    :class:`vallis.chem.distance.FingerprintComparison`) is evaluated lazily;
    anything else is a sequence of items and ``comparison`` names how to
    compare them, as in :func:`vallis.chem.distance.pdist`, again evaluated
    lazily. The lazy paths compare only the pairs the selection needs, O(N·k)
    for k picks, and never build the O(N^2) matrix.

    Every position argument and result -- ``seed``, ``initial``, ``indices``,
    ``excluded`` -- refers to the caller's ``items``, even when normalization
    dropped some of them. Left unset, ``seed`` starts from the first item that
    survived normalization.

    :param items: Matrix, prebuilt comparison, or sequence of items.
    :param count: Total selection size, ``initial`` included; a positive int.
    :param threshold: Stop before a candidate at or within this distance.
        At least one of ``count`` and ``threshold`` is required.
    :param seed: Starting position (default 0), ``"medoid"`` for the item
        with the smallest distance sum (matrix path only), or
        ``"farthest"`` for the item farthest from the first item that
        survived normalization.
    :param initial: An existing selection to extend, reported first. Cannot
        be combined with an explicit ``seed``.
    :param comparison: Comparison name, required with a sequence of items.
    :param similarity: Refused when True; selection runs on distances.
    :param num_threads: Worker threads for the lazy paths; 0 selects the
        hardware concurrency. Each worker holds one clone of the comparison,
        which for comparisons that copy their items (MCS) costs O(N) apiece.
    :param chunk_size: Items per work unit, at least one.
    :param kwargs: Comparison options for a named comparison.
    :returns: A :class:`MaxMinSelection`.
    :raises TypeError: If the arguments fit none of the three paths, a
        comparison option is unknown, an ``initial`` entry is not an int, or
        ``initial`` comes with an explicit ``seed``.
    :raises ValueError: On an invalid ``count``, ``threshold``, ``seed``,
        ``initial``, ``num_threads`` or ``chunk_size``; ``similarity=True``;
        sparse storage; an empty input; normalization that expanded the
        input or dropped a named position; ``seed="medoid"`` without a
        matrix; a matrix or comparison whose distances cannot be ranked; or,
        from C++, a distance read during the selection that is NaN or
        infinite, or a medoid seed's distance sum that overflows.

    Example::

        picked = cluster.maxmin_select(mols, comparison="fingerprint", count=50)
        subset = [mols[i] for i in picked.indices]
    """
    if similarity:
        raise ValueError(
            "maxmin_select() selects on distances; similarity=True is not supported")
    count_value = None if count is None else _input.diversity_int(count, "count", 1)
    threshold_value = None if threshold is None else _input.diversity_threshold(threshold)
    if count_value is None and threshold_value is None:
        raise ValueError("maxmin_select() requires count, threshold, or both")
    num_threads_value = _input.diversity_int(num_threads, "num_threads", 0)
    chunk_size_value = _input.diversity_int(chunk_size, "chunk_size", 1)
    seed_mode, seed_position = _maxmin_seed(seed)
    if initial is None:
        initial_positions = []
    else:
        # bool passes operator.index(); it is refused as diversity_int refuses
        # it, so initial=[True] is not read as position 1. The iterable is
        # materialized once so one-shot iterators work.
        try:
            initial_list = list(initial)
            if any(isinstance(p, bool) for p in initial_list):
                raise TypeError("bool entry")
            initial_positions = [operator.index(p) for p in initial_list]
        except TypeError as error:
            raise TypeError("maxmin_select() initial must be a sequence of ints") from error
    if initial_positions and seed is not _SEED_UNSET:
        raise TypeError(
            "maxmin_select() takes initial or seed, not both: an initial "
            "selection replaces the seed")
    if any(p < 0 for p in initial_positions):
        raise ValueError("initial entries must be non-negative")
    if len(set(initial_positions)) != len(initial_positions):
        raise ValueError("initial entries must be unique")
    if count_value is not None and len(initial_positions) > count_value:
        raise ValueError("initial holds more entries than count")

    source = _input.diversity_source(items, comparison, kwargs, "maxmin_select")
    if source.size == 0:
        raise ValueError("maxmin_select() requires at least one item")
    # Tested on the caller's string rather than seed_mode, which is an int.
    wants_medoid = isinstance(seed, str) and seed.lower() == "medoid"
    if wants_medoid and source.matrix is None:
        raise ValueError(
            "seed='medoid' requires a distance matrix: on a comparison it "
            "would cost every pairwise comparison, which the lazy path exists "
            "to avoid")
    if count_value is not None and count_value > source.size:
        raise ValueError(f"count must be at most the item count ({source.size})")
    seed_index = 0 if seed_position is None else source.native_index(seed_position, "seed")
    initial_indices = [source.native_index(p, "initial entry") for p in initial_positions]
    if source.matrix is not None:
        _facts.require_comparable(source.matrix, "maxmin_select")

    options = _cluster.MaxMinOptions()
    options.count = 0 if count_value is None else count_value
    options.threshold = math.nan if threshold_value is None else threshold_value
    options.seed_mode = seed_mode
    options.seed = seed_index
    options.initial = initial_indices
    options.num_threads = num_threads_value
    options.chunk_size = chunk_size_value

    native = _cluster.maxmin_select(source.target, options)
    return MaxMinSelection(
        indices=[source.caller_position(i) for i in native._indices],
        pick_distances=[float(d) for d in native._pick_distances],
        stop=_MAXMIN_STOP_NAMES[native._stop],
        excluded=source.excluded,
    )


def circles(items, *, threshold, method="maxmin", comparison=None, similarity=False,
            num_threads=0, chunk_size=256, **kwargs) -> CirclesResult:
    """
    Count the #Circles coverage of a set: a packing at a distance threshold.

    #Circles (Xie et al., ICLR 2023) is the size of a set of items that are
    pairwise strictly farther apart than ``threshold``. The paper's headline
    threshold is a Tanimoto distance of 0.75. Any valid packing is a lower
    bound on the true packing number, so ``count`` is a lower bound under
    either method, and the two methods can disagree.

    ``method="maxmin"`` packs farthest-first from the first item that
    survived normalization: it is :func:`maxmin_select` with this threshold,
    no count, and the default seed.
    ``method="sequential"`` is the paper's reference greedy pass over input
    order, accepting an item when it is farther than ``threshold`` from every
    member so far. The paper's implementation also shuffles and repeats that
    pass in chunks; this one does not.

    ``items`` selects the path exactly as for :func:`maxmin_select`, and
    ``members`` and ``excluded`` refer to the caller's positions.

    :param items: Matrix, prebuilt comparison, or sequence of items.
    :param threshold: Distance threshold; finite and non-negative.
    :param method: ``"maxmin"`` (the default) or ``"sequential"``.
    :param comparison: Comparison name, required with a sequence of items.
    :param similarity: Refused when True; the threshold is a distance.
    :param num_threads: Worker threads for the lazy paths; 0 selects the
        hardware concurrency.
    :param chunk_size: Items per work unit, at least one.
    :param kwargs: Comparison options for a named comparison.
    :returns: A :class:`CirclesResult`.
    :raises TypeError: If the arguments fit none of the three paths, a
        comparison option is unknown, or ``seed`` or ``initial`` is passed.
    :raises ValueError: On an invalid ``threshold``, ``method``,
        ``num_threads`` or ``chunk_size``; ``similarity=True``; sparse
        storage; an empty input; normalization that expanded the input; a
        matrix or comparison whose distances cannot be ranked; or, from C++,
        a distance read during the packing that is NaN or infinite.

    Example::

        packing = cluster.circles(mols, comparison="fingerprint", threshold=0.75)
        print(packing.count)
    """
    if "seed" in kwargs or "initial" in kwargs:
        raise TypeError(
            "circles() takes no seed or initial: the packing always starts "
            "from the first item that survived normalization")
    if similarity:
        raise ValueError("circles() packs on distances; similarity=True is not supported")
    threshold_value = _input.diversity_threshold(threshold)
    method_key = method.lower() if isinstance(method, str) else None
    if method_key not in _CIRCLES_METHODS:
        raise ValueError(
            f"Unknown circles method: {method!r}; expected 'maxmin' or 'sequential'")
    num_threads_value = _input.diversity_int(num_threads, "num_threads", 0)
    chunk_size_value = _input.diversity_int(chunk_size, "chunk_size", 1)

    source = _input.diversity_source(items, comparison, kwargs, "circles")
    if source.size == 0:
        raise ValueError("circles() requires at least one item")
    if source.matrix is not None:
        _facts.require_comparable(source.matrix, "circles")

    options = _cluster.CirclesOptions()
    options.method = _CIRCLES_METHODS[method_key]
    options.num_threads = num_threads_value
    options.chunk_size = chunk_size_value

    native = _cluster.circles(source.target, threshold_value, options)
    return CirclesResult(
        count=int(native._count),
        members=[source.caller_position(i) for i in native._members],
        threshold=float(native._threshold),
        method=method_key,
        excluded=source.excluded,
    )


def _diversity_number(value, name):
    """
    Coerce a real-valued option, refusing a non-number with TypeError.

    :param value: Caller value.
    :param name: Option name for the messages.
    :returns: The coerced float; an int beyond double range becomes infinity,
        which every caller refuses as non-finite.
    :raises TypeError: If the value is a bool, a string, or not a real number.
    """
    if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise TypeError(f"{name} must be a number, got {value!r}")
    try:
        return float(value)
    except OverflowError:
        return math.inf


def _diversity_kernel(kernel, bandwidth):
    """
    Resolve the kernel name and its bandwidth.

    :param kernel: ``"complement"`` or ``"laplacian"``.
    :param bandwidth: None for complement; a positive finite number for
        laplacian.
    :returns: ``(kernel_key, bandwidth_value)``; the bandwidth is NaN (the
        native "unset") for complement.
    :raises ValueError: If the kernel is unknown or the bandwidth does not fit
        it.
    :raises TypeError: If the bandwidth is not a number.
    """
    key = kernel.lower() if isinstance(kernel, str) else None
    if key not in _DIVERSITY_KERNELS:
        raise ValueError(f"Unknown kernel: {kernel!r}; expected 'complement' or 'laplacian'")
    if key == "complement":
        if bandwidth is not None:
            raise ValueError("bandwidth applies only to kernel='laplacian'")
        return key, math.nan
    if bandwidth is None:
        raise ValueError("kernel='laplacian' requires a bandwidth")
    value = _diversity_number(bandwidth, "bandwidth")
    if not math.isfinite(value) or value <= 0.0:
        raise ValueError("bandwidth must be positive and finite")
    return key, value


def _condensed_pair(n, index):
    """Map a condensed index back to its (row, column) pair, row < column."""
    row = 0
    while index >= n - 1 - row:
        index -= n - 1 - row
        row += 1
    return row, row + 1 + index


def _require_kernel_distances(matrix, kernel_key, caller):
    """
    Refuse a matrix holding a distance the kernel cannot use.

    Native code would refuse it too, after reading up to the offending pair;
    checking the whole matrix here names the first such pair whatever the
    thread schedule, as the gate's refusal of a non-finite entry does.

    :param matrix: A Matrix that already passed the gate.
    :param kernel_key: ``"complement"`` or ``"laplacian"``.
    :param caller: Entry point name for the messages.
    :raises ValueError: On a complement distance outside [0, 1], or a negative
        Laplacian distance, naming the first such pair.
    """
    condensed = np.asarray(matrix.condensed)
    upper_bound = kernel_key == "complement"
    # Looked up at each call, so the chunk size the gate's tests set applies.
    for offset, chunk in _facts._chunks(condensed):
        # A boolean mask and argmax per chunk, not flatnonzero: a chunk that
        # is wrong throughout (distances above 1 under the complement kernel)
        # would otherwise allocate an int64 index for every entry in it.
        mask = chunk < 0.0
        if upper_bound:
            mask |= chunk > 1.0
        if not mask.any():
            continue
        index = offset + int(np.argmax(mask))
        row, column = _condensed_pair(matrix.num_samples, index)
        value = float(condensed[index])
        if upper_bound:
            raise ValueError(
                f"{caller}() kernel='complement' requires distances in "
                f"[0, 1], but d({row}, {column}) = {value!r}; use "
                "kernel='laplacian' for other distances")
        raise ValueError(
            f"{caller}() kernel='laplacian' requires non-negative distances, "
            f"but d({row}, {column}) = {value!r}")


def _require_exact_size(size, max_exact, caller):
    """
    Refuse an input above the exact-score ceiling, ahead of native code.

    :param size: Items that survived normalization.
    :param max_exact: The ceiling.
    :param caller: Entry point name for the messages.
    :raises ValueError: If size exceeds max_exact.
    """
    if size > max_exact:
        raise ValueError(
            f"{caller}() computes an exact spectrum of at most "
            f"max_exact={max_exact} items, but the input has {size}; raise "
            "max_exact (memory grows as 8n^2 bytes and time as n^3) or use "
            "vendi_score(order=2), which needs no spectrum")


def vendi_score(items, *, order=1, kernel="complement", bandwidth=None, max_exact=2048,
                comparison=None, similarity=False, num_threads=0, chunk_size=256,
                **kwargs) -> VendiResult:
    """
    Score a set's diversity as its Vendi score.

    The Vendi score (Friedman and Dieng, TMLR 2023) is the effective number of
    distinct items in a set: 1 when every item is identical, and the item
    count when every pair is maximally dissimilar. It reads the similarity
    kernel K built from the distances by ``kernel``: ``"complement"`` is
    ``1 - d`` and needs distances in [0, 1]; ``"laplacian"`` is
    ``exp(-d / bandwidth)``.

    ``order=1`` is ``exp(-sum p log p)`` over ``p = lambda / n`` for the
    eigenvalues of K above ``n * eps * max|lambda|``. The rest are dropped
    without renormalizing, as the reference implementation does, and
    ``min_eigenvalue`` and ``negative_mass`` report what a non-PSD kernel
    lost. It decomposes an n x n kernel, so it refuses more than
    ``max_exact`` items. ``order=2`` is ``n^2 / ||K||_F^2``: it needs no
    spectrum, has no ceiling, and on a comparison runs in O(N) memory. For a
    non-PSD kernel it includes the negative eigenvalues' squares, and so
    differs from the reference.

    ``items`` selects the path exactly as for :func:`maxmin_select`.

    :param items: Matrix, prebuilt comparison, or sequence of items.
    :param order: 1 or 2.
    :param kernel: ``"complement"`` (the default) or ``"laplacian"``.
    :param bandwidth: Laplacian bandwidth, positive and finite; None for
        complement.
    :param max_exact: Largest input order 1 decomposes. Memory grows as
        ``8 n^2`` bytes and time as ``n^3``.
    :param comparison: Comparison name, required with a sequence of items.
    :param similarity: Refused when True; the kernel is built from distances.
    :param num_threads: Worker threads for the lazy paths; 0 selects the
        hardware concurrency. Each worker holds one clone of the comparison,
        which for comparisons that copy their items (MCS) costs O(N) apiece.
    :param chunk_size: Rows per work unit, at least one.
    :param kwargs: Comparison options for a named comparison.
    :returns: A :class:`VendiResult`.
    :raises TypeError: If the arguments fit none of the three paths, a
        comparison option is unknown, or ``bandwidth`` is not a number.
    :raises ValueError: On an invalid ``order``, ``kernel``, ``bandwidth``,
        ``max_exact``, ``num_threads`` or ``chunk_size``; ``similarity=True``;
        sparse storage; an empty input; normalization that expanded the
        input; more than ``max_exact`` items at order 1; a refused matrix or
        comparison; a matrix distance the kernel cannot use; or, from C++, a
        distance read from a comparison that is NaN, infinite, or one the
        kernel cannot use.
    :raises RuntimeError: If the eigenvalue solver does not converge.

    Example::

        result = cluster.vendi_score(mols, comparison="fingerprint")
        print(result.score)
    """
    if similarity:
        raise ValueError("vendi_score() scores distances; similarity=True is not supported")
    if (isinstance(order, bool)
            or not isinstance(order, (int, np.integer))
            or order not in (1, 2)):
        raise ValueError(f"vendi_score() order must be 1 or 2, got {order!r}")
    order_value = int(order)
    kernel_key, bandwidth_value = _diversity_kernel(kernel, bandwidth)
    max_exact_value = _input.diversity_int(max_exact, "max_exact", 1)
    num_threads_value = _input.diversity_int(num_threads, "num_threads", 0)
    chunk_size_value = _input.diversity_int(chunk_size, "chunk_size", 1)

    source = _input.diversity_source(items, comparison, kwargs, "vendi_score")
    if source.size == 0:
        raise ValueError("vendi_score() requires at least one item")
    if order_value == 1:
        _require_exact_size(source.size, max_exact_value, "vendi_score")
    if source.matrix is not None:
        _facts.require_comparable(source.matrix, "vendi_score")
        _require_kernel_distances(source.matrix, kernel_key, "vendi_score")

    options = _cluster.VendiOptions()
    options.order = order_value
    options.kernel = _DIVERSITY_KERNELS[kernel_key]
    options.bandwidth = bandwidth_value
    options.max_exact = max_exact_value
    options.num_threads = num_threads_value
    options.chunk_size = chunk_size_value

    native = _cluster.vendi_score(source.target, options)
    exact = order_value == 1
    return VendiResult(
        score=float(native._score),
        order=order_value,
        size=int(native._size),
        kernel=kernel_key,
        min_eigenvalue=float(native._min_eigenvalue) if exact else None,
        negative_mass=float(native._negative_mass) if exact else None,
        excluded=source.excluded,
    )


def logdet_diversity(items, *, ridge=0.0, kernel="complement", bandwidth=None, max_exact=2048,
                     comparison=None, similarity=False, num_threads=0, chunk_size=256,
                     **kwargs) -> LogDetResult:
    """
    Score a set's diversity as the log-determinant of its kernel.

    The score is ``log det(K + ridge I)`` over the similarity kernel K that
    ``kernel`` builds from the distances, as for :func:`vendi_score`. It is a
    positive-definite log-determinant: when any eigenvalue of ``K + ridge I``
    is at or below ``n * eps * max|mu|``, the score is ``-inf``. That covers a
    singular kernel (duplicate items) and an indefinite one, even when an
    even number of negative eigenvalues leaves the determinant positive.
    ``nonpositive_count`` and ``min_eigenvalue`` tell the two apart. A ridge
    makes a singular PSD kernel finite only when it clears that tolerance; for
    n identical items the smallest useful ridge is about ``n * eps * n``.

    It decomposes an n x n kernel, so it refuses more than ``max_exact``
    items.

    :param items: Matrix, prebuilt comparison, or sequence of items.
    :param ridge: Added to every eigenvalue; finite and non-negative.
    :param kernel: ``"complement"`` (the default) or ``"laplacian"``.
    :param bandwidth: Laplacian bandwidth, positive and finite; None for
        complement.
    :param max_exact: Largest input decomposed. Memory grows as ``8 n^2``
        bytes and time as ``n^3``.
    :param comparison: Comparison name, required with a sequence of items.
    :param similarity: Refused when True; the kernel is built from distances.
    :param num_threads: Worker threads for the lazy paths; 0 selects the
        hardware concurrency.
    :param chunk_size: Rows per work unit, at least one.
    :param kwargs: Comparison options for a named comparison.
    :returns: A :class:`LogDetResult`.
    :raises TypeError: If the arguments fit none of the three paths, a
        comparison option is unknown, or ``ridge`` or ``bandwidth`` is not a
        number.
    :raises ValueError: As :func:`vendi_score`, plus a negative or non-finite
        ``ridge``.
    :raises RuntimeError: As :func:`vendi_score`.

    Example::

        result = cluster.logdet_diversity(mols, comparison="fingerprint", ridge=1e-6)
        print(result.score, result.nonpositive_count)
    """
    if similarity:
        raise ValueError(
            "logdet_diversity() scores distances; similarity=True is not supported")
    ridge_value = _diversity_number(ridge, "ridge")
    if not math.isfinite(ridge_value) or ridge_value < 0.0:
        raise ValueError("ridge must be finite and non-negative")
    kernel_key, bandwidth_value = _diversity_kernel(kernel, bandwidth)
    max_exact_value = _input.diversity_int(max_exact, "max_exact", 1)
    num_threads_value = _input.diversity_int(num_threads, "num_threads", 0)
    chunk_size_value = _input.diversity_int(chunk_size, "chunk_size", 1)

    source = _input.diversity_source(items, comparison, kwargs, "logdet_diversity")
    if source.size == 0:
        raise ValueError("logdet_diversity() requires at least one item")
    _require_exact_size(source.size, max_exact_value, "logdet_diversity")
    if source.matrix is not None:
        _facts.require_comparable(source.matrix, "logdet_diversity")
        _require_kernel_distances(source.matrix, kernel_key, "logdet_diversity")

    options = _cluster.LogDetOptions()
    options.ridge = ridge_value
    options.kernel = _DIVERSITY_KERNELS[kernel_key]
    options.bandwidth = bandwidth_value
    options.max_exact = max_exact_value
    options.num_threads = num_threads_value
    options.chunk_size = chunk_size_value

    native = _cluster.logdet_diversity(source.target, options)
    return LogDetResult(
        score=float(native._score),
        ridge=ridge_value,
        size=int(native._size),
        kernel=kernel_key,
        min_eigenvalue=float(native._min_eigenvalue),
        nonpositive_count=int(native._nonpositive_count),
        excluded=source.excluded,
    )
