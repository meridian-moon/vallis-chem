"""The neighbour-based clustering entry points.

:func:`butina` and :func:`dbscan` cluster a matrix or straight from a
comparison behind the metric gate. :func:`sphere_exclusion`,
:func:`knn_graph`, :func:`jarvis_patrick` and :func:`leiden` take the same
three inputs and report caller positions when a comparison drops items. The
native functions are looked up on :mod:`vallis.chem._cluster` at each call.
"""

import math
import operator

import numpy as np

from vallis.chem import _cluster
from vallis.chem.cluster import _input
from vallis.chem.cluster._input import MISSING
from vallis.chem.distance import Matrix, _facts


def _at_positions(native, positions, num_positions, excluded):
    """
    Give a result over the kept items back at the caller's positions.

    :param native: A native result over the kept items.
    :param positions: Caller position per kept item, or None for identity.
    :param num_positions: The caller's item count.
    :param excluded: ``[position, reason]`` for each item normalization dropped.
    :returns: The result, its excluded items recorded.
    """
    if positions is not None:
        native = _cluster._at_positions(native, positions, num_positions)
    native._set_excluded(excluded)
    return native


# ----------------------------------------------------------------------------
# Butina and DBSCAN
# ----------------------------------------------------------------------------
def butina(items=MISSING, threshold=MISSING, *, distance_matrix=MISSING, reordering=False,
           comparison=None, similarity=False, num_threads=0, chunk_size=4096,
           allow_nonmetric=False, max_graph_bytes=None, **kwargs):
    """
    Cluster with the Butina algorithm, from a distance matrix or a comparison.

    :param items: What the distances come from: a
        :class:`vallis.chem.distance.Matrix` returned by ``distance.pdist``
        (dense, memory-mapped or sparse); a built comparison such as
        :class:`vallis.chem.distance.FingerprintComparison`; or a sequence of
        items with ``comparison=``. The comparison forms hold no matrix. They
        compare every pair twice, once to count each item's neighbors and once
        to record them, and hold no pairwise structure but the threshold
        graph: 16 bytes per within-threshold pair plus 16 per item on a 64-bit
        platform.
    :param threshold: Maximum distance for two items to be neighbors.
    :param distance_matrix: Keyword alias for ``items`` that accepts only a
        Matrix. Passing both is a TypeError.
    :param reordering: Recompute candidate neighbor counts after each cluster.
    :param comparison: Comparison name, such as ``"fingerprint"``, when
        ``items`` is a sequence of items. Its options go in ``**kwargs``.
    :param similarity: Refused when True; the threshold is a distance.
    :param num_threads: Thread count for threshold graph construction.
    :param chunk_size: Condensed-distance pairs per work unit; 0 selects 4096.
    :param allow_nonmetric: Cluster anyway when the distances are known not to
        satisfy the triangle inequality, or a comparison scores on per-pair
        feature subsets. Does not override the refusals for similarity-valued
        or non-finite distances.
    :param max_graph_bytes: The comparison forms only: the most memory the
        threshold graph may take, in bytes. None applies the default limit,
        the larger of the condensed matrix the graph replaces and 1 GiB. The
        graph's exact size is known before it is allocated, so a larger one is
        refused rather than attempted. At a million items the default is the
        4 TB matrix size, so set a budget on large runs.
    :param kwargs: Comparison options, with ``comparison=`` only.
    :returns: :class:`ButinaResult` with per-item labels and grouped
        clusters. The first member of each cluster is the
        highest-neighborhood representative, and each member's label equals
        its cluster index. A comparison form returns exactly what the matrix
        form returns over a matrix filled through the same ``compare``.
        Against ``distance.pdist``, whose batched kernels agree with
        ``compare`` only to about 1e-12, a pair that close to the threshold
        can be decided differently.
    :raises TypeError: If both or neither of ``items`` and ``distance_matrix``
        are given, or ``threshold`` is missing; the arguments fit none of the
        three forms, or ``comparison`` or a keyword this function does not
        take accompanies a matrix or a built comparison; ``num_threads`` or
        ``chunk_size`` is not an integer; ``allow_nonmetric`` is not a bool or
        ``numpy.bool_``; or ``max_graph_bytes`` accompanies a matrix, or is a
        bool or not an integer.
    :raises ValueError: If threshold or a size argument is negative;
        ``similarity=True``; ``max_graph_bytes`` is not positive; the matrix
        is not a metric or the comparison's declared facts refuse it;
        normalizing the items dropped one; or a sparse matrix's cutoff is
        below the threshold.
    :raises MemoryError: If the threshold graph would exceed its limit, with
        a message naming the item and edge counts and the bytes needed; or if
        memory runs out while clustering.
    :raises RuntimeError: If a comparison returns a NaN or infinite distance,
        or changes an item's neighbor count between the two passes.
    """
    items = _input.metric_input(items, distance_matrix, comparison, kwargs, "butina")
    if threshold is MISSING:
        raise TypeError("butina() missing required argument: 'threshold'")
    if similarity:
        raise ValueError("butina() clusters on distances; similarity=True is not supported")
    if threshold < 0.0:
        raise ValueError("Butina threshold must be non-negative")

    # Coerced before the gate, so that an invalid type is reported ahead of an
    # advisory refusal that names a remedy which cannot rescue it.
    num_threads_int = _input.size_argument(num_threads, "num_threads")
    chunk_size_int = _input.size_argument(chunk_size, "chunk_size")
    budget = _input.graph_budget(
        max_graph_bytes, "butina",
        refusal=_input.MATRIX_BUDGET_REFUSAL if isinstance(items, Matrix) else None)
    target = _input.streaming_target(items, comparison, kwargs, "butina", allow_nonmetric)

    options = _cluster.ButinaOptions()
    options.distance_threshold = float(threshold)
    options.reordering = _input.flag(reordering, "reordering")
    options.num_threads = num_threads_int
    options.chunk_size = chunk_size_int
    options.max_graph_bytes = budget
    return _cluster.butina(target, options)


def dbscan(items=MISSING, eps=MISSING, *, distance_matrix=MISSING, min_samples=5,
           comparison=None, similarity=False, num_threads=0, chunk_size=4096,
           allow_nonmetric=False, max_graph_bytes=None, **kwargs):
    """
    Cluster with DBSCAN, from a distance matrix or a comparison.

    :param items: What the distances come from, as for :func:`butina`. The
        comparison forms hold no matrix; they compare every pair twice and
        hold no pairwise structure but the eps-neighbor graph: 16 bytes per
        within-eps pair plus 16 per item on a 64-bit platform.
    :param eps: Maximum distance for two items to be neighbors.
    :param distance_matrix: Keyword alias for ``items`` that accepts only a
        Matrix. Passing both is a TypeError.
    :param min_samples: Minimum self-inclusive neighbor count for a core
        sample.
    :param comparison: Comparison name, such as ``"fingerprint"``, when
        ``items`` is a sequence of items. Its options go in ``**kwargs``.
    :param similarity: Refused when True; eps is a distance.
    :param num_threads: Thread count for threshold graph construction.
    :param chunk_size: Condensed-distance pairs per work unit; 0 selects 4096.
    :param allow_nonmetric: As for :func:`butina`.
    :param max_graph_bytes: The comparison forms only: the most memory the
        eps-neighbor graph may take, in bytes, as for :func:`butina`.
    :param kwargs: Comparison options, with ``comparison=`` only.
    :returns: :class:`DBSCANResult` with labels, clusters, and core sample
        indices. A comparison form returns exactly what the matrix form
        returns over a matrix filled through the same ``compare``.
    :raises TypeError: As for :func:`butina`, with ``eps`` for ``threshold``,
        and if ``min_samples`` is not an integer.
    :raises ValueError: If eps, min_samples, or a size argument is invalid;
        ``similarity=True``; ``max_graph_bytes`` is not positive; the matrix
        is not a metric or the comparison's declared facts refuse it; or
        normalizing the items dropped one.
    :raises MemoryError: If the eps-neighbor graph would exceed its limit, or
        memory runs out while clustering.
    :raises RuntimeError: If a comparison returns a NaN or infinite distance,
        or changes an item's neighbor count between the two passes.
    """
    items = _input.metric_input(items, distance_matrix, comparison, kwargs, "dbscan")
    if eps is MISSING:
        raise TypeError("dbscan() missing required argument: 'eps'")
    if similarity:
        raise ValueError("dbscan() clusters on distances; similarity=True is not supported")
    if eps < 0.0:
        raise ValueError("DBSCAN eps must be non-negative")
    # operator.index refuses None and a float or str, which int() would
    # truncate or parse.
    min_samples_int = operator.index(min_samples)
    if min_samples_int < 1:
        raise ValueError("DBSCAN min_samples must be at least one")

    num_threads_int = _input.size_argument(num_threads, "num_threads")
    chunk_size_int = _input.size_argument(chunk_size, "chunk_size")
    budget = _input.graph_budget(
        max_graph_bytes, "dbscan",
        refusal=_input.MATRIX_BUDGET_REFUSAL if isinstance(items, Matrix) else None)
    target = _input.streaming_target(items, comparison, kwargs, "dbscan", allow_nonmetric)

    options = _cluster.DBSCANOptions()
    options.eps = float(eps)
    options.min_samples = min_samples_int
    options.num_threads = num_threads_int
    options.chunk_size = chunk_size_int
    options.max_graph_bytes = budget
    return _cluster.dbscan(target, options)


# ----------------------------------------------------------------------------
# Sphere exclusion
# ----------------------------------------------------------------------------
_SPHERE_ORDERS = {
    "input": _cluster.SphereOrder_INPUT,
    "neighbors": _cluster.SphereOrder_NEIGHBORS,
}

_SPHERE_ASSIGNMENTS = {
    "first": _cluster.SphereAssignment_FIRST,
    "nearest": _cluster.SphereAssignment_NEAREST,
}

_SPHERE_ORDER_TYPE = (
    "sphere_exclusion() order must be 'input', 'neighbors' or a sequence of ints")


def _sphere_order(order):
    """
    Resolve sphere_exclusion()'s order argument.

    :param order: ``"input"``, ``"neighbors"``, or an iterable of caller
        positions.
    :returns: ``(native_order, positions)``; positions is None unless the
        order is a sequence.
    :raises ValueError: If a string names no order.
    :raises TypeError: If the order is neither a string nor an iterable of
        ints, or an entry is a bool.
    """
    if isinstance(order, str):
        native = _SPHERE_ORDERS.get(order.lower())
        if native is None:
            raise ValueError(
                f"Unknown sphere_exclusion order: {order!r}; expected "
                "'input', 'neighbors' or a sequence of positions")
        return native, None
    try:
        entries = list(order)
    except TypeError:
        raise TypeError(_SPHERE_ORDER_TYPE) from None
    positions = []
    for entry in entries:
        # bool is an int subclass; order=[0, True] is a mistake, not item 1.
        if isinstance(entry, bool):
            raise TypeError(_SPHERE_ORDER_TYPE)
        try:
            positions.append(operator.index(entry))
        except TypeError:
            raise TypeError(_SPHERE_ORDER_TYPE) from None
    return _cluster.SphereOrder_PERMUTATION, positions


def _sphere_native_order(positions, source):
    """
    Map a permutation of caller positions to native indices.

    :param positions: Caller positions from :func:`_sphere_order`.
    :param source: The call's :class:`_input.DiversitySource`.
    :returns: Native indices in the caller's order, dropped positions skipped.
    :raises ValueError: If ``positions`` is not a permutation of every caller
        position, dropped ones included.
    """
    count = source.num_positions
    if len(positions) != count:
        raise ValueError(
            f"sphere_exclusion order has {len(positions)} entries for {count} items")
    seen = set()
    for position in positions:
        if position < 0 or position >= count:
            raise ValueError(
                f"sphere_exclusion order entry {position} is outside the "
                f"item range (0 to {count - 1})")
        if position in seen:
            raise ValueError(f"sphere_exclusion order repeats position {position}")
        seen.add(position)
    if source.positions is None:
        return positions
    native = {kept: index for index, kept in enumerate(source.positions)}
    return [native[position] for position in positions if position in native]


def sphere_exclusion(items, threshold, *, order="input", reordering=False, assignment="first",
                     comparison=None, similarity=False, num_threads=0, chunk_size=4096,
                     max_graph_bytes=None, **kwargs):
    """
    Cluster by sphere exclusion: leader, Butina or DISE, by seed order.

    Centers are taken in ``order``. Each center claims every unclaimed item
    at or within ``threshold`` of it. ``order="input"`` is leader clustering.
    ``order="neighbors"`` is Butina: descending neighbor count, with equal
    counts going to the larger index, and optional ``reordering``. With
    ``assignment="first"`` it equals :func:`butina` on every matrix both
    accept; nearest assignment keeps Butina's centers but may move members.
    A sequence of caller positions is Directed Sphere Exclusion (DISE): for
    example, ``argsort`` of the distances to a reference item. The sequence
    must name every caller position, including positions that normalization
    dropped.

    ``assignment="nearest"`` keeps the centers and moves each other item to
    its nearest center, with ties going to the earlier center.

    Labels, clusters, centers and ``excluded`` refer to the caller's
    positions. On a comparison, ``order="neighbors"`` builds Butina's
    threshold graph in two passes over every pair, as :func:`butina` does,
    and holds no matrix.

    :param items: Matrix, built comparison, or sequence of items.
    :param threshold: Distance threshold; finite and non-negative.
    :param order: ``"input"`` (the default), ``"neighbors"``, or a sequence
        of caller positions.
    :param reordering: Butina's reordering; ``order="neighbors"`` only.
    :param assignment: ``"first"`` (the default) or ``"nearest"``.
    :param comparison: Comparison name, required with a sequence of items.
    :param similarity: Refused when True; the threshold is a distance.
    :param num_threads: Worker threads for the lazy paths and the neighbor
        graph; 0 selects the hardware concurrency.
    :param chunk_size: Items or pairs per work unit, at least one.
    :param max_graph_bytes: ``order="neighbors"`` on a comparison only: the
        most memory the threshold graph may take, in bytes. None applies the
        default limit, the larger of the condensed matrix the graph replaces
        and 1 GiB; a larger graph is refused before it is allocated.
    :param kwargs: Comparison options for a named comparison.
    :returns: A :class:`SphereExclusionResult`.
    :raises TypeError: If the arguments fit none of the three paths, a
        comparison option is unknown, ``order`` is not a string or a sequence
        of ints, or ``reordering`` is a string; or ``max_graph_bytes``
        accompanies a matrix or an order other than ``"neighbors"``, or is a
        bool or not an integer.
    :raises ValueError: On an invalid ``threshold``, ``order``,
        ``assignment``, ``num_threads`` or ``chunk_size``; ``reordering``
        without the neighbor order; ``similarity=True``; sparse storage; an
        empty sequence; a ``max_graph_bytes`` that is not positive; a ROCS
        comparison under the neighbor order; or a matrix or comparison whose
        distances cannot be ranked.
    :raises MemoryError: If the neighbor order's threshold graph would exceed
        its limit, or memory runs out while clustering.
    :raises RuntimeError: If a comparison returns a NaN or infinite distance,
        or changes an item's neighbor count between the threshold graph's two
        passes.

    Example::

        reference = distances_to_reference  # one distance per item
        result = cluster.sphere_exclusion(
            mols, 0.6, comparison="fingerprint",
            order=numpy.argsort(reference, kind="stable"))
        print(result.centers)
    """
    if similarity:
        raise ValueError(
            "sphere_exclusion() clusters on distances; similarity=True is not supported")
    threshold_value = _input.diversity_threshold(threshold)
    order_native, order_positions = _sphere_order(order)
    reordering_value = _input.flag(reordering, "reordering")
    if reordering_value and order_native != _cluster.SphereOrder_NEIGHBORS:
        raise ValueError("sphere_exclusion() reordering requires order='neighbors'")
    assignment_key = assignment.lower() if isinstance(assignment, str) else None
    if assignment_key not in _SPHERE_ASSIGNMENTS:
        raise ValueError(
            f"Unknown sphere_exclusion assignment: {assignment!r}; expected "
            "'first' or 'nearest'")
    num_threads_value = _input.diversity_int(num_threads, "num_threads", 0)
    chunk_size_value = _input.diversity_int(chunk_size, "chunk_size", 1)
    builds_graph = (not isinstance(items, Matrix)
                    and order_native == _cluster.SphereOrder_NEIGHBORS)
    refusal = None
    if isinstance(items, Matrix):
        refusal = _input.MATRIX_BUDGET_REFUSAL
    elif not builds_graph:
        refusal = "only order='neighbors' builds one"
    budget = _input.graph_budget(max_graph_bytes, "sphere_exclusion", refusal=refusal)
    if builds_graph:
        _input.refuse_unrepeatable(items, comparison, "sphere_exclusion")

    source = _input.diversity_source(items, comparison, kwargs, "sphere_exclusion")
    native_order = (None if order_positions is None
                    else _sphere_native_order(order_positions, source))
    if source.matrix is not None:
        _facts.require_comparable(source.matrix, "sphere_exclusion")

    options = _cluster.SphereExclusionOptions()
    options.distance_threshold = threshold_value
    options.order = order_native
    if native_order is not None:
        options.permutation = native_order
    options.reordering = reordering_value
    options.assignment = _SPHERE_ASSIGNMENTS[assignment_key]
    options.num_threads = num_threads_value
    options.chunk_size = chunk_size_value
    options.max_graph_bytes = budget

    native = _cluster.sphere_exclusion(source.target, options)
    return _at_positions(native, source.positions, source.num_positions, source.excluded)


# ----------------------------------------------------------------------------
# k-nearest-neighbor graph
# ----------------------------------------------------------------------------
_INTP_MAX = int(np.iinfo(np.intp).max)


def _knn_check_k(k, size, caller):
    """
    Refuse a neighbor count that does not fit the item count.

    Checked ahead of the native check, whose message names no caller.

    :param k: Coerced neighbor count.
    :param size: Native item count.
    :param caller: Entry point name for the messages.
    :raises ValueError: If there is one item, or k is outside 1..size - 1.
    """
    if size == 0:
        return
    if size == 1:
        raise ValueError(f"{caller}() needs at least two items: a single item has no neighbors")
    if not 1 <= k <= size - 1:
        raise ValueError(
            f"{caller}() k must be between 1 and {size - 1} for {size} items, got {k}")


def _ranking_source(items, comparison, kwargs, caller, k):
    """
    Dispatch the input of a graph-building entry point and gate it for ranking.

    The fact check waits until ``k`` has been checked against the item count,
    and is skipped for no items, which a similarity input may also be.

    :param items: Matrix, built comparison, or sequence of items.
    :param comparison: Comparison name, for the named path.
    :param kwargs: Comparison options; consumed.
    :param caller: Entry point name for the messages.
    :param k: Coerced neighbor count.
    :returns: The call's :class:`_input.DiversitySource`.
    """
    source = _input.diversity_source(items, comparison, kwargs, caller, allow_sparse=True,
                                     defer_comparable_check=True)
    _knn_check_k(k, source.size, caller)
    return source


def _gate_ranking(source, caller):
    """Refuse a non-empty input whose distances cannot be ranked."""
    if source.size == 0:
        return
    if source.matrix is not None:
        _facts.require_comparable(source.matrix, caller)
    else:
        _input.refuse_comparison_facts(source.target, caller)


def knn_graph(items, k, *, comparison=None, similarity=False, num_threads=0, chunk_size=4096,
              **kwargs):
    """
    Find each item's ``k`` nearest other items.

    Each row lists ``k`` items other than its own, ordered by ascending
    (distance, position); equal distances go to the lower position. The
    result does not depend on ``num_threads`` or ``chunk_size``.

    ``items`` selects the path as for :func:`sphere_exclusion`, and sparse
    storage is also accepted. A sparse matrix must hold every pair at or
    within its cutoff, as ``distance.pdist`` with a cutoff produces, and every
    item needs at least ``k`` stored neighbors; raise the cutoff or lower
    ``k`` otherwise. The lazy paths evaluate every ordered pair, N(N-1)
    comparisons, and keep only the graph.

    :param items: Matrix, built comparison, or sequence of items.
    :param k: Neighbors per item, 1 to n - 1.
    :param comparison: Comparison name, required with a sequence of items.
    :param similarity: Refused when True; the graph ranks distances.
    :param num_threads: Worker threads; 0 selects the hardware concurrency.
    :param chunk_size: Pairwise distances per work unit, at least one.
    :param kwargs: Comparison options for a named comparison.
    :returns: A :class:`KNNGraph`.
    :raises TypeError: If the arguments fit none of the three paths, or a
        comparison option is unknown.
    :raises ValueError: On an invalid ``k``, ``num_threads`` or
        ``chunk_size`` (including one item, ``k`` outside 1 to n - 1, or
        ``k`` above the largest NumPy array dimension); ``similarity=True``;
        an empty sequence; a matrix or comparison whose distances cannot be
        ranked; or a sparse item with fewer than ``k`` stored neighbors.
    :raises RuntimeError: If a comparison returns a NaN or infinite distance.

    Example::

        graph = cluster.knn_graph(mols, 5, comparison="fingerprint")
        print(graph.indices[0], graph.distances[0])
    """
    if similarity:
        raise ValueError("knn_graph() ranks distances; similarity=True is not supported")
    k_value = _input.diversity_int(k, "k", 0)
    # The arrays are shaped (rows, k) even with zero rows, and NumPy refuses a
    # dimension above intp's maximum, so a zero-item call cannot accept every
    # size_t k the native layer does.
    if k_value > _INTP_MAX:
        raise ValueError(
            f"knn_graph() k must be at most {_INTP_MAX}, the largest NumPy "
            f"array dimension, got {k_value}")
    num_threads_value = _input.diversity_int(num_threads, "num_threads", 0)
    chunk_size_value = _input.diversity_int(chunk_size, "chunk_size", 1)

    source = _ranking_source(items, comparison, kwargs, "knn_graph", k_value)
    _gate_ranking(source, "knn_graph")

    options = _cluster.KNNGraphOptions()
    options.k = k_value
    options.num_threads = num_threads_value
    options.chunk_size = chunk_size_value
    graph = _cluster.knn_graph(source.target, options)
    graph._set_source(source.positions, source.num_positions, source.excluded)
    return graph


def _graph_k(graph, k, caller):
    """
    Check the ``k`` a caller passed beside a graph.

    :param graph: The :class:`KNNGraph`.
    :param k: The caller's ``k``, or None.
    :param caller: Entry point name for the messages.
    :raises ValueError: If ``k`` is not an integer or differs from the graph's.
    """
    if k is not None:
        k_value = _input.diversity_int(k, "k", 0)
        if k_value != graph.k:
            raise ValueError(f"{caller}() k={k_value} does not match the graph's k={graph.k}")


def _refuse_graph_comparison(comparison, kwargs, caller):
    if comparison is not None or kwargs:
        raise TypeError(
            f"{caller}() takes no comparison or comparison options with a "
            "KNNGraph, which already fixes the neighbors")


# ----------------------------------------------------------------------------
# Jarvis-Patrick
# ----------------------------------------------------------------------------
def _jarvis_patrick_check_kmin(kmin, k, size):
    """
    Refuse a shared-neighbor count no mutual pair can reach.

    :param kmin: Coerced shared-neighbor count.
    :param k: Neighbors per item.
    :param size: Item count; nothing is refused for zero items.
    :raises ValueError: If kmin >= k with items.
    """
    if size and kmin >= k:
        raise ValueError(
            f"jarvis_patrick() kmin must be less than k = {k}, got {kmin}; a "
            "mutual pair shares at most k - 1 neighbors")


def jarvis_patrick(items, *, kmin, k=None, comparison=None, similarity=False, num_threads=0,
                   chunk_size=4096, **kwargs):
    """
    Cluster by the classic Jarvis-Patrick shared-nearest-neighbor rule.

    Items i and j are linked when each is among the other's ``k`` nearest
    items and the two neighbor lists share at least ``kmin`` items; clusters
    are the connected components of the links, and an unlinked item is a
    singleton. Neighbor lists exclude the item itself, so a formulation that
    counts the item among its own neighbors uses ``k + 1`` for this ``k`` and
    ``kmin + 2`` for this ``kmin``.

    ``items`` is a :class:`KNNGraph` from :func:`knn_graph`, or any input
    :func:`knn_graph` accepts, in which case ``k`` is required and the graph
    is built first. ``k`` and ``kmin`` are keyword-only so they cannot be
    swapped by position. With a graph, ``k`` must be omitted or equal
    ``graph.k``, and ``num_threads`` and ``chunk_size`` are validated but
    unused.

    :param items: A KNNGraph, matrix, built comparison, or sequence of items.
    :param kmin: Shared neighbors required to link a mutual pair; below k.
    :param k: Neighbors per item, 1 to n - 1; required unless items is a
        KNNGraph.
    :param comparison: Comparison name, required with a sequence of items.
    :param similarity: Refused when True; the graph ranks distances.
    :param num_threads: Worker threads for the graph; 0 selects the hardware
        concurrency.
    :param chunk_size: Pairwise distances per work unit, at least one.
    :param kwargs: Comparison options for a named comparison.
    :returns: A :class:`JarvisPatrickResult`.
    :raises TypeError: If the arguments fit no path, comparison arguments
        accompany a KNNGraph, or ``k`` is missing with raw input.
    :raises ValueError: On an invalid ``k``, ``kmin``, ``num_threads`` or
        ``chunk_size`` (including ``kmin >= k``); a graph whose ``k`` differs
        from ``k``; ``similarity=True``; an empty sequence; a matrix or
        comparison whose distances cannot be ranked; or a sparse item with
        fewer than ``k`` stored neighbors.
    :raises RuntimeError: If a comparison returns a NaN or infinite distance.

    Example::

        result = cluster.jarvis_patrick(mols, k=6, kmin=3, comparison="fingerprint")
        print(result.clusters)
    """
    if similarity:
        raise ValueError(
            "jarvis_patrick() clusters on distances; similarity=True is not supported")
    kmin_value = _input.diversity_int(kmin, "kmin", 0)
    num_threads_value = _input.diversity_int(num_threads, "num_threads", 0)
    chunk_size_value = _input.diversity_int(chunk_size, "chunk_size", 1)

    if isinstance(items, _cluster.KNNGraph):
        _refuse_graph_comparison(comparison, kwargs, "jarvis_patrick")
        _graph_k(items, k, "jarvis_patrick")
        _jarvis_patrick_check_kmin(kmin_value, items.k, len(items))
        native = _cluster.jarvis_patrick(items, kmin_value)
        return _at_positions(native, *items._source())

    if k is None:
        raise TypeError("jarvis_patrick() requires k= unless items is a KNNGraph")
    k_value = _input.diversity_int(k, "k", 0)
    source = _ranking_source(items, comparison, kwargs, "jarvis_patrick", k_value)
    _jarvis_patrick_check_kmin(kmin_value, k_value, source.size)
    _gate_ranking(source, "jarvis_patrick")

    options = _cluster.JarvisPatrickOptions()
    options.k = k_value
    options.kmin = kmin_value
    options.num_threads = num_threads_value
    options.chunk_size = chunk_size_value
    native = _cluster.jarvis_patrick(source.target, options)
    return _at_positions(native, source.positions, source.num_positions, source.excluded)


# ----------------------------------------------------------------------------
# Leiden
# ----------------------------------------------------------------------------
# leiden labels clusters with int and indexes nodes with uint32_t; this is the
# native INT_MAX limit.
_LEIDEN_MAX_ITEMS = 2147483647


def _leiden_check_size(size):
    """
    Refuse more items than leiden can label.

    :param size: Native item count.
    :raises ValueError: If size exceeds INT_MAX.
    """
    if size > _LEIDEN_MAX_ITEMS:
        raise ValueError(f"leiden() supports at most {_LEIDEN_MAX_ITEMS} items, got {size}")


def _leiden_int(value, name, minimum, maximum):
    """
    Coerce a bounded integer option of leiden().

    :param value: Caller value.
    :param name: Option name for the messages.
    :param minimum: Smallest accepted value.
    :param maximum: Largest accepted value.
    :returns: The coerced int.
    :raises ValueError: If the value is not an integer or is out of range.
    """
    # Bounded here rather than by diversity_int because n_iterations is signed
    # and seed spans the full uint64_t range; SWIG must never see a value it
    # cannot convert.
    if isinstance(value, bool):
        raise ValueError(f"leiden() {name} must be an integer, got {value!r}")
    try:
        coerced = operator.index(value)
    except TypeError:
        raise ValueError(f"leiden() {name} must be an integer, got {value!r}") from None
    if not minimum <= coerced <= maximum:
        raise ValueError(
            f"leiden() {name} must be between {minimum} and {maximum}, got {coerced}")
    return coerced


def _leiden_real(value, name, requirement, accepts):
    """
    Coerce a finite real option of leiden().

    :param value: Caller value.
    :param name: Option name for the messages.
    :param requirement: Phrase completing "must be" in the message.
    :param accepts: Predicate a finite value must also satisfy.
    :returns: The coerced float.
    :raises ValueError: If the value is a bool, not a real number, NaN,
        infinite or refused by accepts.
    """
    if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise ValueError(f"leiden() {name} must be {requirement}, got {value!r}")
    try:
        coerced = float(value)
    except OverflowError:
        # An int beyond double range is the infinity refused below, failing
        # one step earlier.
        coerced = math.inf
    if not (math.isfinite(coerced) and accepts(coerced)):
        raise ValueError(f"leiden() {name} must be {requirement}, got {value!r}")
    return coerced


def _leiden_objective(objective):
    """
    Map an objective name to the native enum, matched exactly.

    :param objective: ``"modularity"`` or ``"cpm"``.
    :returns: The native LeidenObjective constant.
    :raises ValueError: For any other value.
    """
    objectives = {"modularity": _cluster.LeidenObjective_MODULARITY,
                  "cpm": _cluster.LeidenObjective_CPM}
    if not isinstance(objective, str) or objective not in objectives:
        raise ValueError(f"leiden() objective must be 'modularity' or 'cpm', got {objective!r}")
    return objectives[objective]


def leiden(items, *, k=None, objective="modularity", resolution=1.0, prune=1 / 15, theta=0.01,
           n_iterations=-1, seed=0, comparison=None, similarity=False, num_threads=0,
           chunk_size=4096, **kwargs):
    """
    Partition items by Leiden community detection on a shared-neighbor graph.

    The k-nearest-neighbor graph is reweighted by shared-nearest-neighbor
    Jaccard: with N+(i) the ``k`` neighbors of i plus i itself, the edge
    {i, j} weighs s / (2(k + 1) - s) for s = ``|N+(i) & N+(j)|``. Only pairs in
    which one item names the other get an edge, and edges below ``prune``
    are dropped. Leiden (Traag, Waltman and van Eck, 2019) then optimizes
    ``objective`` on that graph; every returned cluster is connected.

    ``items`` is a :class:`KNNGraph` from :func:`knn_graph`, or any input
    :func:`knn_graph` accepts, in which case ``k`` is required and the graph
    is built first. With a graph, ``k`` must be omitted or equal
    ``graph.k``. The same inputs, options and build give the same result,
    whatever ``num_threads`` is.

    :param items: A KNNGraph, matrix, built comparison, or sequence of items.
    :param k: Neighbors per item, 1 to n - 1; required unless items is a
        KNNGraph. Seurat's ``k.param`` is this ``k + 1``.
    :param objective: ``"modularity"`` (Reichardt-Bornholdt, with
        ``resolution``) or ``"cpm"`` (Constant Potts Model).
    :param resolution: Finite and non-negative. Higher values give smaller
        clusters. 1.0 is the modularity default; CPM with Jaccard weights
        typically needs a value well below the median edge weight.
    :param prune: Jaccard weights below this are dropped; in [0, 1).
    :param theta: Randomness of the refinement step; finite and positive.
    :param n_iterations: -1 repeats passes until one changes nothing;
        otherwise exactly that many passes, up to 2**63 - 1.
    :param seed: Seed for the random stream, 0 to 2**64 - 1.
    :param comparison: Comparison name, required with a sequence of items.
    :param similarity: Refused when True; the graph ranks distances.
    :param num_threads: Worker threads for the graph and the weights; 0
        selects the hardware concurrency.
    :param chunk_size: Pairwise distances per work unit, at least one.
    :param kwargs: Comparison options for a named comparison.
    :returns: A :class:`LeidenResult`.
    :raises TypeError: If the arguments fit no path, comparison arguments
        accompany a KNNGraph, or ``k`` is missing with raw input.
    :raises ValueError: On an invalid option; a graph whose ``k`` differs
        from ``k``; ``similarity=True``; more than 2147483647 items; an empty
        sequence; a matrix or comparison whose distances cannot be ranked; or
        a sparse item with fewer than ``k`` stored neighbors.
    :raises RuntimeError: If a comparison returns a NaN or infinite distance.

    Example::

        result = cluster.leiden(mols, k=15, comparison="fingerprint")
        print(result.clusters, result.quality)
    """
    if similarity:
        raise ValueError("leiden() clusters on distances; similarity=True is not supported")
    options = _cluster.LeidenOptions()
    options.objective = _leiden_objective(objective)
    options.resolution = _leiden_real(resolution, "resolution", "finite and non-negative",
                                      lambda value: value >= 0.0)
    options.prune = _leiden_real(prune, "prune", "finite and in [0, 1)",
                                 lambda value: 0.0 <= value < 1.0)
    options.theta = _leiden_real(theta, "theta", "finite and positive",
                                 lambda value: value > 0.0)
    options.n_iterations = _leiden_int(n_iterations, "n_iterations", -1, 2**63 - 1)
    options.seed = _leiden_int(seed, "seed", 0, 2**64 - 1)
    options.num_threads = _input.diversity_int(num_threads, "num_threads", 0)
    options.chunk_size = _input.diversity_int(chunk_size, "chunk_size", 1)

    if isinstance(items, _cluster.KNNGraph):
        _refuse_graph_comparison(comparison, kwargs, "leiden")
        _graph_k(items, k, "leiden")
        _leiden_check_size(len(items))
        native = _cluster.leiden(items, options)
        return _at_positions(native, *items._source())

    if k is None:
        raise TypeError("leiden() requires k= unless items is a KNNGraph")
    k_value = _input.diversity_int(k, "k", 0)
    source = _input.diversity_source(items, comparison, kwargs, "leiden", allow_sparse=True,
                                     defer_comparable_check=True)
    _leiden_check_size(source.size)
    _knn_check_k(k_value, source.size, "leiden")
    _gate_ranking(source, "leiden")

    options.k = k_value
    native = _cluster.leiden(source.target, options)
    return _at_positions(native, source.positions, source.num_positions, source.excluded)
