"""The clustering entry points.

:func:`butina`, :func:`dbscan`, :func:`hdbscan` and :func:`agglomerative`
cluster a matrix or straight from a comparison behind the metric gate, and
:func:`k_medoids` behind the comparability gate. :func:`sphere_exclusion`,
:func:`knn_graph`, :func:`jarvis_patrick` and :func:`leiden` take the same
three inputs and report caller positions when a comparison drops items.
:func:`murcko` takes molecules, and :func:`bitbirch` and its variants a
fingerprint batch. The native functions are looked up on
:mod:`vallis.chem._cluster` at each call.
"""

import math
import operator

import numpy as np

from vallis.chem import _cluster
from vallis.chem.cluster import _input
from vallis.chem.cluster._input import MISSING
from vallis.chem.distance import Matrix, SparseStorage, _facts
from vallis.chem.fingerprint import Batch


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


# ----------------------------------------------------------------------------
# HDBSCAN
# ----------------------------------------------------------------------------
#: Why HDBSCAN from a comparison needs a repeatable comparison.
_HDBSCAN_REASON = "HDBSCAN compares pairs in two passes that must agree"

_HDBSCAN_SELECTION_METHODS = {
    "eom": _cluster.HDBSCANClusterSelectionMethod_EOM,
    "leaf": _cluster.HDBSCANClusterSelectionMethod_LEAF,
}


def hdbscan(items=MISSING, *, distance_matrix=MISSING, min_cluster_size=5, min_samples=None,
            cluster_selection_epsilon=0.0, max_cluster_size=None, alpha=1.0,
            cluster_selection_method="eom", allow_single_cluster=False, comparison=None,
            num_threads=0, chunk_size=64, allow_nonmetric=False, **kwargs):
    """
    Cluster with HDBSCAN, from a distance matrix or a comparison.

    :param items: What the distances come from: a
        :class:`vallis.chem.distance.Matrix` returned by ``distance.pdist``
        (dense or memory-mapped); a built comparison such as
        :class:`vallis.chem.distance.FingerprintComparison`; or a sequence of
        items with ``comparison=``. The comparison forms hold no matrix. One
        pass compares every pair once for the core distances, holding
        ``min_samples - 1`` distances per item; a second pass compares at
        most every pair again to build the spanning tree, holding a few
        numbers per item, and skips the pairs that cannot change it. With
        ``min_samples=1`` there is only the second pass, which then compares
        every pair. Each worker thread also holds one clone of the
        comparison, whose size depends on its family.
    :param distance_matrix: Keyword alias for ``items`` that accepts only a
        Matrix. Passing both is a TypeError.
    :param min_cluster_size: Minimum size for selected clusters.
    :param min_samples: Self-inclusive core-distance neighbor count. Defaults
        to min_cluster_size when omitted.
    :param cluster_selection_epsilon: Epsilon threshold for merging selected
        clusters.
    :param max_cluster_size: Optional maximum selected cluster size.
    :param alpha: Mutual-reachability distance scaling; must be positive.
    :param cluster_selection_method: Cluster selection method, "eom" or "leaf".
    :param allow_single_cluster: Whether the root cluster may be selected.
    :param comparison: Comparison name, such as ``"fingerprint"``, when
        ``items`` is a sequence of items. Its options go in ``**kwargs``.
    :param num_threads: Worker threads. 0 asks for every core for the
        core-distance pass and at most 8 for the spanning-tree pass, which is
        bound by memory traffic and waits for its slowest thread at every
        step, so on a busy machine a smaller explicit value can be faster.
        A comparison that runs OpenEye code gets one worker under an OpenEye
        memory-pool mode that is not thread-safe.
    :param chunk_size: Ceiling on rows per work unit in the matrix form's
        core-distance pass; 0 selects 64. The comparison forms do not read it.
    :param allow_nonmetric: Cluster anyway when the distances are known not
        to satisfy the triangle inequality, or a comparison scores on
        per-pair feature subsets. Does not override the refusals for
        similarity-valued or non-finite distances.
    :param kwargs: Comparison options, with ``comparison=`` only.
    :returns: :class:`HDBSCANResult` with labels, clusters, and
        probabilities. A comparison form returns exactly what the matrix form
        returns over a matrix filled through the same ``compare``, provided
        the comparison is repeatable: ``compare(i, j)`` returns a
        bit-identical value on every call and every clone. ROCS is refused,
        because nothing guarantees that of it. Against ``distance.pdist``,
        whose batched kernels agree with ``compare`` only to about 1e-12,
        distances that close can tie or order differently and change the
        tree.
    :raises TypeError: If both or neither of ``items`` and
        ``distance_matrix`` are given; the arguments fit none of the three
        forms, or ``comparison`` or a keyword this function does not take
        accompanies a matrix or a built comparison; ``min_cluster_size``,
        ``num_threads`` or ``chunk_size`` is not an integer; ``min_samples``
        or ``max_cluster_size`` is neither None nor an integer; or
        ``allow_nonmetric`` is not a bool or ``numpy.bool_``.
    :raises ValueError: If options are invalid, ``alpha`` included when it is
        NaN; ``min_samples`` exceeds the item count; the matrix uses sparse
        storage, holds a NaN or infinite distance, or is not a metric, or the
        comparison's declared facts refuse it; the input is a ROCS
        comparison; normalizing the items dropped one; or a distance divided
        by ``alpha`` is not finite.
    :raises MemoryError: If memory runs out while clustering.
    :raises RuntimeError: If a comparison returns a NaN or infinite distance,
        or a distance from either input is negative, each naming the two
        items. A matrix's non-finite distances are refused earlier, as a
        ValueError.
    """
    # operator.index refuses None and a float or str, which int() would
    # truncate or parse.
    min_cluster_size_int = operator.index(min_cluster_size)
    if min_cluster_size_int < 2:
        raise ValueError("HDBSCAN min_cluster_size must be at least two")
    min_samples_int = 0 if min_samples is None else operator.index(min_samples)
    if min_samples is not None and min_samples_int < 1:
        raise ValueError("HDBSCAN min_samples must be at least one")
    if cluster_selection_epsilon < 0.0:
        raise ValueError("HDBSCAN cluster_selection_epsilon must be non-negative")
    max_cluster_size_int = 0 if max_cluster_size is None else operator.index(max_cluster_size)
    if max_cluster_size is not None and max_cluster_size_int < 1:
        raise ValueError("HDBSCAN max_cluster_size must be at least one")
    # Written as `not alpha > 0` so that NaN, which `alpha <= 0` let through,
    # is refused too.
    if not alpha > 0.0:
        raise ValueError("HDBSCAN alpha must be positive")
    items = _input.metric_input(items, distance_matrix, comparison, kwargs, "hdbscan")

    method_key = str(cluster_selection_method).lower()
    if method_key not in _HDBSCAN_SELECTION_METHODS:
        raise ValueError(
            f"Unknown HDBSCAN cluster_selection_method: {cluster_selection_method!r}")

    # Coerced before the gate, so that an invalid type is reported ahead of an
    # advisory refusal that names a remedy which cannot rescue it.
    num_threads_int = _input.size_argument(num_threads, "num_threads")
    chunk_size_int = _input.size_argument(chunk_size, "chunk_size")

    # The native layer bounds the min_samples it uses, which is
    # min_cluster_size when the caller leaves min_samples unset.
    effective_min_samples = min_cluster_size_int if min_samples is None else min_samples_int
    is_matrix = isinstance(items, Matrix)
    if is_matrix:
        if effective_min_samples > items.num_samples:
            raise ValueError(
                f"HDBSCAN min_samples must be at most the item count ({items.num_samples})")
        # ValueError, not TypeError: the argument's type is right, its
        # storage is not.
        if isinstance(items.storage, SparseStorage):
            raise ValueError(
                "HDBSCAN requires complete pairwise distances; SparseStorage is not supported")

    # Coerced here, so that every local check is answered before a comparison
    # the call will never reach is built.
    cluster_selection_epsilon_float = float(cluster_selection_epsilon)
    alpha_float = float(alpha)
    allow_single_cluster_flag = _input.flag(allow_single_cluster, "allow_single_cluster")

    # Local validation first: allow_nonmetric cannot rescue an unknown
    # selection method, an out-of-range min_samples or sparse storage, so the
    # gate must not pre-empt those messages.
    target = _input.streaming_target(items, comparison, kwargs, "hdbscan", allow_nonmetric,
                                     reason=_HDBSCAN_REASON)
    # A comparison's item count is known once it is built, and is checked
    # before any pair is scored.
    if not is_matrix and effective_min_samples > target.size():
        raise ValueError(
            f"HDBSCAN min_samples must be at most the item count ({target.size()})")

    options = _cluster.HDBSCANOptions()
    options.min_cluster_size = min_cluster_size_int
    options.min_samples = min_samples_int
    options.cluster_selection_epsilon = cluster_selection_epsilon_float
    options.max_cluster_size = max_cluster_size_int
    options.alpha = alpha_float
    options.cluster_selection_method = _HDBSCAN_SELECTION_METHODS[method_key]
    options.allow_single_cluster = allow_single_cluster_flag
    options.num_threads = num_threads_int
    options.chunk_size = chunk_size_int
    return _cluster.hdbscan(target, options)


# ----------------------------------------------------------------------------
# Agglomerative
# ----------------------------------------------------------------------------
#: Why single linkage from a comparison needs a repeatable comparison, worded
#: as the native refusal words it.
_SINGLE_LINKAGE_REASON = (
    "the spanning tree cannot be relied on to come out the same whatever "
    "order the pairs are scored in")

_LINKAGES = {
    "single": _cluster.AgglomerativeLinkageMethod_SINGLE,
    "complete": _cluster.AgglomerativeLinkageMethod_COMPLETE,
    "average": _cluster.AgglomerativeLinkageMethod_AVERAGE,
    "weighted": _cluster.AgglomerativeLinkageMethod_WEIGHTED,
}


def agglomerative(items=MISSING, *, distance_matrix=MISSING, n_clusters=2,
                  distance_threshold=None, linkage="average", compute_full_tree=True,
                  comparison=None, num_threads=0, chunk_size=4096, allow_nonmetric=False,
                  **kwargs):
    """
    Cluster hierarchically, from a distance matrix or, for single linkage, a comparison.

    :param items: What the distances come from: a
        :class:`vallis.chem.distance.Matrix` returned by ``distance.pdist``
        (dense or memory-mapped); or, with ``linkage="single"``, a built
        comparison such as
        :class:`vallis.chem.distance.FingerprintComparison` or a sequence of
        items with ``comparison=``. The comparison forms hold no matrix: the
        spanning tree compares every pair exactly once and holds a few
        numbers per item, plus one clone of the comparison per worker thread.
    :param distance_matrix: Keyword alias for ``items`` that accepts only a
        Matrix. Passing both is a TypeError.
    :param n_clusters: Number of flat clusters when distance_threshold is
        omitted.
    :param distance_threshold: Optional merge-distance cutoff for flat
        clusters.
    :param linkage: Linkage method: "single", "complete", "average", or
        "weighted". Single linkage is built from the minimum spanning tree in
        O(N) memory beyond the input, so merges at a tied height come in the
        tree's order, and an ``n_clusters`` cut that falls inside a tie level
        can return a different, equally valid partition than a
        pairwise-merge implementation. Merge distances and
        ``distance_threshold`` cuts are unaffected.
    :param compute_full_tree: Whether to request full-tree computation.
    :param comparison: Comparison name, such as ``"fingerprint"``, when
        ``items`` is a sequence of items. Its options go in ``**kwargs``.
    :param num_threads: Worker threads. 0 asks for every core for the passes
        that read the input matrix, and at most 8 for the step-by-step part
        of every linkage, which is bound by memory traffic and waits for its
        slowest thread at every step. A larger explicit value is honored
        everywhere, except that a comparison that runs OpenEye code gets one
        worker under an OpenEye memory-pool mode that is not thread-safe.
    :param chunk_size: Rows per work unit when complete, average and weighted
        linkage materialize their distances; single linkage does not read it.
    :param allow_nonmetric: Cluster anyway when the distances are known not to
        satisfy the triangle inequality, or a comparison scores on per-pair
        feature subsets. Does not override the refusals for similarity-valued
        or non-finite distances.
    :param kwargs: Comparison options, with ``comparison=`` only.
    :returns: :class:`AgglomerativeResult` with labels, clusters, children,
        distances, and cluster sizes. A comparison form returns exactly what
        the matrix form returns over a matrix filled through the same
        ``compare``, provided the comparison is repeatable; ROCS is refused.
        Against ``distance.pdist``, whose batched kernels agree with
        ``compare`` only to about 1e-12, distances that close can tie or
        order differently.
    :raises TypeError: If both or neither of ``items`` and
        ``distance_matrix`` are given; the arguments fit none of the three
        forms, or ``comparison`` or a keyword this function does not take
        accompanies a matrix or a built comparison; ``n_clusters``,
        ``num_threads`` or ``chunk_size`` is not an integer; or
        ``allow_nonmetric`` is not a bool or ``numpy.bool_``.
    :raises ValueError: If options are invalid; a comparison form asks for a
        linkage other than single; ``n_clusters`` exceeds the item count
        without a ``distance_threshold``; the matrix uses sparse storage,
        holds a NaN or infinite distance, or is not a metric, or the
        comparison's declared facts refuse it; the input is a ROCS
        comparison; or normalizing the items dropped one.
    :raises MemoryError: If memory runs out while clustering.
    :raises RuntimeError: If a NaN or infinite distance is read from a
        comparison, naming the two items; single linkage is the only linkage
        a comparison reaches. A matrix's non-finite distances are refused
        earlier, as a ValueError, on every linkage.
    """
    items = _input.metric_input(items, distance_matrix, comparison, kwargs, "agglomerative")
    if distance_threshold is None:
        # operator.index refuses None and a float or str, which int() would
        # truncate or parse.
        n_clusters_int = operator.index(n_clusters)
        if n_clusters_int < 1:
            raise ValueError("Agglomerative n_clusters must be at least one")
    if distance_threshold is not None and distance_threshold < 0.0:
        raise ValueError("Agglomerative distance_threshold must be non-negative")
    if distance_threshold is not None and np.isnan(distance_threshold):
        raise ValueError("Agglomerative distance_threshold must not be NaN")

    linkage_key = str(linkage).lower()
    if linkage_key not in _LINKAGES:
        raise ValueError(f"Unknown agglomerative linkage: {linkage!r}")

    # Coerced before the gate, so that an invalid type is reported ahead of an
    # advisory refusal that names a remedy which cannot rescue it.
    if distance_threshold is not None:
        # Here, not above, so an invalid threshold or linkage is still
        # reported first when n_clusters is not the parameter in use.
        n_clusters_int = operator.index(n_clusters)
    num_threads_int = operator.index(num_threads)
    chunk_size_int = operator.index(chunk_size)

    # All three reach size_t option fields, where a negative value would raise
    # OverflowError. n_clusters needs its own check because the "at least
    # one" guard above only runs when distance_threshold is omitted.
    if n_clusters_int < 0:
        raise ValueError("Agglomerative n_clusters must be non-negative")
    if num_threads_int < 0:
        raise ValueError("num_threads must be non-negative")
    if chunk_size_int < 0:
        raise ValueError("chunk_size must be non-negative")

    is_matrix = isinstance(items, Matrix)
    # ValueError, not TypeError: the argument's type is right, its storage is
    # not.
    if is_matrix and isinstance(items.storage, SparseStorage):
        raise ValueError(
            "Agglomerative clustering requires complete pairwise distances; "
            "SparseStorage is not supported")

    # The native rule: chunk_size == 0 is refused here, where butina and
    # dbscan read it as the default.
    if chunk_size_int == 0:
        raise ValueError("Agglomerative chunk_size must be at least one")

    # The native bound on n_clusters applies only without a
    # distance_threshold, because a threshold cut ignores n_clusters.
    if is_matrix and distance_threshold is None and n_clusters_int > items.num_samples:
        raise ValueError(
            f"Agglomerative n_clusters must be at most the item count ({items.num_samples})")

    # Before the build: complete, average and weighted linkage update cluster
    # distances that no single pass over the pairs can supply.
    if not is_matrix and linkage_key != "single":
        raise ValueError(
            "agglomerative() clusters a comparison only with linkage='single'; "
            f"{linkage_key} linkage needs a matrix. Pass linkage='single', or "
            "compute the matrix with pdist() and pass that instead")

    distance_threshold_float = -1.0 if distance_threshold is None else float(distance_threshold)
    compute_full_tree_flag = _input.flag(compute_full_tree, "compute_full_tree")

    # Local validation first: allow_nonmetric cannot rescue a bad n_clusters,
    # distance_threshold, linkage or sparse storage, so the gate must not
    # pre-empt those messages. The checks run in the order the native call
    # applies them, so the first reason is the same whichever layer reports it.
    target = _input.streaming_target(items, comparison, kwargs, "agglomerative",
                                     allow_nonmetric, reason=_SINGLE_LINKAGE_REASON)
    if not is_matrix and distance_threshold is None and n_clusters_int > target.size():
        raise ValueError(
            f"Agglomerative n_clusters must be at most the item count ({target.size()})")

    options = _cluster.AgglomerativeOptions()
    options.n_clusters = n_clusters_int
    options.distance_threshold = distance_threshold_float
    options.linkage = _LINKAGES[linkage_key]
    options.compute_full_tree = compute_full_tree_flag
    options.num_threads = num_threads_int
    options.chunk_size = chunk_size_int
    return _cluster.agglomerative(target, options)


# ----------------------------------------------------------------------------
# k-medoids
# ----------------------------------------------------------------------------
#: Why a matrix takes no comparison budget.
_MATRIX_COMPARISON_REFUSAL = "a distance matrix is read as it is, with no pair left to score"

#: Why k-medoids from a comparison needs a repeatable comparison, worded as
#: the native refusal words it.
_KMEDOIDS_REASON = ("the many passes k-medoids makes over a pair cannot be "
                    "relied on to see the same distance")

_KMEDOIDS_INITS = {
    "build": _cluster.KMedoidsInit_BUILD,
    "farthest_first": _cluster.KMedoidsInit_FARTHEST_FIRST,
    "explicit": _cluster.KMedoidsInit_EXPLICIT,
}


def k_medoids(items=MISSING, *, distance_matrix=MISSING, n_clusters=2, init="build",
              initial_medoids=None, max_iterations=100, comparison=None, num_threads=0,
              chunk_size=4096, max_comparisons=None, **kwargs):
    """
    Cluster with k-medoids (PAM), from a distance matrix or a comparison.

    Places exactly ``n_clusters`` medoids, each a real member of the input,
    minimizing the sum of every item's distance to its assigned medoid. Every
    item receives a label; ``-1`` is never emitted.

    The comparison forms hold no matrix and so need no ``O(N^2)`` memory;
    their auxiliary arrays are ``O(n_clusters * item count)``. They pay for
    that in repeated work, scoring every pair again on each pass: one pass
    per BUILD step, one per swap iteration -- including the final scan that
    finds no improving swap and ends the loop -- and ``n_clusters`` more for
    the verification, where the matrix form reads each pair from storage
    once. ``max_comparisons`` bounds that work.

    Unlike :func:`butina`, :func:`dbscan`, :func:`hdbscan` and
    :func:`agglomerative`, this function does **not** require a metric and
    takes no ``allow_nonmetric`` parameter. PAM's objective is a sum of
    distances and its swap step compares two such sums, so no step appeals to
    the triangle inequality and there is nothing for a flag to override. A
    Dice or Tanimoto matrix clusters here with no override at all.

    That creates one asymmetry worth knowing about in advance: ``report``
    *does* assume a metric, so a matrix this function accepted may be refused
    by the report unless you pass ``allow_nonmetric=True`` there.

    :param items: What the distances come from: a
        :class:`vallis.chem.distance.Matrix` returned by ``distance.pdist``;
        a built comparison such as
        :class:`vallis.chem.distance.FingerprintComparison`; or a sequence of
        items with ``comparison=``.
    :param distance_matrix: Keyword alias for ``items`` that accepts only a
        Matrix. Passing both is a TypeError.
    :param n_clusters: Number of medoids to place; must be in [1, item count].
    :param init: Initialization strategy: "build" (greedy PAM BUILD),
        "farthest_first" (deterministic MaxMin), or "explicit"
        (use ``initial_medoids``). Case-insensitive.
    :param initial_medoids: Starting medoid indices; a non-empty sequence is
        required when ``init="explicit"`` and refused otherwise. An empty
        sequence is refused under every ``init``, being indistinguishable
        from omitting the option.
    :param max_iterations: Swap iterations before giving up. Reaching the cap
        is not an error: the result is valid and ``converged`` is False.
    :param comparison: Comparison name, such as ``"fingerprint"``, when
        ``items`` is a sequence of items. Its options go in ``**kwargs``.
    :param num_threads: Worker threads; 0 auto-detects hardware concurrency.
    :param chunk_size: Items per work unit in the parallelized swap scan.
    :param max_comparisons: The comparison forms only: the most pair
        comparisons a streamed run may make, counting one pass over every
        pair as ``N * (N - 1)``. None applies the native default. The work no
        run can avoid -- the initializer, the medoid column cache, one scan
        for a swap and one verification pass -- is priced before any pair is
        scored and the call refused if it exceeds the budget:
        ``init="build"`` spends ``n_clusters`` passes initializing where
        ``init="farthest_first"`` spends one, and both then pay the scan's one
        and the verification's ``n_clusters``, so the floors are
        ``2 * n_clusters + 1`` passes against ``n_clusters + 2``. A refusal
        prices the floor for the ``n_clusters`` asked for, and one under
        ``init="build"`` prices farthest-first's floor beside it, unless the
        two come out equal, as they do at ``n_clusters == 1``. Within the
        budget the swap loop stops between passes once it is spent, reporting
        ``converged=False`` with ``n_iterations`` below ``max_iterations``.
        The bound is a brake rather than a ceiling: it is accurate to within
        an additive ``O(n_clusters * item count)``.
    :param kwargs: Comparison options, with ``comparison=`` only.
    :returns: :class:`KMedoidsResult` with labels, clusters, medoids, cost,
        iteration count, and convergence. A comparison form returns exactly
        what the matrix form returns over a matrix filled through the same
        ``compare``. Against ``distance.pdist``, whose batched kernels agree
        with ``compare`` only to about 1e-12, a cost that close to a tie can
        be decided differently.
    :raises TypeError: If both or neither of ``items`` and
        ``distance_matrix`` are given; the arguments fit none of the three
        forms, or ``comparison`` or a keyword this function does not take
        accompanies a matrix or a built comparison; an integer argument is
        not an integer; or ``max_comparisons`` accompanies a matrix, or is a
        bool or not an integer.
    :raises ValueError: If options are invalid (including negative or
        oversized integers for max_iterations/num_threads/chunk_size), the
        matrix uses sparse storage, the matrix is not comparable or the
        comparison's declared facts refuse it, normalizing the items dropped
        one, ``max_comparisons`` is not positive, or the comparisons no run
        can avoid exceed it.
    :raises IndexError: If an explicit medoid index is outside the input.
    :raises RuntimeError: If a streamed comparison returns a distance that is
        not finite.

    Example::

        dm = distance.pdist(mols, "fingerprint", metric="dice")
        result = cluster.k_medoids(dm, n_clusters=10)
        for label, medoid in enumerate(result.medoids):
            print(label, mols[medoid].GetTitle())
    """
    items = _input.metric_input(items, distance_matrix, comparison, kwargs, "k_medoids")
    is_matrix = isinstance(items, Matrix)

    # An unrecognized init is deliberately not refused here. Its row is the
    # last one in the native table, so refusing it first would make
    # k_medoids(dm, init="bogus", chunk_size=0) report the init where the
    # native call reports the chunk size. It is reported below, in its place.
    init_key = str(init).lower()

    # Coerced before the gate, so that an invalid type is reported ahead of an
    # advisory refusal that names a remedy which cannot rescue it.
    # operator.index() accepts int, bool and numpy integers and refuses
    # float/str/None; int() would silently truncate 2.5 to two clusters.
    n_clusters_int = operator.index(n_clusters)
    max_iterations_int = operator.index(max_iterations)
    num_threads_int = operator.index(num_threads)
    chunk_size_int = operator.index(chunk_size)

    if initial_medoids is None:
        seeds = []
    else:
        try:
            seeds = [operator.index(index) for index in initial_medoids]
        except TypeError as error:
            raise TypeError("k_medoids() initial_medoids must be a sequence of ints") from error
        # Tested after materializing, since a generator has no length, and
        # ahead of the init-mismatch and count checks, so an explicit
        # initialization reports the empty sequence rather than a count that
        # happens to disagree.
        if not seeds:
            raise ValueError(
                "K-medoids initial_medoids= was given as an empty sequence, "
                "which cannot be told apart from never passing it. Pass the "
                "medoid indices you want, or omit initial_medoids= to let "
                "init= choose.")

    # All four reach size_t option fields, where a negative value or an
    # oversized positive would raise OverflowError. Zero stays legal for
    # num_threads: it means "choose for me". They are checked before the gate
    # so an oversized value cannot hide behind an advisory refusal.
    if n_clusters_int < 0:
        raise ValueError("K-medoids n_clusters must be non-negative")
    if max_iterations_int < 0:
        raise ValueError("K-medoids max_iterations must be non-negative")
    if max_iterations_int > _input.SIZE_T_MAX:
        raise ValueError("K-medoids max_iterations exceeds size_t maximum")
    if num_threads_int < 0:
        raise ValueError("num_threads must be non-negative")
    if num_threads_int > _input.SIZE_T_MAX:
        raise ValueError("num_threads exceeds size_t maximum")
    if chunk_size_int < 0:
        raise ValueError("chunk_size must be non-negative")
    if chunk_size_int > _input.SIZE_T_MAX:
        raise ValueError("chunk_size exceeds size_t maximum")
    if any(index < 0 for index in seeds):
        raise ValueError("K-medoids initial_medoids must be non-negative")

    # With the argument-shape checks rather than in the mirror below: the
    # native storage overload ignores the field instead of refusing it, so
    # nothing else would tell a caller that the budget they set does not
    # apply.
    budget = _input.comparison_budget(
        max_comparisons, "k_medoids",
        refusal=_MATRIX_COMPARISON_REFUSAL if is_matrix else None)

    # Every native check below is mirrored here, in the order the native call
    # applies them and before the gate, so that the first reason a caller
    # sees is the same whichever layer reports it, and an index outside the
    # input is the IndexError this function documents.

    # ValueError, not TypeError: the argument's type is right, its storage is
    # not.
    if is_matrix and isinstance(items.storage, SparseStorage):
        raise ValueError(
            "K-medoids clustering requires complete pairwise distances; "
            "SparseStorage is not supported")
    if chunk_size_int == 0:
        raise ValueError("K-medoids chunk_size must be at least one")
    if max_iterations_int == 0:
        raise ValueError("K-medoids max_iterations must be at least one")
    if n_clusters_int == 0:
        raise ValueError("K-medoids n_clusters must be at least one")

    # Here, between the rows of the mirror that need no item count and those
    # that do: a named comparison has no count until it is built, and
    # building it any earlier would charge a bad chunk_size for a comparison
    # the call will never use. allow_sparse: the matrix path refuses sparse
    # storage above, earlier and with its own message. refuse_dropped:
    # medoids are reported as caller positions, which a dropped item would
    # shift.
    _input.refuse_unrepeatable(items, comparison, "k_medoids", _KMEDOIDS_REASON)
    source = _input.diversity_source(items, comparison, kwargs, "k_medoids", allow_sparse=True,
                                     refuse_dropped=True)

    if n_clusters_int > source.size:
        raise ValueError(f"K-medoids n_clusters must be at most the item count ({source.size})")
    if init_key != "explicit":
        if seeds:
            raise ValueError("K-medoids initial_medoids requires an explicit initialization")
    else:
        if len(seeds) != n_clusters_int:
            raise ValueError("K-medoids initial_medoids must hold exactly n_clusters indices")
        for index in seeds:
            if index >= source.size:
                raise IndexError("K-medoids initial_medoids index is outside the storage range")
        if len(set(seeds)) != len(seeds):
            raise ValueError("K-medoids initial_medoids must be unique")
    # Last, mirroring the last row of the native table.
    if init_key not in _KMEDOIDS_INITS:
        raise ValueError(
            f"Unknown k-medoids init: {init!r}; expected 'build', "
            "'farthest_first', or 'explicit'")

    # require_comparable, not require_metric: PAM never appeals to the
    # triangle inequality, so refusing a matrix for violating it would be
    # over-refusal. Its subset_scored refusal matters here, because PAM adds
    # the incomparable numbers up. A comparison is judged on its declared
    # facts instead, inside the dispatch above.
    if source.matrix is not None:
        _facts.require_comparable(source.matrix, "k_medoids")

    options = _cluster.KMedoidsOptions()
    options.n_clusters = n_clusters_int
    options.init = _KMEDOIDS_INITS[init_key]
    if seeds:
        options.initial_medoids = seeds
    options.max_iterations = max_iterations_int
    options.num_threads = num_threads_int
    options.chunk_size = chunk_size_int
    options.max_comparisons = budget
    # The budget refusal the native call alone can make, since it prices this
    # call's initializer floors, is a std::invalid_argument and so already
    # the ValueError this function documents.
    return _cluster.k_medoids(source.target, options)


# ----------------------------------------------------------------------------
# Murcko scaffolds
# ----------------------------------------------------------------------------
_SCAFFOLD_TYPES = {
    "framework": _cluster.ScaffoldType_FRAMEWORK,
    "generic": _cluster.ScaffoldType_GENERIC,
}


def _murcko_options(mols, scaffold, num_threads, caller):
    """
    Validate the Murcko keywords and build the native options.

    The native checks are mirrored here, before the call, so that each
    refusal names the public function. The scaffold level is judged before
    the input, matching the native order; ``num_threads`` has no native check
    to mirror -- the native layer clamps rather than refuses -- and is only
    bounded here to what a ``size_t`` can hold.

    :param mols: The caller's molecule list, judged only for type and
        emptiness.
    :param scaffold: Scaffold level name; case-insensitive.
    :param num_threads: Worker thread request.
    :param caller: Public function name, for the messages.
    :returns: A populated native ``MurckoOptions``.
    :raises TypeError: If ``scaffold`` is not a string, ``mols`` is not a
        list, or ``num_threads`` is not index-coercible.
    :raises ValueError: If ``scaffold`` is not a known level, ``mols`` is
        empty, or ``num_threads`` is negative or larger than a ``size_t``.
    """
    if not isinstance(scaffold, str):
        raise TypeError(f"{caller}() scaffold must be a string")
    key = scaffold.lower()
    if key not in _SCAFFOLD_TYPES:
        raise ValueError(
            f"Unknown Murcko scaffold type: {scaffold!r}; expected 'framework' or 'generic'")
    # The molecule-list conversion accepts only a list (PyList_Check), and
    # refuses anything else with a message that names neither this function
    # nor the argument, so the check is mirrored here with one that does.
    #
    # list.__len__ rather than ``not mols``: the conversion reads the list's
    # own size through PyList_AsTuple, which an overridden __len__ on a list
    # subclass does not change, so a subclass reporting a length it does not
    # have must be judged by its real one.
    if not isinstance(mols, list):
        raise TypeError(f"{caller}() requires a list of molecules")
    if list.__len__(mols) == 0:
        raise ValueError(f"{caller}() requires at least one molecule")

    num_threads_int = operator.index(num_threads)
    if num_threads_int < 0:
        raise ValueError("num_threads must be non-negative")
    if num_threads_int > _input.SIZE_T_MAX:
        raise ValueError("num_threads exceeds size_t maximum")

    options = _cluster.MurckoOptions()
    options.scaffold = _SCAFFOLD_TYPES[key]
    options.num_threads = num_threads_int
    return options


def murcko_scaffolds(mols, *, scaffold="framework", num_threads=0):
    """
    Compute the Bemis-Murcko scaffold of each molecule.

    Returns one canonical SMILES per molecule, in input order, suitable for
    passing straight to ``scaffold_agreement`` or to the ``scaffold_labels=``
    argument of the representative functions.

    A molecule with no ring system yields ``''``, which is the "missing
    scaffold" convention those consumers already use. A molecule that *has*
    rings but from which no framework can be extracted is an error rather
    than an empty string.

    Three normalizations are applied, all of them so that scaffold identity
    is string identity. Stereochemistry is dropped, because deleting
    sidechains can orphan a stereocenter and leave a configuration that means
    nothing; enantiomers and diastereomers therefore share a scaffold.
    Explicit hydrogens are suppressed, so an SD-file molecule and the same
    molecule read from SMILES agree. Hydrogen counts and formal charges are
    recomputed on the atoms the cut touched, because removing a sidechain
    takes its bond order with it; diphenyl sulfone, diphenyl sulfoxide and
    diphenyl sulfide therefore share one framework scaffold, as their carbon
    analogues already did, while a charged ring atom whose bonds all survive
    keeps its charge. Nothing else is standardized: there is no salt
    stripping and no largest-component selection. An acyclic counter-ion
    contributes no framework, so most salt forms already match the free base;
    a counter-ion that *also* carries a ring -- a tosylate or besylate --
    yields one ``.``-joined scaffold that will not. Strip salts first if you
    want the parent scaffold of those.

    Input molecules are never modified.

    :param mols: List of OEMolBase molecules.
    :param scaffold: ``"framework"`` for the classic Bemis-Murcko scaffold --
        ring systems plus their linkers -- or ``"generic"`` to reduce that
        framework to its topology, every heavy atom carbon and every bond
        single. Case-insensitive.
    :param num_threads: Worker threads; 0 auto-detects hardware concurrency.
        An over-large value is clamped, not refused. Extraction runs serially
        whatever this value is when the OpenEye memory-pool mode is not
        thread-safe.
    :returns: Scaffold SMILES, one per molecule, in input order.
    :raises TypeError: If ``scaffold`` is not a string, ``num_threads`` is
        not an integer, or ``mols`` is not a list of OEMolBase molecules.
    :raises ValueError: If ``scaffold`` is not ``"framework"`` or
        ``"generic"``, ``mols`` is empty, or ``num_threads`` is negative or
        exceeds a ``size_t``.
    :raises RuntimeError: If a ring-containing molecule yields no framework.
        The message names the first such molecule's index.
    """
    options = _murcko_options(mols, scaffold, num_threads, "murcko_scaffolds")
    return list(_cluster.murcko_scaffolds(mols, options))


def murcko(mols, *, scaffold="framework", num_threads=0):
    """
    Cluster molecules by Bemis-Murcko scaffold identity.

    Two molecules share a cluster exactly when their scaffolds canonicalize
    to the same non-empty SMILES. Unlike :func:`butina` and the other
    distance-driven algorithms, this one takes molecules rather than a
    distance matrix -- there is no distance in it -- following the same rule
    as :func:`bitbirch`, whose first argument is a fingerprint batch.

    Labels come from sorting the distinct non-empty scaffold strings, so two
    runs over permuted inputs give the same label to the same scaffold.
    Acyclic molecules are noise: they carry ``-1``, appear in ``scaffolds``
    as ``''``, and belong to no cluster.

    Every normalization and caveat on :func:`murcko_scaffolds` applies here
    unchanged, including the salt-stripping one.

    :param mols: List of OEMolBase molecules.
    :param scaffold: ``"framework"`` (default) or ``"generic"``;
        case-insensitive. See :func:`murcko_scaffolds`.
    :param num_threads: Worker threads; 0 auto-detects hardware concurrency.
    :returns: :class:`MurckoResult` with labels, clusters, per-item
        ``scaffolds`` and the sorted ``cluster_scaffolds``.
    :raises TypeError: If ``scaffold`` is not a string, ``num_threads`` is
        not an integer, or ``mols`` is not a list of OEMolBase molecules.
    :raises ValueError: If ``scaffold`` is not ``"framework"`` or
        ``"generic"``, ``mols`` is empty, or ``num_threads`` is negative or
        exceeds a ``size_t``.
    :raises RuntimeError: If a ring-containing molecule yields no framework.
    """
    options = _murcko_options(mols, scaffold, num_threads, "murcko")
    return _cluster.murcko(mols, options)


# ----------------------------------------------------------------------------
# BitBirch
# ----------------------------------------------------------------------------
_MERGE_CRITERIA = {
    "radius": _cluster.BitBirchMergeCriterion_RADIUS,
    "diameter": _cluster.BitBirchMergeCriterion_DIAMETER,
    "tolerance": _cluster.BitBirchMergeCriterion_TOLERANCE,
    "tolerance_tough": _cluster.BitBirchMergeCriterion_TOLERANCE_TOUGH,
}

_BITBIRCH_MODES = {
    "strict_parity": _cluster.BitBirchMode_STRICT_PARITY,
    "fast": _cluster.BitBirchMode_FAST,
}


def _bitbirch_merge_criterion(value):
    key = str(value).lower()
    if key not in _MERGE_CRITERIA:
        raise ValueError(f"Unknown BitBirch merge_criterion: {value!r}")
    return _MERGE_CRITERIA[key]


def _bitbirch_mode(value):
    key = str(value).lower()
    if key not in _BITBIRCH_MODES:
        raise ValueError(f"Unknown BitBirch mode: {value!r}")
    return _BITBIRCH_MODES[key]


def _require_batch(fingerprints, function_name):
    """Refuse anything but a :class:`vallis.chem.fingerprint.Batch`."""
    if not isinstance(fingerprints, Batch):
        raise TypeError(f"{function_name}() expects a fingerprint.Batch")


def _bitbirch_threads(num_threads):
    # A negative value would reach the size_t option field and raise
    # OverflowError there.
    num_threads_int = operator.index(num_threads)
    if num_threads_int < 0:
        raise ValueError("num_threads must be non-negative")
    return num_threads_int


def bitbirch(fingerprints, *, threshold=0.65, branching_factor=50, merge_criterion="diameter",
             tolerance=0.05, singly=True, mode="strict_parity", num_threads=0):
    """
    Cluster dense binary fingerprints using BitBirch.

    :param fingerprints: :class:`vallis.chem.fingerprint.Batch` of dense
        binary fingerprints.
    :param threshold: Similarity threshold used by the merge criterion.
    :param branching_factor: Maximum number of subclusters per tree node.
    :param merge_criterion: "radius", "diameter", "tolerance", or
        "tolerance_tough".
    :param tolerance: Tolerance penalty for tolerance-based criteria.
    :param singly: Whether to skip parent-pointer maintenance for the faster
        single-pass reference behavior.
    :param mode: "strict_parity" (default, exact reference parity) or
        "fast". Fast partitions the input, fits chunk trees in parallel, and
        merges them; its output is deterministic and independent of
        num_threads, may differ from strict cluster shapes, and is
        byte-identical to strict for small inputs.
    :param num_threads: Thread count for parallel-safe phases.
    :returns: :class:`BitBirchResult` with labels, clusters, centroids, and
        cluster sizes.
    :raises TypeError: If fingerprints is not a
        :class:`vallis.chem.fingerprint.Batch`, or ``branching_factor`` or
        ``num_threads`` is not an integer.
    :raises ValueError: If an option is invalid, or ``num_threads`` is
        negative.
    """
    _require_batch(fingerprints, "bitbirch")
    if threshold < 0.0:
        raise ValueError("BitBirch threshold must be non-negative")
    # operator.index refuses None and a float or str, which int() would
    # truncate or parse.
    branching_factor_int = operator.index(branching_factor)
    if branching_factor_int < 1:
        raise ValueError("BitBirch branching_factor must be at least one")
    if tolerance < 0.0:
        raise ValueError("BitBirch tolerance must be non-negative")

    options = _cluster.BitBirchOptions()
    options.threshold = float(threshold)
    options.branching_factor = branching_factor_int
    options.merge_criterion = _bitbirch_merge_criterion(merge_criterion)
    options.tolerance = float(tolerance)
    options.singly = _input.flag(singly, "singly")
    options.mode = _bitbirch_mode(mode)
    options.num_threads = _bitbirch_threads(num_threads)
    return _cluster.bitbirch(fingerprints, options)


def bitbirch_recluster(fingerprints, *, initial_threshold=0.65, second_threshold=0.7,
                       second_tolerance=0.0, branching_factor=50, mode="strict_parity",
                       num_threads=0):
    """
    Cluster dense binary fingerprints using two-stage BitBirch reclustering.

    :param fingerprints: :class:`vallis.chem.fingerprint.Batch` of dense
        binary fingerprints.
    :param initial_threshold: Diameter threshold for the first pass.
    :param second_threshold: Tolerance threshold for the second pass.
    :param second_tolerance: Tolerance penalty for the second pass.
    :param branching_factor: Maximum number of subclusters per tree node.
    :param mode: "strict_parity" (default, exact reference parity) or
        "fast". Fast partitions the input, fits chunk trees in parallel, and
        merges them; its output is deterministic and independent of
        num_threads, may differ from strict cluster shapes, and is
        byte-identical to strict for small inputs.
    :param num_threads: Thread count for parallel-safe phases.
    :returns: :class:`BitBirchResult` with labels, clusters, centroids, and
        cluster sizes.
    :raises TypeError: If fingerprints is not a
        :class:`vallis.chem.fingerprint.Batch`, or ``branching_factor`` or
        ``num_threads`` is not an integer.
    :raises ValueError: If an option is invalid, or ``num_threads`` is
        negative.
    """
    _require_batch(fingerprints, "bitbirch_recluster")
    if initial_threshold < 0.0 or second_threshold < 0.0:
        raise ValueError("BitBirch reclustering thresholds must be non-negative")
    if second_tolerance < 0.0:
        raise ValueError("BitBirch reclustering tolerance must be non-negative")
    # operator.index refuses None and a float or str, which int() would
    # truncate or parse.
    branching_factor_int = operator.index(branching_factor)
    if branching_factor_int < 1:
        raise ValueError("BitBirch branching_factor must be at least one")

    options = _cluster.BitBirchReclusteringOptions()
    options.initial_threshold = float(initial_threshold)
    options.second_threshold = float(second_threshold)
    options.second_tolerance = float(second_tolerance)
    options.branching_factor = branching_factor_int
    options.mode = _bitbirch_mode(mode)
    options.num_threads = _bitbirch_threads(num_threads)
    return _cluster.bitbirch_recluster(fingerprints, options)


def bitbirch_refine(fingerprints, *, threshold=0.65, branching_factor=50,
                    merge_criterion="diameter", tolerance=0.05, singly=False,
                    redistribute_largest_cluster=False, reassign_top_clusters=0,
                    mode="strict_parity", num_threads=0):
    """
    Fit BitBirch and apply requested refinement passes.

    :param fingerprints: :class:`vallis.chem.fingerprint.Batch` of dense
        binary fingerprints.
    :param threshold: Similarity threshold used by the merge criterion.
    :param branching_factor: Maximum number of subclusters per tree node.
    :param merge_criterion: "radius", "diameter", "tolerance", or
        "tolerance_tough".
    :param tolerance: Tolerance penalty for tolerance-based criteria.
    :param singly: Whether to skip parent-pointer maintenance during the fit.
    :param redistribute_largest_cluster: Whether to redistribute molecules
        from the largest cluster after fitting.
    :param reassign_top_clusters: Number of largest clusters to reassign by
        centroid similarity. Use zero to disable reassignment.
    :param mode: "strict_parity" or "fast"; refinement always runs the
        strict-parity path. The fast partition-merge path is not applied to
        refine because its prune/reassign passes are order-sensitive.
    :param num_threads: Thread count for parallel-safe refinement scoring.
    :returns: :class:`BitBirchResult` with labels, clusters, centroids, and
        cluster sizes, every cluster holding at least one member. A leaf
        subcluster is dropped rather than reported when the prune pass
        empties it, and when reassignment leaves it starved because its
        centroid won no members. Both diverge from the Python reference
        deliberately: it reports the pruned one as an empty cluster, and on
        reassignment it writes the centroids that won members into the first
        selected subclusters in order and leaves the rest untouched, so with
        ``s`` starved centroids its last ``s`` selected subclusters keep
        members it has already placed in another cluster, unless they were
        empty to begin with. Clusters are ordered by member count, largest
        first, so a dropped one is trailing and no label is renumbered.
    :raises TypeError: If fingerprints is not a
        :class:`vallis.chem.fingerprint.Batch`, or ``branching_factor``,
        ``reassign_top_clusters`` or ``num_threads`` is not an integer.
    :raises ValueError: If an option is invalid, or ``num_threads`` or
        ``reassign_top_clusters`` is negative.
    """
    _require_batch(fingerprints, "bitbirch_refine")
    if threshold < 0.0:
        raise ValueError("BitBirch threshold must be non-negative")
    # operator.index refuses None and a float or str, which int() would
    # truncate or parse.
    branching_factor_int = operator.index(branching_factor)
    if branching_factor_int < 1:
        raise ValueError("BitBirch branching_factor must be at least one")
    if tolerance < 0.0:
        raise ValueError("BitBirch tolerance must be non-negative")
    # Its native range check is an equality, which a non-integer can pass, so
    # coercing and checking it here refuses a non-integer or negative value
    # ahead of the checks below.
    reassign_top_clusters_int = operator.index(reassign_top_clusters)
    if reassign_top_clusters_int < 0:
        raise ValueError("BitBirch reassign_top_clusters must be non-negative")
    if reassign_top_clusters_int == 1:
        raise ValueError("BitBirch reassign_top_clusters must be zero or at least two")
    if redistribute_largest_cluster and singly:
        raise ValueError("BitBirch redistribute_largest_cluster requires singly=False")

    fit_options = _cluster.BitBirchOptions()
    fit_options.threshold = float(threshold)
    fit_options.branching_factor = branching_factor_int
    fit_options.merge_criterion = _bitbirch_merge_criterion(merge_criterion)
    fit_options.tolerance = float(tolerance)
    fit_options.singly = _input.flag(singly, "singly")
    fit_options.mode = _bitbirch_mode(mode)
    num_threads_int = _bitbirch_threads(num_threads)
    fit_options.num_threads = num_threads_int

    options = _cluster.BitBirchRefinementOptions()
    options.fit_options = fit_options
    options.redistribute_largest_cluster = _input.flag(
        redistribute_largest_cluster, "redistribute_largest_cluster")
    options.reassign_top_clusters = reassign_top_clusters_int
    options.num_threads = num_threads_int
    return _cluster.bitbirch_refine(fingerprints, options)
