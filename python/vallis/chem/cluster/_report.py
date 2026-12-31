"""Quality reports, partition agreement and cluster representatives.

:func:`report` scores a clustering against its distances, in any of the three
input forms the clustering functions take, and :func:`isim_report` against
binary fingerprints in time linear in their number. :func:`compare_reports`
sets reports side by side. :func:`partition_agreement` and
:func:`scaffold_agreement` score two labelings of the same items, and
:func:`representative`, :func:`rank_representatives` and
:func:`select_representatives` choose members of one cluster.

A function that takes a result reads its ``labels`` (and ``clusters``) as
Python holds them, so a label edited in place counts, and a result built by
hand or unpickled is read as given. The native functions are looked up on
:mod:`vallis.chem._cluster` at each call.
"""

import collections.abc
import math
import operator
from typing import ClassVar

import numpy as np

from vallis.chem import _cluster
from vallis.chem._cluster import Report, Result
from vallis.chem.cluster import _input
from vallis.chem.cluster._algorithms import _require_batch
from vallis.chem.cluster._input import MISSING
from vallis.chem.distance import Matrix, SparseStorage, _facts

# The range of the native label type, a 32-bit signed int.
_LABEL_MIN = -(1 << 31)
_LABEL_MAX = (1 << 31) - 1


# ----------------------------------------------------------------------------
# Representatives
# ----------------------------------------------------------------------------
def _cluster_members(cluster, function_name):
    """
    Read a cluster's member indices.

    :param cluster: Iterable of item indices.
    :param function_name: Entry point name for the message.
    :returns: The members as a list of ints.
    :raises TypeError: If a member is not an integer.
    :raises OverflowError: If a member is negative or does not fit a size_t.
    :raises ValueError: If the cluster is empty.
    """
    members = []
    for member in cluster:
        # operator.index refuses None and a float or str, which int() would
        # truncate or parse.
        index = operator.index(member)
        # Refused here, in the members' order, as oecluster's size_t vector
        # refused it while the members were read.
        if not 0 <= index <= _input.SIZE_T_MAX:
            raise OverflowError(f"cluster member {index} does not fit a size_t")
        members.append(index)
    if not members:
        raise ValueError(f"{function_name}() requires a non-empty cluster")
    return members


def _representative_method(method):
    method_map = {
        "medoid": _cluster.RepresentativeMethod_MEDOID,
        "minimax": _cluster.RepresentativeMethod_MINIMAX,
        "highest_neighborhood": _cluster.RepresentativeMethod_HIGHEST_NEIGHBORHOOD,
        "weighted_medoid": _cluster.RepresentativeMethod_WEIGHTED_MEDOID,
    }
    method_key = str(method).lower()
    if method_key not in method_map:
        raise ValueError(f"Unknown representative method: {method!r}")
    return method_key, method_map[method_key]


def _representative_selection(selection):
    selection_map = {
        "score": _cluster.RepresentativeSelection_SCORE,
        "diversity": _cluster.RepresentativeSelection_DIVERSITY,
    }
    selection_key = str(selection).lower()
    if selection_key not in selection_map:
        raise ValueError(f"Unknown representative selection: {selection!r}")
    return selection_map[selection_key]


def _optional_float_vector(values, name, distance_matrix):
    if values is None:
        return []
    converted = [float(value) for value in values]
    if converted and len(converted) != distance_matrix.num_samples:
        raise ValueError(f"{name} must be empty or the same length as the distance matrix")
    return converted


def _optional_string_vector(values, name, distance_matrix):
    if values is None:
        return []
    converted = [str(value) for value in values]
    if converted and len(converted) != distance_matrix.num_samples:
        raise ValueError(f"{name} must be empty or the same length as the distance matrix")
    return converted


def _representative_options(distance_matrix, function_name, *, method, threshold,
                            selection="score", alpha=1.0, beta=1.0, gamma=1.0,
                            liability_penalties=None, priority_scores=None,
                            scaffold_labels=None):
    if not isinstance(distance_matrix, Matrix):
        raise TypeError("representative functions expect a Matrix")

    method_key, native_method = _representative_method(method)
    if threshold is None:
        threshold_value = -1.0
    else:
        threshold_value = float(threshold)
        if threshold_value < 0.0:
            raise ValueError("Representative threshold must be non-negative")
    if method_key == "highest_neighborhood" and threshold is None:
        raise ValueError("highest_neighborhood representative requires a threshold")

    weights = _cluster.RepresentativeWeights()
    weights.alpha = float(alpha)
    weights.beta = float(beta)
    weights.gamma = float(gamma)

    options = _cluster.RepresentativeOptions()
    options.method = native_method
    options.selection = _representative_selection(selection)
    options.neighbor_threshold = threshold_value
    options.weights = weights
    options.liability_penalties = _optional_float_vector(
        liability_penalties, "liability_penalties", distance_matrix)
    options.priority_scores = _optional_float_vector(
        priority_scores, "priority_scores", distance_matrix)
    options.scaffold_labels = _optional_string_vector(
        scaffold_labels, "scaffold_labels", distance_matrix)

    # Last, because it reads every distance.
    _facts.require_comparable(distance_matrix, function_name)
    return options


def _adopted_representatives(native_representatives):
    return tuple(representative._adopt() for representative in native_representatives)


def representative(cluster, distance_matrix, *, method="medoid", threshold=None, alpha=1.0,
                   beta=1.0, gamma=1.0, liability_penalties=None, priority_scores=None,
                   scaffold_labels=None):
    """
    Select the best representative member from a cluster.

    :param cluster: Iterable of item indices, such as one cluster returned by
        :func:`vallis.chem.cluster.butina`.
    :param distance_matrix: :class:`vallis.chem.distance.Matrix` used to
        compute representative scores.
    :param method: Scoring method: "medoid", "minimax",
        "highest_neighborhood", or "weighted_medoid".
    :param threshold: Distance threshold for highest-neighborhood scoring and
        neighbor-fraction metrics.
    :param alpha: Weight applied to mean distance for weighted medoids.
    :param beta: Weight applied to liability penalties for weighted medoids.
    :param gamma: Weight applied to priority scores for weighted medoids.
    :param liability_penalties: Optional per-item penalty vector.
    :param priority_scores: Optional per-item priority vector.
    :param scaffold_labels: Optional per-item scaffold label vector.
    :returns: Selected member index.
    :raises TypeError: If distance_matrix is not a Matrix, or a ``cluster``
        member is not an integer.
    :raises ValueError: If cluster, method, threshold, or metadata is invalid,
        or if the matrix holds similarities, self-distances that are not zero,
        non-finite values, or distances scored on a subset of features.
    """
    members = _cluster_members(cluster, "representative")
    options = _representative_options(
        distance_matrix, "representative", method=method, threshold=threshold,
        alpha=alpha, beta=beta, gamma=gamma, liability_penalties=liability_penalties,
        priority_scores=priority_scores, scaffold_labels=scaffold_labels)
    return int(_cluster.representative(members, distance_matrix.storage, options))


def rank_representatives(cluster, distance_matrix, *, method="medoid", threshold=None, alpha=1.0,
                         beta=1.0, gamma=1.0, liability_penalties=None, priority_scores=None,
                         scaffold_labels=None):
    """
    Rank all cluster members as representatives.

    :param cluster: Iterable of item indices.
    :param distance_matrix: :class:`vallis.chem.distance.Matrix` used to
        compute representative scores.
    :param method: Scoring method: "medoid", "minimax",
        "highest_neighborhood", or "weighted_medoid".
    :param threshold: Distance threshold for highest-neighborhood scoring and
        neighbor-fraction metrics.
    :param alpha: Weight applied to mean distance for weighted medoids.
    :param beta: Weight applied to liability penalties for weighted medoids.
    :param gamma: Weight applied to priority scores for weighted medoids.
    :param liability_penalties: Optional per-item penalty vector.
    :param priority_scores: Optional per-item priority vector.
    :param scaffold_labels: Optional per-item scaffold label vector.
    :returns: Tuple of :class:`Representative` objects sorted by score.
    :raises TypeError: If distance_matrix is not a Matrix, or a ``cluster``
        member is not an integer.
    :raises ValueError: If cluster, method, threshold, or metadata is invalid,
        or if the matrix holds similarities, self-distances that are not zero,
        non-finite values, or distances scored on a subset of features.
    """
    members = _cluster_members(cluster, "rank_representatives")
    options = _representative_options(
        distance_matrix, "rank_representatives", method=method, threshold=threshold,
        alpha=alpha, beta=beta, gamma=gamma, liability_penalties=liability_penalties,
        priority_scores=priority_scores, scaffold_labels=scaffold_labels)
    return _adopted_representatives(
        _cluster.rank_representatives(members, distance_matrix.storage, options))


def select_representatives(cluster, distance_matrix, *, k, method="medoid", selection="score",
                           threshold=None, alpha=1.0, beta=1.0, gamma=1.0,
                           liability_penalties=None, priority_scores=None, scaffold_labels=None):
    """
    Select up to k representatives from a cluster.

    :param cluster: Iterable of item indices.
    :param distance_matrix: :class:`vallis.chem.distance.Matrix` used to
        compute representative scores.
    :param k: Maximum number of representatives to return.
    :param method: Scoring method: "medoid", "minimax",
        "highest_neighborhood", or "weighted_medoid".
    :param selection: "score" for top-k ranking or "diversity" for greedy
        coverage after the top-scoring representative.
    :param threshold: Distance threshold for highest-neighborhood scoring and
        neighbor-fraction metrics.
    :param alpha: Weight applied to mean distance for weighted medoids.
    :param beta: Weight applied to liability penalties for weighted medoids.
    :param gamma: Weight applied to priority scores for weighted medoids.
    :param liability_penalties: Optional per-item penalty vector.
    :param priority_scores: Optional per-item priority vector.
    :param scaffold_labels: Optional per-item scaffold label vector.
    :returns: Tuple of selected :class:`Representative` objects.
    :raises TypeError: If distance_matrix is not a Matrix, or a ``cluster``
        member or ``k`` is not an integer.
    :raises ValueError: If cluster, k, method, selection, threshold, or metadata
        is invalid, or if the matrix holds similarities, self-distances that are
        not zero, non-finite values, or distances scored on a subset of features.
    """
    # operator.index refuses None and a float or str, which int() would truncate or parse.
    k_int = operator.index(k)
    if k_int < 0:
        raise ValueError("k must be non-negative")

    members = _cluster_members(cluster, "select_representatives")
    options = _representative_options(
        distance_matrix, "select_representatives", method=method, threshold=threshold,
        selection=selection, alpha=alpha, beta=beta, gamma=gamma,
        liability_penalties=liability_penalties, priority_scores=priority_scores,
        scaffold_labels=scaffold_labels)
    return _adopted_representatives(
        _cluster.select_representatives(members, distance_matrix.storage, k_int, options))


# ----------------------------------------------------------------------------
# Reports
# ----------------------------------------------------------------------------
class ReportComparison:
    """Two or more Reports aligned for side-by-side reading."""

    # Scalar metric -> the ReportRequested flag that gates it. A metric named
    # here reads as None when its flag is False, which is what keeps "nobody
    # asked" apart from the NaN of "asked and undefined".
    _OPT_IN_SCALARS: ClassVar[dict[str, str]] = {
        "c_index": "pair_rank_indices",
        "baker_hubert_gamma": "pair_rank_indices",
    }

    def __init__(self, reports):
        """
        Hold the reports to compare.

        :param reports: The reports, in column order.
        """
        self._reports = tuple(reports)

    @property
    def reports(self):
        """The compared reports, in input order (tuple)."""
        return self._reports

    def _column_labels(self):
        """Per-report column labels: the method name, or report{i} if empty."""
        return [report.method if report.method else f"report{index}"
                for index, report in enumerate(self._reports)]

    def to_table(self):
        """Return rows ``(metric_name, *values)`` -- one value per report.

        Scalar-metric rows come first, then ``requested_pair_rank_indices``,
        then coverage rows aligned by threshold value across all reports, then
        the matching noise-coverage rows.

        A cell is ``None`` when that report never asked the question: an opt-in
        metric it did not request, a threshold it did not use, or a threshold it
        does carry but answered nothing at, as when the clustering has no
        clusters and both coverage curves come back empty. ``nan`` keeps
        its single meaning of asked-and-undefined.
        """
        def _scalar_cell(report, name):
            flag = self._OPT_IN_SCALARS.get(name)
            if flag is not None and not getattr(report.requested, flag):
                return None
            return getattr(report, name)

        rows = [(name, *(_scalar_cell(r, name) for r in self._reports))
                for name in Report._SCALAR_FIELDS]

        # Placed directly beneath the two rows it summarises, c_index and
        # baker_hubert_gamma being the last two scalar fields. Those two carry
        # the unasked state themselves, as None, so this row states in one
        # line what their None means rather than being the only way to see it.
        # There is deliberately no matching row for per_cluster_records: that
        # flag governs ``records``, which this table does not carry, so the row
        # would be inert.
        rows.append(("requested_pair_rank_indices",
                     *(r.requested.pair_rank_indices for r in self._reports)))

        def _coverage_lookup(report, threshold, curve_name):
            """This report's value at ``threshold`` on ``curve_name``, or None.

            The ``i < len(curve)`` bound is what turns an empty curve -- a
            report with no clusters, which carries its thresholds but has no
            answers -- into "not asked" rather than a stale value.
            """
            curve = getattr(report, curve_name)
            for i, t in enumerate(report.coverage_thresholds):
                if t == threshold and i < len(curve):
                    return curve[i]
            return None

        thresholds = sorted(set().union(*(r.coverage_thresholds for r in self._reports)))
        for curve_name in ("coverage_at", "noise_coverage_at"):
            for threshold in thresholds:
                rows.append((f"{curve_name}[{threshold}]",
                             *(_coverage_lookup(r, threshold, curve_name)
                               for r in self._reports)))
        return rows

    def __repr__(self):
        return _cluster._format_metric_table(self.to_table(), self._column_labels())


def _cluster_threshold(preset):
    preset_map = {
        "default": _cluster.Threshold_DEFAULT,
        "tight": _cluster.Threshold_TIGHT,
        "diversity": _cluster.Threshold_DIVERSITY,
    }
    key = str(preset).lower()
    if key not in preset_map:
        raise ValueError(f"Unknown cluster report preset: {preset!r}")
    return preset_map[key]


def _coverage_thresholds(values):
    """
    Read explicit coverage thresholds.

    :param values: The caller's thresholds.
    :returns: The thresholds as a list of floats.
    :raises ValueError: If one is NaN or negative.
    """
    thresholds = []
    for value in values:
        v = float(value)
        # NaN slips past the negative check, and every later comparison
        # against it is false: the native computes a coverage value, the
        # comparison table's threshold match never finds it, and the cell
        # publishes as None, which in that table means nobody asked.
        # Refusing here is the only place the caller can still be told.
        if math.isnan(v):
            raise ValueError("coverage thresholds must not be NaN")
        if v < 0.0:
            raise ValueError("coverage thresholds must be non-negative")
        thresholds.append(v)
    return thresholds


def report(result, items=MISSING, *, distance_matrix=MISSING, comparison=None, preset="default",
           coverage_thresholds=None, boundary_threshold=None, representative_method="medoid",
           treat_noise_as_singletons=True, num_threads=0, chunk_size=4096,
           compute_pair_rank_indices=False, compute_per_cluster_records=False,
           allow_nonmetric=False, **kwargs):
    """
    Compute a method-agnostic clustering-quality report.

    :param result: A clustering result, such as one from
        :func:`vallis.chem.cluster.butina`, or one built by hand. Its
        ``labels`` and ``clusters`` are read as Python holds them.
    :param items: What the distances come from: a complete
        :class:`vallis.chem.distance.Matrix` for the same items; a prebuilt
        comparison such as :class:`vallis.chem.distance.FingerprintComparison`;
        or a sequence of items with ``comparison=`` naming the comparison to
        build. The two comparison forms compute the report without a matrix, in
        memory linear in the number of items, reading about ``N * (N - 1) / 2``
        pairs per pass through the same unordered-pair seam
        :func:`vallis.chem.distance.pdist` fills through, always with the lower
        index first. Their results are identical to the matrix path over a
        matrix holding that seam's value for every pair, except that a zero
        median is always +0.0. For every comparison but ``"rocs"`` that value
        is ``compare(min(i, j), max(i, j))``; ``"rocs"`` scores both
        orientations and keeps the better overlay, so the comparison forms
        agree with a ``pdist`` matrix rather than with a direct-``compare`` one.
    :param distance_matrix: Keyword alias for ``items`` that accepts only a
        Matrix. Passing both is a TypeError.
    :param comparison: Comparison name, such as ``"fingerprint"``, when
        ``items`` is a sequence of items. Its options go in ``**kwargs``.
    :param preset: Threshold preset: "default", "tight", or "diversity".
    :param coverage_thresholds: Optional override for coverage distances; NaN
        is refused, because no reported value can be matched back to it.
    :param boundary_threshold: Optional override for the boundary-violation
        distance; NaN is refused, because no distance compares against it.
    :param representative_method: Centrality method for medoid selection:
        "medoid" (default), "minimax", or "weighted_medoid". The
        "highest_neighborhood" method is not supported.
    :param treat_noise_as_singletons: Fold noise into singleton accounting.
    :param num_threads: Worker threads for a comparison's distance
        evaluations; 0 selects the hardware concurrency. The matrix path
        ignores it. The result does not depend on it.
    :param chunk_size: Pairwise distances per work unit on the comparison
        paths, at least 1; validated on every path. The result does not
        depend on it.
    :param compute_pair_rank_indices: Compute ``c_index`` and
        ``baker_hubert_gamma``. Both are read off two sorted arrays holding
        every pairwise distance among clustered points,
        ``Nc * (Nc - 1) / 2`` doubles between them -- roughly 400 MB at
        ``Nc = 10,000`` and 10 GB at ``Nc = 50,000``. Both are built only
        under this flag; without it no path holds a pair-sized array, and
        ``median_intra_distance`` is taken by selection. Raises
        ``MemoryError`` if the allocation fails. Refused on the comparison
        paths, whose point is to never hold every pair.
    :param compute_per_cluster_records: Populate :attr:`Report.records`.
        Off by default. A cluster with at most 2**20 pairs has its median
        taken from a buffer of its distances; a larger cluster's median is
        selected by re-walking its pairs, so the stage buffers at most 2**20
        doubles (8 MB) on every path. Under ``compute_pair_rank_indices``,
        which already holds every pair, each cluster is buffered whole.
    :param allow_nonmetric: Score anyway when the distances are known not to
        satisfy the triangle inequality, or were scored on a per-pair feature
        subset. Does not override the refusals for similarity-valued or
        non-finite distances.
    :param kwargs: Comparison options, with ``comparison=`` only.
    :returns: A :class:`Report`.
    :raises TypeError: If result is not a :class:`Result`; both or neither of
        ``items`` and ``distance_matrix`` are given; ``distance_matrix`` is not
        a Matrix; ``items`` fits none of the three forms; ``comparison`` or a
        keyword this function does not take accompanies a matrix or a prebuilt
        comparison; ``num_threads`` is not an integer; or
        treat_noise_as_singletons, compute_pair_rank_indices,
        compute_per_cluster_records or allow_nonmetric is not a bool or
        ``numpy.bool_``.
    :raises ValueError: If a preset/method/threshold is invalid, ``chunk_size``
        is not an integer of at least 1, the result and the distances cover
        different numbers of samples, the matrix uses sparse storage, the
        distances are not a metric, or the result's labels and members
        describe different partitions -- and additionally: any non-finite
        entry anywhere in a matrix is refused before the report is computed,
        whether or not that pair reaches a reported value. On the comparison
        paths: pair-rank indices are requested, the comparison's declared
        facts refuse it, or normalizing the items drops or expands one. A
        comparison is checked only on the pairs the report reads.
    :raises OverflowError: If a label does not fit a C int.
    :raises RuntimeError: If the distance matrix cannot provide complete
        distances; if a cluster member is outside the distances; or if a
        comparison returns a non-finite distance for a pair the report reads.
    :raises MemoryError: If the pair-rank stage cannot allocate its distance
        arrays, or would exceed its couple counter.
    """
    if not isinstance(result, Result):
        raise TypeError("report() expects a Result")
    items = _input.metric_input(items, distance_matrix, comparison, kwargs, "report")

    # Every caller argument is resolved into a local before the gate runs, so
    # that an invalid preset, threshold, or representative method is reported
    # ahead of an advisory refusal that names a remedy which cannot rescue it.
    # The options object is still built only after the gate.
    threshold = _cluster_threshold(preset)

    coverage = None if coverage_thresholds is None else _coverage_thresholds(coverage_thresholds)

    bt = None
    if boundary_threshold is not None:
        bt = float(boundary_threshold)
        if math.isnan(bt):
            raise ValueError("boundary_threshold must not be NaN")
        if bt < 0.0:
            raise ValueError("boundary_threshold must be non-negative")

    method_key, native_method = _representative_method(representative_method)
    if method_key == "highest_neighborhood":
        raise ValueError(
            "report does not support the 'highest_neighborhood' "
            "representative method; use 'medoid', 'minimax', or 'weighted_medoid'")

    # Checked here rather than beside the two bool keywords below, because
    # this block reports its arguments in signature order: a call that is
    # wrong in two ways names the keyword the caller wrote first, and
    # treat_noise_as_singletons is declared ahead of num_threads. numpy.bool_
    # is admitted on the same terms as allow_nonmetric, which the gate takes:
    # one call must not apply two admissibility rules to its bool keywords,
    # and np.bool_ is what arr.any() and every comparison of numpy scalars
    # returns. Truthiness stays refused, because
    # compute_pair_rank_indices="no" reads to a caller as off while switching
    # an expensive stage on. The message carries the value as well as the
    # type, because numpy.bool_.__name__ is itself "bool".
    if not isinstance(treat_noise_as_singletons, (bool, np.bool_)):
        raise TypeError(
            "treat_noise_as_singletons must be True or False, "
            f"not {type(treat_noise_as_singletons).__name__} "
            f"({treat_noise_as_singletons!r}).")

    # num_threads reaches a size_t option field, where a negative value raises
    # OverflowError below the gate. Zero stays legal: it means "choose for me".
    num_threads_int = _input.size_argument(num_threads, "num_threads")

    chunk_size_int = _input.diversity_int(chunk_size, "chunk_size", 1)

    for name, value in (("compute_pair_rank_indices", compute_pair_rank_indices),
                        ("compute_per_cluster_records", compute_per_cluster_records)):
        if not isinstance(value, (bool, np.bool_)):
            raise TypeError(
                f"{name} must be True or False, not {type(value).__name__} ({value!r}).")

    if isinstance(items, Matrix):
        # Nothing else ties the result to the matrix: the native reporter
        # reads cluster members as storage indices, so a result scored against
        # a larger unrelated matrix stays in range and returns a confident,
        # wrong scorecard. This outranks the storage and metric refusals below
        # -- which matrix it is, sparse or dense, metric or not, cannot be the
        # caller's first problem when it is the wrong matrix. ValueError, not
        # TypeError: both argument types are right, their pairing is not.
        if result.num_samples != items.num_samples:
            raise ValueError(
                f"report requires a result and a distance matrix over "
                f"the same items, but the result covers {result.num_samples} "
                f"samples and the matrix {items.num_samples}")

        # ValueError, not TypeError: the argument's type is right, its storage
        # is not.
        if isinstance(items.storage, SparseStorage):
            raise ValueError(
                "report requires complete pairwise distances; SparseStorage is not supported")

        # Local argument validation first: allow_nonmetric cannot rescue a bad
        # preset, representative method, or sparse storage, so the gate must
        # not pre-empt those messages.
        _facts.require_metric(items, "report", allow_nonmetric=allow_nonmetric)
        target = items.storage
    else:
        # Before the comparison is built: pair-rank indices sort every pair,
        # which no comparison path holds.
        if compute_pair_rank_indices:
            raise ValueError(
                "report cannot compute pair-rank indices from a "
                "comparison; pass a Matrix or set "
                "compute_pair_rank_indices=False")
        # Also before the build, as require_metric checks it before reading
        # any fact: a malformed override is the caller's to fix whatever the
        # comparison turns out to be.
        _facts.check_allow_nonmetric(allow_nonmetric)
        source = _input.diversity_source(
            items, comparison, kwargs, "report", refuse_dropped=True,
            refuse_facts=lambda obj, caller: _input.refuse_report_comparison(
                obj, caller, allow_nonmetric=allow_nonmetric))
        if result.num_samples != source.size:
            raise ValueError(
                f"report requires a result and a comparison over the "
                f"same items, but the result covers {result.num_samples} "
                f"samples and the comparison {source.size}")
        target = source.target

    options = _cluster.ReportOptions(threshold)
    if coverage is not None:
        options.coverage_thresholds = coverage
    if bt is not None:
        options.boundary_threshold = bt
    options.representative_method = native_method
    # bool() because the SWIG bool setters take only a Python bool, and a
    # numpy.bool_ is admitted above.
    options.treat_noise_as_singletons = bool(treat_noise_as_singletons)
    options.num_threads = num_threads_int
    options.chunk_size = chunk_size_int
    options.compute_pair_rank_indices = bool(compute_pair_rank_indices)
    options.compute_per_cluster_records = bool(compute_per_cluster_records)

    # The native call reads the result's Python labels and clusters (the
    # conversion in cluster.i), never the C++ object behind it.
    return _cluster.report(result, target, options)._adopt(result.method)


def _require_isim_metric(metric, function_name):
    # Reserved for metrics whose iSIM is the exact mean pair similarity.
    if metric != "tanimoto":
        raise ValueError(f"{function_name}() supports only metric='tanimoto', not {metric!r}")


def isim(fingerprints, *, metric="tanimoto"):
    """
    iSIM Tanimoto similarity of a set of binary fingerprints.

    Summed pairwise intersections over summed pairwise unions, in time linear
    in the number of fingerprints. This is not the mean of per-pair Tanimoto
    similarities.

    :param fingerprints: :class:`vallis.chem.fingerprint.Batch` of binary
        fingerprints.
    :param metric: Only ``"tanimoto"``.
    :returns: The similarity; NaN for fewer than two fingerprints and 1.0 when
        every fingerprint is all-zero.
    :raises TypeError: When ``fingerprints`` is not a ``fingerprint.Batch``.
    :raises ValueError: For any metric other than ``"tanimoto"``.
    """
    _require_batch(fingerprints, "isim")
    _require_isim_metric(metric, "isim")
    options = _cluster.ISimOptions()
    options.metric = "tanimoto"
    return float(_cluster.isim(fingerprints, options))


def isim_report(result, fingerprints, *, metric="tanimoto", preset="default",
                coverage_thresholds=None, treat_noise_as_singletons=True,
                compute_centroid_indices=False, compute_per_cluster_records=False, num_threads=0):
    """
    Approximate clustering-quality report from binary fingerprints.

    The core runs in time linear in the number of fingerprints; the opt-in
    centroid stage adds silhouette, nearest cluster, medoid Davies-Bouldin and
    Dunn and coverage at O(N K) cost and ``K * bits * 4`` bytes.

    :param result: A clustering result over the same items as
        ``fingerprints``; its ``labels`` and ``clusters`` are read as Python
        holds them.
    :param fingerprints: :class:`vallis.chem.fingerprint.Batch` of binary
        fingerprints.
    :param metric: Only ``"tanimoto"``.
    :param preset: "default", "tight" or "diversity"; seeds the coverage
        thresholds.
    :param coverage_thresholds: Explicit coverage thresholds; overrides the
        preset.
    :param treat_noise_as_singletons: Counts noise as singletons in
        ``singleton_fraction`` only.
    :param compute_centroid_indices: Runs the centroid stage.
    :param compute_per_cluster_records: Fills ``records``.
    :param num_threads: Worker threads; 0 means hardware concurrency, capped at
        the cluster count.
    :returns: An :class:`ISimReport`.
    :raises TypeError: For a result that is not a :class:`Result`, a
        fingerprint set that is not a ``fingerprint.Batch``, a non-bool flag,
        or a ``num_threads`` that is not an integer.
    :raises ValueError: For an unsupported metric or preset, a NaN or negative
        threshold, a negative ``num_threads``, a result and batch of different
        sizes, or a result whose labels and members describe different
        partitions.
    """
    if not isinstance(result, Result):
        raise TypeError("isim_report() expects a Result")
    _require_batch(fingerprints, "isim_report")
    _require_isim_metric(metric, "isim_report")
    threshold = _cluster_threshold(preset)

    coverage = None if coverage_thresholds is None else _coverage_thresholds(coverage_thresholds)

    # Signature order, so a call wrong in two ways names the keyword written
    # first. Truthiness is refused: "no" would switch the O(N K) stage on.
    for name, value in (("treat_noise_as_singletons", treat_noise_as_singletons),
                        ("compute_centroid_indices", compute_centroid_indices),
                        ("compute_per_cluster_records", compute_per_cluster_records)):
        if not isinstance(value, (bool, np.bool_)):
            raise TypeError(
                f"{name} must be True or False, "
                f"not {_input.result_type_name(value)} ({value!r}).")

    num_threads_int = _input.size_argument(num_threads, "num_threads")

    if result.num_samples != len(fingerprints):
        raise ValueError(
            f"isim_report requires a result and a fingerprint batch over the "
            f"same items, but the result covers {result.num_samples} samples "
            f"and the batch {len(fingerprints)}")

    options = _cluster.ISimReportOptions(threshold)
    options.metric = "tanimoto"
    if coverage is not None:
        options.coverage_thresholds = coverage
    # bool() because the SWIG bool setters refuse numpy.bool_.
    options.treat_noise_as_singletons = bool(treat_noise_as_singletons)
    options.compute_centroid_indices = bool(compute_centroid_indices)
    options.compute_per_cluster_records = bool(compute_per_cluster_records)
    options.num_threads = num_threads_int

    return _cluster.isim_report(result, fingerprints, options)._adopt(result.method)


def compare_reports(*reports):
    """
    Compare two or more Reports side by side.

    :param reports: Two or more :class:`Report` objects.
    :returns: A :class:`ReportComparison`.
    :raises TypeError: If any argument is not a Report.
    :raises ValueError: If fewer than two reports are given.
    """
    if len(reports) < 2:
        raise ValueError("compare_reports() requires at least two reports")
    for each in reports:
        if not isinstance(each, Report):
            raise TypeError("compare_reports() expects Report objects")
    return ReportComparison(reports)


# ----------------------------------------------------------------------------
# Agreement
# ----------------------------------------------------------------------------
def _noise_handling(noise):
    noise_map = {
        "singletons": _cluster.NoiseHandling_SINGLETONS,
        "grouped": _cluster.NoiseHandling_GROUPED,
        "excluded": _cluster.NoiseHandling_EXCLUDED,
    }
    key = str(noise).lower()
    if key not in noise_map:
        raise ValueError(
            f"Unknown noise handling: {noise!r}; expected 'singletons', "
            f"'grouped' or 'excluded'")
    return noise_map[key]


def _agreement_options(noise, adjusted_mutual_information):
    options = _cluster.PartitionAgreementOptions()
    options.noise_handling = _noise_handling(noise)
    options.compute_adjusted_mutual_information = _input.flag(
        adjusted_mutual_information, "adjusted_mutual_information")
    return options


def _agreement_labels(value, argument_name):
    """
    Read a clustering result's labels, or a sequence of ints, as native labels.

    A result's ``labels`` array is read as it is now, so an edited label
    counts. Both arguments of :func:`partition_agreement` go through here and
    reach the label overload of the native function, so a result and a
    sequence mix freely and each argument's error names it.

    :param value: A result (anything with ``labels``) or a sequence of ints.
    :param argument_name: Name of the argument, for the messages.
    :returns: The labels as a list of ints.
    :raises TypeError: If the value is a mapping, is not iterable, or yields a
        non-integer.
    :raises ValueError: If a label does not fit the native 32-bit signed int.
    """
    labels = getattr(value, "labels", value)
    # A Mapping iterates its keys, so {0: "a", 1: "b"} would score the keys and
    # report a plausible number for a labeling the caller never passed. The
    # values are the likelier intent, but guessing between the two is worse
    # than refusing.
    if isinstance(labels, collections.abc.Mapping):
        raise TypeError(
            f"{argument_name} must be a clustering result or a sequence of "
            f"ints, not a mapping")
    converted = []
    try:
        for label in labels:
            # operator.index() accepts int, bool, numpy integers, and rejects
            # float/Decimal/str/None. int() would silently truncate floats and
            # coerce strings, publishing a wrong metric instead of raising.
            index = operator.index(label)
            # Raised in reading order, so a label too wide for the native int
            # is reported ahead of a later label of the wrong type, as
            # oecluster's native vector refused it while reading.
            if not _LABEL_MIN <= index <= _LABEL_MAX:
                raise OverflowError(index)
            converted.append(index)
    except OverflowError as error:
        # Folding this into the clause below would report a type problem,
        # which is false.
        raise ValueError(
            f"{argument_name} must contain labels that fit a 32-bit signed int") from error
    except (TypeError, ValueError) as error:
        raise TypeError(
            f"{argument_name} must be a clustering result or a sequence of ints") from error
    return converted


def _string_vector(value, argument_name, noun):
    """
    Read a sequence of strings.

    :param value: The caller's sequence.
    :param argument_name: Name of the argument, for the messages.
    :param noun: Plural noun for what the strings are, e.g. ``"scaffold
        strings"``. Two entry points annotate samples with strings and each
        wants its own word in the refusal; the rules are identical.
    :returns: The strings as a list.
    :raises TypeError: If the value is a bare str, a mapping, not iterable, or
        yields a non-str or a str that cannot be encoded as UTF-8.
    """
    # A bare str is iterable, so without this guard a single annotation string
    # would silently become one annotation per character.
    if isinstance(value, str):
        raise TypeError(f"{argument_name} must be a sequence of {noun}, not a single str")
    # As in _agreement_labels: a Mapping's iteration yields its keys, which
    # would score something the caller did not pass.
    if isinstance(value, collections.abc.Mapping):
        raise TypeError(f"{argument_name} must be a sequence of {noun}, not a mapping")
    try:
        iterator = iter(value)
    except TypeError as error:
        raise TypeError(f"{argument_name} must be a sequence of {noun}") from error
    strings = []
    for label in iterator:
        # Require actual strings. str() would coerce None, numbers, etc.,
        # publishing a wrong metric instead of raising.
        if not isinstance(label, str):
            raise TypeError(f"{argument_name} must be a sequence of {noun}")
        # A lone surrogate, which surrogateescape decoding of a mis-encoded
        # file produces, is a str the native side cannot take; refused here so
        # the message names the argument.
        try:
            label.encode("utf-8")
        except UnicodeEncodeError as error:
            raise TypeError(f"{argument_name} must be a sequence of {noun}") from error
        strings.append(label)
    return strings


def partition_agreement(a, b, *, noise="singletons", adjusted_mutual_information=False):
    """
    Score the agreement between two labelings of the same samples.

    Takes labels and nothing else -- no distance matrix, unlike
    :func:`report`. Side A is always the first argument: ``homogeneity`` is
    ``MI / H(a)`` and ``completeness`` is ``MI / H(b)``, and those two
    exchange values when the arguments are swapped, as do ``num_clusters_a``
    and ``num_clusters_b``; every other metric is symmetric, though
    ``adjusted_mutual_information`` only to within rounding, because a swap
    exchanges the two marginal values inside each expected-MI term and so
    changes the floating-point order they evaluate in.

    Undefined metrics are NaN rather than a convention, which diverges from
    scikit-learn on five degenerate inputs.

    :param a: A clustering result, whose ``labels`` are read as they are now,
        or a sequence of ints fitting the native 32-bit signed label type
        (list, tuple, or a numpy integer array). The reference labeling.
    :param b: The candidate labeling, in the same forms.
    :param noise: How negatively-labelled samples enter the contingency table:
        ``"singletons"`` (the default, each noise sample is its own cluster),
        ``"grouped"`` (each side's noise forms one cluster, which is how
        scikit-learn reads a -1 label), or ``"excluded"`` (a sample noisy on
        either side is dropped from both).
    :param adjusted_mutual_information: Also compute AMI. Off by default: the
        other six metrics are essentially free once the contingency table is
        built, while the expected-MI correction adds an O(N) log-factorial
        table and a sum over pairs of distinct cluster sizes.
    :returns: A :class:`PartitionAgreement`.
    :raises TypeError: If either argument is neither a clustering result nor a
        sequence of ints.
    :raises ValueError: If the labelings differ in length, either is empty, a
        label does not fit the native 32-bit signed label type, or ``noise`` is
        not one of the three accepted strings.
    """
    labels_a = _agreement_labels(a, "a")
    labels_b = _agreement_labels(b, "b")
    if not labels_a or not labels_b:
        raise ValueError("partition_agreement() requires non-empty labelings")
    if len(labels_a) != len(labels_b):
        raise ValueError(f"b has {len(labels_b)} entries but a has {len(labels_a)} samples")
    options = _agreement_options(noise, adjusted_mutual_information)
    return _cluster.partition_agreement(labels_a, labels_b, options)._adopt()


def scaffold_agreement(result, scaffold_labels, *, noise="singletons",
                       adjusted_mutual_information=False):
    """
    Score a clustering against a per-sample scaffold annotation.

    The clustering is side A and the annotation is side B, following the same
    positional rule as :func:`partition_agreement`. So ``completeness`` carries
    the scaffold-purity reading -- whether each cluster's members share a
    single scaffold -- and ``homogeneity`` carries its transpose, whether each
    scaffold landed in a single cluster.

    An empty scaffold string is missing data, not a category, and follows
    ``noise`` exactly as a negative label does on the integer side.

    :param result: A clustering result, whose ``labels`` are read as they are
        now, or a sequence of ints fitting the native 32-bit signed label type.
    :param scaffold_labels: One scaffold string per sample.
    :param noise: As for :func:`partition_agreement`.
    :param adjusted_mutual_information: As for :func:`partition_agreement`.
    :returns: A :class:`PartitionAgreement`.
    :raises TypeError: If ``result`` is not a clustering result or sequence of
        ints, or ``scaffold_labels`` is not a sequence of strings.
    :raises ValueError: If the two differ in length, either is empty, a label
        does not fit the native 32-bit signed label type, or ``noise`` is not
        one of the three accepted strings.
    """
    labels = _agreement_labels(result, "result")
    scaffolds = _string_vector(scaffold_labels, "scaffold_labels", "scaffold strings")
    if not labels or not scaffolds:
        raise ValueError(
            "scaffold_agreement() requires a non-empty clustering and a "
            "non-empty scaffold annotation")
    if len(labels) != len(scaffolds):
        raise ValueError(
            f"scaffold_labels has {len(scaffolds)} entries but the clustering "
            f"has {len(labels)} samples")
    options = _agreement_options(noise, adjusted_mutual_information)
    return _cluster.scaffold_agreement(labels, scaffolds, options)._adopt()

