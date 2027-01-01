"""Whether structural neighbourhood predicts activity.

:func:`sar_coherence` scores how much of an activity's variance a clustering
explains, from labels alone. :func:`activity_landscape` and
:func:`modelability` read pairwise distances, in any of the three input forms
the clustering functions take, against a continuous activity or against
class annotations.

:func:`sar_coherence` reads a result's ``labels`` as Python holds them, so a
label edited in place counts, and a result built by hand or unpickled is read
as given. The native functions are looked up on :mod:`vallis.chem._cluster`
at each call.
"""

import collections.abc
import math

from vallis.chem import _cluster
from vallis.chem._cluster import Result
from vallis.chem.cluster import _input
from vallis.chem.cluster._input import MISSING
from vallis.chem.cluster._report import _agreement_labels, _noise_handling, _string_vector
from vallis.chem.distance import Matrix, SparseStorage, _facts


def _activity_values(value, argument_name):
    """Read a sequence of activity measurements as floats.

    :param value: The caller's sequence; NaN marks a missing measurement.
    :param argument_name: Name of the argument, for the messages.
    :returns: The measurements as a list of floats.
    :raises TypeError: If the value is a bare str, a ``bytes``, a ``bytearray``
        or a ``memoryview``, a mapping, not iterable, or yields one of those
        four or an element ``float()`` refuses. Those three binary containers
        are named one by one rather than tested for as buffers, so a
        byte-format ``array.array`` or a numpy ``uint8`` column is iterated
        like any other sequence and read as the numbers it holds:
        ``array("B", b"12")`` scores ``[49.0, 50.0]``. Exporting a buffer is
        neither what admits a value nor what refuses one -- an ``mmap`` is
        refused because it yields ``bytes``, and a memoryview is refused
        whatever its format, so a float buffer is refused with the rest; pass
        ``np.asarray(view)`` to score one.
    :raises ValueError: If it yields a number too large to convert to a double,
        such as ``10 ** 1000``. A magnitude fault rather than a type fault, so
        it is not folded into the TypeError above. An infinity converts
        perfectly well and is refused in C++ instead.
    """
    if isinstance(value, str):
        raise TypeError(f"{argument_name} must be a sequence of floats, not a single str")
    # Refused whatever the buffer's format. bytes and bytearray iterate as
    # ints, so b"12" would score as the activities [49.0, 50.0]; a numeric
    # memoryview would convert correctly, but it is refused with them rather
    # than branching on .format -- pass np.asarray(view) to score a float
    # buffer. Three concrete types are named here rather than the buffer
    # protocol tested for, and that closes the reinterpretation for these three
    # only: a buffer test cannot tell a uint8 measurement column from misread
    # text, so array("B", b"12") and np.frombuffer(b"12", "u1") are accepted and
    # read as the numbers they hold. The three named types earn the refusal by
    # being the text-and-binary containers, which a caller holding one has
    # almost certainly not meant as a column of measurements.
    if isinstance(value, (bytes, bytearray, memoryview)):
        raise TypeError(f"{argument_name} must be a sequence of floats, not a bytes-like object")
    # As in _agreement_labels: a Mapping iterates its keys, so
    # {0: 5.4, 1: 6.1} would score the indices and report a plausible number.
    if isinstance(value, collections.abc.Mapping):
        raise TypeError(f"{argument_name} must be a sequence of floats, not a mapping")
    try:
        iterator = iter(value)
    except TypeError as error:
        raise TypeError(f"{argument_name} must be a sequence of floats") from error
    values = []
    for item in iterator:
        # float() rather than operator.index(), which _agreement_labels uses:
        # an activity is a measurement, so 7 and 7.0 are the same input and a
        # numpy float has to pass. str, bytes, bytearray and memoryview are
        # refused explicitly because float() converts str, bytes, bytearray and
        # a byte-format memoryview -- a column read from a CSV without
        # conversion, or one whose entries survived a single layer of
        # deserialization, would otherwise score as numbers. These four are
        # named concretely rather than tested for as buffers, for the reason
        # the column guard gives, and they are the whole of the type test:
        # every other element is handed to float(), which reads a numpy scalar
        # numerically, parses a nested byte-format array.array as text -- such
        # an element of array("B", b"1") scores 1.0, the digit its byte spells,
        # rather than the 49 the array holds -- and refuses the rest. Among the
        # four, a numeric memoryview is the one spelling float() does not
        # convert; it is refused with them for consistency with that guard.
        if isinstance(item, (str, bytes, bytearray, memoryview)):
            raise TypeError(f"{argument_name} must be a sequence of floats")
        try:
            values.append(float(item))
        except OverflowError as error:
            # float() admits any Python int until the cast itself, so a value
            # beyond double range only fails inside it, never at the type check
            # above. Folding it into the clause below would report a type
            # problem, which is false: the magnitude is the only thing wrong.
            raise ValueError(f"{argument_name} must contain values that fit a double") from error
        except (TypeError, ValueError) as error:
            raise TypeError(f"{argument_name} must be a sequence of floats") from error
    return values


def sar_coherence(result, activity, *, noise="excluded"):
    """
    Score how much of an activity's variance a clustering explains.

    Takes labels and measurements and nothing else -- no distance matrix,
    unlike :func:`activity_landscape` -- so it answers the question for a
    clustering computed any way at all, including one read in from elsewhere.

    Read ``omega_squared`` when comparing clusterings that differ in cluster
    count, and ``eta_squared`` only within a fixed count: the raw ratio rises
    with the number of clusters even when activity is independent of the
    labels.

    :param result: A clustering result, whose ``labels`` are read as they are
        now, or a sequence of ints fitting the native 32-bit signed label type.
        Negative labels are noise.
    :param activity: One measurement per sample. NaN marks a missing
        measurement, and those samples are dropped rather than refused.
    :param noise: How negatively-labelled samples are treated: ``"excluded"``
        (the default, dropped), ``"grouped"`` (all noise forms one cluster) or
        ``"singletons"`` (each noise sample is its own cluster). The default
        differs from :func:`partition_agreement`'s, because a noise point
        promoted to a singleton has a group mean equal to its own value and so
        reads as perfectly explained variance.
    :returns: A :class:`SARCoherence`.
    :raises TypeError: If ``result`` is neither a clustering result nor a
        sequence of ints, or ``activity`` is not a sequence of floats.
    :raises ValueError: If ``activity`` is empty, differs in length from the
        labeling, or holds a number too large to convert to a double; if a
        label does not fit the native 32-bit signed label type, or a
        clustering result carries a negative member index; if ``noise`` is not
        one of the three accepted strings; or, from C++, if an activity value
        is infinite, in which case the message names the offending index, or
        the magnitudes are large enough that a mean or a sum of squares
        overflows, in which case it names the quantity that overflowed rather
        than an index, no single sample being responsible.

    Example::

        result = cluster.butina(dm, threshold=0.35)
        coherence = cluster.sar_coherence(result, activity)
        print(coherence.eta_squared, coherence.omega_squared)
        print(coherence.clusters[0].mean_activity)
    """
    values = _activity_values(activity, "activity")
    # Ahead of the overload split, because emptiness is the one refusal both
    # branches would otherwise disagree about. A length check alone lets
    # Result([], []) with an empty activity through -- 0 == 0 -- and the native
    # refusal that catches it downstream names neither argument.
    if not values:
        raise ValueError("sar_coherence() requires a non-empty activity")

    options = _cluster.SARCoherenceOptions()
    options.noise_handling = _noise_handling(noise)

    # A Result takes the native overload that reads the result; anything else
    # goes through the shared label coercion to the overload that reads a label
    # vector. The split is made here rather than left to the native overload
    # dispatch, which would send a list of ints to the label overload without
    # the argument errors the coercion gives.
    if isinstance(result, Result):
        if len(values) != result.num_samples:
            raise ValueError(
                f"activity has {len(values)} entries but the clustering has "
                f"{result.num_samples} samples")
        # The result's labels and members are intp values with no range check,
        # so one too wide for the native label or a negative member surfaces as
        # OverflowError in the conversion. The label branch reports the label
        # case as ValueError, and the two must not disagree about which
        # exception a caller catches. The message names both fields because
        # OverflowError does not say which one was refused.
        try:
            native = _cluster.sar_coherence(result, values, options)
        except OverflowError as error:
            raise ValueError(
                "result must contain labels that fit a 32-bit signed int and "
                "member indices that fit a native size_t") from error
    else:
        labels = _agreement_labels(result, "result")
        # No separate emptiness refusal here. The activity is already known to
        # be non-empty, so an empty labeling is always a length mismatch, and
        # the comparison below reports it with the same message the Result
        # branch gives for the same input shape.
        if len(values) != len(labels):
            raise ValueError(
                f"activity has {len(values)} entries but the clustering has "
                f"{len(labels)} samples")
        native = _cluster.sar_coherence(labels, values, options)
    return native._adopt()


def _checked_thresholds(distance_threshold, activity_threshold, rmodi_delta):
    """
    Coerce activity_landscape's three thresholds, in the native check's order.

    :returns: The three as floats.
    :raises ValueError: If one is non-finite or negative, finiteness tested
        first.
    """
    checked = []
    for name, value in (("distance_threshold", distance_threshold),
                        ("activity_threshold", activity_threshold),
                        ("rmodi_delta", rmodi_delta)):
        try:
            coerced = float(value)
        except OverflowError as error:
            # An int beyond double range is the same condition isfinite() is
            # there to refuse; it just fails one step earlier, in the cast.
            raise ValueError(f"{name} must be finite") from error
        # isfinite rather than isnan: an infinite distance_threshold would call
        # every pair structurally near instead of failing.
        if not math.isfinite(coerced):
            raise ValueError(f"{name} must be finite")
        if coerced < 0.0:
            raise ValueError(f"{name} must be non-negative")
        checked.append(coerced)
    return checked


def activity_landscape(items=MISSING, activity=MISSING, *, distance_matrix=MISSING,
                       comparison=None, distance_threshold=0.30, activity_threshold=1.0,
                       rmodi_delta=0.625, num_threads=0, chunk_size=4096, **kwargs):
    """
    Measure the activity cliffs in a distance matrix or a comparison.

    Answers a different question from :func:`sar_coherence`: not whether a
    clustering groups molecules that behave alike, but whether the descriptor
    itself puts similar activities near one another. A high cliff density says
    small structural changes swing the activity, which is what makes a series
    hard to model and interesting to a chemist.

    :param items: What the distances come from: a complete
        :class:`vallis.chem.distance.Matrix` (SparseStorage is refused: a
        nearest neighbour read off a partial matrix is not one); a prebuilt
        comparison such as :class:`vallis.chem.distance.FingerprintComparison`;
        or a sequence of items with ``comparison=``. The comparison forms hold
        no matrix and read each of the ``N * (N - 1) / 2`` pairs once, where
        ``N`` is the number of scored samples, through the same unordered-pair
        seam :func:`vallis.chem.distance.pdist` fills through, always with the
        lower index first. Their result is identical to the matrix path over a
        matrix holding that seam's value for every pair:
        ``Compare(min(i, j), max(i, j))`` for every comparison but ``"rocs"``,
        which scores both orientations and keeps the better overlay, so the
        comparison forms agree with a ``pdist`` matrix rather than with a
        direct-``Compare`` one.
    :param activity: One measurement per sample; NaN marks a missing one.
    :param distance_matrix: Keyword alias for ``items`` that accepts only a
        Matrix. Passing both is a TypeError.
    :param comparison: Comparison name, such as ``"fingerprint"``, when
        ``items`` is a sequence of items. Its options go in ``**kwargs``.
    :param distance_threshold: Pairs at or below this are structurally near.
        Shares :func:`report`'s boundary default of 0.30, because it encodes
        the same judgement about fingerprint distance.
    :param activity_threshold: Activity differences at or above this are
        sharp. One log unit by default.
    :param rmodi_delta: Half-width of the RMODI activity band, in standard
        deviations. 0.625 is the published value.
    :param num_threads: 0 selects the hardware concurrency. The result does not
        depend on this value, bit for bit. Must be an integer -- an int, a bool
        or a numpy integer, read through ``operator.index`` -- so a float
        (infinity and NaN included), a str or None is a ``TypeError`` rather
        than being truncated or parsed: -0.5 is refused, not read as 0. An
        integer too large for a ``size_t``, such as ``10**30``, passes the
        non-negative check and raises ``OverflowError`` in the binding layer's
        ``size_t`` assignment.
    :param chunk_size: Pairwise distances per work unit on the comparison
        paths, at least 1; validated on every path. A unit is never smaller
        than 64 rows, so a small value does not fragment the sweep. The result
        does not depend on it.
    :param kwargs: Comparison options, with ``comparison=`` only.
    :returns: An :class:`ActivityLandscape`.
    :raises TypeError: If both or neither of ``items`` and
        ``distance_matrix`` are given, or ``activity`` is missing;
        ``distance_matrix`` is not a Matrix; ``items`` fits none of the three
        forms, or ``comparison`` or a keyword this function does not take
        accompanies a matrix or a prebuilt comparison; ``activity`` is not a
        sequence of floats, or ``num_threads`` is not an integer, such as a
        float, a str or None. That coercion runs before the non-negative check
        below.
    :raises ValueError: If the matrix uses sparse storage, the activity is
        empty, the activity holds a number too large to convert to a double,
        the activity and the matrix cover different numbers of samples, any of
        the three thresholds is non-finite or negative, ``num_threads`` is a
        negative integer, ``chunk_size`` is not an integer of at least 1, or
        the gate refuses the matrix -- similarity-valued, a non-zero
        self-distance, a non-finite entry, or scored on a per-pair feature
        subset. A comparison is refused on the same declared facts, less the
        non-finite entry, which it cannot know before scoring; normalizing its
        items may not drop or expand one. A comparison is checked only on the
        pairs the sweep reads, so a non-finite value on a pair no metric reads
        is never seen. Also raised from C++ if an activity value is infinite, a
        stored or compared distance is negative or non-finite, or the activity
        magnitudes are large enough that ``activity_stddev`` or a SALI
        accumulator overflows to infinity, in which case the message names the
        quantity that overflowed rather than an index. A negative distance
        reaches C++ because the gate measures finiteness, not sign.
    :raises OverflowError: If ``num_threads`` is an integer too large for a
        ``size_t``.

    Example::

        landscape = cluster.activity_landscape(
            dm, activity, distance_threshold=0.30, activity_threshold=1.0)
        print(landscape.num_cliffs, landscape.cliff_density)
        print(landscape.max_sali, landscape.rmodi)
    """
    items = _input.metric_input(items, distance_matrix, comparison, kwargs, "activity_landscape")
    if activity is MISSING:
        raise TypeError("activity_landscape() missing required argument: 'activity'")
    is_matrix = isinstance(items, Matrix)

    # ValueError, not TypeError: the argument's type is right, its storage is
    # not. Ahead of the gate, whose remedies cannot rescue a sparse matrix.
    if is_matrix and isinstance(items.storage, SparseStorage):
        raise ValueError(
            "activity_landscape requires complete pairwise distances; "
            "SparseStorage is not supported")

    values = _activity_values(activity, "activity")
    # Ahead of the length check for the same reason as in sar_coherence(): a
    # zero-sample matrix is constructible, so 0 == 0 agrees and the emptiness
    # would only be caught in C++.
    if not values:
        raise ValueError("activity_landscape() requires a non-empty activity")

    if is_matrix and len(values) != items.num_samples:
        raise ValueError(
            f"activity has {len(values)} entries but the matrix covers "
            f"{items.num_samples} samples")

    # Mirrors validate_landscape_options() in src/cluster/sar_coherence.cpp:
    # the same three thresholds in the same order, each tested for finiteness
    # before sign, so a threshold Python can inspect for itself is refused
    # with the message this signature documents.
    distance_value, activity_value, rmodi_value = _checked_thresholds(
        distance_threshold, activity_threshold, rmodi_delta)
    num_threads_value = _input.size_argument(num_threads, "num_threads")
    chunk_size_value = _input.diversity_int(chunk_size, "chunk_size", 1)

    if is_matrix:
        _facts.require_comparable(items, "activity_landscape")
        target = items.storage
    else:
        source = _input.diversity_source(items, comparison, kwargs, "activity_landscape",
                                         refuse_dropped=True)
        # A comparison's size is known only once it is built, so this check
        # follows its facts check, where a matrix's precedes its gate.
        if len(values) != source.size:
            raise ValueError(
                f"activity has {len(values)} entries but the comparison "
                f"covers {source.size} samples")
        target = source.target

    options = _cluster.ActivityLandscapeOptions()
    options.distance_threshold = distance_value
    options.activity_threshold = activity_value
    options.rmodi_delta = rmodi_value
    options.num_threads = num_threads_value
    options.chunk_size = chunk_size_value
    return _cluster.activity_landscape(target, values, options)._adopt()


def modelability(items=MISSING, activity_classes=MISSING, *, distance_matrix=MISSING,
                 comparison=None, num_threads=0, chunk_size=4096, **kwargs):
    """
    Score how well a descriptor separates activity classes.

    The MODI index of Golbraikh et al. (2014), generalized to K classes: the
    mean over classes of the fraction of members whose nearest neighbour shares
    the class. Run it before fitting a classifier, to find out whether the
    descriptor carries the signal at all.

    :param items: What the distances come from, in the three forms
        :func:`activity_landscape` takes; SparseStorage is refused on the same
        grounds. The comparison forms read every ordered pair through the same
        unordered-pair seam :func:`activity_landscape` reads,
        ``N * (N - 1)`` reads over ``N`` scored samples, because each sample's
        nearest neighbour is sought over its whole row; that is twice the reads
        of :func:`activity_landscape`, and the two visits of a pair see one
        value because both pass it lower index first. The result matches the
        matrix path on those same seam values, so a ``"rocs"`` run agrees with
        a ``pdist`` matrix rather than with a direct-``Compare`` one. With a
        single scored class nothing is scored and each pair is only validated,
        ``N * (N - 1) / 2`` reads.
    :param activity_classes: One class string per sample. An empty string is a
        missing annotation rather than a category, and its sample is dropped.
    :param distance_matrix: Keyword alias for ``items`` that accepts only a
        Matrix. Passing both is a TypeError.
    :param comparison: Comparison name, such as ``"fingerprint"``, when
        ``items`` is a sequence of items. Its options go in ``**kwargs``.
    :param num_threads: 0 selects the hardware concurrency. Nearest-neighbour
        ties resolve to the lowest scored index, so the result does not depend
        on this value. Coerced on :func:`activity_landscape`'s terms: a
        non-integer, -0.5 and infinity included, is a ``TypeError``, and an
        integer too large for a ``size_t`` raises ``OverflowError`` from the
        binding layer's ``size_t`` assignment.
    :param chunk_size: Pairwise distances per work unit on the comparison
        paths, at least 1; validated on every path. The result does not
        depend on it.
    :param kwargs: Comparison options, with ``comparison=`` only.
    :returns: A :class:`Modelability`.
    :raises TypeError: On :func:`activity_landscape`'s argument-routing
        conditions, reading ``activity_classes`` for ``activity``;
        ``activity_classes`` is not a sequence of strings, or ``num_threads``
        is not an integer, on :func:`activity_landscape`'s terms.
    :raises ValueError: On the same conditions as :func:`activity_landscape`,
        reading ``activity_classes`` for ``activity``, less the three threshold
        refusals, the oversized-value refusal and the activity refusals from
        C++: this function has no thresholds, and a class string has no
        magnitude. The negative ``num_threads`` refusal and the refusal of a
        negative or non-finite distance from C++ carry over unchanged.
    :raises OverflowError: If ``num_threads`` is an integer too large for a
        ``size_t``.

    Example::

        # nan >= 6.0 is False, so without the nan arm every missing
        # measurement would be annotated "inactive" rather than dropped.
        classes = ["" if math.isnan(a) else "active" if a >= 6.0 else "inactive"
                   for a in activity]
        report = cluster.modelability(dm, classes)
        print(report.modi, report.num_classes)
        print(report.classes[0].label, report.classes[0].fraction_same_class)
    """
    items = _input.metric_input(items, distance_matrix, comparison, kwargs, "modelability")
    if activity_classes is MISSING:
        raise TypeError("modelability() missing required argument: 'activity_classes'")
    is_matrix = isinstance(items, Matrix)

    if is_matrix and isinstance(items.storage, SparseStorage):
        raise ValueError(
            "modelability requires complete pairwise distances; "
            "SparseStorage is not supported")

    classes = _string_vector(activity_classes, "activity_classes", "class strings")
    # See activity_landscape(): the length check alone lets a zero-sample
    # matrix with an empty annotation through.
    if not classes:
        raise ValueError("modelability() requires a non-empty activity_classes")

    if is_matrix and len(classes) != items.num_samples:
        raise ValueError(
            f"activity_classes has {len(classes)} entries but the matrix "
            f"covers {items.num_samples} samples")

    num_threads_value = _input.size_argument(num_threads, "num_threads")
    chunk_size_value = _input.diversity_int(chunk_size, "chunk_size", 1)

    if is_matrix:
        _facts.require_comparable(items, "modelability")
        target = items.storage
    else:
        source = _input.diversity_source(items, comparison, kwargs, "modelability",
                                         refuse_dropped=True)
        # See activity_landscape(): a comparison's size is known only once it
        # is built.
        if len(classes) != source.size:
            raise ValueError(
                f"activity_classes has {len(classes)} entries but the "
                f"comparison covers {source.size} samples")
        target = source.target

    options = _cluster.ModelabilityOptions()
    options.num_threads = num_threads_value
    options.chunk_size = chunk_size_value
    return _cluster.modelability(target, classes, options)._adopt()
