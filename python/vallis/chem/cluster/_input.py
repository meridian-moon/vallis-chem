"""Input handling shared by the clustering entry points.

Three ways to name the distances reach every entry point: a
:class:`vallis.chem.distance.Matrix`, a built
:class:`vallis.chem.distance.Comparison`, or a sequence of items with a
comparison name. :func:`metric_input` resolves the ``items`` and
``distance_matrix`` arguments of the entry points that take both,
:func:`diversity_source` dispatches an input onto one of the three paths, and
:func:`streaming_target` adds the metric gate of the entry points that cluster
a matrix or straight from a comparison. The coercions of the result
constructors and of the scalar options several entry points share live here
too.
"""

import collections.abc
import ctypes
import math
import operator

import numpy as np

from vallis.chem.distance import (
    Comparison,
    CrossMatrix,
    Matrix,
    SparseStorage,
    _comparisons,
    _facts,
)

#: The one "not given" default of every entry point whose first arguments may
#: come by keyword; a second sentinel would read as a real argument to the
#: entry points that compare against this one.
MISSING = object()

SIZE_T_MAX = (1 << (8 * ctypes.sizeof(ctypes.c_size_t))) - 1

#: Why a matrix takes no threshold-graph budget, for :func:`graph_budget`.
MATRIX_BUDGET_REFUSAL = "a distance matrix is clustered as it is, with no graph budget"

#: Why the threshold-graph paths need a repeatable comparison.
THRESHOLD_GRAPH_REASON = "the threshold graph compares every pair twice"


# ----------------------------------------------------------------------------
# Result constructor fields
# ----------------------------------------------------------------------------
def result_type_name(value):
    """
    Name a refused value's type for a message, with its module unless builtin.

    numpy's scalar types share builtin names (``type(numpy.True_).__name__``
    is ``"bool"``), so an unqualified name could name an accepted type.
    """
    kind = type(value)
    if kind.__module__ == "builtins":
        return kind.__qualname__
    return f"{kind.__module__}.{kind.__qualname__}"


def result_iterable(values, field):
    """
    Return an iterator over a result constructor's sequence field.

    A mapping iterates its keys, and a str, bytes or bytearray its characters
    or byte values, so each would hand the constructor elements the caller
    never listed. They are refused rather than guessed at.

    :param values: The caller's sequence.
    :param field: Field name, for the message.
    :returns: An iterator over ``values``.
    :raises TypeError: If ``values`` is a mapping, a str, bytes or bytearray,
        or is not iterable.
    """
    if isinstance(values, (collections.abc.Mapping, str, bytes, bytearray)):
        raise TypeError(f"{field} must be a sequence, not {result_type_name(values)}")
    try:
        return iter(values)
    except TypeError as error:
        raise TypeError(f"{field} must be a sequence, not {result_type_name(values)}") from error


def result_indices(values, field):
    """
    Coerce a result constructor's sequence field with ``operator.index``.

    Each element is coerced on its own. ``int()`` would truncate a float and
    parse a numeric string, and a vectorized dtype check would disagree with
    ``operator.index`` on object and boolean arrays.

    :param values: The caller's sequence.
    :param field: Field name, for the messages.
    :returns: The elements as Python ints, in order.
    :raises TypeError: If ``values`` is refused by :func:`result_iterable`, or
        an element is refused by ``operator.index`` (a float, a str, None, a
        nested list or array, or on NumPy 2.3 and later a ``numpy.bool_``).
    """
    indices = []
    for position, value in enumerate(result_iterable(values, field)):
        try:
            indices.append(operator.index(value))
        except TypeError as error:
            raise TypeError(
                f"{field} must contain integers; element {position} is "
                f"{result_type_name(value)}") from error
    return indices


def result_index(value, field):
    """
    Coerce a result constructor's scalar integer field with ``operator.index``.

    :param value: The caller's value.
    :param field: Field name, for the message.
    :returns: The value as a Python int.
    :raises TypeError: If ``value`` is refused by ``operator.index``.
    """
    try:
        return operator.index(value)
    except TypeError as error:
        raise TypeError(f"{field} must be an integer, not {result_type_name(value)}") from error


def result_pairs(values, field):
    """
    Coerce a result constructor's sequence of index pairs, such as a merge tree.

    :param values: The caller's sequence of pairs.
    :param field: Field name, for the messages.
    :returns: A tuple of ``(int, int)`` tuples.
    :raises TypeError: If ``values`` or a pair is refused by
        :func:`result_iterable`, or an entry by ``operator.index``.
    :raises ValueError: If a pair does not hold exactly two entries.
    """
    pairs = []
    for position, pair in enumerate(result_iterable(values, field)):
        name = f"{field}[{position}]"
        # The count is checked before the entries, so a pair of the wrong
        # length is always the ValueError, whatever its entries hold.
        entries = list(result_iterable(pair, name))
        if len(entries) != 2:
            raise ValueError(f"{name} must hold exactly two entries, not {len(entries)}")
        left, right = result_indices(entries, name)
        pairs.append((left, right))
    return tuple(pairs)


def result_str(value, field):
    """
    Require a result constructor's string field to be a str.

    :param value: The caller's value.
    :param field: Field name, for the message.
    :returns: ``value`` as an exact str.
    :raises TypeError: If ``value`` is not a str.
    """
    if not isinstance(value, str):
        raise TypeError(f"{field} must be a str, not {result_type_name(value)}")
    # str.__str__ copies a subclass instance into an exact str, so a
    # subclass's overridden methods never reach the stored result.
    return str.__str__(value)


def result_strings(values, field):
    """
    Require every element of a result constructor's sequence field to be a str.

    :param values: The caller's sequence.
    :param field: Field name, for the messages.
    :returns: The elements as exact strs, in order.
    :raises TypeError: If ``values`` is refused by :func:`result_iterable`, or
        an element is not a str.
    """
    strings = []
    for position, value in enumerate(result_iterable(values, field)):
        if not isinstance(value, str):
            raise TypeError(
                f"{field} must contain str; element {position} is {result_type_name(value)}")
        strings.append(str.__str__(value))
    return strings


def result_labels_and_clusters(labels, clusters):
    """
    Coerce the two fields every result constructor takes.

    :param labels: Per-item integer labels.
    :param clusters: Iterable of cluster member iterables.
    :returns: ``(labels, clusters)``: a writable numpy ``intp`` array and a
        tuple of member tuples.
    :raises TypeError: If a field, a cluster, a label or a member is refused
        by :func:`result_indices`.
    :raises ValueError: If a label does not fit a numpy ``intp``.
    """
    coerced = result_indices(labels, "labels")
    try:
        array = np.array(coerced, dtype=np.intp)
    except OverflowError as error:
        # operator.index admits any Python int; only the intp array cannot
        # hold one, and that is a bad value, not a bad type.
        raise ValueError("labels must contain integers that fit a numpy intp") from error
    members = tuple(
        tuple(result_indices(cluster, f"clusters[{position}]"))
        for position, cluster in enumerate(result_iterable(clusters, "clusters")))
    return array, members


# ----------------------------------------------------------------------------
# Scalar options
# ----------------------------------------------------------------------------
def flag(value, argument_name):
    """
    Coerce a caller-supplied boolean option, refusing strings.

    Every non-empty str is truthy, so ``bool("false")`` and ``bool("no")`` are
    both ``True`` and a flag the caller meant to clear would silently be set.
    Only str is rejected: ints, numpy bools and None all have an unambiguous
    truth value, and callers do pass ``1`` and ``0``.

    :param value: The option as the caller passed it.
    :param argument_name: Parameter name, for the error message.
    :returns: The value as a native bool.
    :raises TypeError: If ``value`` is a str.
    """
    if isinstance(value, str):
        raise TypeError(
            f"{argument_name} must be a bool, not a str: every non-empty "
            f"string is true, so {value!r} would enable it")
    return bool(value)


def size_argument(value, name):
    """
    Coerce a ``num_threads`` or ``chunk_size`` that refuses a non-integer with TypeError.

    :param value: Caller value; zero means "choose for me".
    :param name: Option name for the message.
    :returns: The coerced int.
    :raises TypeError: If the value is not an integer.
    :raises ValueError: If the value is negative.
    """
    # operator.index refuses None and a float or str, which int() would
    # truncate or parse. A negative value would reach a size_t option field
    # and raise OverflowError there.
    coerced = operator.index(value)
    if coerced < 0:
        raise ValueError(f"{name} must be non-negative")
    return coerced


def diversity_int(value, name, minimum):
    """
    Coerce an integer option, refusing a non-integer with ValueError.

    :param value: Caller value.
    :param name: Option name for the messages.
    :param minimum: Smallest accepted value.
    :returns: The coerced int.
    :raises ValueError: If the value is not an integer, is below the minimum,
        or does not fit a size_t.
    """
    # operator.index() accepts int and numpy integers and refuses
    # float/str/None; int() would silently truncate 2.5. bool is an int
    # subclass that index() also accepts, and count=True is a caller mistake
    # rather than a count of one, so it is refused first.
    if isinstance(value, bool):
        raise ValueError(f"{name} must be an integer, got {value!r}")
    try:
        coerced = operator.index(value)
    except TypeError:
        raise ValueError(f"{name} must be an integer, got {value!r}") from None
    if coerced < minimum:
        raise ValueError(f"{name} must be at least {minimum}")
    if coerced > SIZE_T_MAX:
        raise ValueError(f"{name} exceeds size_t maximum")
    return coerced


def diversity_threshold(value):
    """
    Coerce a distance threshold, refusing NaN, infinity and negatives.

    :param value: Caller value.
    :returns: The coerced float.
    :raises ValueError: If the value is NaN, infinite or negative.
    """
    try:
        coerced = float(value)
    except OverflowError as error:
        # An int beyond double range is the infinity refused below, failing
        # one step earlier.
        raise ValueError("threshold must be finite") from error
    if math.isnan(coerced):
        raise ValueError("threshold must be a number, not NaN")
    if math.isinf(coerced):
        raise ValueError("threshold must be finite")
    if coerced < 0.0:
        raise ValueError("threshold must be non-negative")
    return coerced


def _budget(value, *, unit, caller, refusal, refused_when):
    """
    Validate a byte or comparison budget in the fixed order both budgets share.

    A call that spends no such budget is refused first, whatever the value;
    then a bool; then the type and the sign.

    :param value: Caller value; None applies the native default.
    :param unit: ``"max_graph_bytes"`` or ``"max_comparisons"``.
    :param caller: Entry point name for the messages.
    :param refusal: Why this call spends no such budget, or None.
    :param refused_when: Completes "takes <unit> only when it ...".
    :returns: The budget, or 0 for the native default.
    """
    if value is None:
        return 0
    if refusal is not None:
        raise TypeError(f"{caller}() takes {unit} only when it {refused_when}; {refusal}")
    noun = "bytes" if unit == "max_graph_bytes" else "comparisons"
    # bool is an int subclass, and True would read as a budget of one.
    if isinstance(value, bool):
        raise TypeError(f"{unit} must be an integer number of {noun}, not a bool")
    try:
        coerced = operator.index(value)
    except TypeError:
        raise TypeError(
            f"{unit} must be an integer number of {noun} or None, not "
            f"{type(value).__name__}") from None
    if coerced <= 0:
        raise ValueError(f"{unit} must be positive, got {coerced}")
    if coerced > SIZE_T_MAX:
        raise ValueError(f"{unit} exceeds size_t maximum")
    return coerced


def graph_budget(max_graph_bytes, caller, *, refusal=None):
    """
    Validate a threshold-graph memory budget and return its native value.

    :param max_graph_bytes: Caller value; None applies the native default.
    :param caller: Entry point name for the messages.
    :param refusal: Why this call builds no threshold graph, or None when it
        builds one.
    :returns: The byte budget, or 0 for the default limit.
    :raises TypeError: If the call builds no graph, or the value is a bool or
        not an integer.
    :raises ValueError: If the value is not positive or exceeds a size_t.
    """
    return _budget(max_graph_bytes, unit="max_graph_bytes", caller=caller, refusal=refusal,
                   refused_when="builds a threshold graph from a comparison")


def comparison_budget(max_comparisons, caller, *, refusal=None):
    """
    Validate a streamed-comparison work budget and return its native value.

    :param max_comparisons: Caller value; None applies the native default.
    :param caller: Entry point name for the messages.
    :param refusal: Why this call scores no pair, or None when it does.
    :returns: The comparison budget, or 0 for the native default.
    :raises TypeError: If the call scores no pair, or the value is a bool or
        not an integer.
    :raises ValueError: If the value is not positive or exceeds a size_t.
    """
    return _budget(max_comparisons, unit="max_comparisons", caller=caller, refusal=refusal,
                   refused_when="clusters from a comparison")


# ----------------------------------------------------------------------------
# Comparison facts
# ----------------------------------------------------------------------------
def refuse_distance_facts(facts, caller):
    """
    Refuse the declared facts that no caller may waive.

    :param facts: Facts dictionary from :func:`_facts.facts_from_comparison`.
    :param caller: Entry point name for the messages.
    :raises ValueError: If a fact refuses.
    """
    if facts['is_distance'] is False:
        raise ValueError(
            f"{caller} requires distances, but the comparison reports "
            "similarities; build it with similarity=False")
    if facts['zero_self'] is False:
        raise ValueError(
            f"{caller} requires a zero self-distance, but the comparison "
            "reports that d(x, x) is not zero")
    if facts['data_integrity'] == "nan_present":
        raise ValueError(
            f"{caller} cannot rank distances the comparison declares may be "
            "non-finite (missing='propagate'); use missing='complete_case'")


def refuse_comparison_facts(comparison_obj, caller):
    """
    Refuse a comparison whose declared facts rule out ranking its distances.

    Every fact read here is declared before any pair is scored, so a
    count-limited call cannot pass merely by never reaching a bad pair.
    "unknown" is accepted throughout.

    :param comparison_obj: Comparison about to be run.
    :param caller: Entry point name for the messages.
    :raises ValueError: If a fact refuses.
    """
    facts = _facts.facts_from_comparison(comparison_obj)
    refuse_distance_facts(facts, caller)
    if facts['data_integrity'] == "subset_scored":
        raise ValueError(
            f"{caller} cannot rank distances scored on per-pair feature "
            "subsets (missing='ignore'); they are not mutually comparable. "
            "Use missing='complete_case'")


def refuse_report_comparison(comparison_obj, caller, *, allow_nonmetric):
    """
    Refuse a comparison a metric-assuming entry point cannot score.

    The comparison counterpart of :func:`_facts.require_metric`: the refusals
    no flag waives, then its overridable tier, read from the declared facts.
    ``metric_probe`` is a matrix stamp with no comparison counterpart.

    :param comparison_obj: Comparison about to be run.
    :param caller: Entry point name for the messages.
    :param allow_nonmetric: Proceed despite a triangle or subset fact.
    :raises ValueError: If a fact refuses.
    """
    facts = _facts.facts_from_comparison(comparison_obj)
    refuse_distance_facts(facts, caller)
    if allow_nonmetric:
        return
    if facts['triangle'] is False:
        raise ValueError(
            f"the measure behind this comparison "
            f"({comparison_obj.comparison_name()}) violates the triangle "
            f"inequality; {caller} assumes a metric. "
            f"Pass allow_nonmetric=True to proceed anyway.")
    if facts['data_integrity'] == "subset_scored":
        raise ValueError(
            f"this comparison scores on a per-pair subset of features "
            f"(missing='ignore'), so its distances are not mutually "
            f"comparable; {caller} assumes a metric. "
            f"Pass allow_nonmetric=True to proceed anyway.")


def refuse_dropped_items(excluded, caller):
    """
    Refuse an item list whose normalization dropped an item.

    Labels and activities are positional, one per caller item, so a dropped
    item would shift every later one onto another item's distances.

    :param excluded: ``(position, reason)`` pairs from normalization.
    :param caller: Entry point name for the message.
    :raises ValueError: If any item was dropped.
    """
    if excluded:
        position, reason = excluded[0]
        raise ValueError(
            f"{caller} scores every item by position, but normalizing the "
            f"inputs dropped item {position} ({reason}); remove it, with its "
            "label or activity, before the call")


def refuse_unrepeatable(items, comparison, caller, reason=THRESHOLD_GRAPH_REASON):
    """
    Refuse an unrepeatable comparison ahead of dispatch on a comparison path.

    The paths that cluster a pair in more than one pass, or in an order unlike
    a matrix fill, need ``compare`` to return the same value for a pair on
    every call, and the native entry points refuse a comparison that does not
    declare that through ``is_repeatable()``. A built comparison is asked
    directly. A named one can only be a built-in, and of those only ROCS
    declares nothing, so the name is checked instead: a ROCS build overlays
    every molecule onto itself before the native refusal could run.

    :param items: The resolved input.
    :param comparison: Comparison name, for the named path.
    :param caller: Entry point name for the messages.
    :param reason: Why the path needs repeatable scores, completing the
        refusal's "..., and ..." clause.
    :raises ValueError: If the input is a ROCS comparison, named or built, or
        a built comparison that does not declare repeatable scoring.
    """
    named_rocs = isinstance(comparison, str) and comparison.lower() == "rocs"
    built = isinstance(items, Comparison)
    if built and items.is_repeatable():
        return
    if named_rocs or (built and items.comparison_name() == "rocs"):
        raise ValueError(
            f"{caller}() cannot cluster a ROCS comparison without a matrix: "
            f"ROCS is not certified for the repeated scoring these paths do, "
            f"and {reason}. Compute the matrix with pdist(items, 'rocs') and "
            "pass that instead")
    if built:
        raise ValueError(
            f"{caller}() cannot cluster the {items.comparison_name()!r} "
            "comparison without a matrix: it does not declare repeatable "
            f"scoring, and {reason}. Compute the matrix with pdist() and pass "
            "that instead")


# ----------------------------------------------------------------------------
# Dispatch
# ----------------------------------------------------------------------------
class DiversitySource:
    """What one call runs on, after its input has been dispatched.

    ``positions`` maps a native index to a caller position and is None when
    the two coincide; ``num_positions`` is the caller's item count.
    """

    def __init__(self, target, size, num_positions, positions, excluded, matrix):
        self.target = target
        self.size = size
        self.num_positions = num_positions
        self.positions = positions
        self.excluded = excluded
        self.matrix = matrix

    def caller_position(self, index):
        """Map a native index back to the caller's position."""
        return index if self.positions is None else self.positions[index]

    def native_index(self, position, what):
        """
        Map a caller position to a native index.

        :param position: Non-negative caller position.
        :param what: Argument name for the messages.
        :returns: The native index.
        :raises ValueError: If the position is out of range, or names an item
            normalization dropped.
        """
        if position >= self.num_positions:
            raise ValueError(
                f"{what} {position} is outside the item range "
                f"(0 to {self.num_positions - 1})")
        if self.positions is None:
            return position
        for index, kept in enumerate(self.positions):
            if kept == position:
                return index
        reason = next(r for p, r in self.excluded if p == position)
        raise ValueError(
            f"{what} {position} names an item that normalization dropped ({reason})")


def _fixes_the_distances(items):
    """Whether ``items`` already fixes the distances: a matrix or a built comparison."""
    return isinstance(items, (Matrix, Comparison))


def diversity_source(items, comparison, kwargs, caller, *, allow_sparse=False,
                     defer_comparable_check=False, refuse_dropped=False,
                     refuse_facts=refuse_comparison_facts):
    """
    Dispatch an entry point's input onto one of its three paths.

    :param items: A Matrix, a built Comparison, or a sequence of items for a
        named comparison.
    :param comparison: Comparison name; the named path only.
    :param kwargs: Comparison options; the named path only. Consumed.
    :param caller: Entry point name for the messages.
    :param allow_sparse: Accept SparseStorage; for callers whose native entry
        points read sparse entries directly.
    :param defer_comparable_check: Skip the up-front comparison fact check;
        for callers that need to inspect ``source.size`` before gating.
    :param refuse_dropped: Refuse any item normalization dropped, before the
        comparison is built; for callers that score every item by position.
    :param refuse_facts: Fact check run on the comparison, called as
        ``refuse_facts(comparison_obj, caller)``; for callers whose gate
        differs from the default ranking gate.
    :returns: A :class:`DiversitySource`.
    :raises TypeError: If the input and the comparison arguments do not fit
        one path.
    :raises ValueError: If the storage is sparse and allow_sparse is False,
        normalization expanded or emptied the item list or, with
        refuse_dropped, dropped an item, or the comparison's facts refuse it
        (unless defer_comparable_check defers the check).
    """
    if isinstance(items, CrossMatrix):
        raise TypeError(
            f"{caller}() requires a Matrix; a CrossMatrix is rectangular and "
            "has no storage backend")

    if _fixes_the_distances(items):
        if comparison is not None or kwargs:
            raise TypeError(
                f"{caller}() takes no comparison or comparison options with a "
                "distance matrix or a prebuilt comparison, which already fix "
                "the distances")
        if isinstance(items, Matrix):
            # ValueError, not TypeError: the argument's type is right, its
            # storage is not.
            if isinstance(items.storage, SparseStorage) and not allow_sparse:
                raise ValueError(
                    f"{caller} requires complete pairwise distances; "
                    "SparseStorage is not supported")
            size = items.num_samples
            return DiversitySource(items.storage, size, size, None, [], items)
        if not defer_comparable_check:
            refuse_facts(items, caller)
        size = items.size()
        return DiversitySource(items, size, size, None, [], None)

    if not isinstance(comparison, str):
        raise TypeError(
            f"{caller}() requires comparison= to name a comparison, such as "
            "'fingerprint', when items is a sequence of items")

    items = list(items)
    _comparisons.validate_request(comparison, False, kwargs)
    kept, excluded = _comparisons.normalize_items(comparison, items, kwargs)
    # Normalization may drop items but must not add them: conformer expansion
    # would map one caller position onto several items, and no index this
    # function returns could then name what was chosen.
    if len(kept) + len(excluded) != len(items):
        raise ValueError(
            f"normalizing the inputs for the {comparison!r} comparison turned "
            f"{len(items)} items into {len(kept)}; {caller} reports caller "
            "positions and cannot map expanded items back to them. Expand "
            "conformers up front, or pass expand_conformers=False")
    # Ahead of the build: a comparison over the survivors can refuse them
    # with a native error that does not name the dropped item, and an empty
    # survivor list would otherwise be reported without it.
    if refuse_dropped:
        refuse_dropped_items(excluded, caller)
    if not kept:
        raise ValueError(f"{caller}() requires at least one item")
    dropped = {index for index, _ in excluded}
    positions = [p for p in range(len(items)) if p not in dropped]
    comparison_obj, _, _ = _comparisons.build_comparison(
        kept, comparison, False, kwargs, symmetric=True)
    refuse_facts(comparison_obj, caller)
    return DiversitySource(comparison_obj, comparison_obj.size(), len(items), positions,
                           [list(entry) for entry in excluded], None)


def metric_input(items, distance_matrix, comparison, kwargs, caller):
    """
    Resolve a metric entry point's ``items``/``distance_matrix`` pair.

    :param items: The positional input, or :data:`MISSING`.
    :param distance_matrix: The keyword alias, or :data:`MISSING`.
    :param comparison: Comparison name, for the named path.
    :param kwargs: Comparison options collected by ``**kwargs``.
    :param caller: Entry point name for the messages.
    :returns: The input to dispatch.
    :raises TypeError: If both or neither are given, the alias is not a
        Matrix, or the arguments fit no path.
    """
    if items is not MISSING and distance_matrix is not MISSING:
        raise TypeError(f"{caller}() got both items and distance_matrix; pass one")
    if items is MISSING and distance_matrix is MISSING:
        raise TypeError(f"{caller}() missing required argument: 'items'")
    if distance_matrix is not MISSING:
        # The alias keeps the old parameter's meaning exactly -- a matrix and
        # nothing else -- so it never routes a call onto a lazy path.
        if not isinstance(distance_matrix, Matrix):
            raise TypeError(f"{caller}() expects a Matrix")
        items = distance_matrix
    if _fixes_the_distances(items):
        # **kwargs exists only for comparison options. Beside a matrix or a
        # built comparison, every extra keyword is therefore a misspelling of
        # one of the function's own, and is named as Python would name it.
        if kwargs:
            raise TypeError(f"{caller}() got unexpected keyword arguments {sorted(kwargs)}")
        if comparison is not None:
            raise TypeError(
                f"{caller}() takes no comparison with a distance matrix or a "
                "prebuilt comparison, which already fix the distances")
    elif comparison is None:
        raise TypeError(
            f"{caller}() expects a Matrix, a prebuilt comparison, or a "
            "sequence of items with comparison=")
    return items


def streaming_target(items, comparison, kwargs, caller, allow_nonmetric, *,
                     reason=THRESHOLD_GRAPH_REASON):
    """
    Gate a metric clustering input and return what to cluster.

    Shared by the entry points that cluster either a matrix or straight from
    a comparison. A matrix passes :func:`_facts.require_metric`. A comparison
    is refused on its declared facts, honoring allow_nonmetric, before any
    pair is scored.

    :param items: The input :func:`metric_input` resolved.
    :param comparison: Comparison name, for the named path.
    :param kwargs: Comparison options; consumed.
    :param caller: Entry point name for the messages.
    :param allow_nonmetric: Proceed despite a triangle or subset fact.
    :param reason: Why the comparison path needs repeatable scores, for the
        ROCS refusal.
    :returns: Storage or a comparison.
    :raises TypeError: If allow_nonmetric is not a bool or ``numpy.bool_``,
        or a comparison option is unknown.
    :raises ValueError: If the gate refuses the input, the input is a ROCS
        comparison, or normalizing the items dropped one.
    """
    if not isinstance(items, Matrix):
        # Before the build, as require_metric checks it before reading any
        # fact: a malformed override is the caller's to fix whatever the
        # comparison turns out to be.
        _facts.check_allow_nonmetric(allow_nonmetric)
        refuse_unrepeatable(items, comparison, caller, reason)
    # allow_sparse: butina and dbscan read sparse entries, and the others
    # refuse sparse storage themselves, earlier and with their own message.
    # refuse_dropped: none of these results carries an excluded field, and
    # DBSCAN's -1 already means noise, so a dropped item has no faithful
    # representation.
    source = diversity_source(
        items, comparison, kwargs, caller, allow_sparse=True, refuse_dropped=True,
        refuse_facts=lambda obj, name: refuse_report_comparison(
            obj, name, allow_nonmetric=allow_nonmetric))
    if source.matrix is not None:
        _facts.require_metric(source.matrix, caller, allow_nonmetric=allow_nonmetric)
    return source.target
