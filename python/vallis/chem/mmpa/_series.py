"""The series query functions: oemmpa's keywords over the store's request methods.

Each function checks its keywords with oemmpa's messages, fills the request
struct and calls the store method, which releases the GIL. The store's own
validation failures are ``ValueError`` already (the C++ ``std::invalid_argument``),
so nothing is translated here.
"""

from __future__ import annotations

import math
import operator
import os
from collections.abc import Mapping
from itertools import pairwise

from vallis.chem._mmpa import (
    _UINT32_MAX,
    _UINT64_MAX,
    PropertyDirection_HIGHER_IS_BETTER,
    PropertyDirection_LOWER_IS_BETTER,
    SeriesNetworkRequest,
    SeriesSimilarityRequest,
    SimilarityMeasure_CENTRED_RMSD,
    SimilarityMeasure_SPEARMAN,
    SubstituentRankingRequest,
    _checked_selection,
    _integer,
)

_DIRECTIONS = {
    "higher": PropertyDirection_HIGHER_IS_BETTER,
    "higher_is_better": PropertyDirection_HIGHER_IS_BETTER,
    "lower": PropertyDirection_LOWER_IS_BETTER,
    "lower_is_better": PropertyDirection_LOWER_IS_BETTER,
}
_MEASURES = {
    "spearman": SimilarityMeasure_SPEARMAN,
    "crmsd": SimilarityMeasure_CENTRED_RMSD,
    "centred_rmsd": SimilarityMeasure_CENTRED_RMSD,
    "centered_rmsd": SimilarityMeasure_CENTRED_RMSD,
}
# Every stored constant has environment rows for radii 0 to 5 (seams spec 10.1).
_MAX_ENVIRONMENT_RADIUS = 5


def _enumerator(kind, value, names, spellings, enum, accepted, refusal=""):
    """Return the enumerator a name or an enumerator value stands for.

    :param kind: ``"direction"`` or ``"measure"``, for the messages.
    :param value: A key of ``names`` (case-insensitive, ``-`` read as ``_``) or
        one of ``accepted``.
    :param names: Name to enumerator.
    :param spellings: The two names the messages offer.
    :param enum: The C++ enum's name, for the messages.
    :param accepted: The enumerators accepted as values.
    :param refusal: Appended to the message for an int outside ``accepted``.
    :raises ValueError: For anything else, with oemmpa's message.
    """
    first, second = spellings
    if isinstance(value, str):
        key = value.strip().lower().replace("-", "_")
        if key not in names:
            raise ValueError(f"{kind} must be {first!r} or {second!r}, not {value!r}")
        return names[key]
    loose = f"{kind} must be {first!r}, {second!r} or a {enum} constant"
    # bool is an int subclass, so the test below would read True as an
    # enumerator and run a real query on a malformed request.
    if isinstance(value, bool):
        raise ValueError(f"{loose}, not {value!r}")
    # The enumerators are plain ints, so a float equal to one would compare equal
    # and then fail in the SWIG setter with a TypeError. Normalising first keeps
    # the failure a ValueError and makes the returned value the enumerator itself.
    try:
        normalized = operator.index(value)
    except TypeError:
        raise ValueError(f"{loose}, not {value!r}") from None
    if normalized in accepted:
        return normalized
    raise ValueError(loose + refusal)


def _direction_constant(direction):
    """Return the ``PropertyDirection`` enumerator for a name or enumerator."""
    return _enumerator(
        "direction",
        direction,
        _DIRECTIONS,
        ("higher", "lower"),
        "PropertyDirection",
        (PropertyDirection_HIGHER_IS_BETTER, PropertyDirection_LOWER_IS_BETTER),
        " other than UNSPECIFIED",
    )


def _measure_constant(measure):
    """Return the ``SimilarityMeasure`` enumerator for a name or enumerator."""
    return _enumerator(
        "measure",
        measure,
        _MEASURES,
        ("spearman", "crmsd"),
        "SimilarityMeasure",
        (SimilarityMeasure_SPEARMAN, SimilarityMeasure_CENTRED_RMSD),
    )


def _query_source(series_id, rgroups):
    """Return ``(series_id, smiles, values)`` from exactly one query source."""
    if (series_id is None) == (rgroups is None):
        raise ValueError("exactly one of series_id and rgroups is required")
    if series_id is not None:
        return _integer("series_id", series_id, 1, _UINT64_MAX), [], []
    # Callers meet a uniform ValueError at this boundary, so the TypeError of a
    # non-iterable argument or entry must not escape as itself.
    try:
        items = (
            list(rgroups.items())
            if isinstance(rgroups, Mapping)
            else [tuple(item) for item in rgroups]
        )
    except (TypeError, ValueError, OverflowError):
        raise ValueError(
            "rgroups must be a mapping or a sequence of (smiles, value) pairs"
        ) from None
    smiles = []
    values = []
    for item in items:
        if len(item) != 2:
            raise ValueError("rgroups entries must be (smiles, value) pairs")
        # float() raises TypeError for a non-number and OverflowError for an
        # integer too large to represent; both are shape failures, not bugs.
        try:
            smiles.append(str(item[0]))
            values.append(float(item[1]))
        except (TypeError, ValueError, OverflowError):
            raise ValueError(
                "rgroups entries must pair a SMILES string with a finite value"
            ) from None
    if len(smiles) < 2:
        raise ValueError("rgroups needs at least two entries")
    if not all(math.isfinite(value) for value in values):
        raise ValueError("rgroups values must be finite")
    return 0, smiles, values


def _validated_ladder(support_ladder):
    """Return the support ladder as a strictly decreasing list of positive ints."""
    try:
        levels = list(support_ladder)
    except (TypeError, ValueError, OverflowError):
        raise ValueError("support_ladder must be a sequence of positive integers") from None
    ladder = [_integer("support_ladder", level, 1, _UINT32_MAX) for level in levels]
    if not ladder:
        raise ValueError("support_ladder must not be empty")
    if any(later >= earlier for earlier, later in pairwise(ladder)):
        raise ValueError("support_ladder must be strictly decreasing")
    return ladder


def _environment_radius(value):
    """Return the request's radius: -1 for ``None`` (stored series), else 0 to 5.

    -1 is the request's spelling, not an argument: only ``None`` asks for
    stored series, as in oemmpa.
    """
    if value is None:
        return -1
    return _integer("environment_radius", value, 0, _MAX_ENVIRONMENT_RADIUS)


def _threshold(value):
    """Return a network threshold as a finite float."""
    if isinstance(value, bool):
        raise ValueError("threshold must be a number, not bool")
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        raise ValueError("threshold must be a finite number") from None
    if not math.isfinite(number):
        raise ValueError("threshold must be a finite number")
    return number


def rank_next_substituents(
    store,
    property_name,
    direction,
    *,
    series_id=None,
    rgroups=None,
    support_ladder=(20, 10, 5),
    shorten=True,
    min_query_length=3,
    selection=None,
    evidence=False,
    environment_radius=None,
):
    """Rank candidate next substituents for a query series (Matsy).

    A candidate is never a member of the original query, not even one that
    shortening dropped.

    :param store: :class:`DuckDBStore`.
    :param property_name: Stored property the series are ordered by.
    :param direction: ``"higher"`` or ``"lower"`` (case-insensitive) or a
        ``PropertyDirection_*`` constant; which end of the scale is better.
    :param series_id: Stored series to use as the query (its members' medians
        become the query values; when pooled, its pooled profile's). Exactly one
        of ``series_id`` and ``rgroups``.
    :param rgroups: Mapping of R-group SMILES to value, or a sequence of
        ``(smiles, value)`` pairs; at least two, values finite and distinct.
    :param support_ladder: Strictly decreasing positive support levels.
    :param shorten: Drop the least common query member and retry when no
        candidate reaches the last level (never below ``min_query_length``).
    :param min_query_length: Floor of the shortening (at least 2).
    :param selection: Optional :class:`SeriesSelection`; its
        ``include_up_enumerated`` reads the guessed stereo-variant rows too. Its
        ``constant`` must be empty: the store refuses it for a query.
    :param evidence: Also return the per-profile evidence rows, ordered by
        profile, then role (query before candidate), then position or SMILES.
    :param environment_radius: ``None`` ranks over stored series; 0 to 5 pools
        every series of one cut count whose constant shares its attachment
        environment at that radius into one profile, valued by the median over
        its distinct compounds. Pooled evidence reports ``series_id`` 0 and names
        the profile by ``environment_fingerprint_id`` and ``environment``.
    :returns: A :class:`SubstituentRankingResult`. Its ``environment_radius``
        reads ``-1`` for stored series, where oemmpa's collection read ``None``.
    :raises ValueError: For every documented request-validation failure, with
        the store's message.
    :raises TypeError: If ``selection`` is not a :class:`SeriesSelection`.
    :raises StorageError: For a database failure.
    """
    request = SubstituentRankingRequest()
    request.property_name = str(property_name)
    request.direction = _direction_constant(direction)
    query_series_id, smiles, values = _query_source(series_id, rgroups)
    request.query_series_id = query_series_id
    request.query_variable_smiles = smiles
    request.query_values = values
    request.support_ladder = _validated_ladder(support_ladder)
    request.shorten = bool(shorten)
    request.min_query_length = _integer("min_query_length", min_query_length, 2, _UINT32_MAX)
    if selection is not None:
        request.selection = _checked_selection(selection)
    request.include_evidence = bool(evidence)
    request.environment_radius = _environment_radius(environment_radius)
    return store.rank_next_substituents(request)


def find_similar_series(
    store,
    property_name,
    *,
    series_id=None,
    rgroups=None,
    min_overlap=3,
    measure="spearman",
    top=None,
    selection=None,
    evidence=False,
    environment_radius=None,
):
    """Find stored series, or pooled profiles, whose shared R-groups order like the query's.

    :param store: :class:`DuckDBStore`.
    :param property_name: Stored property the series are compared on.
    :param series_id: Stored query series (its own series, or when pooled its own
        profile, is excluded from the results). Exactly one of ``series_id`` and
        ``rgroups``.
    :param rgroups: Mapping of R-group SMILES to value, or ``(smiles, value)``
        pairs; ties are allowed.
    :param min_overlap: Minimum shared valued R-groups (at least 2).
    :param measure: ``"spearman"`` (descending) or ``"crmsd"`` (centred RMSD,
        ascending), or a ``SimilarityMeasure_*`` constant.
    :param top: Keep this many matches after sorting; ``None`` or 0 keeps all.
        The truncation only shortens the output, never the work.
    :param selection: Optional :class:`SeriesSelection`; its
        ``include_up_enumerated`` reads the guessed stereo-variant rows too. Its
        ``constant`` must be empty: the store refuses it for a query.
    :param evidence: Also return one row per (reported match, shared R-group),
        ordered by series id, fingerprint id, then R-group SMILES rather than in
        match order.
    :param environment_radius: ``None`` compares stored series; 0 to 5 pools them
        by attachment environment at that radius, as for
        :func:`rank_next_substituents`. Pooled matches report ``series_id`` 0, an
        empty ``constant``, and the profile's ``environment_fingerprint_id`` and
        ``environment``.
    :returns: A :class:`SeriesSimilarityResult`. Its ``environment_radius``
        reads ``-1`` for stored series, where oemmpa's collection read ``None``.
    :raises ValueError: For every documented request-validation failure, with
        the store's message.
    :raises TypeError: If ``selection`` is not a :class:`SeriesSelection`.
    :raises StorageError: For a database failure.
    """
    request = SeriesSimilarityRequest()
    request.property_name = str(property_name)
    query_series_id, smiles, values = _query_source(series_id, rgroups)
    request.query_series_id = query_series_id
    request.query_variable_smiles = smiles
    request.query_values = values
    request.min_overlap = _integer("min_overlap", min_overlap, 2, _UINT32_MAX)
    request.measure = _measure_constant(measure)
    request.top = 0 if top is None else _integer("top", top, 0, _UINT32_MAX)
    if selection is not None:
        request.selection = _checked_selection(selection)
    request.include_evidence = bool(evidence)
    request.environment_radius = _environment_radius(environment_radius)
    return store.find_similar_series(request)


def series_network(
    store,
    property_name,
    *,
    measure="spearman",
    min_overlap=3,
    top=10,
    threshold=None,
    environment_radius=None,
    selection=None,
    threads=None,
):
    """Build the bounded all-pairs similarity network of the stored series (seams spec 11).

    Every eligible profile (a stored series, or a pooled profile when
    ``environment_radius`` is given) keeps its ``top`` best neighbours by the
    measure among the profiles of its cut count that share at least
    ``min_overlap`` valued R-groups with it, after the threshold; the network is
    the union of those selections as undirected edges. Each profile's
    selections are exactly the first ``top`` matches :func:`find_similar_series`
    returns for it with the same settings. The result does not depend on
    ``threads``.

    :param store: :class:`DuckDBStore`.
    :param property_name: Stored property the profiles are compared on.
    :param measure: ``"spearman"`` (descending) or ``"crmsd"`` (centred RMSD,
        ascending), or a ``SimilarityMeasure_*`` constant.
    :param min_overlap: Minimum shared valued R-groups (at least 2).
    :param top: Neighbours each profile keeps before the union (at least 1).
    :param threshold: Keep only pairs whose Spearman is defined and at least
        this (``"spearman"``), or whose centred RMSD is at most this
        (``"crmsd"``); ``None`` keeps all.
    :param environment_radius: ``None`` for stored series; 0 to 5 pools them by
        attachment environment at that radius, as for
        :func:`rank_next_substituents`.
    :param selection: Optional :class:`SeriesSelection`; ``cut_count`` 0 reads
        every cut count, and profiles of different cut counts never meet. Its
        ``constant`` must be empty: the store refuses it for a query.
    :param threads: Scoring threads; ``None`` uses every CPU.
    :returns: A :class:`SeriesNetworkResult` of the edges and nodes. The
        measure, ``top`` and threshold are the request's, not the result's; its
        ``environment_radius`` reads ``-1`` for stored series, where oemmpa's
        collection read ``None``.
    :raises ValueError: For every documented request-validation failure, with
        the store's message.
    :raises TypeError: If ``selection`` is not a :class:`SeriesSelection`.
    :raises StorageError: For a database failure.
    """
    request = SeriesNetworkRequest()
    request.property_name = str(property_name)
    request.measure = _measure_constant(measure)
    request.min_overlap = _integer("min_overlap", min_overlap, 2, _UINT32_MAX)
    request.top = _integer("top", top, 1, _UINT32_MAX)
    if threshold is not None:
        request.has_threshold = True
        request.threshold = _threshold(threshold)
    request.environment_radius = _environment_radius(environment_radius)
    if selection is not None:
        request.selection = _checked_selection(selection)
    if threads is None:
        threads = os.cpu_count() or 1
    request.threads = _integer("threads", threads, 1, _UINT32_MAX)
    return store.build_series_network(request)
