"""vallis.chem.fingerprint - RDKit-compatible fingerprints on the OpenEye Toolkits.

Morgan, Atom Pair and Topological Torsion fingerprints come dense, sparse and
counted, singly or in contiguous batches.

The classes are the SWIG classes of the ``_fingerprint`` extension, so a batch
built here is accepted by the other vallis extensions. This module adds what
SWIG does not express well:

- read-only numpy views over fingerprint and batch storage (``Fingerprint.words``,
  ``Batch.words``, ``SparseBatch.indices``, ``CountBatch.counts`` and the rest).
  A batch view shares the batch's copy-on-write storage, so a later ``append``
  copies it and the view stays a snapshot of the rows it was taken with; a
  fingerprint view reads a snapshot copy of the fingerprint;
- Arrow export (``pyarrow.table(batch)``, :func:`vallis.chem.io.write_table`)
  through ``__arrow_c_stream__``, without copying, and ``from_arrow``;
- keyword-argument generators and functions (``morgan(mol, radius=2)``), which
  validate their options with oefp's error messages and reuse a cached generator
  for repeated dense calls;
- ``Fingerprint.from_on_bits``, the batch ``from_reader`` builders (and
  ``from_molecules``, another name for them) and :func:`to_openeye`.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the extension loads.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable, Sequence
from functools import lru_cache
from numbers import Integral
from typing import Any

import numpy as np

from vallis.chem import _build, _fingerprint
from vallis.chem._fingerprint import (
    AtomPairOptions,
    AtomPairProfile,
    Batch,
    BitEnvironment,
    BitLabels,
    BitMapping,
    CountBatch,
    CountFingerprint,
    CountFingerprint64,
    Fingerprint,
    MappedCountFingerprint,
    MappedFingerprint,
    MappedSparseCountFingerprint,
    MappedSparseFingerprint,
    MorganOptions,
    MorganProfile,
    SparseBatch,
    SparseFingerprint,
    Spec,
    TopologicalTorsionOptions,
    ValueType_BINARY,
    ValueType_COUNTED,
    dense_word_count,
    from_openeye,
    profile_atom_pair,
    profile_morgan,
)

__all__ = [
    "AtomPairGenerator",
    "AtomPairOptions",
    "AtomPairProfile",
    "Batch",
    "BitEnvironment",
    "BitLabels",
    "BitMapping",
    "CountBatch",
    "CountFingerprint",
    "CountFingerprint64",
    "Fingerprint",
    "MappedCountFingerprint",
    "MappedFingerprint",
    "MappedSparseCountFingerprint",
    "MappedSparseFingerprint",
    "MorganGenerator",
    "MorganOptions",
    "MorganProfile",
    "SparseBatch",
    "SparseFingerprint",
    "Spec",
    "TopologicalTorsionGenerator",
    "TopologicalTorsionOptions",
    "ValueType_BINARY",
    "ValueType_COUNTED",
    "atom_pair",
    "atom_pair_count",
    "atom_pair_sparse",
    "atom_pair_sparse_count",
    "dense_word_count",
    "from_openeye",
    "morgan",
    "morgan_count",
    "morgan_count_with_mapping",
    "morgan_sparse",
    "morgan_sparse_count",
    "morgan_sparse_count_with_mapping",
    "morgan_sparse_with_mapping",
    "morgan_with_mapping",
    "profile_atom_pair",
    "profile_morgan",
    "to_openeye",
    "topological_torsion",
    "topological_torsion_count",
    "topological_torsion_sparse",
    "topological_torsion_sparse_count",
]

_UINT32_MAX = 2**32 - 1

# The sparse functions do not fold, but the options still carry a fold size;
# these are the values oefp passed.
_ATOM_PAIR_SPARSE_NUM_BITS = 1 << 23
_UNFOLDED_NUM_BITS = 2048

# ============================================================================
# numpy views
# ============================================================================


def _storage_view(
    source: tuple[Any, tuple[int, ...]], dtype: type[np.generic]
) -> np.ndarray[Any, Any]:
    """Return a read-only numpy array over a ``(StorageBuffer, shape)`` pair.

    The extension's ``_*_view`` methods return the pair. The buffer is
    read-only and holds the storage it exposes, so the array (whose base it
    is) stays valid as long as it lives, and no write can reach the storage
    or the values the C++ object derives from it (popcounts, row offsets).
    """
    buffer, shape = source
    return np.frombuffer(buffer, dtype=dtype, count=math.prod(shape)).reshape(shape)


def _fingerprint_words(self: Any) -> np.ndarray[Any, Any]:
    """Read-only snapshot of the uint64 words, one row of ``word_count()`` words."""
    return _storage_view(self._words_view(), np.uint64)


def _count_indices(self: Any) -> np.ndarray[Any, Any]:
    """Read-only snapshot of the sorted uint32 indices of the nonzero counts."""
    return _storage_view(self._indices_view(), np.uint32)


def _count64_indices(self: Any) -> np.ndarray[Any, Any]:
    """Read-only snapshot of the sorted uint64 indices of the nonzero counts."""
    return _storage_view(self._indices_view(), np.uint64)


def _count_counts(self: Any) -> np.ndarray[Any, Any]:
    """Read-only snapshot of the uint32 counts, parallel to ``indices``."""
    return _storage_view(self._counts_view(), np.uint32)


def _sparse_indices(self: Any) -> np.ndarray[Any, Any]:
    """Read-only snapshot of the sorted uint32 on-bit identifiers."""
    return _storage_view(self._indices_view(), np.uint32)


def _batch_words(self: Any) -> np.ndarray[Any, Any]:
    """Read-only view of the row-major uint64 word matrix, rows x words per row."""
    return _storage_view(self._words_view(), np.uint64)


def _batch_popcounts(self: Any) -> np.ndarray[Any, Any]:
    """Read-only view of one uint32 popcount per row."""
    return _storage_view(self._popcounts_view(), np.uint32)


def _sparse_batch_indices(self: Any) -> np.ndarray[Any, Any]:
    """Read-only view of the flattened uint32 indices of every row."""
    return _storage_view(self._indices_view(), np.uint32)


def _sparse_batch_counts(self: Any) -> np.ndarray[Any, Any]:
    """Read-only view of the flattened uint32 counts, parallel to ``indices``."""
    return _storage_view(self._counts_view(), np.uint32)


def _sparse_batch_row_offsets(self: Any) -> np.ndarray[Any, Any]:
    """Read-only view of the ``size + 1`` uint64 row offsets into ``indices``."""
    return _storage_view(self._row_offsets_view(), np.uint64)


Fingerprint.words = property(_fingerprint_words)
CountFingerprint.indices = property(_count_indices)
CountFingerprint.counts = property(_count_counts)
CountFingerprint64.indices = property(_count64_indices)
CountFingerprint64.counts = property(_count_counts)
SparseFingerprint.indices = property(_sparse_indices)
Batch.words = property(_batch_words)
Batch.popcounts = property(_batch_popcounts)
CountBatch.indices = property(_sparse_batch_indices)
CountBatch.counts = property(_sparse_batch_counts)
CountBatch.row_offsets = property(_sparse_batch_row_offsets)
SparseBatch.indices = property(_sparse_batch_indices)
SparseBatch.row_offsets = property(_sparse_batch_row_offsets)

# A batch view shares the batch's storage, which is copy-on-write: an append
# while a view is alive copies the storage first, so the view keeps the rows
# it was taken with. A fingerprint view reads a copy of the fingerprint, so a
# later set_bit does not reach it either.

# ============================================================================
# Arrow export and import, equality
# ============================================================================


def _arrow_c_stream(self: Any, requested_schema: Any = None) -> Any:
    """Export the batch as an Arrow C stream PyCapsule, without copying.

    The columns are ``record_index`` (uint64), ``title`` (large_string) and
    the fingerprint data: ``fingerprint``, a ``fixed_size_list<uint64>`` of
    the row's words, for a :class:`Batch`; ``indices``, a
    ``large_list<uint32>``, for a :class:`SparseBatch`; ``indices`` and
    ``counts``, two ``large_list<uint32>`` columns, for a
    :class:`CountBatch`. The schema metadata holds ``vallis.format_version``
    (``"1"``) and ``vallis.fingerprint_spec_json``. The buffers point into
    the batch's storage and hold it, so a table made from the stream
    (``pyarrow.table(batch)``) stays valid after the batch is gone and is
    not changed by a later ``append``, which copies the storage first.

    :param requested_schema: ``None``, or an ``arrow_schema`` PyCapsule
        naming the same fields in the same order; the stream cannot be cast.
    :returns: A PyCapsule named ``"arrow_array_stream"``.
    :raises ValueError: When the requested schema has other fields.
    """
    return self._to_arrow().__arrow_c_stream__(requested_schema)


def _arrow_builder(build: Callable[[Any], Any]) -> Any:
    def from_arrow(cls: Any, source: Any, /) -> Any:
        """Build a batch from an Arrow table laid out as ``__arrow_c_stream__`` exports it.

        The rows are copied and validated as appended fingerprints are; the
        copy runs with the GIL released.

        :param source: Any object with ``__arrow_c_stream__``: an
            :func:`vallis.chem.io.read_table` stream, a ``pyarrow.Table``, a
            batch.
        :returns: A new batch.
        :raises TypeError: When ``source`` is not an Arrow stream producer.
        :raises ValueError: When the table has no ``vallis.fingerprint_spec_json``
            metadata, another ``vallis.format_version``, a spec for another
            batch type, a missing or mistyped column, a null value or an
            invalid row.
        """
        export = getattr(source, "__arrow_c_stream__", None)
        if export is None:
            raise TypeError(
                f"from_arrow expects an object with __arrow_c_stream__, not {type(source)!r}"
            )
        return build(export())

    return classmethod(from_arrow)


def _batch_equals(self: Any, other: Any) -> Any:
    """Return whether two batches hold the same spec, rows, titles and record indices."""
    if type(other) is not type(self):
        return NotImplemented
    return self._equals(other)


def _batch_not_equals(self: Any, other: Any) -> Any:
    result = _batch_equals(self, other)
    return result if result is NotImplemented else not result


for _batch_type, _build_from_arrow in (
    (Batch, _fingerprint._dense_batch_from_arrow),
    (SparseBatch, _fingerprint._sparse_batch_from_arrow),
    (CountBatch, _fingerprint._count_batch_from_arrow),
):
    _batch_type.__arrow_c_stream__ = _arrow_c_stream
    _batch_type.from_arrow = _arrow_builder(_build_from_arrow)
    _batch_type.__eq__ = _batch_equals
    _batch_type.__ne__ = _batch_not_equals
    # A batch is mutable, so it must not be hashed by value.
    _batch_type.__hash__ = None
del _batch_type, _build_from_arrow

# ============================================================================
# Construction helpers
# ============================================================================


def _from_on_bits(
    cls: Any, num_bits: int, bits: Iterable[int], *, algorithm: str = "manual"
) -> Any:
    """Create a dense binary fingerprint from on-bit indices.

    :param num_bits: Fingerprint size in bits.
    :param bits: Indices of the bits to set.
    :param algorithm: Stored as the spec's ``source_type``.
    :returns: A :class:`Fingerprint`.
    :raises RuntimeError: When a bit index is not smaller than ``num_bits``.
    """
    spec = Spec()
    spec.size_bits = int(num_bits)
    spec.value_type = ValueType_BINARY
    spec.source_name = "vallis-chem"
    spec.source_type = algorithm
    fp = cls(spec)
    for bit in bits:
        fp.set_bit(int(bit))
    return fp


Fingerprint.from_on_bits = classmethod(_from_on_bits)


def _batch_builder(build: Callable[..., Any], rows: str) -> tuple[Any, Any]:
    """Return the ``from_reader`` and ``from_molecules`` class methods of one batch type.

    :param build: The extension function that builds this batch type.
    :param rows: How a generator makes each row, for the docstring.
    """

    def from_reader(
        cls: Any,
        source: Any,
        generator: Any,
        /,
        *,
        threads: int = 0,
        chunk_size: int = 256,
        on_error: str = "skip",
    ) -> Any:
        options = _build.build_options(threads, chunk_size, on_error)
        with _build.build_source(source) as built:
            return build(built, generator, *options)

    from_reader.__doc__ = f"""Build a batch from an io reader or an iterable of molecules.

        Each row is ``{rows}`` for one molecule. The build runs in C++ on
        ``threads`` worker threads with the GIL released, and the rows come
        out in input order whatever the thread count.

        An :class:`vallis.chem.io.Reader` is read by the C++ build itself.
        Each row's record index is the record's position in the input,
        continuing from any records already read from the reader, and its
        title is the record's title. The reader is left after the last
        record the build read; while the build runs, reading it from Python
        raises ``RuntimeError``.

        Any other iterable is read one molecule at a time by the build's
        reader thread, which takes the GIL only while it takes and copies a
        molecule. Its record indices are positions in the iterable,
        counting from 0, and its titles the molecules' titles.

        :param source: An :class:`vallis.chem.io.Reader`, or an iterable of
            ``OEMolBase``.
        :param generator: A :class:`MorganGenerator`,
            :class:`AtomPairGenerator` or :class:`TopologicalTorsionGenerator`.
        :param threads: Worker threads; 0 uses one per hardware thread.
        :param chunk_size: Records handed to a worker at a time.
        :param on_error: ``"skip"`` leaves out a record that fails, so the
            batch can have fewer rows than the input and
            ``record_indices()`` has a gap, and writes one OpenEye warning
            listing the skipped records. ``"raise"`` raises
            :class:`vallis.chem.BuildError` for the failing record with the
            lowest index.
        :returns: A new batch, in input order.
        :raises vallis.chem.BuildError: When a record fails under
            ``on_error="raise"``.
        :raises TypeError: When an item of an iterable is not an
            ``OEMolBase`` (whatever ``on_error`` is), or ``generator`` is not
            a generator object.
        :raises ValueError: When ``on_error`` is neither ``"skip"`` nor
            ``"raise"``, ``chunk_size`` is not positive, ``threads`` is
            negative, or ``source`` is a closed reader.
        :raises KeyboardInterrupt: When Ctrl-C stops the build; it stops
            within about 100 ms, after its threads have joined.
        """

    def from_molecules(
        cls: Any,
        molecules: Any,
        generator: Any,
        /,
        *,
        threads: int = 0,
        chunk_size: int = 256,
        on_error: str = "skip",
    ) -> Any:
        """Build a batch from molecules; another name for :meth:`from_reader`.

        oefp's form that took a fingerprint function and keyword options is
        not kept: a generator object carries the options.
        """
        return cls.from_reader(
            molecules, generator, threads=threads, chunk_size=chunk_size, on_error=on_error
        )

    return classmethod(from_reader), classmethod(from_molecules)


Batch.from_reader, Batch.from_molecules = _batch_builder(
    _fingerprint._dense_batch_from_source, "generator.fingerprint(mol)"
)
SparseBatch.from_reader, SparseBatch.from_molecules = _batch_builder(
    _fingerprint._sparse_batch_from_source, "the generator's sparse binary fingerprint"
)
CountBatch.from_reader, CountBatch.from_molecules = _batch_builder(
    _fingerprint._count_batch_from_source, "the generator's folded count fingerprint"
)

# ============================================================================
# Option validation (oefp's messages)
# ============================================================================


def _uint32_option(context: str, name: str, value: Any, *, positive: bool) -> int:
    if not isinstance(value, Integral):
        raise TypeError(f"{context} {name} must be an integer.")
    normalized = int(value)
    if positive:
        if normalized <= 0:
            raise ValueError(f"{context} {name} must be greater than zero.")
    elif normalized < 0:
        raise ValueError(f"{context} {name} must be non-negative.")
    if normalized > _UINT32_MAX:
        raise ValueError(f"{context} {name} must be no greater than {_UINT32_MAX}.")
    return normalized


def _uint32_sequence(context: str, name: str, values: Iterable[Any]) -> list[int]:
    normalized_values: list[int] = []
    for value in values:
        if not isinstance(value, Integral):
            raise TypeError(f"{context} {name} entries must be integers.")
        normalized = int(value)
        if normalized < 0:
            raise ValueError(f"{context} {name} entries must be non-negative.")
        if normalized > _UINT32_MAX:
            raise ValueError(f"{context} {name} entries must be no greater than {_UINT32_MAX}.")
        normalized_values.append(normalized)
    return normalized_values


def _normalized_count_bounds(context: str, count_bounds: Sequence[int] | None) -> tuple[int, ...]:
    if count_bounds is None:
        return (1, 2, 4, 8)
    return tuple(_uint32_sequence(context, "count_bounds", count_bounds))


def _check_count_simulation(
    context: str, count_simulation: bool, count_bounds: tuple[int, ...], num_bits: int
) -> None:
    if count_simulation and not count_bounds:
        raise ValueError(
            f"{context} count_bounds cannot be empty when count simulation is enabled."
        )
    if count_simulation and len(count_bounds) >= num_bits:
        raise ValueError(f"{context} count_bounds length must be smaller than num_bits.")


def _normalized_morgan_values(
    radius: int,
    num_bits: int,
    use_chirality: bool,
    use_features: bool,
    use_bond_types: bool,
    only_nonzero_invariants: bool,
    include_ring_membership: bool,
    include_redundant_environments: bool,
    count_simulation: bool,
    count_bounds: Sequence[int] | None,
) -> tuple[int, int, bool, bool, bool, bool, bool, bool, bool, tuple[int, ...]]:
    radius_int = _uint32_option("Morgan", "radius", radius, positive=False)
    num_bits_int = _uint32_option("Morgan", "num_bits", num_bits, positive=True)
    bounds = _normalized_count_bounds("Morgan", count_bounds)
    _check_count_simulation("Morgan", count_simulation, bounds, num_bits_int)
    return (
        radius_int,
        num_bits_int,
        bool(use_chirality),
        bool(use_features),
        bool(use_bond_types),
        bool(only_nonzero_invariants),
        bool(include_ring_membership),
        bool(include_redundant_environments),
        bool(count_simulation),
        bounds,
    )


def _morgan_options(
    radius: int = 2,
    num_bits: int = 2048,
    use_chirality: bool = False,
    use_features: bool = False,
    use_bond_types: bool = True,
    only_nonzero_invariants: bool = False,
    include_ring_membership: bool = True,
    include_redundant_environments: bool = False,
    count_simulation: bool = False,
    count_bounds: Sequence[int] | None = None,
) -> Any:
    values = _normalized_morgan_values(
        radius,
        num_bits,
        use_chirality,
        use_features,
        use_bond_types,
        only_nonzero_invariants,
        include_ring_membership,
        include_redundant_environments,
        count_simulation,
        count_bounds,
    )
    options = MorganOptions()
    options.radius = values[0]
    options.num_bits = values[1]
    options.use_chirality = values[2]
    options.use_features = values[3]
    options.use_bond_types = values[4]
    options.only_nonzero_invariants = values[5]
    options.include_ring_membership = values[6]
    options.include_redundant_environments = values[7]
    options.count_simulation = values[8]
    options.count_bounds = list(values[9])
    return options


def _normalized_atom_pair_values(
    min_distance: int,
    max_distance: int,
    num_bits: int,
    use_chirality: bool,
    count_simulation: bool,
    count_bounds: Sequence[int] | None,
) -> tuple[int, int, int, bool, bool, tuple[int, ...]]:
    min_distance_int = _uint32_option("Atom Pair", "min_distance", min_distance, positive=False)
    max_distance_int = _uint32_option("Atom Pair", "max_distance", max_distance, positive=False)
    num_bits_int = _uint32_option("Atom Pair", "num_bits", num_bits, positive=True)
    bounds = _normalized_count_bounds("Atom Pair", count_bounds)
    if min_distance_int > max_distance_int:
        raise ValueError("Atom Pair min_distance cannot exceed max_distance.")
    if max_distance_int >= 31:
        raise ValueError("Atom Pair max_distance must be smaller than 31.")
    _check_count_simulation("Atom Pair", count_simulation, bounds, num_bits_int)
    return (
        min_distance_int,
        max_distance_int,
        num_bits_int,
        bool(use_chirality),
        bool(count_simulation),
        bounds,
    )


def _atom_pair_options(
    min_distance: int,
    max_distance: int,
    num_bits: int,
    use_chirality: bool,
    count_simulation: bool,
    count_bounds: Sequence[int] | None,
) -> Any:
    values = _normalized_atom_pair_values(
        min_distance, max_distance, num_bits, use_chirality, count_simulation, count_bounds
    )
    options = AtomPairOptions()
    options.min_distance = values[0]
    options.max_distance = values[1]
    options.num_bits = values[2]
    options.use_chirality = values[3]
    options.count_simulation = values[4]
    options.count_bounds = list(values[5])
    return options


def _normalized_topological_torsion_values(
    torsion_atom_count: int,
    num_bits: int,
    use_chirality: bool,
    count_simulation: bool,
    count_bounds: Sequence[int] | None,
) -> tuple[int, int, bool, bool, tuple[int, ...]]:
    torsion_atom_count_int = _uint32_option(
        "Topological Torsions", "torsion_atom_count", torsion_atom_count, positive=True
    )
    num_bits_int = _uint32_option("Topological Torsions", "num_bits", num_bits, positive=True)
    bounds = _normalized_count_bounds("Topological Torsions", count_bounds)
    if torsion_atom_count_int >= 8:
        raise ValueError("Topological Torsions torsion_atom_count must be smaller than 8.")
    _check_count_simulation("Topological Torsions", count_simulation, bounds, num_bits_int)
    return (
        torsion_atom_count_int,
        num_bits_int,
        bool(use_chirality),
        bool(count_simulation),
        bounds,
    )


def _topological_torsion_options(
    torsion_atom_count: int,
    num_bits: int,
    use_chirality: bool,
    count_simulation: bool,
    count_bounds: Sequence[int] | None,
) -> Any:
    values = _normalized_topological_torsion_values(
        torsion_atom_count, num_bits, use_chirality, count_simulation, count_bounds
    )
    options = TopologicalTorsionOptions()
    options.torsion_atom_count = values[0]
    options.num_bits = values[1]
    options.use_chirality = values[2]
    options.count_simulation = values[3]
    options.count_bounds = list(values[4])
    return options


# ============================================================================
# Generators
# ============================================================================


class MorganGenerator(_fingerprint.MorganGenerator):
    """Reusable generator for folded binary Morgan (ECFP/FCFP) fingerprints."""

    def __init__(
        self,
        *,
        radius: int = 2,
        num_bits: int = 2048,
        use_chirality: bool = False,
        use_features: bool = False,
        use_bond_types: bool = True,
        only_nonzero_invariants: bool = False,
        include_ring_membership: bool = True,
        include_redundant_environments: bool = False,
        count_simulation: bool = False,
        count_bounds: Sequence[int] | None = None,
    ) -> None:
        """Validate the options and create the C++ generator.

        The options and their defaults are RDKit's ``GetMorganGenerator``.

        :raises TypeError: When an integer option is not an integer.
        :raises ValueError: When an option is out of range.
        """
        super().__init__(
            _morgan_options(
                radius,
                num_bits,
                use_chirality,
                use_features,
                use_bond_types,
                only_nonzero_invariants,
                include_ring_membership,
                include_redundant_environments,
                count_simulation,
                count_bounds,
            )
        )


class AtomPairGenerator(_fingerprint.AtomPairGenerator):
    """Reusable generator for folded binary topological Atom Pair fingerprints."""

    def __init__(
        self,
        *,
        min_distance: int = 1,
        max_distance: int = 30,
        num_bits: int = 2048,
        use_chirality: bool = False,
        count_simulation: bool = True,
        count_bounds: Sequence[int] | None = None,
    ) -> None:
        """Validate the options and create the C++ generator.

        :raises TypeError: When an integer option is not an integer.
        :raises ValueError: When an option is out of range.
        """
        super().__init__(
            _atom_pair_options(
                min_distance, max_distance, num_bits, use_chirality, count_simulation, count_bounds
            )
        )


class TopologicalTorsionGenerator(_fingerprint.TopologicalTorsionGenerator):
    """Reusable generator for folded binary Topological Torsion fingerprints."""

    def __init__(
        self,
        *,
        torsion_atom_count: int = 4,
        num_bits: int = 2048,
        use_chirality: bool = False,
        count_simulation: bool = True,
        count_bounds: Sequence[int] | None = None,
    ) -> None:
        """Validate the options and create the C++ generator.

        :raises TypeError: When an integer option is not an integer.
        :raises ValueError: When an option is out of range.
        """
        super().__init__(
            _topological_torsion_options(
                torsion_atom_count, num_bits, use_chirality, count_simulation, count_bounds
            )
        )


# Generators are immutable once built, so the dense keyword functions share one
# per distinct option set. The functions pass normalized values, so equal
# options given as different spellings (a list or a tuple of count_bounds) hit
# the same entry.


@lru_cache(maxsize=32)
def _cached_morgan_generator(
    radius: int,
    num_bits: int,
    use_chirality: bool,
    use_features: bool,
    use_bond_types: bool,
    only_nonzero_invariants: bool,
    include_ring_membership: bool,
    include_redundant_environments: bool,
    count_simulation: bool,
    count_bounds: tuple[int, ...],
) -> MorganGenerator:
    return MorganGenerator(
        radius=radius,
        num_bits=num_bits,
        use_chirality=use_chirality,
        use_features=use_features,
        use_bond_types=use_bond_types,
        only_nonzero_invariants=only_nonzero_invariants,
        include_ring_membership=include_ring_membership,
        include_redundant_environments=include_redundant_environments,
        count_simulation=count_simulation,
        count_bounds=count_bounds,
    )


@lru_cache(maxsize=32)
def _cached_atom_pair_generator(
    min_distance: int,
    max_distance: int,
    num_bits: int,
    use_chirality: bool,
    count_simulation: bool,
    count_bounds: tuple[int, ...],
) -> AtomPairGenerator:
    return AtomPairGenerator(
        min_distance=min_distance,
        max_distance=max_distance,
        num_bits=num_bits,
        use_chirality=use_chirality,
        count_simulation=count_simulation,
        count_bounds=count_bounds,
    )


@lru_cache(maxsize=32)
def _cached_topological_torsion_generator(
    torsion_atom_count: int,
    num_bits: int,
    use_chirality: bool,
    count_simulation: bool,
    count_bounds: tuple[int, ...],
) -> TopologicalTorsionGenerator:
    return TopologicalTorsionGenerator(
        torsion_atom_count=torsion_atom_count,
        num_bits=num_bits,
        use_chirality=use_chirality,
        count_simulation=count_simulation,
        count_bounds=count_bounds,
    )


# ============================================================================
# Keyword functions: Morgan
# ============================================================================


def morgan(
    mol: Any,
    *,
    radius: int = 2,
    num_bits: int = 2048,
    use_chirality: bool = False,
    use_features: bool = False,
    use_bond_types: bool = True,
    only_nonzero_invariants: bool = False,
    include_ring_membership: bool = True,
    include_redundant_environments: bool = False,
    count_simulation: bool = False,
    count_bounds: Sequence[int] | None = None,
) -> Fingerprint:
    """Generate an RDKit-compatible folded binary Morgan fingerprint.

    :param mol: OpenEye molecule.
    :returns: A :class:`Fingerprint`; the options are :class:`MorganGenerator`'s.
    """
    generator = _cached_morgan_generator(
        *_normalized_morgan_values(
            radius,
            num_bits,
            use_chirality,
            use_features,
            use_bond_types,
            only_nonzero_invariants,
            include_ring_membership,
            include_redundant_environments,
            count_simulation,
            count_bounds,
        )
    )
    return generator.fingerprint(mol)


def morgan_with_mapping(
    mol: Any,
    *,
    radius: int = 2,
    num_bits: int = 2048,
    use_chirality: bool = False,
    use_features: bool = False,
    use_bond_types: bool = True,
    only_nonzero_invariants: bool = False,
    include_ring_membership: bool = True,
    include_redundant_environments: bool = False,
    count_simulation: bool = False,
    count_bounds: Sequence[int] | None = None,
) -> MappedFingerprint:
    """Generate a folded binary Morgan fingerprint and its bit-info mapping.

    :param mol: OpenEye molecule.
    :returns: A :class:`MappedFingerprint` (``.fingerprint`` and ``.mapping``).
    """
    options = _morgan_options(
        radius,
        num_bits,
        use_chirality,
        use_features,
        use_bond_types,
        only_nonzero_invariants,
        include_ring_membership,
        include_redundant_environments,
        count_simulation,
        count_bounds,
    )
    return _fingerprint.morgan_with_mapping(mol, options)


def morgan_count(
    mol: Any,
    *,
    radius: int = 2,
    num_bits: int = 2048,
    use_chirality: bool = False,
    use_features: bool = False,
    use_bond_types: bool = True,
    only_nonzero_invariants: bool = False,
    include_ring_membership: bool = True,
    include_redundant_environments: bool = False,
) -> CountFingerprint:
    """Generate an RDKit-compatible folded count Morgan fingerprint.

    :param mol: OpenEye molecule.
    :returns: A :class:`CountFingerprint`.
    """
    options = _morgan_options(
        radius,
        num_bits,
        use_chirality,
        use_features,
        use_bond_types,
        only_nonzero_invariants,
        include_ring_membership,
        include_redundant_environments,
    )
    return _fingerprint.morgan_count(mol, options)


def morgan_count_with_mapping(
    mol: Any,
    *,
    radius: int = 2,
    num_bits: int = 2048,
    use_chirality: bool = False,
    use_features: bool = False,
    use_bond_types: bool = True,
    only_nonzero_invariants: bool = False,
    include_ring_membership: bool = True,
    include_redundant_environments: bool = False,
) -> MappedCountFingerprint:
    """Generate a folded count Morgan fingerprint and its bit-info mapping.

    :param mol: OpenEye molecule.
    :returns: A :class:`MappedCountFingerprint`.
    """
    options = _morgan_options(
        radius,
        num_bits,
        use_chirality,
        use_features,
        use_bond_types,
        only_nonzero_invariants,
        include_ring_membership,
        include_redundant_environments,
    )
    return _fingerprint.morgan_count_with_mapping(mol, options)


def morgan_sparse(
    mol: Any,
    *,
    radius: int = 2,
    use_chirality: bool = False,
    use_features: bool = False,
    use_bond_types: bool = True,
    only_nonzero_invariants: bool = False,
    include_ring_membership: bool = True,
    include_redundant_environments: bool = False,
) -> SparseFingerprint:
    """Generate an RDKit-compatible sparse (unfolded) binary Morgan fingerprint.

    :param mol: OpenEye molecule.
    :returns: A :class:`SparseFingerprint`.
    """
    options = _morgan_options(
        radius,
        _UNFOLDED_NUM_BITS,
        use_chirality,
        use_features,
        use_bond_types,
        only_nonzero_invariants,
        include_ring_membership,
        include_redundant_environments,
    )
    return _fingerprint.morgan_sparse(mol, options)


def morgan_sparse_with_mapping(
    mol: Any,
    *,
    radius: int = 2,
    use_chirality: bool = False,
    use_features: bool = False,
    use_bond_types: bool = True,
    only_nonzero_invariants: bool = False,
    include_ring_membership: bool = True,
    include_redundant_environments: bool = False,
) -> MappedSparseFingerprint:
    """Generate a sparse binary Morgan fingerprint and its raw bit-info mapping.

    :param mol: OpenEye molecule.
    :returns: A :class:`MappedSparseFingerprint`.
    """
    options = _morgan_options(
        radius,
        _UNFOLDED_NUM_BITS,
        use_chirality,
        use_features,
        use_bond_types,
        only_nonzero_invariants,
        include_ring_membership,
        include_redundant_environments,
    )
    return _fingerprint.morgan_sparse_with_mapping(mol, options)


def morgan_sparse_count(
    mol: Any,
    *,
    radius: int = 2,
    use_chirality: bool = False,
    use_features: bool = False,
    use_bond_types: bool = True,
    only_nonzero_invariants: bool = False,
    include_ring_membership: bool = True,
    include_redundant_environments: bool = False,
) -> CountFingerprint:
    """Generate an RDKit-compatible sparse (unfolded) count Morgan fingerprint.

    :param mol: OpenEye molecule.
    :returns: A :class:`CountFingerprint` over the raw identifier domain.
    """
    options = _morgan_options(
        radius,
        _UNFOLDED_NUM_BITS,
        use_chirality,
        use_features,
        use_bond_types,
        only_nonzero_invariants,
        include_ring_membership,
        include_redundant_environments,
    )
    return _fingerprint.morgan_sparse_count(mol, options)


def morgan_sparse_count_with_mapping(
    mol: Any,
    *,
    radius: int = 2,
    use_chirality: bool = False,
    use_features: bool = False,
    use_bond_types: bool = True,
    only_nonzero_invariants: bool = False,
    include_ring_membership: bool = True,
    include_redundant_environments: bool = False,
) -> MappedSparseCountFingerprint:
    """Generate a sparse count Morgan fingerprint and its raw bit-info mapping.

    :param mol: OpenEye molecule.
    :returns: A :class:`MappedSparseCountFingerprint`.
    """
    options = _morgan_options(
        radius,
        _UNFOLDED_NUM_BITS,
        use_chirality,
        use_features,
        use_bond_types,
        only_nonzero_invariants,
        include_ring_membership,
        include_redundant_environments,
    )
    return _fingerprint.morgan_sparse_count_with_mapping(mol, options)


# ============================================================================
# Keyword functions: Atom Pair
# ============================================================================


def atom_pair(
    mol: Any,
    *,
    min_distance: int = 1,
    max_distance: int = 30,
    num_bits: int = 2048,
    use_chirality: bool = False,
    count_simulation: bool = True,
    count_bounds: Sequence[int] | None = None,
) -> Fingerprint:
    """Generate an RDKit-compatible folded binary topological Atom Pair fingerprint.

    :param mol: OpenEye molecule.
    :returns: A :class:`Fingerprint`; the options are :class:`AtomPairGenerator`'s.
    """
    generator = _cached_atom_pair_generator(
        *_normalized_atom_pair_values(
            min_distance, max_distance, num_bits, use_chirality, count_simulation, count_bounds
        )
    )
    return generator.fingerprint(mol)


def atom_pair_count(
    mol: Any,
    *,
    min_distance: int = 1,
    max_distance: int = 30,
    num_bits: int = 2048,
    use_chirality: bool = False,
) -> CountFingerprint:
    """Generate an RDKit-compatible folded count Atom Pair fingerprint.

    :param mol: OpenEye molecule.
    :returns: A :class:`CountFingerprint`.
    """
    options = _atom_pair_options(min_distance, max_distance, num_bits, use_chirality, False, None)
    return _fingerprint.atom_pair_count(mol, options)


def atom_pair_sparse(
    mol: Any,
    *,
    min_distance: int = 1,
    max_distance: int = 30,
    use_chirality: bool = False,
    count_simulation: bool = True,
    count_bounds: Sequence[int] | None = None,
) -> SparseFingerprint:
    """Generate an RDKit-compatible sparse binary Atom Pair fingerprint.

    :param mol: OpenEye molecule.
    :returns: A :class:`SparseFingerprint`.
    """
    options = _atom_pair_options(
        min_distance,
        max_distance,
        _ATOM_PAIR_SPARSE_NUM_BITS,
        use_chirality,
        count_simulation,
        count_bounds,
    )
    return _fingerprint.atom_pair_sparse(mol, options)


def atom_pair_sparse_count(
    mol: Any,
    *,
    min_distance: int = 1,
    max_distance: int = 30,
    use_chirality: bool = False,
) -> CountFingerprint:
    """Generate an RDKit-compatible sparse count Atom Pair fingerprint.

    :param mol: OpenEye molecule.
    :returns: A :class:`CountFingerprint` over the raw identifier domain.
    """
    options = _atom_pair_options(
        min_distance, max_distance, _ATOM_PAIR_SPARSE_NUM_BITS, use_chirality, False, None
    )
    return _fingerprint.atom_pair_sparse_count(mol, options)


# ============================================================================
# Keyword functions: Topological Torsion
# ============================================================================


def topological_torsion(
    mol: Any,
    *,
    torsion_atom_count: int = 4,
    num_bits: int = 2048,
    use_chirality: bool = False,
    count_simulation: bool = True,
    count_bounds: Sequence[int] | None = None,
) -> Fingerprint:
    """Generate an RDKit-compatible folded binary Topological Torsion fingerprint.

    :param mol: OpenEye molecule.
    :returns: A :class:`Fingerprint`; the options are
        :class:`TopologicalTorsionGenerator`'s.
    """
    generator = _cached_topological_torsion_generator(
        *_normalized_topological_torsion_values(
            torsion_atom_count, num_bits, use_chirality, count_simulation, count_bounds
        )
    )
    return generator.fingerprint(mol)


def topological_torsion_count(
    mol: Any,
    *,
    torsion_atom_count: int = 4,
    num_bits: int = 2048,
    use_chirality: bool = False,
) -> CountFingerprint:
    """Generate an RDKit-compatible folded count Topological Torsion fingerprint.

    :param mol: OpenEye molecule.
    :returns: A :class:`CountFingerprint`.
    """
    options = _topological_torsion_options(torsion_atom_count, num_bits, use_chirality, False, None)
    return _fingerprint.topological_torsion_count(mol, options)


def topological_torsion_sparse(
    mol: Any,
    *,
    torsion_atom_count: int = 4,
    use_chirality: bool = False,
    count_simulation: bool = True,
    count_bounds: Sequence[int] | None = None,
) -> SparseFingerprint:
    """Generate an RDKit-compatible sparse binary Topological Torsion fingerprint.

    :param mol: OpenEye molecule.
    :returns: A :class:`SparseFingerprint`.
    """
    options = _topological_torsion_options(
        torsion_atom_count, _UNFOLDED_NUM_BITS, use_chirality, count_simulation, count_bounds
    )
    return _fingerprint.topological_torsion_sparse(mol, options)


def topological_torsion_sparse_count(
    mol: Any,
    *,
    torsion_atom_count: int = 4,
    use_chirality: bool = False,
) -> CountFingerprint64:
    """Generate an RDKit-compatible raw sparse count Topological Torsion fingerprint.

    :param mol: OpenEye molecule.
    :returns: A :class:`CountFingerprint64`, whose indices are uint64 codes.
    """
    options = _topological_torsion_options(
        torsion_atom_count, _UNFOLDED_NUM_BITS, use_chirality, False, None
    )
    return _fingerprint.topological_torsion_sparse_count(mol, options)


# ============================================================================
# OpenEye interop
# ============================================================================


def to_openeye(fp: Fingerprint) -> Any:
    """Export a fingerprint imported with :func:`from_openeye` as an ``OEFingerPrint``.

    The fingerprint type is resolved through ``openeye.oegraphsim`` in this
    process, so ``OEIsSameFPType`` compares it with fingerprints Python made.

    :param fp: A dense binary fingerprint whose spec carries OpenEye type metadata.
    :returns: An ``openeye.oegraphsim.OEFingerPrint``.
    :raises ValueError: When the spec carries no OpenEye type metadata, or the
        type it names cannot be resolved.
    """
    from openeye import oechem, oegraphsim

    spec = fp.spec
    if spec.value_type != ValueType_BINARY or spec.source_name != "OpenEye":
        raise ValueError("Fingerprint spec does not contain OpenEye fingerprint type metadata.")

    fp_type = None
    if spec.source_type:
        fp_type = oegraphsim.OEGetFPType(spec.source_type)
        if fp_type is None:
            raise ValueError("OpenEye fingerprint type metadata could not be resolved.")
    elif spec.has_source_type_id:
        fp_type = oegraphsim.OEGetFPType(spec.source_type_id)

    if fp_type is None:
        raise ValueError("OpenEye fingerprint type metadata could not be resolved.")

    exported = oegraphsim.OEFingerPrint()
    byte_count = (fp.num_bits + 7) // 8
    data = oechem.OEUCharArray(fp.words.tobytes()[:byte_count])
    exported.SetData(data, fp.num_bits)
    exported.SetFPTypeBase(fp_type)
    return exported
