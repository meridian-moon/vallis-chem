"""vallis.chem.fingerprint - RDKit-compatible fingerprints on the OpenEye Toolkits.

Morgan, Atom Pair and Topological Torsion fingerprints come dense, sparse and
counted, singly or in contiguous batches. :class:`OpenEyeGenerator` makes
OpenEye's own circular, tree, path and MACCS fingerprints, dense and sparse.

The classes are the SWIG classes of the ``_fingerprint`` extension, so a batch
built here is accepted by the other vallis extensions. This module adds what
SWIG does not express well:

- read-only numpy views over fingerprint and batch storage (``Fingerprint.words``,
  ``Batch.words``, ``SparseBatch.indices``, ``CountBatch.counts`` and the rest).
  A batch view shares the batch's copy-on-write storage, so a later ``append``
  copies it and the view stays a snapshot of the rows it was taken with; a
  fingerprint view reads a snapshot copy of the fingerprint;
- Arrow export (``pyarrow.table(batch)``, :func:`vallis.chem.io.write_table`)
  through ``__arrow_c_stream__``, without copying, and ``from_arrow``. After
  ``record_index`` (uint64) and ``title`` (large_string), a :class:`Batch`
  has ``fingerprint``, a ``fixed_size_list<uint64>`` of the row's words; a
  :class:`SparseBatch` ``indices``, a ``large_list<uint32>``; a
  :class:`CountBatch` ``indices`` and ``counts``, two ``large_list<uint32>``
  columns; a :class:`CountBatch64` the same columns with ``indices`` a
  ``large_list<uint64>``. The schema metadata holds ``vallis.format_version``
  (``"1"``) and ``vallis.fingerprint_spec_json``;
- keyword-argument generators and functions (``morgan(mol, radius=2)``), which
  validate their options with oefp's error messages and reuse a cached generator
  for repeated dense calls;
- ``Fingerprint.from_on_bits``, the batch ``from_reader`` builders (and
  ``from_molecules``, another name for them) and :func:`to_openeye`.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the extension loads.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Sequence
from functools import lru_cache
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
    CountBatch64,
    CountFingerprint,
    CountFingerprint64,
    Fingerprint,
    MappedCountFingerprint,
    MappedFingerprint,
    MappedSparseCountFingerprint,
    MappedSparseFingerprint,
    MorganOptions,
    MorganProfile,
    OpenEyeOptions,
    OpenEyeType_CIRCULAR,
    OpenEyeType_MACCS,
    OpenEyeType_PATH,
    OpenEyeType_TREE,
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
from vallis.chem._fingerprint_options import (
    atom_pair_options,
    morgan_options,
    normalized_atom_pair_values,
    normalized_morgan_values,
    normalized_topological_torsion_values,
    openeye_options,
    topological_torsion_options,
)
from vallis.chem._presentation import (
    arrow_builder,
    arrow_c_stream,
    install_equality,
    storage_view,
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
    "CountBatch64",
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
    "OpenEyeGenerator",
    "OpenEyeOptions",
    "OpenEyeType_CIRCULAR",
    "OpenEyeType_MACCS",
    "OpenEyeType_PATH",
    "OpenEyeType_TREE",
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

# The sparse functions do not fold, but the options still carry a fold size;
# these are the values oefp passed.
_ATOM_PAIR_SPARSE_NUM_BITS = 1 << 23
_UNFOLDED_NUM_BITS = 2048

# ============================================================================
# numpy views
# ============================================================================


def _fingerprint_words(self: Any) -> np.ndarray[Any, Any]:
    """Read-only snapshot of the uint64 words, one row of ``word_count()`` words."""
    return storage_view(self._words_view(), np.uint64)


def _count_indices(self: Any) -> np.ndarray[Any, Any]:
    """Read-only snapshot of the sorted uint32 indices of the nonzero counts."""
    return storage_view(self._indices_view(), np.uint32)


def _count64_indices(self: Any) -> np.ndarray[Any, Any]:
    """Read-only snapshot of the sorted uint64 indices of the nonzero counts."""
    return storage_view(self._indices_view(), np.uint64)


def _count_counts(self: Any) -> np.ndarray[Any, Any]:
    """Read-only snapshot of the uint32 counts, parallel to ``indices``."""
    return storage_view(self._counts_view(), np.uint32)


def _sparse_indices(self: Any) -> np.ndarray[Any, Any]:
    """Read-only snapshot of the sorted uint32 on-bit identifiers."""
    return storage_view(self._indices_view(), np.uint32)


def _batch_words(self: Any) -> np.ndarray[Any, Any]:
    """Read-only view of the row-major uint64 word matrix, rows x words per row."""
    return storage_view(self._words_view(), np.uint64)


def _batch_popcounts(self: Any) -> np.ndarray[Any, Any]:
    """Read-only view of one uint32 popcount per row."""
    return storage_view(self._popcounts_view(), np.uint32)


def _sparse_batch_indices(self: Any) -> np.ndarray[Any, Any]:
    """Read-only view of the flattened uint32 indices of every row."""
    return storage_view(self._indices_view(), np.uint32)


def _count_batch64_indices(self: Any) -> np.ndarray[Any, Any]:
    """Read-only view of the flattened uint64 indices of every row."""
    return storage_view(self._indices_view(), np.uint64)


def _sparse_batch_counts(self: Any) -> np.ndarray[Any, Any]:
    """Read-only view of the flattened uint32 counts, parallel to ``indices``."""
    return storage_view(self._counts_view(), np.uint32)


def _sparse_batch_row_offsets(self: Any) -> np.ndarray[Any, Any]:
    """Read-only view of the ``size + 1`` uint64 row offsets into ``indices``."""
    return storage_view(self._row_offsets_view(), np.uint64)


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
CountBatch64.indices = property(_count_batch64_indices)
CountBatch64.counts = property(_sparse_batch_counts)
CountBatch64.row_offsets = property(_sparse_batch_row_offsets)
SparseBatch.indices = property(_sparse_batch_indices)
SparseBatch.row_offsets = property(_sparse_batch_row_offsets)

# A batch view shares the batch's storage, which is copy-on-write: an append
# while a view is alive copies the storage first, so the view keeps the rows
# it was taken with. A fingerprint view reads a copy of the fingerprint, so a
# later set_bit does not reach it either.

# ============================================================================
# Arrow export and import, equality
# ============================================================================

_FROM_ARROW_DOC = """Build a batch from an Arrow table in the ``__arrow_c_stream__`` layout.

    The rows are copied and validated as appended fingerprints are; the copy
    runs with the GIL released.

    :param source: Any object with ``__arrow_c_stream__``: an
        :func:`vallis.chem.io.read_table` stream, a ``pyarrow.Table``, a batch.
    :returns: A new batch.
    :raises TypeError: When ``source`` is not an Arrow stream producer.
    :raises ValueError: When the table has no ``vallis.fingerprint_spec_json``
        metadata, another ``vallis.format_version``, a spec for another batch
        type, a missing or mistyped column, a null value or an invalid row.
    """

for _batch_type, _build_from_arrow in (
    (Batch, _fingerprint._dense_batch_from_arrow),
    (SparseBatch, _fingerprint._sparse_batch_from_arrow),
    (CountBatch, _fingerprint._count_batch_from_arrow),
    (CountBatch64, _fingerprint._count_batch64_from_arrow),
):
    _batch_type.__arrow_c_stream__ = arrow_c_stream
    _batch_type.from_arrow = arrow_builder(_build_from_arrow, _FROM_ARROW_DOC)
del _batch_type, _build_from_arrow
install_equality((Batch, SparseBatch, CountBatch, CountBatch64))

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


_ANY_GENERATOR = """A :class:`MorganGenerator`, :class:`AtomPairGenerator`,
        :class:`TopologicalTorsionGenerator` or :class:`OpenEyeGenerator`. A
        Morgan generator with ``count_simulation=True`` builds a :class:`Batch`
        only; for it, :class:`SparseBatch` and :class:`CountBatch` raise a
        ``ValueError``. An OpenEye generator has no counts, so for it the count
        batches raise a ``TypeError``. While OpenEye's memory-pool mode is not
        thread-safe, a build with one keeps the GIL and runs on the calling
        thread, whatever ``threads`` is."""


def _from_reader_doc(
    rows: str, generator: str = _ANY_GENERATOR, form_param: str = "", type_error: str = ""
) -> str:
    """Return the docstring of one batch type's ``from_reader``.

    :param rows: How a generator makes each row.
    :param generator: The text of the ``generator`` parameter's entry.
    :param form_param: The ``:param:`` entry of a keyword only this type takes.
    :param type_error: Another reason for the ``TypeError`` about ``generator``.
    """
    return f"""Build a batch from an io reader or an iterable of molecules.

    Each row is {rows} for one molecule.
{_build.BUILD_DOC}
    :param source: An :class:`vallis.chem.io.Reader`, or an iterable of
        ``OEMolBase``.
    :param generator: {generator}{form_param}
    {_build.BUILD_PARAMS}
    :returns: A new batch, in input order.
    {_build.BUILD_RAISES}
    :raises TypeError: When ``generator`` is not a generator object{type_error}.
    """


def _from_molecules_doc(form: str = "") -> str:
    """Return the docstring of one batch type's ``from_molecules``.

    :param form: A closing sentence about a keyword only this type takes.
    """
    return f"""Build a batch from molecules; another name for :meth:`from_reader`.

    oefp's form that took a fingerprint function and keyword options is not
    kept: a generator object carries the options.{form}
    """


def _build_batch(
    build: Callable[..., Any],
    source: Any,
    generator: Any,
    threads: int,
    chunk_size: int,
    on_error: str,
    *form: bool,
) -> Any:
    """Run one batch type's build: the body every ``from_reader`` shares.

    :param build: The extension function that builds the batch type.
    :param form: The extension function's arguments after the build options.
    """
    options = _build.build_options(threads, chunk_size, on_error)
    with _build.build_source(source) as built:
        return build(built, generator, *options, *form)


def _public_class_methods(owner: str, *functions: Callable[..., Any]) -> tuple[Any, ...]:
    """Return ``functions`` as class methods that name ``owner`` in their errors.

    The TypeError for a wrong call is built from ``__qualname__``, which would
    otherwise name the private factory the function was defined in.
    """
    for function in functions:
        function.__qualname__ = f"{owner}.{function.__name__}"
    return tuple(classmethod(function) for function in functions)


def _batch_builder(build: Callable[..., Any], doc: str, owner: str) -> tuple[Any, ...]:
    """Return the ``from_reader`` and ``from_molecules`` class methods of one batch type.

    :param build: The extension function that builds this batch type.
    :param doc: The docstring of ``from_reader``.
    :param owner: The batch class's name, so a wrong call's TypeError names
        ``Owner.from_reader`` rather than this factory's local function.
    """

    def from_reader(
        cls: Any,
        source: Any,
        generator: Any,
        *,
        threads: int = 0,
        chunk_size: int = 256,
        on_error: str = "skip",
    ) -> Any:
        return _build_batch(build, source, generator, threads, chunk_size, on_error)

    def from_molecules(
        cls: Any,
        molecules: Any,
        generator: Any,
        *,
        threads: int = 0,
        chunk_size: int = 256,
        on_error: str = "skip",
    ) -> Any:
        return cls.from_reader(
            molecules, generator, threads=threads, chunk_size=chunk_size, on_error=on_error
        )

    from_reader.__doc__ = doc
    from_molecules.__doc__ = _from_molecules_doc()
    return _public_class_methods(owner, from_reader, from_molecules)


def _count_batch_builder() -> tuple[Any, ...]:
    """Return ``CountBatch``'s ``from_reader`` and ``from_molecules`` class methods.

    They are :func:`_batch_builder`'s with the ``unfolded`` keyword, which no
    other batch type takes.
    """

    def from_reader(
        cls: Any,
        source: Any,
        generator: Any,
        *,
        unfolded: bool = False,
        threads: int = 0,
        chunk_size: int = 256,
        on_error: str = "skip",
    ) -> Any:
        return _build_batch(
            _fingerprint._count_batch_from_source,
            source,
            generator,
            threads,
            chunk_size,
            on_error,
            bool(unfolded),
        )

    def from_molecules(
        cls: Any,
        molecules: Any,
        generator: Any,
        *,
        unfolded: bool = False,
        threads: int = 0,
        chunk_size: int = 256,
        on_error: str = "skip",
    ) -> Any:
        return cls.from_reader(
            molecules,
            generator,
            unfolded=unfolded,
            threads=threads,
            chunk_size=chunk_size,
            on_error=on_error,
        )

    from_reader.__doc__ = _from_reader_doc(
        "the generator's folded count fingerprint, or its unfolded one\n"
        "    (:func:`morgan_sparse_count`, :func:`atom_pair_sparse_count`) with\n"
        "    ``unfolded=True``,",
        form_param="""
    :param unfolded: Whether the rows keep the method's own feature identifiers
        as indices instead of folding them to the generator's ``num_bits``. A
        :class:`TopologicalTorsionGenerator`'s identifiers need 64 bits; build
        those rows with :class:`CountBatch64`.""",
        type_error=""",
        or it has no count form, or ``unfolded`` is set and it has no 32-bit
        unfolded one; nothing is read from ``source`` then""",
    )
    from_molecules.__doc__ = _from_molecules_doc(
        """ ``unfolded=True``
    keeps the unfolded counts, as in :meth:`from_reader`."""
    )
    return _public_class_methods("CountBatch", from_reader, from_molecules)


Batch.from_reader, Batch.from_molecules = _batch_builder(
    _fingerprint._dense_batch_from_source,
    _from_reader_doc("``generator.fingerprint(mol)``"),
    "Batch",
)
SparseBatch.from_reader, SparseBatch.from_molecules = _batch_builder(
    _fingerprint._sparse_batch_from_source,
    _from_reader_doc("the generator's sparse binary fingerprint"),
    "SparseBatch",
)
CountBatch.from_reader, CountBatch.from_molecules = _count_batch_builder()
CountBatch64.from_reader, CountBatch64.from_molecules = _batch_builder(
    _fingerprint._count_batch64_from_source,
    _from_reader_doc(
        "the generator's unfolded count fingerprint\n"
        "    (:func:`topological_torsion_sparse_count`)",
        generator="""A :class:`TopologicalTorsionGenerator`, whose ``num_bits``
        and count simulation do not affect the rows. The unfolded counts of
        Morgan and atom pair have 32-bit indices; build those with
        :class:`CountBatch` and ``unfolded=True``.""",
        type_error=""",
        or has no 64-bit unfolded count form; nothing is read from ``source``
        then""",
    ),
    "CountBatch64",
)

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
            morgan_options(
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
            atom_pair_options(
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
            topological_torsion_options(
                torsion_atom_count, num_bits, use_chirality, count_simulation, count_bounds
            )
        )


class OpenEyeGenerator(_fingerprint.OpenEyeGenerator):
    """Reusable generator for OpenEye's circular, tree, path and MACCS fingerprints.

    The bits are those of ``OEMakeCircularFP``, ``OEMakeTreeFP``,
    ``OEMakePathFP`` and ``OEMakeMACCS166FP``. ``options()`` returns the
    options with every default resolved. OEGraphSim makes no fingerprint of an
    empty molecule, so ``fingerprint`` raises a ``ValueError`` for one.

    OpenEye may run on several threads only when the mode given to
    ``oechem.OESetMemPoolMode`` has the ``ThreadLocal`` bit, as the default has,
    or the ``Mutexed`` one. Under any other mode ``fingerprint`` keeps the GIL,
    and a batch is built on the calling thread.
    """

    def __init__(
        self,
        type: str = "circular",
        *,
        num_bits: int | None = None,
        min_distance: int | None = None,
        max_distance: int | None = None,
        atom_type: str | None = None,
        bond_type: str | None = None,
    ) -> None:
        """Validate the options and create the C++ generator.

        An option left at ``None`` takes OpenEye's default for the type.
        ``"maccs"`` takes no option but the type.

        :param type: ``"circular"``, ``"tree"``, ``"path"`` or ``"maccs"``, in
            any case.
        :param num_bits: Fingerprint size in bits.
        :param min_distance: Smallest radius (circular) or number of bonds
            (tree and path).
        :param max_distance: Largest radius or number of bonds.
        :param atom_type: Atom type expression, such as
            ``"AtmNum|Arom|Chiral"`` or ``"DefaultCircularAtom"``.
        :param bond_type: Bond type expression, such as ``"Order|Chiral"``.
        :raises TypeError: When an option has the wrong type.
        :raises ValueError: When the type is unknown, or an option is out of
            range, not an expression OpenEye can parse, a value OEGraphSim
            would replace with one of its own, or set for ``"maccs"``.
        """
        super().__init__(
            openeye_options(type, num_bits, min_distance, max_distance, atom_type, bond_type)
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
        *normalized_morgan_values(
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
    options = morgan_options(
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
    options = morgan_options(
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
    options = morgan_options(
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
    options = morgan_options(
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
    options = morgan_options(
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
    options = morgan_options(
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
    options = morgan_options(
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
        *normalized_atom_pair_values(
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
    options = atom_pair_options(min_distance, max_distance, num_bits, use_chirality, False, None)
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
    options = atom_pair_options(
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
    options = atom_pair_options(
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
        *normalized_topological_torsion_values(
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
    options = topological_torsion_options(torsion_atom_count, num_bits, use_chirality, False, None)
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
    options = topological_torsion_options(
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
    options = topological_torsion_options(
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
