"""vallis.chem.descriptor - molecular descriptors on the OpenEye Toolkits.

Schema-backed descriptor rows and batches (Mordred, RDKit and OpenEye property
descriptors, merged by :class:`Calculator`), counted-key descriptors (Morgan,
Atom Pair and Topological Torsion environments) and per-atom and per-bond
kallisto descriptors.

The classes are the SWIG classes of the ``_descriptor`` extension, so a row or
batch built here is accepted by the other vallis extensions. This module adds
what SWIG does not express well:

- oefp's Python surface on those classes: properties (``row.schema``,
  ``batch.size``), named value access (``row["MW"]``), typed numpy columns,
  dictionary iteration over batch rows, and oefp's argument validation and
  error messages;
- read-only numpy views over legacy counted-key storage (``Row.counts``,
  ``Batch.counts``, ``Batch.offsets``), schema-backed columns
  (``Batch.column``, ``Batch.validity``) and kallisto batch segments. A view
  is a snapshot: it holds the storage it reads, and a later ``append`` copies
  that storage rather than change it;
- Arrow export (``pyarrow.table(batch)``, :func:`vallis.chem.io.write_table`)
  through ``__arrow_c_stream__``, without copying, and ``from_arrow``;
- keyword-argument descriptor functions (``morgan(mol, radius=2)``),
  :meth:`Batch.from_molecules` and the statistics helpers.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the extension loads.
"""

from __future__ import annotations

import math
import operator
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from numbers import Integral
from typing import Any, NamedTuple, NoReturn

import numpy as np

from vallis.chem import _build, _descriptor
from vallis.chem._descriptor import (
    ATOM_PAIR_PREREQUISITES,
    PREREQUISITE_ALL,
    PREREQUISITE_COORDINATES_2D,
    PREREQUISITE_COORDINATES_3D,
    PREREQUISITE_GRAPH,
    PREREQUISITE_NONE,
    TOPOLOGICAL_TORSION_PREREQUISITES,
    AtomBatch,
    AtomRow,
    Batch,
    BondBatch,
    BondRow,
    Calculator,
    ColumnStatistics,
    ComparisonMode_COUNT_OVERLAP,
    ComparisonMode_EXACT_COUNT,
    ComparisonMode_PRESENCE,
    Covariance,
    Definition,
    InverseCovariance,
    MordredSource,
    NumericMatrix,
    PropertySource,
    RDKitSource,
    Row,
    RowBuilder,
    Schema,
    SchemaBuilder,
    Selection,
    Source,
    SourceEntry,
    Spec,
    Value,
    ValueKind_BOOL,
    ValueKind_COUNTED_FLOAT_KEYS,
    ValueKind_COUNTED_INTEGER_KEYS,
    ValueKind_COUNTED_STRING_KEYS,
    ValueKind_DENSE_BINARY_FINGERPRINT,
    ValueKind_DENSE_COUNT_FINGERPRINT,
    ValueKind_FLOAT,
    ValueKind_FLOAT_MATRIX,
    ValueKind_FLOAT_VECTOR,
    ValueKind_INT,
    ValueKind_INT_MATRIX,
    ValueKind_INT_VECTOR,
    ValueKind_SPARSE_BINARY_FINGERPRINT,
    ValueKind_SPARSE_COUNT_FINGERPRINT,
    ValueKind_STRING,
    ValueType_FLOAT,
    ValueType_INTEGER,
    ValueType_STRING,
    kallisto_atom_schema,
    kallisto_bond_schema,
    kallisto_bonds,
    mordred,
    mordred_schema,
    rdkit,
    rdkit_schema,
)
from vallis.chem.fingerprint import (
    _atom_pair_options,
    _morgan_options,
    _topological_torsion_options,
)

__all__ = [
    "ATOM_PAIR_PREREQUISITES",
    "PREREQUISITE_ALL",
    "PREREQUISITE_COORDINATES_2D",
    "PREREQUISITE_COORDINATES_3D",
    "PREREQUISITE_GRAPH",
    "PREREQUISITE_NONE",
    "TOPOLOGICAL_TORSION_PREREQUISITES",
    "AtomBatch",
    "AtomRow",
    "Batch",
    "BondBatch",
    "BondRow",
    "Calculator",
    "ColumnStatistics",
    "ComparisonMode_COUNT_OVERLAP",
    "ComparisonMode_EXACT_COUNT",
    "ComparisonMode_PRESENCE",
    "Covariance",
    "Definition",
    "InverseCovariance",
    "MordredSource",
    "NumericMatrix",
    "PropertySource",
    "RDKitSource",
    "Row",
    "RowBuilder",
    "Schema",
    "SchemaBuilder",
    "Selection",
    "Source",
    "SourceEntry",
    "Spec",
    "Sterimol",
    "Value",
    "ValueKind_BOOL",
    "ValueKind_COUNTED_FLOAT_KEYS",
    "ValueKind_COUNTED_INTEGER_KEYS",
    "ValueKind_COUNTED_STRING_KEYS",
    "ValueKind_DENSE_BINARY_FINGERPRINT",
    "ValueKind_DENSE_COUNT_FINGERPRINT",
    "ValueKind_FLOAT",
    "ValueKind_FLOAT_MATRIX",
    "ValueKind_FLOAT_VECTOR",
    "ValueKind_INT",
    "ValueKind_INT_MATRIX",
    "ValueKind_INT_VECTOR",
    "ValueKind_SPARSE_BINARY_FINGERPRINT",
    "ValueKind_SPARSE_COUNT_FINGERPRINT",
    "ValueKind_STRING",
    "ValueType_FLOAT",
    "ValueType_INTEGER",
    "ValueType_STRING",
    "atom_pair",
    "column_statistics",
    "covariance_matrix",
    "inverse_covariance_matrix",
    "kallisto_atom_batch",
    "kallisto_atom_schema",
    "kallisto_atoms",
    "kallisto_bond_batch",
    "kallisto_bond_schema",
    "kallisto_bonds",
    "kallisto_sterimol",
    "missing_prerequisites",
    "mordred",
    "mordred_schema",
    "morgan",
    "prerequisites_satisfied",
    "rdkit",
    "rdkit_schema",
    "topological_torsion",
]

_UINT32_MAX = 2**32 - 1

# The value-kind names oefp used for schema columns; Definition also accepts
# "integer", as oefp did.
_KIND_NAMES = {
    ValueKind_BOOL: "bool",
    ValueKind_INT: "int",
    ValueKind_FLOAT: "float",
    ValueKind_STRING: "string",
}
_KIND_BY_NAME = {
    "bool": ValueKind_BOOL,
    "int": ValueKind_INT,
    "integer": ValueKind_INT,
    "float": ValueKind_FLOAT,
    "string": ValueKind_STRING,
}
_VALUE_TYPE_NAMES = {
    ValueType_INTEGER: "integer",
    ValueType_FLOAT: "float",
    ValueType_STRING: "string",
}
_VALUE_TYPE_BY_NAME = {name: value for value, name in _VALUE_TYPE_NAMES.items()}

# ============================================================================
# numpy views
# ============================================================================


def _storage_view(
    source: tuple[Any, tuple[int, ...]], dtype: type[np.generic]
) -> np.ndarray[Any, Any]:
    """Return a read-only numpy array over a ``(StorageBuffer, shape)`` pair.

    The extension's ``_*_view`` methods return the pair. The buffer is
    read-only and holds a snapshot of the row or batch, so the array (whose
    base it is) stays valid as long as it lives and never sees a later
    ``append``.
    """
    buffer, shape = source
    return np.frombuffer(buffer, dtype=dtype, count=math.prod(shape)).reshape(shape)


# ============================================================================
# Prerequisites
# ============================================================================


def _normalized_prerequisites(value: Any) -> int:
    prerequisites = int(value)
    if prerequisites < 0 or prerequisites > _UINT32_MAX:
        raise ValueError("Descriptor prerequisites must fit in uint32.")
    return prerequisites


def missing_prerequisites(required: int, available: int) -> int:
    """Return prerequisite bits required by a descriptor but absent from an input.

    :param required: Descriptor prerequisite bitmap.
    :param available: Input prerequisite bitmap.
    :returns: Bitmap of missing prerequisite bits.
    :raises ValueError: When a bitmap does not fit in uint32.
    """
    return int(
        _descriptor.missing_prerequisites(
            _normalized_prerequisites(required), _normalized_prerequisites(available)
        )
    )


def prerequisites_satisfied(required: int, available: int) -> bool:
    """Return whether an input satisfies a descriptor prerequisite bitmap.

    :param required: Descriptor prerequisite bitmap.
    :param available: Input prerequisite bitmap.
    :returns: ``True`` when all required bits are present.
    :raises ValueError: When a bitmap does not fit in uint32.
    """
    return bool(
        _descriptor.prerequisites_satisfied(
            _normalized_prerequisites(required), _normalized_prerequisites(available)
        )
    )


# ============================================================================
# Definition and Schema
# ============================================================================


def _normalized_kind(value_kind: Any) -> int:
    if isinstance(value_kind, str):
        kind = _KIND_BY_NAME.get(value_kind.lower())
        if kind is None:
            raise ValueError(f"Unknown descriptor value type: {value_kind!r}.")
        return kind
    return int(value_kind)


def _kind_name(value_kind: int) -> str:
    return _KIND_NAMES.get(value_kind, f"ValueKind({value_kind})")


_swig_definition_init = Definition.__init__


def _definition_init(
    self: Any,
    name: str = "",
    value_kind: int | str = ValueKind_FLOAT,
    *,
    group: str = "",
    source_name: str = "",
    source_type: str = "",
    source_version: str = "",
    parameters: str = "",
    units: str = "",
    description: str = "",
    prerequisites: int = 0,
    canonical_id: str = "",
) -> None:
    """Create a descriptor column definition.

    :param name: Descriptor column name.
    :param value_kind: A ``ValueKind_*`` constant, or one of ``"bool"``,
        ``"int"`` (or ``"integer"``), ``"float"`` and ``"string"``.
    :param group: Descriptor group used for selection.
    :param source_name: Source package or toolkit name.
    :param source_type: Source descriptor family.
    :param source_version: Source version string.
    :param parameters: Serialized source parameters.
    :param units: Physical units for numeric descriptors.
    :param description: Human-readable description.
    :param prerequisites: Bitmap of input prerequisites (``PREREQUISITE_*``).
    :param canonical_id: Curated cross-source identity; descriptors sharing a
        non-empty ``canonical_id`` produce identical values, and
        :class:`Calculator` keeps the first of them.
    :raises ValueError: For an unknown value type, or prerequisites that do not
        fit in uint32.
    """
    kind = _normalized_kind(value_kind)
    normalized_prerequisites = _normalized_prerequisites(prerequisites)
    _swig_definition_init(self)
    self.name = str(name)
    self.value_kind = kind
    self.group = str(group)
    self.source_name = str(source_name)
    self.source_type = str(source_type)
    self.source_version = str(source_version)
    self.parameters = str(parameters)
    self.units = str(units)
    self.description = str(description)
    self.prerequisites = normalized_prerequisites
    self.canonical_id = str(canonical_id)


def _definition_eq(self: Any, other: object) -> bool:
    if not isinstance(other, Definition):
        return NotImplemented
    return bool(self._equals(other))


def _definition_repr(self: Any) -> str:
    return f"Definition(name={self.name!r}, value_kind={_kind_name(self.value_kind)!r})"


Definition.__init__ = _definition_init
Definition.__eq__ = _definition_eq
Definition.__hash__ = None
Definition.__repr__ = _definition_repr


def _schema_index(self: Any, name: str) -> int:
    """Return the position of a descriptor name.

    :param name: Descriptor name to resolve.
    :returns: Zero-based descriptor position.
    :raises KeyError: When the name is not in the schema.
    """
    if not isinstance(name, str) or not self.contains(name):
        raise KeyError(name)
    return int(self.index_of(name))


def _schema_group(self: Any, group: str) -> tuple[int, ...]:
    """Return the positions of the descriptors in a group, in schema order."""
    return tuple(int(index) for index in self.indices_for_group(str(group)))


def _schema_subset(self: Any, names: Sequence[str]) -> Any:
    """Return a schema projected to descriptor names in selection order.

    :raises KeyError: When a name is not in the schema.
    """
    selected = list(names)
    for name in selected:
        self.index(name)
    return self.project(selected)


def _schema_eq(self: Any, other: object) -> bool:
    if not isinstance(other, Schema):
        return NotImplemented
    # The schema identifier hashes every definition field, so equal
    # identifiers mean equal definitions, as oefp's comparison required.
    return bool(self._schema_id() == other._schema_id())


def _schema_ne(self: Any, other: object) -> bool:
    result = _schema_eq(self, other)
    if result is NotImplemented:
        return NotImplemented
    return not result


Schema.names = property(
    lambda self: tuple(definition.name for definition in self._definitions()),
    doc="Descriptor names in schema order.",
)
Schema.definitions = property(
    lambda self: tuple(self._definitions()),
    doc="Descriptor definitions in schema order (copies).",
)
Schema.schema_id = property(
    lambda self: str(self._schema_id()),
    doc="Stable identifier derived from every definition field.",
)
Schema.index = _schema_index
Schema.group = _schema_group
Schema.subset = _schema_subset
Schema.__len__ = lambda self: int(self.size())
Schema.__contains__ = lambda self, name: isinstance(name, str) and bool(self.contains(name))
Schema.__eq__ = _schema_eq
Schema.__ne__ = _schema_ne
Schema.__hash__ = lambda self: hash(self._schema_id())
Schema.__repr__ = lambda self: f"Schema(columns={int(self.size())})"

# ============================================================================
# Spec
# ============================================================================


def _normalized_value_type(value_type: Any) -> int:
    if isinstance(value_type, str):
        normalized = _VALUE_TYPE_BY_NAME.get(value_type.lower())
        if normalized is None:
            raise ValueError(f"Unknown descriptor value type: {value_type!r}.")
        return normalized
    return int(value_type)


_swig_spec_init = Spec.__init__


def _spec_init(
    self: Any,
    value_type: int | str = ValueType_STRING,
    source_name: str = "",
    source_type: str = "",
    source_version: str = "",
    parameters: str = "",
) -> None:
    """Create counted-key descriptor metadata.

    :param value_type: A ``ValueType_*`` constant, or ``"integer"``,
        ``"float"`` or ``"string"``.
    :raises ValueError: For an unknown value type.
    """
    normalized = _normalized_value_type(value_type)
    _swig_spec_init(self)
    self.value_type = normalized
    self.source_name = str(source_name)
    self.source_type = str(source_type)
    self.source_version = str(source_version)
    self.parameters = str(parameters)


def _spec_eq(self: Any, other: object) -> bool:
    if not isinstance(other, Spec):
        return NotImplemented
    return bool(self._equals(other))


def _spec_repr(self: Any) -> str:
    return (
        f"Spec(value_type={_VALUE_TYPE_NAMES.get(self.value_type, 'unknown')!r}, "
        f"source_name={self.source_name!r}, source_type={self.source_type!r}, "
        f"source_version={self.source_version!r}, parameters={self.parameters!r})"
    )


Spec.__init__ = _spec_init
Spec.__eq__ = _spec_eq
Spec.__hash__ = None
Spec.__repr__ = _spec_repr

# ============================================================================
# Row
# ============================================================================


def _native_value(definition: Any, value: Any) -> Any:
    """Return the C++ value of one Python value, with vallis-chem's type checks."""
    name = definition.name
    kind = definition.value_kind
    if value is None:
        return None
    if kind == ValueKind_BOOL:
        if not isinstance(value, bool):
            raise TypeError(f"Descriptor {name!r} must be a bool.")
        return Value.bool(value)
    if kind == ValueKind_INT:
        if isinstance(value, bool) or not isinstance(value, Integral):
            raise TypeError(f"Descriptor {name!r} must be an integer.")
        return Value.int(int(value))
    if kind == ValueKind_FLOAT:
        if isinstance(value, bool):
            raise TypeError(f"Descriptor {name!r} must be a float.")
        return Value.float(float(value))
    if kind == ValueKind_STRING:
        if not isinstance(value, str):
            raise TypeError(f"Descriptor {name!r} must be a string.")
        return Value.string(value)
    raise TypeError(
        f"Descriptor {name!r} has value kind {_kind_name(kind)!r}, which Python rows "
        "do not support."
    )


def _native_values(schema: Any, values: Mapping[str, Any]) -> list[Any]:
    return [
        _native_value(definition, values.get(definition.name))
        for definition in schema.definitions
    ]


_swig_row_init = Row.__init__


def _row_init(
    self: Any,
    schema: Any = None,
    values: Mapping[str, Any] | None = None,
    *,
    row_id: str = "",
) -> None:
    """Create a schema-backed descriptor row.

    :param schema: The row's :class:`Schema`.
    :param values: Values by descriptor name; a missing name or ``None`` marks
        a missing value.
    :param row_id: Optional row identifier.
    :raises TypeError: When ``schema`` is not a :class:`Schema`, ``values`` is
        missing, or a value does not match its column type.
    """
    if not isinstance(schema, Schema) or values is None:
        raise TypeError(
            "Row objects are created by Row(schema, values), Row.from_strings(), "
            "Row.from_integers(), Row.from_floats(), or descriptor factories."
        )
    _swig_row_init(self, schema, _native_values(schema, values), str(row_id))


def _manual_spec(
    value_type: int,
    spec: Any,
    source_name: str,
    source_type: str,
    source_version: str,
    parameters: str,
) -> Any:
    if spec is not None:
        return spec
    return Spec(
        value_type=value_type,
        source_name=source_name,
        source_type=source_type,
        source_version=source_version,
        parameters=parameters,
    )


def _row_factory(
    value_type: int, uncounted: Callable[..., Any], counted: Callable[..., Any], doc: str
) -> Any:
    def factory(
        cls: Any,
        keys: Sequence[Any],
        counts: Sequence[int] | None = None,
        *,
        spec: Any = None,
        source_name: str = "vallis-chem",
        source_type: str = "manual",
        source_version: str = "",
        parameters: str = "",
    ) -> Any:
        descriptor_spec = _manual_spec(
            value_type, spec, source_name, source_type, source_version, parameters
        )
        if counts is None:
            return uncounted(descriptor_spec, list(keys))
        return counted(descriptor_spec, list(keys), list(counts))

    factory.__doc__ = doc
    return classmethod(factory)


Row.from_strings = _row_factory(
    ValueType_STRING,
    Row._from_strings,
    Row._from_string_counts,
    """Create counted string-key descriptors.

    :param keys: Keys; repeated keys add up when ``counts`` is omitted.
    :param counts: Optional count per key.
    :param spec: Metadata; built from the remaining arguments when omitted.
    :returns: A legacy (counted-key) :class:`Row`.
    """,
)
Row.from_integers = _row_factory(
    ValueType_INTEGER,
    Row._from_integers,
    Row._from_integer_counts,
    """Create counted integer-key descriptors; see :meth:`Row.from_strings`.""",
)
Row.from_floats = _row_factory(
    ValueType_FLOAT,
    Row._from_floats,
    Row._from_float_counts,
    """Create counted float-key descriptors; see :meth:`Row.from_strings`.""",
)


def _row_is_schema_backed(row: Any) -> bool:
    return row._schema_ptr() is not None


def _row_require_legacy(row: Any) -> None:
    if _row_is_schema_backed(row):
        raise TypeError("Schema-backed descriptor sets do not expose legacy descriptor storage.")


def _row_schema(self: Any) -> Any:
    schema = self._schema_ptr()
    if schema is None:
        raise TypeError("Legacy descriptor sets do not expose a descriptor schema.")
    return schema


def _row_value_type(self: Any) -> int:
    _row_require_legacy(self)
    return int(self._value_type())


def _row_size(self: Any) -> int:
    _row_require_legacy(self)
    return int(self._size())


def _row_total_count(self: Any) -> int:
    _row_require_legacy(self)
    return int(self._total_count())


def _row_string_keys(self: Any) -> tuple[str, ...]:
    if _row_value_type(self) != ValueType_STRING:
        return ()
    return tuple(self._string_keys())


def _row_integer_keys(self: Any) -> tuple[int, ...]:
    if _row_value_type(self) != ValueType_INTEGER:
        return ()
    return tuple(self._integer_keys())


def _row_float_keys(self: Any) -> tuple[float, ...]:
    if _row_value_type(self) != ValueType_FLOAT:
        return ()
    return tuple(self._float_keys())


def _row_counts(self: Any) -> np.ndarray[Any, Any]:
    """Read-only view of the uint32 counts, parallel to the active keys."""
    _row_require_legacy(self)
    return _storage_view(self._counts_view(), np.uint32)


def _row_spec(self: Any) -> Any:
    _row_require_legacy(self)
    return self._spec()


def _row_getitem(self: Any, name: str) -> Any:
    """Return one schema-backed value by name, or ``None`` when it is missing.

    :raises TypeError: For a legacy (counted-key) row.
    :raises KeyError: When the name is not in the schema.
    """
    return self._value_object(name)


def _row_subset(self: Any, names: Sequence[str]) -> Any:
    """Return a schema-backed row projected to named columns.

    :raises TypeError: For a legacy (counted-key) row.
    :raises KeyError: When a name is not in the schema.
    """
    if not _row_is_schema_backed(self):
        raise TypeError("Legacy descriptor sets do not support named subsets.")
    selected = list(names)
    schema = self.schema
    for name in selected:
        schema.index(name)
    return self._subset(selected)


def _row_repr(self: Any) -> str:
    schema = self._schema_ptr()
    if schema is not None:
        row_id = self._row_id()
        if row_id:
            return f"Row(columns={len(schema)}, row_id={row_id!r})"
        return f"Row(columns={len(schema)})"
    return (
        f"Row(value_type={_VALUE_TYPE_NAMES.get(self._value_type(), 'unknown')!r}, "
        f"size={int(self._size())}, total_count={int(self._total_count())})"
    )


def _row_eq(self: Any, other: object) -> bool:
    if not isinstance(other, Row):
        return NotImplemented
    return bool(self._equals(other))


Row.__init__ = _row_init
Row.schema = property(_row_schema, doc="Descriptor schema of a schema-backed row.")
Row.row_id = property(lambda self: str(self._row_id()), doc="Optional row identifier.")
Row.value_type = property(_row_value_type, doc="Key type of a legacy row (``ValueType_*``).")
Row.size = property(_row_size, doc="Number of unique keys of a legacy row.")
Row.total_count = property(_row_total_count, doc="Sum of a legacy row's counts.")
Row.string_keys = property(_row_string_keys, doc="Sorted string keys, or ().")
Row.integer_keys = property(_row_integer_keys, doc="Sorted integer keys, or ().")
Row.float_keys = property(_row_float_keys, doc="Sorted float keys, or ().")
Row.counts = property(_row_counts)
Row.spec = property(_row_spec, doc="Metadata of a legacy row (a copy).")
Row.__getitem__ = _row_getitem
Row.subset = _row_subset
Row.__repr__ = _row_repr
Row.__eq__ = _row_eq
Row.__hash__ = None

# ============================================================================
# Batch
# ============================================================================

_swig_batch_init = Batch.__init__


def _batch_init(
    self: Any,
    *,
    schema: Any = None,
    rows: Sequence[Mapping[str, Any]] | None = None,
    row_ids: Sequence[str] | None = None,
) -> None:
    """Create a schema-backed batch from row dictionaries.

    :param schema: The batch's :class:`Schema`.
    :param rows: One ``{name: value}`` mapping per row; ``None`` or a missing
        name marks a missing value.
    :param row_ids: Optional identifier per row.
    :raises TypeError: When ``schema`` or ``rows`` is missing, or a value does
        not match its column type.
    :raises ValueError: When ``row_ids`` and ``rows`` differ in length.
    """
    if schema is None or rows is None:
        raise TypeError("Batch objects are created by Batch.from_descriptors().")
    _swig_batch_init(self, schema, _native_rows(schema, rows, row_ids))


def _native_rows(
    schema: Any, rows: Sequence[Mapping[str, Any]], row_ids: Sequence[str] | None
) -> list[Any]:
    row_values = [_native_values(schema, row) for row in rows]
    if row_ids is not None and len(row_ids) != len(row_values):
        raise ValueError("Batch row_ids length must match row count.")
    identifiers = [str(row_id) for row_id in row_ids] if row_ids else [""] * len(row_values)
    native_rows = []
    for values, row_id in zip(row_values, identifiers, strict=True):
        row = Row.__new__(Row)
        _swig_row_init(row, schema, values, row_id)
        native_rows.append(row)
    return native_rows


def _rebuilt_batch(
    schema: Any,
    rows: Sequence[Mapping[str, Any]],
    row_ids: Sequence[str],
    titles: Sequence[str],
    record_indices: Sequence[int],
) -> Any:
    """Build a schema-backed batch from rows taken out of existing batches.

    Slicing and concatenation go through this rather than ``Batch(...)``, which
    numbers rows from 0 with empty titles: each row keeps the title and record
    index it had in its source batch, so it still names its source record.
    """
    batch = Batch.empty(schema)
    for row, title, record_index in zip(
        _native_rows(schema, rows, row_ids), titles, record_indices, strict=True
    ):
        batch.append(row, title, record_index)
    return batch


def _require_unmixed(rows: list[Any]) -> None:
    if rows and all(isinstance(row, Row) for row in rows):
        backed = [_row_is_schema_backed(row) for row in rows]
        if any(backed) and not all(backed):
            raise TypeError("Cannot mix schema-backed and legacy descriptor sets.")


def _from_descriptors(cls: Any, descriptors: Iterable[Any]) -> Any:
    """Create a contiguous batch from rows.

    Rows built this way have empty titles and record indices 0 to n-1.

    :param descriptors: Rows that are all schema-backed, with one schema, or
        all legacy, with one spec.
    :returns: A :class:`Batch`; an empty input gives an empty legacy batch.
    :raises TypeError: When schema-backed and legacy rows are mixed.
    :raises ValueError: When the rows' schemas or specs differ.
    """
    rows = list(descriptors)
    _require_unmixed(rows)
    return Batch.from_descriptor_sets(rows)


def _from_molecules(
    cls: Any,
    molecules: Iterable[Any],
    generator: Callable[..., Any],
    /,
    **options: Any,
) -> Any:
    """Build a batch from molecules with a descriptor function.

    Each row's title is its molecule's title, and its record index is its
    position in ``molecules``, as in :meth:`Calculator.calculate_batch`.

    :param molecules: OpenEye molecules.
    :param generator: Callable mapping one molecule to one :class:`Row`, such
        as :func:`morgan`; called as ``generator(mol, **options)``.
    :param options: Keyword options forwarded to ``generator``.
    :returns: A :class:`Batch` with one row per molecule, in order.
    :raises TypeError: When ``generator`` returns something other than a Row.
    """
    descriptors = []
    titles = []
    for mol in molecules:
        row = generator(mol, **options)
        if not isinstance(row, Row):
            raise TypeError(
                f"Batch.from_molecules generator must return Row, got {type(row).__name__}."
            )
        descriptors.append(row)
        titles.append(mol.GetTitle())
    _require_unmixed(descriptors)
    # An empty batch takes its schema or spec from the first row appended.
    batch = Batch.from_descriptor_sets([])
    for index, (row, title) in enumerate(zip(descriptors, titles, strict=True)):
        batch.append(row, title, index)
    return batch


def _batch_require_legacy(batch: Any) -> None:
    if batch._is_schema_backed():
        raise TypeError(
            "Schema-backed descriptor batches do not expose legacy descriptor storage."
        )


def _batch_schema(self: Any) -> Any:
    if not self._is_schema_backed():
        raise TypeError("Legacy descriptor batches do not expose a descriptor schema.")
    return self._schema_ptr()


def _batch_row_ids(self: Any) -> tuple[str, ...]:
    _batch_schema(self)
    return tuple(self._row_ids())


def _batch_value_type(self: Any) -> int:
    _batch_require_legacy(self)
    return int(self._value_type())


def _batch_entry_count(self: Any) -> int:
    _batch_require_legacy(self)
    return int(self._entry_count())


def _batch_string_keys(self: Any) -> tuple[str, ...]:
    if _batch_value_type(self) != ValueType_STRING:
        return ()
    return tuple(self._string_keys())


def _batch_integer_keys(self: Any) -> tuple[int, ...]:
    if _batch_value_type(self) != ValueType_INTEGER:
        return ()
    keys = _storage_view(self._integer_keys_view(), np.int64)
    return tuple(int(value) for value in keys)


def _batch_float_keys(self: Any) -> tuple[float, ...]:
    if _batch_value_type(self) != ValueType_FLOAT:
        return ()
    keys = _storage_view(self._float_keys_view(), np.float64)
    return tuple(float(value) for value in keys)


def _batch_counts(self: Any) -> np.ndarray[Any, Any]:
    """Read-only view of the flattened uint32 counts of every row."""
    _batch_require_legacy(self)
    return _storage_view(self._counts_view(), np.uint32)


def _batch_offsets(self: Any) -> np.ndarray[Any, Any]:
    """Read-only view of the ``size + 1`` uint64 row offsets into the keys."""
    _batch_require_legacy(self)
    return _storage_view(self._row_offsets_view(), np.uint64)


def _batch_spec(self: Any) -> Any:
    _batch_require_legacy(self)
    return self._spec()


def _batch_definition(batch: Any, name: str) -> Any:
    schema = _batch_schema(batch)
    return schema.definition(schema.index(name))


def _batch_require_kind(batch: Any, name: str, kind: int) -> None:
    actual = _batch_definition(batch, name).value_kind
    if actual != kind:
        raise TypeError(
            f"Descriptor {name!r} has value type {_kind_name(actual)!r}, "
            f"not {_kind_name(kind)!r}."
        )


def _batch_float_column(self: Any, name: str) -> np.ndarray[Any, Any]:
    """Return a float column as float64, with NaN for missing values."""
    _batch_require_kind(self, name, ValueKind_FLOAT)
    values = np.array(self._float_column(name), dtype=np.float64)
    values[~np.array(self._column_validity(name), dtype=np.bool_)] = np.nan
    return values


def _object_or_typed(values: list[Any], dtype: type[np.generic]) -> np.ndarray[Any, Any]:
    if any(value is None for value in values):
        return np.array(values, dtype=object)
    return np.array(values, dtype=dtype)


def _batch_int_column(self: Any, name: str) -> np.ndarray[Any, Any]:
    """Return an int column as int64, or as objects with None when any is missing."""
    _batch_require_kind(self, name, ValueKind_INT)
    return _object_or_typed(self._column_values(name), np.int64)


def _batch_bool_column(self: Any, name: str) -> np.ndarray[Any, Any]:
    """Return a bool column as bool, or as objects with None when any is missing."""
    _batch_require_kind(self, name, ValueKind_BOOL)
    return _object_or_typed(self._column_values(name), np.bool_)


def _batch_string_column(self: Any, name: str) -> tuple[str | None, ...]:
    """Return a string column, with None for missing values."""
    _batch_require_kind(self, name, ValueKind_STRING)
    return tuple(self._column_values(name))


def _batch_column_validity(self: Any, name: str) -> np.ndarray[Any, Any]:
    """Return a bool mask in which True marks the present values of a column."""
    _batch_definition(self, name)
    return np.array(self._column_validity(name), dtype=np.bool_)


def _batch_column(self: Any, name: str) -> np.ndarray[Any, Any]:
    """Return a numeric column as a float64 array.

    For a float column the array is a zero-copy, read-only view of the
    batch's storage. A missing entry holds an unspecified placeholder there
    (the batch stores no NaN), so :meth:`validity` is authoritative for which
    entries are present. The view is a snapshot: it holds the storage it
    reads, and a later ``append`` copies that storage instead of changing it.
    Use :meth:`float_column` for a copy with NaN for missing values.

    Int and bool columns are stored in their own types, so for them the
    array is a new float64 copy with NaN at missing entries.

    :param name: Name of a bool, int or float column.
    :returns: One float64 value per row.
    :raises TypeError: For a legacy batch or a string column.
    :raises KeyError: When the name is not in the schema.
    """
    kind = _batch_definition(self, name).value_kind
    if kind == ValueKind_FLOAT:
        return _storage_view(self._float_column_view(name), np.float64)
    if kind == ValueKind_INT:
        raw: list[Any] = self._int_column(name)
    elif kind == ValueKind_BOOL:
        raw = self._bool_column(name)
    else:
        raise TypeError(
            f"Descriptor {name!r} has value type {_kind_name(kind)!r}, which is not a "
            "numeric scalar."
        )
    values = np.array(raw, dtype=np.float64)
    values[~_batch_validity(self, name)] = np.nan
    return values


def _batch_validity(self: Any, name: str) -> np.ndarray[Any, Any]:
    """Return a bool array in which True marks the present values of a column.

    The array is a zero-copy, read-only view of the batch's validity flags,
    which hold exactly 0 or 1 for every scalar column kind. Like
    :meth:`column`, it is a snapshot. Use :meth:`column_validity` for a
    writable copy.

    :param name: Name of a scalar column.
    :returns: One bool per row.
    :raises TypeError: For a legacy batch.
    :raises KeyError: When the name is not in the schema.
    """
    _batch_definition(self, name)
    return _storage_view(self._validity_view(name), np.bool_)


def _batch_to_numeric_matrix(
    self: Any, names: Sequence[str]
) -> tuple[np.ndarray[Any, Any], np.ndarray[Any, Any]]:
    """Materialize named scalar columns as a dense numeric matrix.

    Bool columns map to 0.0 and 1.0; int columns widen to float64. Missing
    values are NaN in ``values`` and False in ``validity``.

    :param names: Column names, in the order they should occupy.
    :returns: A ``(values, validity)`` pair of C-contiguous arrays of shape
        ``(size, len(names))``; ``values`` is float64 and ``validity`` bool.
    :raises TypeError: For a legacy batch or a column that is not a numeric
        scalar.
    :raises ValueError: When ``names`` is empty, or an int column holds a value
        whose magnitude exceeds 2^53.
    :raises KeyError: When a name is not in the schema.
    """
    schema = _batch_schema(self)
    selected = list(names)
    if not selected:
        raise ValueError("to_numeric_matrix requires at least one column name.")
    for name in selected:
        kind = schema.definition(schema.index(name)).value_kind
        if kind not in (ValueKind_BOOL, ValueKind_INT, ValueKind_FLOAT):
            raise TypeError(
                f"Descriptor {name!r} has value type {_kind_name(kind)!r}, which is not a "
                "numeric scalar."
            )
    matrix = self._to_numeric_matrix(Selection.names(selected))
    shape = (int(matrix.rows), int(matrix.columns))
    values = np.array(matrix._values, dtype=np.float64).reshape(shape)
    validity = np.array(matrix._validity, dtype=np.bool_).reshape(shape)
    values[~validity] = np.nan
    return values, validity


def _batch_rows(batch: Any) -> list[dict[str, Any]]:
    if not batch._is_schema_backed():
        raise TypeError("Legacy descriptor batches do not support named columns.")
    names = batch._schema_ptr().names
    if not names:
        return [{} for _ in range(int(batch._size()))]
    columns = [batch._column_values(name) for name in names]
    return [dict(zip(names, values, strict=True)) for values in zip(*columns, strict=True)]


def _batch_iter(self: Any) -> Iterator[dict[str, Any]]:
    """Iterate rows as ``{name: value}`` dictionaries, with None for missing values.

    ``dict(batch)`` is not supported; use :meth:`to_dict` for columns.
    """
    return iter(_batch_rows(self))


def _batch_keys(self: Any) -> NoReturn:
    """Refuse the mapping protocol, so ``dict(batch)`` fails clearly.

    ``dict()`` looks for ``keys()`` before the iterable-of-pairs path, so this
    makes ``dict(batch)`` raise whatever the column count (a two-column batch
    would otherwise read as ``(key, value)`` pairs).

    :raises TypeError: Always.
    """
    raise TypeError("dict(Batch) is unsupported; use to_dict() (columns) or to_records() (rows).")


def _batch_getitem(self: Any, key: int | slice) -> Any:
    """Return one row as a dictionary, or a slice of rows as a new Batch.

    An integer key reads only that row, so ``batch[i]`` costs one value per
    column. Negative keys count from the end, as for a list. A slice keeps
    each selected row's title, record index and row identifier.
    """
    if isinstance(key, slice):
        return _rebuilt_batch(
            self.schema,
            _batch_rows(self)[key],
            self.row_ids[key],
            self.titles()[key],
            list(self.record_indices())[key],
        )
    if not self._is_schema_backed():
        raise TypeError("Legacy descriptor batches do not support named columns.")
    try:
        index = operator.index(key)
    except TypeError:
        raise TypeError(
            f"Batch indices must be integers or slices, not {type(key).__name__}"
        ) from None
    size = int(self._size())
    if index < 0:
        index += size
    if not 0 <= index < size:
        raise IndexError("Batch index out of range")
    names = self._schema_ptr().names
    return dict(zip(names, self._row_values(index), strict=True))


def _batch_to_dict(self: Any) -> dict[str, list[Any]]:
    """Return a column-oriented ``{name: [values...]}`` mapping."""
    schema = _batch_schema(self)
    return {name: list(self._column_values(name)) for name in schema.names}


def _batch_add(self: Any, other: object) -> Any:
    """Concatenate two schema-backed batches vertically.

    Every row keeps the title, record index and row identifier it had in its
    source batch.

    :raises ValueError: When the batches have different schemas.
    """
    if not isinstance(other, Batch):
        return NotImplemented
    if self.schema.schema_id != other.schema.schema_id:
        raise ValueError("Cannot concatenate Batches with different schemas.")
    return _rebuilt_batch(
        self.schema,
        _batch_rows(self) + _batch_rows(other),
        self.row_ids + other.row_ids,
        self.titles() + other.titles(),
        [*self.record_indices(), *other.record_indices()],
    )


def _batch_subset(self: Any, names: Sequence[str]) -> Any:
    """Return a schema-backed batch projected to named columns.

    :raises TypeError: For a legacy batch.
    :raises KeyError: When a name is not in the schema.
    """
    schema = _batch_schema(self)
    selected = list(names)
    for name in selected:
        schema.index(name)
    return self._subset(Selection.names(selected))


def _batch_repr(self: Any) -> str:
    if self._is_schema_backed():
        return f"Batch(size={int(self._size())}, columns={len(self._schema_ptr())})"
    return (
        f"Batch(size={int(self._size())}, "
        f"value_type={_VALUE_TYPE_NAMES.get(self._value_type(), 'unknown')!r})"
    )


def _batch_eq(self: Any, other: object) -> bool:
    if not isinstance(other, Batch):
        return NotImplemented
    return bool(self._equals(other))


Batch.__init__ = _batch_init
Batch.from_descriptors = classmethod(_from_descriptors)
Batch.from_molecules = classmethod(_from_molecules)
Batch.schema = property(_batch_schema, doc="Descriptor schema of a schema-backed batch.")
Batch.row_ids = property(_batch_row_ids, doc="Row identifiers of a schema-backed batch.")
Batch.value_type = property(_batch_value_type, doc="Key type of a legacy batch.")
Batch.size = property(lambda self: int(self._size()), doc="Number of rows.")
Batch.entry_count = property(_batch_entry_count, doc="Number of flattened legacy entries.")
Batch.string_keys = property(_batch_string_keys, doc="Flattened string keys, or ().")
Batch.integer_keys = property(_batch_integer_keys, doc="Flattened integer keys, or ().")
Batch.float_keys = property(_batch_float_keys, doc="Flattened float keys, or ().")
Batch.counts = property(_batch_counts)
Batch.offsets = property(_batch_offsets)
Batch.spec = property(_batch_spec, doc="Metadata shared by a legacy batch's rows (a copy).")
Batch.float_column = _batch_float_column
Batch.int_column = _batch_int_column
Batch.bool_column = _batch_bool_column
Batch.string_column = _batch_string_column
Batch.column_validity = _batch_column_validity
Batch.column = _batch_column
Batch.validity = _batch_validity
Batch.to_numeric_matrix = _batch_to_numeric_matrix
Batch.subset = _batch_subset
Batch.__len__ = lambda self: int(self._size())
Batch.__iter__ = _batch_iter
Batch.keys = _batch_keys
Batch.__getitem__ = _batch_getitem
Batch.to_records = lambda self: _batch_rows(self)
Batch.to_list = lambda self: _batch_rows(self)
Batch.to_dict = _batch_to_dict
Batch.__add__ = _batch_add
Batch.__repr__ = _batch_repr
Batch.__eq__ = _batch_eq
Batch.__hash__ = None

# ============================================================================
# Calculator and sources
# ============================================================================

_swig_calculator_init = Calculator.__init__


def _calculator_init(self: Any, sources: Iterable[Any]) -> None:
    """Create a calculator that merges and deduplicates descriptor sources.

    Sources are resolved in order; when two sources expose the same
    ``canonical_id``, the first wins and later duplicates are dropped.

    :param sources: Items that are a source (:class:`MordredSource`,
        :class:`PropertySource`, :class:`RDKitSource`) or a ``(source, names)``
        pair, where ``names`` lists the columns to keep (``None`` keeps all).
    """
    entries = []
    for item in sources:
        source, names = item if isinstance(item, tuple) else (item, None)
        if names is None:
            entries.append(SourceEntry(source))
        else:
            entries.append(SourceEntry(source, Selection.names(list(names))))
    _swig_calculator_init(self, entries)


Calculator.__init__ = _calculator_init

# The build docstring paragraphs every descriptor batch builder shares.
_BUILD_DOC = """
    The build runs in C++ on ``threads`` worker threads with the GIL released,
    and the rows come out in input order whatever the thread count.

    An :class:`vallis.chem.io.Reader` is read by the C++ build itself: each
    row's record index is the record's position in the input, continuing from
    any records already read from the reader, and while the build runs reading
    the reader from Python raises ``RuntimeError``. Any other iterable (a list
    of molecules, say) is read one molecule at a time, each copied while the
    GIL is held, and its record indices are positions in the iterable,
    counting from 0. Titles are the molecules' titles.

    Under ``on_error="skip"`` (the default) a molecule whose computation fails,
    or a record that cannot be read, is left out, so the batch can have fewer
    rows than the input: ``record_indices()`` maps each row back to its input
    position. One OpenEye warning lists the skipped records. Under
    ``on_error="raise"`` the failing record with the lowest index raises
    :class:`vallis.chem.BuildError`, whose ``record_index`` names it.
"""

_BUILD_PARAMS = """:param threads: Worker threads; 0 uses one per hardware thread.
    :param chunk_size: Records handed to a worker at a time.
    :param on_error: ``"skip"`` or ``"raise"``; see above."""

_BUILD_RAISES = """:raises vallis.chem.BuildError: When a record fails under
        ``on_error="raise"``.
    :raises TypeError: When an item of an iterable is not an ``OEMolBase``,
        whatever ``on_error`` is.
    :raises ValueError: When ``on_error`` is neither ``"skip"`` nor ``"raise"``,
        ``chunk_size`` is not positive, ``threads`` is negative, or ``source``
        is a closed reader.
    :raises KeyboardInterrupt: When Ctrl-C stops the build, which happens within
        about 100 ms, after its threads have joined."""


def _calculate_batch(
    self: Any,
    source: Any,
    *,
    threads: int = 0,
    chunk_size: int = 256,
    on_error: str = "skip",
) -> Any:
    options = _build.build_options(threads, chunk_size, on_error)
    with _build.build_source(source) as built:
        return self._calculate_from_source(built, *options)


_calculate_batch.__doc__ = f"""Compute a schema-backed batch from a reader or molecules.
{_BUILD_DOC}
    :param source: An :class:`vallis.chem.io.Reader`, or an iterable of
        ``OEMolBase``.
    {_BUILD_PARAMS}
    :returns: A new :class:`Batch` with one row per molecule computed.
    {_BUILD_RAISES}
    """

Calculator.calculate_batch = _calculate_batch
Calculator.schema = property(
    lambda self: self._schema_ptr(), doc="Merged, deduplicated schema of every column."
)
Source.schema = property(lambda self: self._schema(), doc="Schema of the source's columns.")

# ============================================================================
# Counted-key descriptor functions
# ============================================================================


def morgan(
    mol: Any,
    *,
    radius: int = 2,
    use_chirality: bool = False,
    use_features: bool = False,
    use_bond_types: bool = True,
    only_nonzero_invariants: bool = False,
    include_ring_membership: bool = True,
    include_redundant_environments: bool = False,
    count_simulation: bool = False,
) -> Any:
    """Generate raw Morgan environment descriptors as counted integer keys.

    :returns: A legacy :class:`Row` of integer keys.
    :raises ValueError: When ``count_simulation`` is set or an option is out of
        range.
    """
    if count_simulation:
        raise ValueError("Morgan count simulation is only supported for binary fingerprints.")
    options = _morgan_options(
        radius,
        2048,
        use_chirality,
        use_features,
        use_bond_types,
        only_nonzero_invariants,
        include_ring_membership,
        include_redundant_environments,
    )
    return _descriptor._morgan(mol, options)


def atom_pair(
    mol: Any,
    *,
    min_distance: int = 1,
    max_distance: int = 30,
    use_chirality: bool = False,
) -> Any:
    """Generate raw topological Atom Pair descriptors as counted string keys.

    :returns: A legacy :class:`Row` of string keys.
    :raises ValueError: When an option is out of range.
    """
    options = _atom_pair_options(min_distance, max_distance, 2048, use_chirality, False, None)
    return _descriptor._atom_pair(mol, options)


def topological_torsion(
    mol: Any,
    *,
    torsion_atom_count: int = 4,
    use_chirality: bool = False,
) -> Any:
    """Generate raw Topological Torsion descriptors as counted string keys.

    :returns: A legacy :class:`Row` of string keys.
    :raises ValueError: When an option is out of range.
    """
    options = _topological_torsion_options(torsion_atom_count, 2048, use_chirality, False, None)
    return _descriptor._topological_torsion(mol, options)


# ============================================================================
# kallisto
# ============================================================================


def _kallisto_schema(self: Any) -> Any:
    return self._schema_ptr()


def _kallisto_validity(self: Any) -> dict[str, np.ndarray[Any, Any]]:
    names = self._schema_ptr().names
    return {
        name: np.array(self._column_validity(index), dtype=np.bool_)
        for index, name in enumerate(names)
    }


def _kallisto_getitem(self: Any, name: str) -> np.ndarray[Any, Any]:
    """Return a descriptor column by name, as a new float64 array.

    A missing value reads 0.0; ``validity[name]`` marks the present values.

    :raises KeyError: When the name is not a column.
    """
    return np.array(self._column_values(self._schema_ptr().index(name)), dtype=np.float64)


def _kallisto_getattr(self: Any, name: str) -> np.ndarray[Any, Any]:
    # Only reached when normal lookup fails; SWIG's own attributes never get
    # here, and private names are refused before any column lookup.
    if name.startswith("_") or name in ("this", "thisown"):
        raise AttributeError(f"No attribute {name!r}")
    try:
        return _kallisto_getitem(self, name)
    except KeyError:
        raise AttributeError(f"No descriptor column {name!r}") from None


def _readonly(values: Any, dtype: type[np.generic]) -> np.ndarray[Any, Any]:
    array = np.array(values, dtype=dtype)
    array.flags.writeable = False
    return array


for _row_class in (AtomRow, BondRow):
    _row_class.schema = property(_kallisto_schema, doc="Schema of the columns (a copy).")
    _row_class.column_names = property(
        lambda self: self._schema_ptr().names, doc="Column names in schema order."
    )
    _row_class.validity = property(
        _kallisto_validity, doc="Per-column bool masks of the present values (copies)."
    )
    _row_class.__getitem__ = _kallisto_getitem
    _row_class.__getattr__ = _kallisto_getattr
del _row_class

AtomRow.atom_count = property(lambda self: int(self._atom_count()), doc="Number of atoms.")
AtomRow.atom_indices = property(
    lambda self: _readonly(self._atom_indices(), np.uint32),
    doc="OpenEye atom indices (GetIdx) parallel to the columns (a read-only copy).",
)
BondRow.bond_count = property(lambda self: int(self._bond_count()), doc="Number of bonds.")
BondRow.begin = property(
    lambda self: _readonly(self._bond_begin(), np.uint32),
    doc="Begin atom indices (GetIdx) parallel to the columns (a read-only copy).",
)
BondRow.end = property(
    lambda self: _readonly(self._bond_end(), np.uint32),
    doc="End atom indices (GetIdx) parallel to the columns (a read-only copy).",
)


def kallisto_atoms(mol: Any, charge: int | None = None) -> Any:
    """Compute kallisto atom descriptors for a 3D molecule.

    Computes coordination numbers, proximity shells, EEQ charges,
    polarizabilities and van der Waals radii for every atom. Requires 3D
    coordinates and atoms with Z <= 86; an ineligible molecule gives an empty
    result.

    :param mol: OpenEye molecule.
    :param charge: Molecular charge override; defaults to the formal charge.
    :returns: An :class:`AtomRow`.
    """
    return _descriptor.kallisto_atoms(mol, None if charge is None else int(charge))


def kallisto_atom_batch(
    source: Any,
    charge: int | None = None,
    *,
    threads: int = 0,
    chunk_size: int = 256,
    on_error: str = "skip",
) -> Any:
    options = _build.build_options(threads, chunk_size, on_error)
    charge = None if charge is None else int(charge)
    with _build.build_source(source) as built:
        return _descriptor._kallisto_atom_batch_from_source(built, charge, *options)


kallisto_atom_batch.__doc__ = f"""Compute kallisto atom descriptors for a reader or molecules.

    A molecule the kallisto source cannot describe (not 3D, or an element past
    radon) gives an empty segment rather than a failure.
{_BUILD_DOC}
    :param source: An :class:`vallis.chem.io.Reader`, or an iterable of
        ``OEMolBase``.
    :param charge: Molecular charge override applied to every molecule.
    {_BUILD_PARAMS}
    :returns: A new :class:`AtomBatch` with one segment per molecule computed.
    {_BUILD_RAISES}
    """


def kallisto_bond_batch(
    source: Any,
    *,
    threads: int = 0,
    chunk_size: int = 256,
    on_error: str = "skip",
) -> Any:
    options = _build.build_options(threads, chunk_size, on_error)
    with _build.build_source(source) as built:
        return _descriptor._kallisto_bond_batch_from_source(built, *options)


kallisto_bond_batch.__doc__ = f"""Compute kallisto bond descriptors for a reader or molecules.
{_BUILD_DOC}
    :param source: An :class:`vallis.chem.io.Reader`, or an iterable of
        ``OEMolBase``.
    {_BUILD_PARAMS}
    :returns: A new :class:`BondBatch` with one segment per molecule computed.
    {_BUILD_RAISES}
    """


def _segment_bounds(batch: Any, index: int) -> tuple[int, int]:
    size = int(batch._size())
    if not isinstance(index, Integral) or index < 0 or index >= size:
        raise IndexError(f"Segment index {index} out of range [0, {size})")
    # Appends only add segments, so these bounds stay valid in the column
    # views below even when another thread appends between the snapshots.
    offsets = _storage_view(batch._row_offsets_view(), np.uint64)
    return int(offsets[index]), int(offsets[index + 1])


def _segment_columns(batch: Any, start: int, end: int) -> dict[str, Any]:
    columns: dict[str, Any] = {}
    validity: dict[str, np.ndarray[Any, Any]] = {}
    for column, name in enumerate(batch._schema_ptr().names):
        values = _storage_view(batch._column_values_view(column), np.float64)
        flags = _storage_view(batch._column_validity_view(column), np.uint8)
        columns[name] = values[start:end]
        validity[name] = flags[start:end].astype(bool)
    columns["validity"] = validity
    return columns


def _atom_batch_getitem(self: Any, index: int) -> dict[str, Any]:
    """Return one molecule's segment.

    :returns: A dictionary of read-only per-atom column views by name, plus
        ``"validity"`` (bool mask copies by name) and ``"atom_indices"``.
    :raises IndexError: When the index is outside ``[0, size)``.
    """
    start, end = _segment_bounds(self, index)
    segment = _segment_columns(self, start, end)
    indices = _storage_view(self._atom_indices_view(), np.uint32)
    segment["atom_indices"] = indices[start:end]
    return segment


def _bond_batch_getitem(self: Any, index: int) -> dict[str, Any]:
    """Return one molecule's segment.

    :returns: A dictionary of read-only per-bond column views by name, plus
        ``"validity"`` (bool mask copies by name), ``"begin"`` and ``"end"``.
    :raises IndexError: When the index is outside ``[0, size)``.
    """
    start, end = _segment_bounds(self, index)
    segment = _segment_columns(self, start, end)
    begin = _storage_view(self._bond_begin_view(), np.uint32)
    finish = _storage_view(self._bond_end_view(), np.uint32)
    segment["begin"] = begin[start:end]
    segment["end"] = finish[start:end]
    return segment


for _batch_class in (AtomBatch, BondBatch):
    _batch_class.size = property(lambda self: int(self._size()), doc="Number of molecules.")
    _batch_class.__len__ = lambda self: int(self._size())
    _batch_class.schema = property(_kallisto_schema, doc="Schema of the columns (a copy).")
    _batch_class.column_names = property(
        lambda self: self._schema_ptr().names, doc="Column names in schema order."
    )
del _batch_class

AtomBatch.atom_count = property(lambda self: int(self._atom_count()), doc="Atoms in all segments.")
AtomBatch.__getitem__ = _atom_batch_getitem
BondBatch.bond_count = property(lambda self: int(self._bond_count()), doc="Bonds in all segments.")
BondBatch.__getitem__ = _bond_batch_getitem


# ============================================================================
# Arrow export and import, segment batch equality
# ============================================================================


def _arrow_c_stream(self: Any, requested_schema: Any = None) -> Any:
    """Export the batch as an Arrow C stream PyCapsule, without copying.

    The columns are ``record_index`` (uint64) and ``title`` (large_string),
    then the descriptor data. A :class:`Batch` has one column per definition,
    in schema order: float64, int64, bool or large_string, with nulls for
    missing values. An :class:`AtomBatch` has ``atom_index`` and a
    :class:`BondBatch` ``begin`` and ``end``, each a ``large_list<uint32>``,
    then one ``large_list<float64>`` per descriptor; every list column shares
    the molecule segment offsets. The schema metadata holds
    ``vallis.format_version`` (``"1"``), ``vallis.schema_id`` and
    ``vallis.descriptor_schema_json``. The buffers point into the batch's
    storage and hold it, so a table made from the stream
    (``pyarrow.table(batch)``) stays valid after the batch is gone and is not
    changed by a later ``append``, which copies the storage first. Row ids
    are not exported.

    :param requested_schema: ``None``, or an ``arrow_schema`` PyCapsule
        naming the same fields in the same order; the stream cannot be cast.
    :returns: A PyCapsule named ``"arrow_array_stream"``.
    :raises ValueError: For a legacy counted-key batch, which has no Arrow
        layout, or when the requested schema has other fields.
    """
    return self._to_arrow().__arrow_c_stream__(requested_schema)


def _arrow_builder(build: Callable[[Any], Any]) -> Any:
    def from_arrow(cls: Any, source: Any, /) -> Any:
        """Build a batch from an Arrow table laid out as ``__arrow_c_stream__`` exports it.

        Columns are found by name, so their order does not matter and extra
        columns are ignored. The rows are copied and validated as appended
        rows are; the copy runs with the GIL released.

        :param source: Any object with ``__arrow_c_stream__``: an
            :func:`vallis.chem.io.read_table` stream, a ``pyarrow.Table``, a
            batch.
        :returns: A new batch.
        :raises TypeError: When ``source`` is not an Arrow stream producer.
        :raises ValueError: When the table has no
            ``vallis.descriptor_schema_json`` metadata, another
            ``vallis.format_version``, a schema id that does not match the
            schema, a missing or mistyped column, or an invalid row.
        """
        export = getattr(source, "__arrow_c_stream__", None)
        if export is None:
            raise TypeError(
                f"from_arrow expects an object with __arrow_c_stream__, not {type(source)!r}"
            )
        return build(export())

    return classmethod(from_arrow)


def _segment_batch_equals(self: Any, other: Any) -> Any:
    """Return whether two batches hold the same schema, segments, titles and indices."""
    if type(other) is not type(self):
        return NotImplemented
    return bool(self._equals(other))


def _segment_batch_not_equals(self: Any, other: Any) -> Any:
    result = _segment_batch_equals(self, other)
    return result if result is NotImplemented else not result


for _batch_class, _build_from_arrow in (
    (Batch, _descriptor._descriptor_batch_from_arrow),
    (AtomBatch, _descriptor._atom_batch_from_arrow),
    (BondBatch, _descriptor._bond_batch_from_arrow),
):
    _batch_class.__arrow_c_stream__ = _arrow_c_stream
    _batch_class.from_arrow = _arrow_builder(_build_from_arrow)
del _batch_class, _build_from_arrow

for _batch_class in (AtomBatch, BondBatch):
    _batch_class.__eq__ = _segment_batch_equals
    _batch_class.__ne__ = _segment_batch_not_equals
    # A batch is mutable, so it must not be hashed by value.
    _batch_class.__hash__ = None
del _batch_class


class Sterimol(NamedTuple):
    """Sterimol steric parameters for a directed atom pair, in Bohr.

    :ivar L: Maximum projection along the axis plus the van der Waals radius.
    :ivar B1: Minimum perpendicular radius.
    :ivar B5: Maximum perpendicular radius.
    """

    L: float
    B1: float
    B5: float


def kallisto_sterimol(mol: Any, origin: int, partner: int) -> Sterimol | None:
    """Compute Sterimol parameters for the directed pair origin -> partner.

    Any two distinct atoms work, bonded or not.

    :param mol: OpenEye molecule with 3D coordinates.
    :param origin: Origin atom index (GetIdx, as in :func:`kallisto_bonds`).
    :param partner: Partner atom index (GetIdx).
    :returns: The parameters, or None when the molecule is ineligible, the
        indices are equal or unknown, or the geometry is degenerate.
    """
    try:
        if int(origin) == int(partner):
            return None
        # The C++ takes positions in atom iteration order; the public indices
        # are GetIdx values, which differ once atoms have been deleted.
        position_by_index = {
            atom.GetIdx(): position for position, atom in enumerate(mol.GetAtoms())
        }
        origin_position = position_by_index.get(int(origin))
        partner_position = position_by_index.get(int(partner))
        if origin_position is None or partner_position is None:
            return None
        values = _descriptor._kallisto_sterimol(mol, origin_position, partner_position)
        if len(values) != 3 or not all(math.isfinite(value) for value in values):
            return None
        return Sterimol(L=values[0], B1=values[1], B5=values[2])
    except (RuntimeError, ValueError, IndexError):
        return None


# ============================================================================
# Statistics
# ============================================================================


def _numeric_matrix_for(
    batch: Any, columns: Sequence[str]
) -> tuple[np.ndarray[Any, Any], np.ndarray[Any, Any] | None]:
    if not isinstance(batch, Batch) or not batch._is_schema_backed():
        raise TypeError("The columns= argument requires a schema-backed Batch.")
    values, validity = batch.to_numeric_matrix(columns)
    # The C++ reads both buffers in place, so they must stay referenced for the
    # call; an all-present matrix passes no mask.
    mask = None if bool(validity.all()) else np.ascontiguousarray(validity, dtype=np.uint8)
    return np.ascontiguousarray(values), mask


def _address(array: np.ndarray[Any, Any] | None) -> int:
    return 0 if array is None else int(array.ctypes.data)


def column_statistics(batch: Any, columns: Sequence[str]) -> Any:
    """Summarize the selected numeric columns of a schema-backed batch.

    Each column is summarized over its own present values. A present NaN
    counts toward ``present_count`` and makes that column's mean, variance,
    minimum and maximum NaN; clear its validity bit to exclude it.

    :param batch: Schema-backed :class:`Batch`.
    :param columns: Names of numeric scalar columns.
    :returns: A :class:`ColumnStatistics`.
    :raises TypeError: For a legacy batch or a non-numeric column.
    :raises ValueError: When a native constraint is violated.
    """
    values, mask = _numeric_matrix_for(batch, columns)
    try:
        result = _descriptor.column_statistics_address(
            _address(values), _address(mask), values.shape[0], values.shape[1]
        )
    except RuntimeError as error:
        raise ValueError(str(error)) from error
    result._names = list(columns)
    return result


def covariance_matrix(batch: Any, columns: Sequence[str]) -> Any:
    """Compute the sample covariance of the selected numeric columns.

    Rows missing any selected value are dropped (listwise deletion).

    :param batch: Schema-backed :class:`Batch`.
    :param columns: Names of numeric scalar columns.
    :returns: A :class:`Covariance`.
    :raises TypeError: For a legacy batch or a non-numeric column.
    :raises ValueError: When fewer than two complete rows remain.
    """
    values, mask = _numeric_matrix_for(batch, columns)
    try:
        result = _descriptor.covariance_matrix_address(
            _address(values), _address(mask), values.shape[0], values.shape[1]
        )
    except RuntimeError as error:
        raise ValueError(str(error)) from error
    result._column_names = tuple(columns)
    return result


def inverse_covariance_matrix(
    batch: Any, columns: Sequence[str], *, rcond: float | None = None
) -> Any:
    """Compute the pseudo-inverse of the covariance, ready for a Mahalanobis metric.

    :param batch: Schema-backed :class:`Batch`.
    :param columns: Names of numeric scalar columns.
    :param rcond: Relative eigenvalue cutoff; ``None`` selects
        ``numpy.finfo(float).eps * len(columns)``.
    :returns: An :class:`InverseCovariance`.
    :raises TypeError: For a legacy batch or a non-numeric column.
    :raises ValueError: When fewer than two complete rows remain or no
        eigenvalue survives the cutoff.
    """
    values, mask = _numeric_matrix_for(batch, columns)
    try:
        result = _descriptor.inverse_covariance_matrix_address(
            _address(values),
            _address(mask),
            values.shape[0],
            values.shape[1],
            0.0 if rcond is None else float(rcond),
        )
    except RuntimeError as error:
        raise ValueError(str(error)) from error
    result._column_names = tuple(columns)
    return result


def _square(values: Sequence[float]) -> np.ndarray[Any, Any]:
    width = math.isqrt(len(values))
    return np.array(values, dtype=np.float64).reshape(width, width)


ColumnStatistics.names = property(lambda self: tuple(self._names), doc="Column names.")
ColumnStatistics.mean = property(lambda self: np.array(self._mean, dtype=np.float64))
ColumnStatistics.variance = property(lambda self: np.array(self._variance, dtype=np.float64))
ColumnStatistics.minimum = property(lambda self: np.array(self._minimum, dtype=np.float64))
ColumnStatistics.maximum = property(lambda self: np.array(self._maximum, dtype=np.float64))
ColumnStatistics.present_count = property(
    lambda self: np.array(self._present_count, dtype=np.uint64)
)
for _matrix_class in (Covariance, InverseCovariance):
    _matrix_class.names = property(
        lambda self: getattr(self, "_column_names", ()), doc="Column names."
    )
    _matrix_class.matrix = property(lambda self: _square(self._matrix), doc="Square matrix.")
del _matrix_class
