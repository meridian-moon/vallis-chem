"""Regression guard for SWIG value marshalling of integer vector elements.

SWIG's ``python/std_common.i`` registers numeric *value* traits (so that
``std::vector`` elements convert to Python ``int`` / ``float`` rather than
opaque ``SwigPyObject`` pointer proxies) only for the fundamental primitive
spellings such as ``long long`` and ``unsigned long long``. Instantiating a
vector over a typedef spelling such as ``std::int64_t`` / ``std::uint64_t``
formerly fell through to ``std_vector.i``'s pointer fallback, so element access
yielded ``<Swig Object of type 'long long *'>`` values and leaked.
``fingerprint.i`` pre-registers value traits for those exact typedef spellings
and instantiates the vectors the other extensions share; these tests lock that
behavior in, including for the descriptor batch's column copies
(``_int_column``, ``_bool_column``, ``_column_validity``) behind
``descriptor.Batch.int_column``, ``bool_column`` and ``column_validity``.
"""

import pytest

from vallis.chem import _fingerprint as _native


def _is_swig_proxy(value: object) -> bool:
    """Return whether a value is an un-marshalled SWIG pointer proxy."""
    return type(value).__name__ == "SwigPyObject"


def test_int64_vector_marshals_python_ints():
    vector = _native.Int64Vector()
    for value in (-9223372036854775808, -1, 0, 7, 9223372036854775807):
        vector.push_back(value)
    values = list(vector)
    assert values == [-9223372036854775808, -1, 0, 7, 9223372036854775807]
    assert all(isinstance(value, int) and not _is_swig_proxy(value) for value in values)


def test_uint64_vector_marshals_python_ints():
    vector = _native.UInt64Vector()
    for value in (0, 7, 18446744073709551615):
        vector.push_back(value)
    values = list(vector)
    assert values == [0, 7, 18446744073709551615]
    assert all(isinstance(value, int) and not _is_swig_proxy(value) for value in values)


def test_uint8_vector_marshals_python_ints():
    vector = _native.UInt8Vector()
    for value in (0, 1, 255):
        vector.push_back(value)
    values = list(vector)
    assert values == [0, 1, 255]
    assert all(isinstance(value, int) and not _is_swig_proxy(value) for value in values)


def test_double_vector_still_marshals_python_floats():
    vector = _native.DoubleVector()
    vector.push_back(7)
    values = list(vector)
    assert values == [7.0]
    assert all(isinstance(value, float) for value in values)


def test_uint32_vector_still_marshals_python_ints():
    vector = _native.UInt32Vector()
    vector.push_back(7)
    values = list(vector)
    assert values == [7]
    assert all(isinstance(value, int) and not _is_swig_proxy(value) for value in values)


@pytest.fixture(scope="module")
def int_bool_batch():
    """Build a native schema-backed batch with an int and a bool column."""
    descriptor = pytest.importorskip("vallis.chem._descriptor")
    builder = descriptor.SchemaBuilder()
    int_def = descriptor.Definition()
    int_def.name = "nAtom"
    int_def.value_kind = descriptor.ValueKind_INT
    bool_def = descriptor.Definition()
    bool_def.name = "Lipinski"
    bool_def.value_kind = descriptor.ValueKind_BOOL
    builder.add(int_def)
    builder.add(bool_def)
    schema = builder.build()

    def row(natom, lipinski, row_id):
        row_builder = descriptor.RowBuilder(schema)
        if natom is not None:
            row_builder.set("nAtom", descriptor.Value.int(natom))
        if lipinski is not None:
            row_builder.set("Lipinski", descriptor.Value.bool(lipinski))
        return row_builder.build(row_id)

    rows = [row(9, True, "r0"), row(-12, False, "r1"), row(None, None, "r2")]
    return descriptor.Batch.from_descriptor_sets(rows)


def test_descriptor_batch_int_column_yields_ints(int_bool_batch):
    values = list(int_bool_batch._int_column("nAtom"))
    assert values == [9, -12, 0]
    assert all(isinstance(value, int) and not _is_swig_proxy(value) for value in values)


def test_descriptor_batch_bool_column_yields_ints(int_bool_batch):
    values = list(int_bool_batch._bool_column("Lipinski"))
    assert values == [1, 0, 0]
    assert all(isinstance(value, int) and not _is_swig_proxy(value) for value in values)


def test_descriptor_batch_column_validity_yields_ints(int_bool_batch):
    int_validity = list(int_bool_batch._column_validity("nAtom"))
    bool_validity = list(int_bool_batch._column_validity("Lipinski"))
    assert int_validity == [1, 1, 0]
    assert bool_validity == [1, 1, 0]
    assert all(isinstance(value, int) and not _is_swig_proxy(value) for value in int_validity)
    assert all(isinstance(value, int) and not _is_swig_proxy(value) for value in bool_validity)
