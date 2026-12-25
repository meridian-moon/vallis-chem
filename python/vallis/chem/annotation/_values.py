"""Conversion between Python objects and annotation :class:`Value` objects."""

from __future__ import annotations

from typing import Any

from openeye import oechem

from vallis.chem._annotation import (
    Blob,
    Point3,
    Value,
    ValueKind_BLOB,
    ValueKind_BOOL,
    ValueKind_INTEGER,
    ValueKind_LIST,
    ValueKind_MOLECULE,
    ValueKind_POINT,
    ValueKind_REAL,
    ValueKind_STRING,
    ValueVector,
)


def to_value(obj: Any) -> Value:
    """Convert a Python object to a :class:`Value`.

    ``bool`` is tested before ``int`` because ``bool`` subclasses ``int``.

    :param obj: A ``bool``, ``int``, ``float``, ``str``, ``list`` or ``tuple``
        of convertible objects, an ``oechem.OEMolBase``, a ``Point3``, a
        ``Blob`` or a ``Value``.
    :returns: The equivalent value; molecules are copied.
    :raises TypeError: For any other type, including ``bytes``.
    """
    if isinstance(obj, Value):
        return obj
    if isinstance(obj, bool):
        return Value.from_bool(obj)
    if isinstance(obj, int):
        return Value.from_int(obj)
    if isinstance(obj, float):
        return Value.from_real(obj)
    if isinstance(obj, str):
        return Value.from_string(obj)
    if isinstance(obj, bytes):
        raise TypeError("use Blob(data, mime_type) for binary data")
    if isinstance(obj, (list, tuple)):
        return Value.from_list(ValueVector([to_value(item) for item in obj]))
    if isinstance(obj, oechem.OEMolBase):
        return Value.from_molecule(obj)
    if isinstance(obj, Point3):
        return Value.from_point(obj)
    if isinstance(obj, Blob):
        return Value.from_blob(obj)
    raise TypeError(f"cannot convert {type(obj).__name__} to an annotation value")


def from_value(value: Value) -> Any:
    """Convert a :class:`Value` to the matching Python object.

    :param value: The value to convert.
    :returns: A ``bool``, ``int``, ``float``, ``str``, ``list``, ``Point3``,
        new ``oechem.OEMol`` or ``Blob``.
    """
    kind = value.kind()
    if kind == ValueKind_BOOL:
        return value.as_bool()
    if kind == ValueKind_INTEGER:
        return value.as_int()
    if kind == ValueKind_REAL:
        return value.as_real()
    if kind == ValueKind_STRING:
        return value.as_string()
    if kind == ValueKind_LIST:
        return [from_value(item) for item in value.as_list()]
    if kind == ValueKind_POINT:
        return value.as_point()
    if kind == ValueKind_MOLECULE:
        mol = oechem.OEMol()
        value.get_molecule(mol)
        return mol
    if kind == ValueKind_BLOB:
        return value.as_blob()
    raise ValueError("unknown value kind")
