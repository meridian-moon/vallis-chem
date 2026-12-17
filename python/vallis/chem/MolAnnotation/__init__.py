"""MolAnnotation - structure annotations attached to molecules.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_MolAnnotation`` extension
loads.
"""

from vallis.chem import __version__, __version_info__
from vallis.chem._MolAnnotation import (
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
from vallis.chem.MolAnnotation._values import from_value, to_value

__all__ = [
    "Blob",
    "Point3",
    "Value",
    "ValueKind_BLOB",
    "ValueKind_BOOL",
    "ValueKind_INTEGER",
    "ValueKind_LIST",
    "ValueKind_MOLECULE",
    "ValueKind_POINT",
    "ValueKind_REAL",
    "ValueKind_STRING",
    "ValueVector",
    "__version__",
    "__version_info__",
    "from_value",
    "to_value",
]
