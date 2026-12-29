"""vallis.chem.distance - pairwise distances between molecules, and the matrices that hold them.

A comparison scores pairs of the items it was built over:
:class:`FingerprintComparison`, :class:`DescriptorComparison`,
:class:`ROCSComparison`, :class:`RMSDComparison` and :class:`MCSComparison`,
all subclasses of the abstract :class:`Comparison`. A :class:`Matrix` holds the
condensed distances of one set in a :class:`DenseStorage`,
:class:`MMapStorage` or :class:`SparseStorage`, with the comparison's name,
the item labels, its parameters and its capability facts; a
:class:`CrossMatrix` holds the distances between two sets.

Errors raised by the C++ code are :class:`ComparisonError` and
:class:`StorageError`, both subclasses of :class:`DistanceError`, which
derives from ``RuntimeError``.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_distance_ext`` extension
loads. It imports neither ``openeye.oechem`` nor SciPy.
"""

from vallis.chem._distance import (
    Comparison,
    ComparisonError,
    CrossMatrix,
    DenseStorage,
    DescriptorComparison,
    DistanceError,
    Facts,
    FingerprintComparison,
    Matrix,
    MCSComparison,
    MMapStorage,
    PDistOptions,
    RMSDComparison,
    ROCSComparison,
    SparseStorage,
    StorageError,
)

# The order groups the names by role.
__all__ = [  # noqa: RUF022
    "Comparison",
    "FingerprintComparison",
    "DescriptorComparison",
    "ROCSComparison",
    "RMSDComparison",
    "MCSComparison",
    "Facts",
    "DenseStorage",
    "MMapStorage",
    "SparseStorage",
    "Matrix",
    "CrossMatrix",
    "PDistOptions",
    "DistanceError",
    "ComparisonError",
    "StorageError",
]
