"""MolAnnotation - structure annotations attached to molecules.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_MolAnnotation`` extension
loads.
"""

from vallis.chem import __version__, __version_info__
from vallis.chem._MolAnnotation import Blob, Point3

__all__ = [
    "Blob",
    "Point3",
    "__version__",
    "__version_info__",
]
