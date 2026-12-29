"""vallis.chem.cluster - clustering of distance matrices and comparisons.

:func:`butina` clusters a :class:`vallis.chem.distance.Matrix`, or straight
from a :class:`vallis.chem.distance.Comparison` without storing a matrix, and
returns a :class:`ButinaResult`, a :class:`Result` with the method's name.
A comparison built by another extension, such as vallis-bio's, is accepted as
one built by :mod:`vallis.chem.distance`.

Errors raised by the C++ code are those of :mod:`vallis.chem.distance`.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_cluster_ext`` extension
loads. It imports neither ``openeye.oechem`` nor SciPy.
"""

# _cluster is imported before vallis.chem.distance, so importing this module
# first loads _cluster_ext first, and the import orders the cross-extension
# tests run stay distinct.
from vallis.chem import _cluster
from vallis.chem._cluster import ButinaOptions, ButinaResult, Result
from vallis.chem.distance import Matrix

# The order groups the names by role.
__all__ = [  # noqa: RUF022
    "butina",
    "Result",
    "ButinaResult",
    "ButinaOptions",
]


def butina(items, threshold):
    """
    Cluster with the Butina algorithm, from a distance matrix or a comparison.

    :param items: A :class:`vallis.chem.distance.Matrix`, or a built
        comparison, which is scored pair by pair without storing a matrix.
    :param threshold: Distance at or below which two items are neighbours.
    :returns: :class:`ButinaResult` whose clusters list the representative
        with the most neighbours first.
    :raises ValueError: If ``threshold`` is negative.
    :raises vallis.chem.distance.ComparisonError: If the comparison reports
        similarities, a non-zero self-distance or values that may be NaN, or
        does not declare that it scores a pair the same way on every call.
    """
    options = ButinaOptions()
    options.distance_threshold = threshold
    if isinstance(items, Matrix):
        return _cluster.butina(items.storage, options)
    return _cluster.butina(items, options)
