"""vallis.chem.cluster - clustering of distance matrices and comparisons.

Every clustering function takes the distances in one of three forms: a
:class:`vallis.chem.distance.Matrix`; a built
:class:`vallis.chem.distance.Comparison`, scored pair by pair without storing
a matrix; or a sequence of items with ``comparison=`` naming the comparison
to build, whose options go in the remaining keywords. A comparison built by
another extension, such as vallis-bio's, is accepted as one built by
:mod:`vallis.chem.distance`.

:func:`butina` and :func:`dbscan` assume a metric and refuse distances known
not to be one unless ``allow_nonmetric=True``. :func:`sphere_exclusion`,
:func:`jarvis_patrick` and :func:`leiden` need distances that can be ranked,
and report the caller's positions when a comparison drops items (descriptor
rows with missing values), listing those items in ``excluded``.
:func:`knn_graph` builds the neighbor graph that :func:`jarvis_patrick` and
:func:`leiden` also accept.

Each result is a :class:`Result`: ``labels`` is one writable numpy ``intp``
array per result, ``clusters`` a tuple of member tuples. A result can be
built by hand from labels and clusters, and pickles and copies.

Errors raised by the C++ code are those of :mod:`vallis.chem.distance`.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_cluster_ext`` extension
loads. It imports neither ``openeye.oechem`` nor SciPy.
"""

# _cluster is imported before vallis.chem.distance, so importing this module
# first loads _cluster_ext first, and the import orders the cross-extension
# tests run stay distinct.
from vallis.chem._cluster import (
    ButinaOptions,
    ButinaResult,
    DBSCANOptions,
    DBSCANResult,
    JarvisPatrickResult,
    KNNGraph,
    LeidenResult,
    Result,
    SphereExclusionResult,
)
from vallis.chem.cluster._algorithms import (
    butina,
    dbscan,
    jarvis_patrick,
    knn_graph,
    leiden,
    sphere_exclusion,
)

# The order groups the names by role.
__all__ = [  # noqa: RUF022
    "butina",
    "dbscan",
    "sphere_exclusion",
    "knn_graph",
    "jarvis_patrick",
    "leiden",
    "Result",
    "ButinaResult",
    "DBSCANResult",
    "SphereExclusionResult",
    "KNNGraph",
    "JarvisPatrickResult",
    "LeidenResult",
    "ButinaOptions",
    "DBSCANOptions",
]
