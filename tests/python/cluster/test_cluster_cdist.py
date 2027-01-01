"""A cross matrix is refused by the clustering and report entry points.

``tests/python/distance/test_cdist.py`` holds the rest of oecluster's cdist tests.
"""

import numpy as np
import pytest

from vallis.chem import cluster
from vallis.chem.distance import CrossMatrix, DenseStorage, Matrix


def test_cross_matrix_rejected_by_clustering():
    """Passing a CrossMatrix to any clustering/report entry point raises TypeError."""
    mat = np.array([[0.1, 0.2], [0.3, 0.4]], dtype=np.float64)
    cross = CrossMatrix(mat, "fingerprint", ["a", "b"], ["x", "y"], {})

    # Guard sites whose first inspected argument is distance_matrix.
    with pytest.raises(TypeError):
        cluster.butina(cross, 0.5)
    with pytest.raises(TypeError):
        cluster.dbscan(cross, 0.5)
    with pytest.raises(TypeError):
        cluster.hdbscan(cross)
    with pytest.raises(TypeError):
        cluster.agglomerative(cross, n_clusters=2)
    # representative(cluster, distance_matrix): the distance_matrix guard runs
    # before any cluster work.
    with pytest.raises(TypeError):
        cluster.representative((0, 1), cross)

    # report(result, distance_matrix): the result-type guard runs FIRST,
    # so a valid Result is required to reach the distance_matrix guard.
    # Build a real result from a small symmetric matrix.
    storage = DenseStorage(4)
    for i in range(4):
        for j in range(i + 1, 4):
            storage.set(i, j, 0.5)
    sym = Matrix(storage, "test", ["a", "b", "c", "d"], {})
    result = cluster.butina(sym, 0.6)
    with pytest.raises(TypeError):
        cluster.report(result, cross)
