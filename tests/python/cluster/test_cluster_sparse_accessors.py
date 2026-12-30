"""A stability subset of a sparse matrix is scanned without the per-entry list.

``tests/python/distance/test_sparse_accessors.py`` holds the rest of
oecluster's tests of the native sparse accessors. oecluster's test of the
command-line negative-value check returns with the ``mol_cluster`` command.
"""

import math

from vallis.chem import distance
from vallis.chem.distance import _matrix


def _storage(n, cutoff, entries):
    storage = distance.SparseStorage(n, cutoff)
    for i, j, value in entries:
        storage.set(i, j, value)
    storage.finalize()
    return storage


def _refuse_entry_list(monkeypatch):
    def refuse(self):
        raise AssertionError("a caller built the per-entry Python list")
    monkeypatch.setattr(distance.SparseStorage, "_entries", refuse)


def _sparse_matrix(storage):
    return distance.Matrix(storage, "test")


def test_stability_scans_a_sparse_subset_without_the_entry_list(monkeypatch):
    # stability takes its subsets with Matrix.take, which re-measures them here.
    clean = _sparse_matrix(_storage(4, 0.9, [(0, 1, 0.1)]))
    holed = _sparse_matrix(_storage(4, 0.9, [(0, 1, math.nan)]))
    _refuse_entry_list(monkeypatch)
    source = {"data_integrity": "nan_present", "metric_probe": "not_run"}
    assert _matrix._data_facts(holed, source)["data_integrity"] == "nan_present"
    # A non-descriptor subset with no NaN left is complete.
    assert _matrix._data_facts(clean, source)["data_integrity"] == "complete"
