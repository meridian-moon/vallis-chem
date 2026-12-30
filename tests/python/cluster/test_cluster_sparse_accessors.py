"""Sparse matrices are scanned without the per-entry list.

``tests/python/distance/test_sparse_accessors.py`` holds the rest of
oecluster's tests of the native sparse accessors.
"""

import math

import pytest

from vallis.chem import distance
from vallis.chem.cluster.cli import input as cli_input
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


def test_the_cli_negative_check_reads_values_without_the_entry_list(
        tmp_path, monkeypatch):
    clean = _sparse_matrix(_storage(4, 0.9, [(0, 1, 0.1)]))
    negative = _sparse_matrix(_storage(4, 0.9, [(0, 1, 0.1), (2, 3, -0.5)]))
    _refuse_entry_list(monkeypatch)
    cli_input._refuse_negative(clean, str(tmp_path / "clean.npz"))
    with pytest.raises(cli_input.InputError, match="negative"):
        cli_input._refuse_negative(negative, str(tmp_path / "negative.npz"))


def test_stability_scans_a_sparse_subset_without_the_entry_list(monkeypatch):
    # stability takes its subsets with Matrix.take, which re-measures them here.
    clean = _sparse_matrix(_storage(4, 0.9, [(0, 1, 0.1)]))
    holed = _sparse_matrix(_storage(4, 0.9, [(0, 1, math.nan)]))
    _refuse_entry_list(monkeypatch)
    source = {"data_integrity": "nan_present", "metric_probe": "not_run"}
    assert _matrix._data_facts(holed, source)["data_integrity"] == "nan_present"
    # A non-descriptor subset with no NaN left is complete.
    assert _matrix._data_facts(clean, source)["data_integrity"] == "complete"
