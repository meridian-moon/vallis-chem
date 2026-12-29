"""Python surface of Matrix.take and fingerprint.Batch.take."""
import math

import numpy as np
import pytest

from vallis.chem import _distance, distance, fingerprint

# --- fixtures ----------------------------------------------------------------

FP_ROWS = ([set(range(8)) | {16 + i} for i in range(5)]
           + [set(range(32, 40)) | {48 + i} for i in range(5)])


def _batch(rows):
    return fingerprint.Batch.from_fingerprints(
        [fingerprint.Fingerprint.from_on_bits(64, sorted(on)) for on in rows])


def _fps():
    """Two groups of five sharing an eight-bit block, one private bit each."""
    return _batch(FP_ROWS)


def _blobs20():
    """Twenty points, two blobs of ten: intra-blob 0.1, inter-blob 0.9."""
    values = [0.1 if (i < 10) == (j < 10) else 0.9
              for i in range(20) for j in range(i + 1, 20)]
    return distance.Matrix.from_condensed(np.array(values))


def _mmap_copy(matrix, path):
    """The same distances behind MMapStorage; pdist(output=) needs molecules."""
    n = matrix.num_samples
    storage = distance.MMapStorage(str(path), n)
    condensed = matrix.condensed
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            storage.set(i, j, float(condensed[k]))
            k += 1
    return distance.Matrix(
        storage, matrix.comparison_name, None, {}, matrix.facts)


def _sparse():
    """Six items, cutoff 0.5: (0,1), (2,3), (4,5) stored at 0.2, (1,4) at 0.4."""
    storage = distance.SparseStorage(6, 0.5)
    for i, j, value in ((0, 1, 0.2), (2, 3, 0.2), (4, 5, 0.2), (1, 4, 0.4)):
        storage.set(i, j, value)
    storage.finalize()
    return distance.Matrix(
        storage, "test", ["a", "b", "c", "d", "e", "f"], {"cutoff": 0.5})


def _violating():
    """d(0,2) = 0.9 > d(0,1) + d(1,2) = 0.2; item 3 sits at 0.5 from everything."""
    return distance.Matrix.from_condensed(
        np.array([0.1, 0.9, 0.5, 0.1, 0.5, 0.5]))


def _planted(n, pairs, facts, cutoff=None):
    """A matrix with hand-set pairs and planted facts, built on raw storage."""
    storage = (distance.SparseStorage(n, cutoff) if cutoff is not None
               else distance.DenseStorage(n))
    for i, j, value in pairs:
        storage.set(i, j, value)
    storage.finalize()
    return distance.Matrix(storage, "test", None, {}, facts)


# --- take: matrices ----------------------------------------------------------

@pytest.mark.parametrize("kind", ["dense", "mmap"])
def test_take_follows_the_given_order(kind, tmp_path):
    matrix = _blobs20()
    if kind == "mmap":
        matrix = _mmap_copy(matrix, tmp_path / "blobs.bin")
    order = [15, 2, 7, 11]
    subset = matrix.take(order)
    assert subset.num_samples == 4
    assert isinstance(subset.storage, distance.DenseStorage)
    np.testing.assert_array_equal(
        subset.squareform(), matrix.squareform()[np.ix_(order, order)])


def test_take_sparse_keeps_the_cutoff_and_stored_pairs_only():
    subset = _sparse().take([4, 1, 0, 3])
    assert isinstance(subset.storage, distance.SparseStorage)
    assert subset.storage.cutoff() == 0.5
    assert subset.storage.get(1, 2) == 0.2    # source (1, 0)
    assert subset.storage.get(0, 1) == 0.4    # source (4, 1)
    assert subset.storage.get(0, 3) == 0.0    # source (4, 3): never stored
    assert subset.storage.get(2, 3) == 0.0    # source (0, 3): never stored
    assert subset.labels == ["e", "b", "a", "d"]
    assert subset.params == {"cutoff": 0.5}


def test_take_preserves_name_params_and_slices_labels():
    matrix = distance.Matrix.from_condensed(
        np.array([0.1, 0.2, 0.3]), labels=["x", "y", "z"],
        comparison_name="tanimoto", params={"bits": 1024})
    subset = matrix.take([2, 0])
    assert subset.comparison_name == "tanimoto"
    assert subset.params == {"bits": 1024}
    assert subset.labels == ["z", "x"]
    unlabelled = _blobs20().take([1, 2])
    assert list(unlabelled.labels) == []


def test_take_thread_count_does_not_change_the_subset():
    matrix = _blobs20()
    order = list(range(19, -1, -1))[:13]
    one = matrix.take(order, num_threads=1)
    auto = matrix.take(order, num_threads=0)
    np.testing.assert_array_equal(one.condensed, auto.condensed)


# --- take: facts -------------------------------------------------------------

def test_take_inherits_the_comparison_facts():
    matrix = _planted(4, [(0, 1, 0.1), (0, 2, 0.2), (0, 3, 0.3), (1, 2, 0.1),
                          (1, 3, 0.2), (2, 3, 0.1)],
                      {"is_distance": True, "zero_self": True, "triangle": True,
                       "data_integrity": "complete"})
    facts = matrix.take([1, 3]).facts
    assert (facts["is_distance"], facts["zero_self"], facts["triangle"]) == (
        True, True, True)
    assert facts["data_integrity"] == "complete"
    assert facts["metric_probe"] == "not_run"


def test_take_leaves_an_unprobed_source_unprobed():
    matrix = distance.Matrix.from_condensed(
        _violating().condensed, probe_triples=0)
    assert matrix.facts["metric_probe"] == "not_run"
    assert matrix.take([0, 1, 2]).facts["metric_probe"] == "not_run"


def test_take_sparse_subset_inherits_the_probe_fields():
    planted = {"metric_probe": "violations_found", "probe_violations": 3,
               "probe_sampled": 9}
    matrix = _planted(5, [(0, 1, 0.2), (3, 4, 0.1)], planted, cutoff=0.5)
    facts = matrix.take([4, 3, 0]).facts
    assert {key: facts[key] for key in planted} == planted


def test_take_remeasures_nan_presence_on_a_dense_subset():
    matrix = _planted(4, [(0, 1, math.nan), (0, 2, 0.1), (0, 3, 0.1),
                          (1, 2, 0.1), (1, 3, 0.1), (2, 3, 0.1)],
                      {"data_integrity": "nan_present"})
    assert matrix.take([2, 3]).facts["data_integrity"] == "complete"
    assert matrix.take([0, 1, 2]).facts["data_integrity"] == "nan_present"


def test_take_remeasures_nan_presence_on_a_sparse_subset_without_densifying(
        monkeypatch):
    matrix = _planted(4, [(0, 1, math.nan), (2, 3, 0.2)],
                      {"data_integrity": "nan_present"}, cutoff=0.5)
    monkeypatch.setattr(
        distance.Matrix, "condensed",
        property(lambda self: pytest.fail("a sparse subset was densified")))
    assert matrix.take([2, 3]).facts["data_integrity"] == "complete"
    assert matrix.take([0, 1, 3]).facts["data_integrity"] == "nan_present"


def test_take_keeps_subset_scored_integrity():
    matrix = _planted(3, [(0, 1, 0.1), (0, 2, 0.2), (1, 2, 0.3)],
                      {"data_integrity": "subset_scored"})
    assert matrix.take([0, 2]).facts["data_integrity"] == "subset_scored"


# --- take: refusals ----------------------------------------------------------

@pytest.mark.parametrize("indices, error", [
    ([0, 0], ValueError),
    ([0, 99], ValueError),
    ([-1], ValueError),
    ([], ValueError),
    ([2 ** 63], ValueError),
    ([[0, 1]], TypeError),
    ([0.9, 1.1], TypeError),
    ([True, False], TypeError),
    (["0", "1"], TypeError),
])
def test_take_refuses_bad_indices_before_any_native_call(indices, error,
                                                          monkeypatch):
    monkeypatch.setattr(_distance, "take_pairs",
                        lambda *args: pytest.fail("native gather ran"))
    with pytest.raises(error):
        _blobs20().take(indices)


def test_take_float_positions_are_refused_not_truncated():
    with pytest.raises(TypeError, match="coerced"):
        _blobs20().take([0.9, 1.1])


@pytest.mark.parametrize("num_threads, error", [
    (1.5, TypeError), (True, TypeError), (-1, ValueError)])
def test_take_checks_num_threads(num_threads, error):
    with pytest.raises(error):
        _blobs20().take([0, 1], num_threads=num_threads)


def test_take_refuses_other_kinds():
    """take is a method of Matrix alone, so other kinds offer nothing to call.

    oecluster's module-level take refused anything but a matrix or a
    fingerprint batch. In vallis-chem a batch has its own ``Batch.take``, a
    cross matrix has none, and the module has no take function to misuse.
    """
    assert not hasattr(distance, "take")
    assert not hasattr(distance.CrossMatrix, "take")
    assert callable(distance.Matrix.take)


# --- take: fingerprint batches ----------------------------------------------

def test_take_batch_copies_rows_in_order_and_keeps_the_spec():
    batch = _fps()
    order = [7, 0, 3]
    subset = batch.take(order)
    assert subset.size == 3
    np.testing.assert_array_equal(np.asarray(subset.words),
                                  np.asarray(batch.words)[order])
    np.testing.assert_array_equal(np.asarray(subset.popcounts),
                                  np.asarray(batch.popcounts)[order])
    assert subset.spec == batch.spec


def test_take_batch_refuses_bad_indices_before_any_native_call():
    """Batch.take is native, so its refusals leave the batch untouched.

    oecluster checked the positions in Python before its native gather and
    refused a repeat. vallis-chem's ``Batch.take`` checks them in C++, allows
    a repeat, and raises IndexError for a position out of range.
    """
    batch = _fps()
    before = np.asarray(batch.words).copy()
    with pytest.raises(IndexError):
        batch.take([0, 10])
    with pytest.raises(IndexError):
        batch.take([-1])
    with pytest.raises(TypeError):
        batch.take([0.0])
    assert batch.size == 10
    np.testing.assert_array_equal(np.asarray(batch.words), before)
    assert batch.take([1, 1]).size == 2


def test_take_treats_an_unrecorded_descriptor_policy_as_subset_scored():
    storage = distance.DenseStorage(3)
    storage.set(0, 1, math.nan)
    storage.set(0, 2, 0.4)
    storage.set(1, 2, 0.5)
    source = distance.Matrix(
        storage, "descriptor", None, {"comparison_type": "descriptor"},
        {"data_integrity": "nan_present"})
    assert source.take([1, 2]).facts["data_integrity"] == "subset_scored"
