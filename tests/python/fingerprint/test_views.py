"""Safety of the numpy views over fingerprint and batch storage.

A view sits on a native read-only buffer that holds the storage it reads, so it
must stay read-only (the C++ side caches popcounts and row offsets derived from
that memory) and it stays valid whatever happens to its owner. A batch view
shares the batch's storage; batch storage is copy-on-write, so changing the
batch afterwards leaves the view a snapshot of the batch as it was. A single
fingerprint's view reads a snapshot copy of the fingerprint.
"""

import gc
import weakref

import numpy as np
import pytest

from vallis.chem import fingerprint

# (batch class, fingerprint function, exported arrays)
BATCH_CASES = [
    pytest.param(fingerprint.Batch, fingerprint.morgan, ("words", "popcounts"), id="Batch"),
    pytest.param(
        fingerprint.CountBatch,
        fingerprint.morgan_count,
        ("indices", "counts", "row_offsets"),
        id="CountBatch",
    ),
    pytest.param(
        fingerprint.CountBatch64,
        fingerprint.topological_torsion_sparse_count,
        ("indices", "counts", "row_offsets"),
        id="CountBatch64",
    ),
    pytest.param(
        fingerprint.SparseBatch,
        fingerprint.morgan_sparse,
        ("indices", "row_offsets"),
        id="SparseBatch",
    ),
]

BATCH_ARRAY_CASES = [
    pytest.param(batch_class, make, array, id=f"{case.id}.{array}")
    for case in BATCH_CASES
    for batch_class, make, arrays in [case.values]
    for array in arrays
]

# (fingerprint function, exported array)
FINGERPRINT_ARRAY_CASES = [
    pytest.param(make, array, id=f"{make.__name__}.{array}")
    for make, arrays in [
        (fingerprint.morgan, ("words",)),
        (fingerprint.morgan_count, ("indices", "counts")),
        (fingerprint.topological_torsion_sparse_count, ("indices", "counts")),
        (fingerprint.morgan_sparse, ("indices",)),
    ]
    for array in arrays
]


def _batch(batch_class, molecules):
    generator = (
        fingerprint.TopologicalTorsionGenerator()
        if batch_class is fingerprint.CountBatch64
        else fingerprint.MorganGenerator()
    )
    return batch_class.from_molecules(molecules, generator)


def _base_chain(array):
    """Return ``array`` and every object beneath it.

    The walk follows ``ndarray.base`` and, for a memoryview, ``memoryview.obj``
    (the exporter the memoryview was taken from), which is where a writable
    object would surface.
    """
    chain = [array]
    while True:
        item = chain[-1]
        if isinstance(item, np.ndarray):
            below = item.base
        elif isinstance(item, memoryview):
            below = item.obj
        else:
            break
        if below is None:
            break
        chain.append(below)
    return chain


def _assert_no_writable_storage(view):
    for item in _base_chain(view):
        # Only numpy arrays, memoryviews, bytes and the extension's read-only
        # storage buffer may sit in the chain: a ctypes array or any other
        # exporter could hand out write access.
        assert isinstance(item, (np.ndarray, memoryview, bytes)) or (
            type(item).__name__ == "StorageBuffer"
        ), type(item)
        assert memoryview(item).readonly, type(item)
        with pytest.raises(TypeError):
            memoryview(item).cast("B")[0] = 0
        # numpy builds the new array over the buffer's exporter, so this also
        # catches a read-only memoryview that sits on a writable object.
        rebuilt = np.ndarray(view.shape, view.dtype, buffer=item)
        assert not rebuilt.flags.writeable
        with pytest.raises(ValueError):
            rebuilt.setflags(write=True)


@pytest.mark.parametrize(("batch_class", "make", "array"), BATCH_ARRAY_CASES)
def test_batch_view_cannot_be_made_writable(batch_class, make, array, aspirin, benzene):
    batch = _batch(batch_class, [aspirin, benzene])
    view = getattr(batch, array)
    before = view.copy()

    assert view.size > 0
    # Two views of an unchanged batch read the same storage.
    assert view.ctypes.data == getattr(batch, array).ctypes.data
    with pytest.raises(ValueError):
        view.setflags(write=True)
    with pytest.raises(ValueError):
        view[...] = 0
    assert (getattr(batch, array) == before).all()


@pytest.mark.parametrize(("batch_class", "make", "array"), BATCH_ARRAY_CASES)
def test_batch_view_base_cannot_be_made_writable(batch_class, make, array, aspirin, benzene):
    batch = _batch(batch_class, [aspirin, benzene])
    view = getattr(batch, array)

    # Every ndarray in the view's base chain must refuse write access too, or
    # a caller could re-enable writes one level down.
    base = view.base
    while isinstance(base, np.ndarray):
        with pytest.raises(ValueError):
            base.setflags(write=True)
        base = base.base


@pytest.mark.parametrize(("batch_class", "make", "array"), BATCH_ARRAY_CASES)
def test_batch_view_exposes_no_writable_storage(batch_class, make, array, aspirin, benzene):
    batch = _batch(batch_class, [aspirin, benzene])
    view = getattr(batch, array)
    before = view.copy()

    _assert_no_writable_storage(view)
    _assert_no_writable_storage(view[1:])
    assert (getattr(batch, array) == before).all()


@pytest.mark.parametrize(("batch_class", "make", "arrays"), BATCH_CASES)
def test_empty_batch_views_expose_no_writable_storage(batch_class, make, arrays, aspirin):
    batch = batch_class(make(aspirin).spec)

    for array in arrays:
        _assert_no_writable_storage(getattr(batch, array))


def test_fingerprint_storage_cannot_be_written_through_the_base_chain():
    fp = fingerprint.Fingerprint.from_on_bits(128, [0, 64], algorithm="unit-test")
    view = fp.words

    for item in _base_chain(view):
        with pytest.raises(TypeError):
            memoryview(item).cast("B")[0] = 0
    assert fp.words.tolist() == [1, 1]
    assert fp.popcount == 2


def test_batch_view_write_attempt_keeps_cached_popcounts(aspirin, benzene):
    batch = _batch(fingerprint.Batch, [aspirin, benzene])
    popcount = batch.pop_count(0)
    view = batch.words

    with pytest.raises(ValueError):
        view.setflags(write=True)
    assert batch.pop_count(0) == popcount
    assert int(sum(int(word).bit_count() for word in batch.words[0])) == popcount


@pytest.mark.parametrize(("batch_class", "make", "array"), BATCH_ARRAY_CASES)
def test_append_after_taking_a_view_leaves_the_view_a_snapshot(
    batch_class, make, array, aspirin, benzene
):
    batch = _batch(batch_class, [aspirin, benzene])
    view = getattr(batch, array)
    before = view.copy()
    address = view.ctypes.data

    batch.append(make(aspirin))

    assert len(batch) == 3
    assert view.ctypes.data == address
    assert (view == before).all()
    # The batch copied its storage rather than writing under the view.
    assert getattr(batch, array).ctypes.data != address
    assert len(getattr(batch, array)) > len(view)


@pytest.mark.parametrize(("batch_class", "make", "array"), BATCH_ARRAY_CASES)
def test_append_after_taking_a_derived_view_leaves_it_a_snapshot(
    batch_class, make, array, aspirin, benzene
):
    batch = _batch(batch_class, [aspirin, benzene])
    derived = getattr(batch, array)[1:]
    before = derived.copy()

    for _ in range(64):
        batch.append(make(aspirin))
    gc.collect()

    assert len(batch) == 66
    assert (derived == before).all()


@pytest.mark.parametrize(("batch_class", "make", "arrays"), BATCH_CASES)
def test_views_taken_after_an_append_see_it(batch_class, make, arrays, aspirin, benzene):
    batch = _batch(batch_class, [aspirin, benzene])
    old = [getattr(batch, array) for array in arrays]

    batch.append(make(aspirin))
    new = [getattr(batch, array) for array in arrays]

    for before, after in zip(old, new, strict=True):
        assert len(after) > len(before)
        assert (after[: len(before)] == before).all()


@pytest.mark.parametrize(("batch_class", "make", "arrays"), BATCH_CASES)
def test_empty_batch_views_are_read_only_and_do_not_block_append(
    batch_class, make, arrays, aspirin
):
    batch = batch_class(make(aspirin).spec)
    views = [getattr(batch, array) for array in arrays]

    for view in views:
        with pytest.raises(ValueError):
            view.setflags(write=True)
    batch.append(make(aspirin))
    assert len(batch) == 1


@pytest.mark.parametrize(("batch_class", "make", "array"), BATCH_ARRAY_CASES)
def test_batch_view_outlives_its_batch(batch_class, make, array, aspirin, benzene):
    batch = _batch(batch_class, [aspirin, benzene])
    view = getattr(batch, array)
    copy = view.copy()

    del batch
    gc.collect()
    assert (view == copy).all()


@pytest.mark.parametrize(("batch_class", "make", "array"), BATCH_ARRAY_CASES)
def test_batch_view_holds_the_storage_not_the_batch(batch_class, make, array, aspirin, benzene):
    batch = _batch(batch_class, [aspirin, benzene])
    owner = weakref.ref(batch)
    derived = getattr(batch, array)[1:]
    copy = derived.copy()

    del batch
    gc.collect()
    assert owner() is None
    assert (derived == copy).all()


@pytest.mark.parametrize(("make", "array"), FINGERPRINT_ARRAY_CASES)
def test_fingerprint_view_cannot_be_made_writable(make, array, aspirin):
    fp = make(aspirin)
    view = getattr(fp, array)

    assert view.size > 0
    with pytest.raises(ValueError):
        view.setflags(write=True)


@pytest.mark.parametrize(("make", "array"), FINGERPRINT_ARRAY_CASES)
def test_fingerprint_view_exposes_no_writable_storage(make, array, aspirin):
    fp = make(aspirin)
    view = getattr(fp, array)
    before = view.copy()

    _assert_no_writable_storage(view)
    assert (getattr(fp, array) == before).all()


@pytest.mark.parametrize(("make", "array"), FINGERPRINT_ARRAY_CASES)
def test_fingerprint_view_holds_a_snapshot_not_the_fingerprint(make, array, aspirin):
    fp = make(aspirin)
    owner = weakref.ref(fp)
    derived = getattr(fp, array)[1:]
    copy = derived.copy()

    del fp
    gc.collect()
    assert owner() is None
    assert (derived == copy).all()


@pytest.mark.parametrize(("make", "array"), FINGERPRINT_ARRAY_CASES)
def test_fingerprint_view_outlives_its_fingerprint(make, array, aspirin):
    fp = make(aspirin)
    view = getattr(fp, array)
    copy = view.copy()

    del fp
    gc.collect()
    assert (view == copy).all()


def test_fingerprint_bit_edits_after_taking_a_view_leave_the_view_a_snapshot():
    fp = fingerprint.Fingerprint.from_on_bits(128, [0], algorithm="unit-test")
    view = fp.words

    fp.set_bit(64)
    fp.clear_bit(0)

    assert view.tolist() == [1, 0]
    assert fp.words.tolist() == [0, 1]
    assert fp.popcount == 1
