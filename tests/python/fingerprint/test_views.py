"""Safety of the numpy views over fingerprint and batch storage.

The views share memory with the C++ objects, so they must stay read-only (the
C++ side caches popcounts and row offsets derived from that memory) and the
batches must refuse to reallocate that memory while a view of it is alive.
"""

import gc
import weakref

import numpy as np
import pytest

from vallis.chem import fingerprint

# (batch class, fingerprint function, exported arrays and their address methods)
BATCH_CASES = [
    pytest.param(
        fingerprint.Batch,
        fingerprint.morgan,
        {"words": "word_data_address", "popcounts": "pop_count_data_address"},
        id="Batch",
    ),
    pytest.param(
        fingerprint.CountBatch,
        fingerprint.morgan_count,
        {
            "indices": "index_data_address",
            "counts": "count_data_address",
            "row_offsets": "row_offset_data_address",
        },
        id="CountBatch",
    ),
    pytest.param(
        fingerprint.SparseBatch,
        fingerprint.morgan_sparse,
        {"indices": "index_data_address", "row_offsets": "row_offset_data_address"},
        id="SparseBatch",
    ),
]

BATCH_ARRAY_CASES = [
    pytest.param(batch_class, make, array, address, id=f"{case.id}.{array}")
    for case in BATCH_CASES
    for batch_class, make, arrays in [case.values]
    for array, address in arrays.items()
]

# (fingerprint function, exported arrays and their address methods)
FINGERPRINT_ARRAY_CASES = [
    pytest.param(make, array, address, id=f"{make.__name__}.{array}")
    for make, arrays in [
        (fingerprint.morgan, {"words": "word_data_address"}),
        (
            fingerprint.morgan_count,
            {"indices": "index_data_address", "counts": "count_data_address"},
        ),
        (
            fingerprint.topological_torsion_sparse_count,
            {"indices": "index_data_address", "counts": "count_data_address"},
        ),
        (fingerprint.morgan_sparse, {"indices": "index_data_address"}),
    ]
    for array, address in arrays.items()
]


def _batch(batch_class, make, molecules):
    return batch_class.from_molecules(molecules, make)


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
        # Only numpy arrays, memoryviews and bytes may sit in the chain: a
        # ctypes array or any other exporter could hand out write access.
        assert isinstance(item, (np.ndarray, memoryview, bytes)), type(item)
        assert memoryview(item).readonly, type(item)
        with pytest.raises(TypeError):
            memoryview(item).cast("B")[0] = 0
        # numpy builds the new array over the buffer's exporter, so this also
        # catches a read-only memoryview that sits on a writable object.
        rebuilt = np.ndarray(view.shape, view.dtype, buffer=item)
        assert not rebuilt.flags.writeable
        with pytest.raises(ValueError):
            rebuilt.setflags(write=True)


@pytest.mark.parametrize(("batch_class", "make", "array", "address"), BATCH_ARRAY_CASES)
def test_batch_view_cannot_be_made_writable(batch_class, make, array, address, aspirin, benzene):
    batch = _batch(batch_class, make, [aspirin, benzene])
    view = getattr(batch, array)
    before = view.copy()

    assert view.size > 0
    assert view.ctypes.data == getattr(batch, address)()
    with pytest.raises(ValueError):
        view.setflags(write=True)
    with pytest.raises(ValueError):
        view[...] = 0
    assert (getattr(batch, array) == before).all()


@pytest.mark.parametrize(("batch_class", "make", "array", "address"), BATCH_ARRAY_CASES)
def test_batch_view_base_cannot_be_made_writable(
    batch_class, make, array, address, aspirin, benzene
):
    batch = _batch(batch_class, make, [aspirin, benzene])
    view = getattr(batch, array)

    # Every ndarray in the view's base chain must refuse write access too, or
    # a caller could re-enable writes one level down.
    base = view.base
    while isinstance(base, np.ndarray):
        with pytest.raises(ValueError):
            base.setflags(write=True)
        base = base.base


@pytest.mark.parametrize(("batch_class", "make", "array", "address"), BATCH_ARRAY_CASES)
def test_batch_view_exposes_no_writable_storage(
    batch_class, make, array, address, aspirin, benzene
):
    batch = _batch(batch_class, make, [aspirin, benzene])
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
        if isinstance(item, (np.ndarray, memoryview, bytes)):
            with pytest.raises(TypeError):
                memoryview(item).cast("B")[0] = 0
        else:
            # The exporter a reviewer reached as ``view.base.base.obj``.
            with pytest.raises(TypeError):
                item[0] = 0
    assert fp.words.tolist() == [1, 1]
    assert fp.popcount == 2


def test_batch_view_write_attempt_keeps_cached_popcounts(aspirin, benzene):
    batch = _batch(fingerprint.Batch, fingerprint.morgan, [aspirin, benzene])
    popcount = batch.pop_count(0)
    view = batch.words

    with pytest.raises(ValueError):
        view.setflags(write=True)
    assert batch.pop_count(0) == popcount
    assert int(sum(int(word).bit_count() for word in batch.words[0])) == popcount


@pytest.mark.parametrize(("batch_class", "make", "array", "address"), BATCH_ARRAY_CASES)
def test_batch_append_is_refused_while_a_view_is_alive(
    batch_class, make, array, address, aspirin, benzene
):
    batch = _batch(batch_class, make, [aspirin, benzene])
    view = getattr(batch, array)
    before = view.copy()

    with pytest.raises(BufferError, match=f"{batch_class.__name__}.append"):
        batch.append(make(aspirin))
    assert len(batch) == 2
    assert view.ctypes.data == getattr(batch, address)()
    assert (view == before).all()

    del view
    gc.collect()
    batch.append(make(aspirin))
    assert len(batch) == 3


@pytest.mark.parametrize(("batch_class", "make", "array", "address"), BATCH_ARRAY_CASES)
def test_batch_append_is_refused_while_a_derived_view_is_alive(
    batch_class, make, array, address, aspirin, benzene
):
    batch = _batch(batch_class, make, [aspirin, benzene])
    derived = getattr(batch, array)[1:]

    with pytest.raises(BufferError):
        batch.append(make(aspirin))

    del derived
    gc.collect()
    batch.append(make(aspirin))
    assert len(batch) == 3


@pytest.mark.parametrize(("batch_class", "make", "arrays"), BATCH_CASES)
def test_batch_append_is_refused_until_every_view_is_released(
    batch_class, make, arrays, aspirin, benzene
):
    batch = _batch(batch_class, make, [aspirin, benzene])
    views = [getattr(batch, array) for array in arrays]

    while views:
        with pytest.raises(BufferError):
            batch.append(make(aspirin))
        views.pop()
        gc.collect()
    batch.append(make(aspirin))
    assert len(batch) == 3


@pytest.mark.parametrize(("batch_class", "make", "arrays"), BATCH_CASES)
def test_views_of_one_batch_do_not_block_another(batch_class, make, arrays, aspirin, benzene):
    first = _batch(batch_class, make, [aspirin, benzene])
    second = _batch(batch_class, make, [aspirin, benzene])
    views = [getattr(first, array) for array in arrays]

    second.append(make(aspirin))
    assert len(second) == 3
    assert len(views) == len(arrays)


@pytest.mark.parametrize(("batch_class", "make", "arrays"), BATCH_CASES)
def test_empty_batch_views_are_read_only_and_block_append(batch_class, make, arrays, aspirin):
    batch = batch_class(make(aspirin).spec)
    views = [getattr(batch, array) for array in arrays]

    for view in views:
        with pytest.raises(ValueError):
            view.setflags(write=True)
    # The rule does not depend on whether the batch has storage yet.
    with pytest.raises(BufferError):
        batch.append(make(aspirin))

    del view, views
    gc.collect()
    batch.append(make(aspirin))
    assert len(batch) == 1


@pytest.mark.parametrize(("batch_class", "make", "array", "address"), BATCH_ARRAY_CASES)
def test_batch_view_outlives_its_batch(batch_class, make, array, address, aspirin, benzene):
    batch = _batch(batch_class, make, [aspirin, benzene])
    view = getattr(batch, array)
    copy = view.copy()

    del batch
    gc.collect()
    assert (view == copy).all()


@pytest.mark.parametrize(("batch_class", "make", "array", "address"), BATCH_ARRAY_CASES)
def test_batch_view_keeps_its_owner_alive_until_released(
    batch_class, make, array, address, aspirin, benzene
):
    batch = _batch(batch_class, make, [aspirin, benzene])
    owner = weakref.ref(batch)
    derived = getattr(batch, array)[1:]

    del batch
    gc.collect()
    assert owner() is not None
    del derived
    gc.collect()
    assert owner() is None


@pytest.mark.parametrize(("make", "array", "address"), FINGERPRINT_ARRAY_CASES)
def test_fingerprint_view_cannot_be_made_writable(make, array, address, aspirin):
    fp = make(aspirin)
    view = getattr(fp, array)

    assert view.size > 0
    assert view.ctypes.data == getattr(fp, address)()
    with pytest.raises(ValueError):
        view.setflags(write=True)


@pytest.mark.parametrize(("make", "array", "address"), FINGERPRINT_ARRAY_CASES)
def test_fingerprint_view_exposes_no_writable_storage(make, array, address, aspirin):
    fp = make(aspirin)
    view = getattr(fp, array)
    before = view.copy()

    _assert_no_writable_storage(view)
    assert (getattr(fp, array) == before).all()


@pytest.mark.parametrize(("make", "array", "address"), FINGERPRINT_ARRAY_CASES)
def test_fingerprint_view_keeps_its_owner_alive_until_released(make, array, address, aspirin):
    fp = make(aspirin)
    owner = weakref.ref(fp)
    derived = getattr(fp, array)[1:]

    del fp
    gc.collect()
    assert owner() is not None
    del derived
    gc.collect()
    assert owner() is None


@pytest.mark.parametrize(("make", "array", "address"), FINGERPRINT_ARRAY_CASES)
def test_fingerprint_view_outlives_its_fingerprint(make, array, address, aspirin):
    fp = make(aspirin)
    view = getattr(fp, array)
    copy = view.copy()

    del fp
    gc.collect()
    assert (view == copy).all()


def test_fingerprint_bit_edits_are_allowed_with_a_live_view():
    # The setters write in place into fixed-size storage, so a live view stays
    # valid and sees the change; only reallocation has to be refused.
    fp = fingerprint.Fingerprint.from_on_bits(128, [0], algorithm="unit-test")
    view = fp.words

    fp.set_bit(64)
    fp.clear_bit(0)

    assert view.ctypes.data == fp.word_data_address()
    assert view.tolist() == [0, 1]
    assert fp.popcount == 1
