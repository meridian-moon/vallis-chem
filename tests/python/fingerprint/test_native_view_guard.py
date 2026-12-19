"""The live-view guard holds for every Python entry point into the extension.

The numpy views read memory the C++ objects own, so a call that reallocates or
frees that memory while a view is alive leaves the view reading freed memory.
The check therefore sits in the SWIG wrappers, which the proxy methods and the
flat ``_fingerprint_ext`` functions both go through, rather than in Python.
"""

import gc
import sys

import pytest

from vallis.chem import _fingerprint, _fingerprint_ext, fingerprint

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

# (fingerprint function, expected class, one exported array and its address method)
FINGERPRINT_CASES = [
    pytest.param(fingerprint.morgan, "Fingerprint", "words", "word_data_address", id="Fingerprint"),
    pytest.param(
        fingerprint.morgan_count,
        "CountFingerprint",
        "indices",
        "index_data_address",
        id="CountFingerprint",
    ),
    pytest.param(
        fingerprint.topological_torsion_sparse_count,
        "CountFingerprint64",
        "counts",
        "count_data_address",
        id="CountFingerprint64",
    ),
    pytest.param(
        fingerprint.morgan_sparse,
        "SparseFingerprint",
        "indices",
        "index_data_address",
        id="SparseFingerprint",
    ),
]


def _batch(batch_class, make, molecules):
    return batch_class.from_molecules(molecules, make)


def _flat_append(batch_class):
    return getattr(_fingerprint_ext, f"{batch_class.__name__}_append")


def _refused_append(batch_class):
    return f"{batch_class.__name__}.append\\(\\) cannot resize storage while numpy views"


@pytest.mark.parametrize(("batch_class", "make", "array", "address"), BATCH_ARRAY_CASES)
def test_flat_append_is_refused_while_a_view_is_alive(
    batch_class, make, array, address, aspirin, benzene
):
    batch = _batch(batch_class, make, [aspirin, benzene])
    view = getattr(batch, array)
    before = view.copy()
    append = _flat_append(batch_class)

    # 127 rows is the reviewer's reproduction: enough to force reallocation.
    for _ in range(127):
        with pytest.raises(BufferError, match=_refused_append(batch_class)):
            append(batch, make(aspirin))
    assert len(batch) == 2
    assert view.ctypes.data == getattr(batch, address)()
    assert (view == before).all()

    del view
    gc.collect()
    append(batch, make(aspirin))
    assert len(batch) == 3


@pytest.mark.parametrize(("batch_class", "make", "array", "address"), BATCH_ARRAY_CASES)
def test_flat_append_through_the_swig_pointer_is_refused(
    batch_class, make, array, address, aspirin, benzene
):
    # The flat functions also accept the raw SwigPyObject behind the proxy, so
    # the count has to follow the C++ object, not the Python object.
    batch = _batch(batch_class, make, [aspirin, benzene])
    view = getattr(batch, array)[1:]
    append = _flat_append(batch_class)

    with pytest.raises(BufferError, match=_refused_append(batch_class)):
        append(batch.this, make(aspirin))
    assert len(batch) == 2

    del view
    gc.collect()
    append(batch.this, make(aspirin))
    assert len(batch) == 3


@pytest.mark.parametrize(("batch_class", "make", "arrays"), BATCH_CASES)
def test_flat_append_is_refused_until_every_view_is_released(
    batch_class, make, arrays, aspirin, benzene
):
    batch = _batch(batch_class, make, [aspirin, benzene])
    views = [getattr(batch, array) for array in arrays]
    append = _flat_append(batch_class)

    while views:
        with pytest.raises(BufferError):
            append(batch, make(aspirin))
        views.pop()
        gc.collect()
    append(batch, make(aspirin))
    assert len(batch) == 3


@pytest.mark.parametrize(("batch_class", "make", "arrays"), BATCH_CASES)
def test_flat_append_on_an_empty_batch_is_refused_while_a_view_is_alive(
    batch_class, make, arrays, aspirin
):
    batch = batch_class(make(aspirin).spec)
    views = [getattr(batch, array) for array in arrays]
    append = _flat_append(batch_class)

    with pytest.raises(BufferError):
        append(batch, make(aspirin))

    del views
    gc.collect()
    append(batch, make(aspirin))
    assert len(batch) == 1


@pytest.mark.parametrize(("batch_class", "make", "array", "address"), BATCH_ARRAY_CASES)
def test_public_append_reports_the_same_error(batch_class, make, array, address, aspirin):
    batch = _batch(batch_class, make, [aspirin])
    view = getattr(batch, array)

    with pytest.raises(BufferError) as public:
        batch.append(make(aspirin))
    with pytest.raises(BufferError) as flat:
        _flat_append(batch_class)(batch, make(aspirin))
    assert str(public.value) == str(flat.value)
    assert str(public.value) == (
        f"{batch_class.__name__}.append() cannot resize storage while numpy views of it "
        "are alive; copy the views you need and release them first."
    )
    assert len(view) == len(getattr(batch, array))


@pytest.mark.parametrize(("batch_class", "make", "array", "address"), BATCH_ARRAY_CASES)
def test_flat_delete_of_a_batch_is_refused_while_a_view_is_alive(
    batch_class, make, array, address, aspirin, benzene
):
    batch = _batch(batch_class, make, [aspirin, benzene])
    view = getattr(batch, array)
    before = view.copy()
    delete = getattr(_fingerprint_ext, f"delete_{batch_class.__name__}")

    with pytest.raises(BufferError, match=f"{batch_class.__name__} cannot be destroyed"):
        delete(batch)
    # The refused call must not leave the proxy disowned, or the object would
    # leak once the views are gone.
    assert batch.thisown
    assert view.ctypes.data == getattr(batch, address)()
    assert (view == before).all()
    assert len(batch) == 2

    del view
    gc.collect()
    batch.append(make(aspirin))
    assert len(batch) == 3


@pytest.mark.parametrize(("make", "class_name", "array", "address"), FINGERPRINT_CASES)
def test_flat_delete_of_a_fingerprint_is_refused_while_a_view_is_alive(
    make, class_name, array, address, aspirin
):
    fp = make(aspirin)
    assert type(fp).__name__ == class_name
    view = getattr(fp, array)
    before = view.copy()
    delete = getattr(_fingerprint_ext, f"delete_{class_name}")

    with pytest.raises(BufferError, match=f"{class_name} cannot be destroyed"):
        delete(fp)
    assert fp.thisown
    assert view.ctypes.data == getattr(fp, address)()
    assert (view == before).all()

    del view
    gc.collect()
    # With no view left the explicit delete goes through. It disowns the proxy,
    # so dropping the proxy afterwards does not free the object a second time.
    delete(fp)
    assert not fp.thisown


@pytest.mark.parametrize(("batch_class", "make", "arrays"), BATCH_CASES)
def test_export_count_follows_live_views(batch_class, make, arrays, aspirin, benzene):
    batch = _batch(batch_class, make, [aspirin, benzene])
    assert _fingerprint._export_count(batch) == 0

    views = [getattr(batch, array) for array in arrays]
    derived = views[0][1:]
    assert _fingerprint._export_count(batch) == len(arrays)
    assert _fingerprint._export_count(batch.this) == len(arrays)

    del views
    gc.collect()
    # The slice keeps its parent's export alive.
    assert _fingerprint._export_count(batch) == 1
    del derived
    gc.collect()
    assert _fingerprint._export_count(batch) == 0


def test_export_token_balances_its_own_count(aspirin):
    batch = _batch(fingerprint.Batch, fingerprint.morgan, [aspirin])
    token = _fingerprint._export_token(batch)
    assert _fingerprint._export_count(batch) == 1
    with pytest.raises(BufferError):
        batch.append(fingerprint.morgan(aspirin))

    del token
    assert _fingerprint._export_count(batch) == 0
    batch.append(fingerprint.morgan(aspirin))


@pytest.mark.parametrize("value", [None, 1, "words", object()])
def test_export_token_rejects_objects_without_storage(value):
    with pytest.raises(TypeError, match="fingerprint or batch"):
        _fingerprint._export_token(value)
    with pytest.raises(TypeError, match="fingerprint or batch"):
        _fingerprint._export_count(value)


def test_replacing_the_swig_pointer_keeps_viewed_storage_alive(aspirin, benzene, monkeypatch):
    # Rebinding proxy.this drops the old SwigPyObject, whose deallocation calls
    # the delete wrapper. That has to refuse too: the object leaks instead of
    # leaving the view on freed memory.
    unraisable = []
    monkeypatch.setattr(sys, "unraisablehook", unraisable.append)
    batch = _batch(fingerprint.Batch, fingerprint.morgan, [aspirin, benzene])
    view = batch.words
    before = view.copy()

    batch.this = fingerprint.Batch(batch.spec).this
    gc.collect()

    assert [hook.exc_type for hook in unraisable] == [BufferError]
    assert (view == before).all()
    assert len(batch) == 0
