"""Views stay valid whichever Python entry point changes or frees their owner.

A numpy view holds a native read-only buffer, which holds the storage it reads
through a ``std::shared_ptr``. Batch storage is copy-on-write: an ``append``
while a view shares the storage copies it first, so the view is a snapshot of
the batch as it was. Nothing in the extension refuses an ``append`` or a
``delete_*`` because of a view, so these tests drive the flat
``_fingerprint_ext`` functions as well as the proxy methods, and the raw
``SwigPyObject`` behind a proxy.
"""

import gc
import sys
import weakref

import pytest

from vallis.chem import _fingerprint, _fingerprint_ext, fingerprint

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

# (fingerprint function, expected class, one exported array)
FINGERPRINT_CASES = [
    pytest.param(fingerprint.morgan, "Fingerprint", "words", id="Fingerprint"),
    pytest.param(fingerprint.morgan_count, "CountFingerprint", "indices", id="CountFingerprint"),
    pytest.param(
        fingerprint.topological_torsion_sparse_count,
        "CountFingerprint64",
        "counts",
        id="CountFingerprint64",
    ),
    pytest.param(fingerprint.morgan_sparse, "SparseFingerprint", "indices", id="SparseFingerprint"),
]

FINGERPRINT_CLASSES = (
    fingerprint.Fingerprint,
    fingerprint.CountFingerprint,
    fingerprint.CountFingerprint64,
    fingerprint.SparseFingerprint,
    fingerprint.Batch,
    fingerprint.CountBatch,
    fingerprint.CountBatch64,
    fingerprint.SparseBatch,
)


def _batch(batch_class, molecules):
    generator = (
        fingerprint.TopologicalTorsionGenerator()
        if batch_class is fingerprint.CountBatch64
        else fingerprint.MorganGenerator()
    )
    return batch_class.from_molecules(molecules, generator)


def _flat_append(batch_class):
    return getattr(_fingerprint_ext, f"{batch_class.__name__}_append")


@pytest.mark.parametrize(("batch_class", "make", "array"), BATCH_ARRAY_CASES)
def test_flat_append_with_a_live_view_leaves_the_view_a_snapshot(
    batch_class, make, array, aspirin, benzene
):
    batch = _batch(batch_class, [aspirin, benzene])
    view = getattr(batch, array)
    before = view.copy()
    address = view.ctypes.data
    append = _flat_append(batch_class)

    # 127 rows force the storage to grow several times over.
    for _ in range(127):
        append(batch, make(aspirin))
    assert len(batch) == 129
    assert view.ctypes.data == address
    assert (view == before).all()
    assert getattr(batch, array).ctypes.data != address


@pytest.mark.parametrize(("batch_class", "make", "array"), BATCH_ARRAY_CASES)
def test_flat_append_through_the_swig_pointer_leaves_the_view_a_snapshot(
    batch_class, make, array, aspirin, benzene
):
    batch = _batch(batch_class, [aspirin, benzene])
    view = getattr(batch, array)[1:]
    before = view.copy()

    _flat_append(batch_class)(batch.this, make(aspirin))
    assert len(batch) == 3
    assert (view == before).all()


@pytest.mark.parametrize(("batch_class", "make", "arrays"), BATCH_CASES)
def test_flat_append_on_an_empty_batch_with_live_views(batch_class, make, arrays, aspirin):
    batch = batch_class(make(aspirin).spec)
    views = [getattr(batch, array) for array in arrays]

    _flat_append(batch_class)(batch, make(aspirin))
    assert len(batch) == 1
    for array, view in zip(arrays, views, strict=True):
        assert len(view) == (1 if array == "row_offsets" else 0)


@pytest.mark.parametrize(("batch_class", "make", "array"), BATCH_ARRAY_CASES)
def test_flat_delete_of_a_batch_leaves_its_views_readable(
    batch_class, make, array, aspirin, benzene
):
    batch = _batch(batch_class, [aspirin, benzene])
    view = getattr(batch, array)
    before = view.copy()
    delete = getattr(_fingerprint_ext, f"delete_{batch_class.__name__}")

    delete(batch)
    assert not batch.thisown
    gc.collect()
    assert (view == before).all()


@pytest.mark.parametrize(("make", "class_name", "array"), FINGERPRINT_CASES)
def test_flat_delete_of_a_fingerprint_leaves_its_views_readable(make, class_name, array, aspirin):
    fp = make(aspirin)
    assert type(fp).__name__ == class_name
    view = getattr(fp, array)
    before = view.copy()
    delete = getattr(_fingerprint_ext, f"delete_{class_name}")

    delete(fp)
    assert not fp.thisown
    gc.collect()
    assert (view == before).all()


def test_replacing_the_swig_pointer_leaves_the_view_readable(aspirin, benzene, monkeypatch):
    # Rebinding proxy.this frees the old C++ batch through its delete wrapper;
    # the view holds the storage, not the batch, so it stays readable.
    unraisable = []
    monkeypatch.setattr(sys, "unraisablehook", unraisable.append)
    batch = _batch(fingerprint.Batch, [aspirin, benzene])
    view = batch.words
    before = view.copy()

    batch.this = fingerprint.Batch(batch.spec).this
    gc.collect()

    assert unraisable == []
    assert (view == before).all()
    assert len(batch) == 0


@pytest.mark.parametrize(("batch_class", "make", "array"), BATCH_ARRAY_CASES)
def test_a_view_does_not_keep_its_batch_alive(batch_class, make, array, aspirin, benzene):
    batch = _batch(batch_class, [aspirin, benzene])
    owner = weakref.ref(batch)
    view = getattr(batch, array)[1:]
    before = view.copy()

    del batch
    gc.collect()
    assert owner() is None
    assert (view == before).all()


def test_the_export_token_is_gone():
    assert not hasattr(_fingerprint, "_export_token")
    assert not hasattr(_fingerprint, "_export_count")


def test_no_raw_storage_address_is_reachable_from_python(aspirin):
    # A raw address would let Python build a view that holds nothing, and read
    # freed memory once the batch grows.
    for cls in FINGERPRINT_CLASSES:
        leaked = [name for name in dir(cls) if "address" in name.lower()]
        assert leaked == [], f"{cls.__name__} exposes {leaked}"
    flat = [
        name
        for name in dir(_fingerprint_ext)
        if "address" in name.lower()
        and name.split("_")[0] in {cls.__name__ for cls in FINGERPRINT_CLASSES}
    ]
    assert flat == [], f"_fingerprint_ext exposes {flat}"
