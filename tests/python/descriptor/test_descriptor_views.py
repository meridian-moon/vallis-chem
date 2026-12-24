"""Read-only numpy views over descriptor storage, and what keeps them valid.

``Row.counts``, ``Batch.counts``, ``Batch.offsets``, ``Batch.column`` for a
float column, ``Batch.validity`` and the kallisto batch segments are numpy
arrays over a native read-only buffer that holds, through a
``std::shared_ptr``, the storage it exposes. Batch storage is copy-on-write:
an ``append`` while a view shares the storage copies it first, so a view is a
snapshot of the batch as it was. A row's view holds a snapshot copy of the
row. Nothing refuses an ``append`` or a ``delete_*`` because of a view, so
these tests drive the flat ``_descriptor_ext`` functions as well as the proxy
methods.
"""

from __future__ import annotations

import gc
import weakref
from typing import Any

import numpy as np
import pytest

from vallis.chem import _descriptor, _descriptor_ext, descriptor

DESCRIPTOR_CLASSES = (
    descriptor.Row,
    descriptor.Batch,
    descriptor.AtomRow,
    descriptor.BondRow,
    descriptor.AtomBatch,
    descriptor.BondBatch,
)


def _string_row(*keys: str) -> Any:
    return descriptor.Row.from_strings(list(keys))


def _legacy_batch() -> Any:
    return descriptor.Batch.from_descriptors([_string_row("alpha", "beta", "alpha")])


def _typed_schema() -> Any:
    return descriptor.Schema(
        [
            descriptor.Definition("MW", "float"),
            descriptor.Definition("nAtom", "int"),
            descriptor.Definition("Lipinski", "bool"),
            descriptor.Definition("Source", "string"),
        ]
    )


def _typed_row(schema: Any) -> Any:
    return descriptor.Row(
        schema, {"MW": 18.015, "nAtom": 3, "Lipinski": True, "Source": "manual"}
    )


def _typed_batch() -> Any:
    return descriptor.Batch(
        schema=_typed_schema(),
        rows=[
            {"MW": 46.069, "nAtom": 9, "Lipinski": True, "Source": "mordred"},
            {"MW": None, "nAtom": None, "Lipinski": None, "Source": None},
            {"MW": 78.114, "nAtom": 12, "Lipinski": False, "Source": "rdkit"},
        ],
    )


def _atom_schema() -> Any:
    return descriptor.kallisto_atom_schema()


def _base_chain(array: Any) -> list[Any]:
    """Return ``array`` and every object beneath it, through ``memoryview.obj``."""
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


def _assert_no_writable_storage(view: Any) -> None:
    assert not view.flags.writeable
    with pytest.raises(ValueError):
        view.setflags(write=True)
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
        rebuilt = np.ndarray(view.shape, view.dtype, buffer=item)
        assert not rebuilt.flags.writeable


def _address(view: Any) -> int:
    return int(view.__array_interface__["data"][0])


# ============================================================================
# Legacy counted-key storage
# ============================================================================


def test_row_counts_view_is_read_only_and_outlives_the_row():
    row = _string_row("alpha", "beta", "alpha")
    counts = row.counts
    np.testing.assert_array_equal(counts, [2, 1])
    _assert_no_writable_storage(counts)
    with pytest.raises(ValueError):
        counts[0] = 7

    # The view holds a snapshot of the row's storage, not the row.
    alive = weakref.ref(row)
    del row
    gc.collect()
    assert alive() is None
    np.testing.assert_array_equal(counts, [2, 1])


@pytest.mark.parametrize("view", ["counts", "offsets"])
def test_batch_append_with_a_live_view_leaves_the_view_a_snapshot(view):
    batch = _legacy_batch()
    held = getattr(batch, view)
    before = held.copy()
    address = _address(held)

    batch.append(_string_row("gamma"))
    _descriptor_ext.Batch_append(batch, _string_row("delta"))

    assert batch.size == 3
    assert _address(held) == address
    np.testing.assert_array_equal(held, before)
    np.testing.assert_array_equal(batch.offsets, [0, 2, 3, 4])
    assert _address(getattr(batch, view)) != address


def test_flat_delete_of_a_batch_leaves_its_views_readable():
    batch = _legacy_batch()
    counts = batch.counts
    _descriptor_ext.delete_Batch(batch)
    assert not batch.thisown
    gc.collect()
    np.testing.assert_array_equal(counts, [2, 1])


def test_flat_delete_of_a_row_leaves_its_views_readable():
    row = _string_row("alpha", "beta", "alpha")
    counts = row.counts
    before = counts.copy()
    _descriptor_ext.delete_Row(row)
    assert not row.thisown
    gc.collect()
    np.testing.assert_array_equal(counts, before)


def test_flat_delete_of_an_atom_batch_leaves_its_views_readable(kallisto_molecules):
    batch = descriptor.kallisto_atom_batch(kallisto_molecules)
    segment = batch[0]
    before = {name: segment[name].copy() for name in batch.column_names}
    indices = segment["atom_indices"].copy()
    assert indices.size > 0
    _descriptor_ext.delete_AtomBatch(batch)
    assert not batch.thisown
    gc.collect()
    for name, expected in before.items():
        np.testing.assert_array_equal(segment[name], expected)
    np.testing.assert_array_equal(segment["atom_indices"], indices)


def test_flat_delete_of_a_bond_batch_leaves_its_views_readable(kallisto_molecules):
    batch = descriptor.kallisto_bond_batch(kallisto_molecules)
    segment = batch[0]
    before = {name: segment[name].copy() for name in ("begin", "end", *batch.column_names)}
    assert before["begin"].size > 0
    _descriptor_ext.delete_BondBatch(batch)
    assert not batch.thisown
    gc.collect()
    for name, expected in before.items():
        np.testing.assert_array_equal(segment[name], expected)


def test_two_views_of_an_unchanged_batch_share_its_storage():
    batch = _legacy_batch()
    assert _address(batch.counts) == _address(batch.counts)
    assert _address(batch.offsets) == _address(batch.offsets)


def test_schema_backed_rows_expose_no_counts_or_offsets():
    schema = descriptor.Schema([descriptor.Definition("MW", "float")])
    row = descriptor.Row(schema, {"MW": 1.0})
    with pytest.raises(TypeError, match="Schema-backed descriptor sets"):
        _ = row.counts
    batch = descriptor.Batch.from_descriptors([row])
    with pytest.raises(TypeError, match="Schema-backed descriptor batches"):
        _ = batch.offsets


def test_integer_and_float_keys_are_read_from_the_batch():
    batch = descriptor.Batch.from_descriptors(
        [descriptor.Row.from_integers([3, 1, 3]), descriptor.Row.from_integers([2])]
    )
    assert batch.integer_keys == (1, 3, 2)
    floats = descriptor.Batch.from_descriptors([descriptor.Row.from_floats([0.5, 0.25])])
    assert floats.float_keys == (0.25, 0.5)


# ============================================================================
# Schema-backed columns
# ============================================================================


def test_float_column_and_validity_are_read_only_views_that_outlive_the_batch():
    batch = _typed_batch()
    values = batch.column("MW")
    validity = batch.validity("MW")
    assert values.dtype == np.float64
    assert values.shape == (3,)
    assert validity.dtype == np.bool_
    np.testing.assert_allclose(values[[0, 2]], [46.069, 78.114])
    np.testing.assert_array_equal(validity, [True, False, True])
    _assert_no_writable_storage(values)
    _assert_no_writable_storage(validity)
    _assert_no_writable_storage(values[1:])

    alive = weakref.ref(batch)
    del batch
    gc.collect()
    assert alive() is None
    np.testing.assert_allclose(values[[0, 2]], [46.069, 78.114])
    np.testing.assert_array_equal(validity, [True, False, True])


@pytest.mark.parametrize("name", ["nAtom", "Lipinski", "Source"])
def test_validity_is_a_view_for_every_scalar_kind(name):
    batch = _typed_batch()
    validity = batch.validity(name)
    assert _address(validity) == _address(batch.validity(name))
    np.testing.assert_array_equal(validity, np.array(batch._column_validity(name), dtype=bool))
    _assert_no_writable_storage(validity)


@pytest.mark.parametrize("accessor", ["column", "validity"])
def test_column_views_are_snapshots_across_append_and_delete(accessor):
    batch = _typed_batch()
    held = getattr(batch, accessor)("MW")[1:]
    before = held.copy()
    row = _typed_row(batch.schema)

    batch.append(row)
    _descriptor_ext.Batch_append(batch, row)
    assert batch.size == 5
    np.testing.assert_array_equal(held, before)
    np.testing.assert_allclose(batch.column("MW")[3:], [18.015, 18.015])

    _descriptor_ext.delete_Batch(batch)
    gc.collect()
    np.testing.assert_array_equal(held, before)


def test_many_appends_never_move_storage_under_a_view():
    batch = _typed_batch()
    view = batch.column("MW")
    before = view.copy()
    address = _address(view)
    row = _typed_row(batch.schema)
    # Enough rows to make the storage grow several times over.
    for _ in range(127):
        batch.append(row)
    assert _address(view) == address
    np.testing.assert_array_equal(view, before)


def test_int_and_bool_columns_are_float64_copies():
    batch = _typed_batch()
    copies = {name: batch.column(name) for name in ("nAtom", "Lipinski")}
    for copy in copies.values():
        assert copy.dtype == np.float64
        assert copy.flags.writeable
        assert copy.flags.owndata
    np.testing.assert_array_equal(copies["nAtom"], [9.0, np.nan, 12.0])
    copies["nAtom"][0] = -1.0
    np.testing.assert_array_equal(batch.column("nAtom"), [9.0, np.nan, 12.0])


def test_empty_batch_column_views_are_empty():
    batch = descriptor.Batch(schema=_typed_schema(), rows=[])
    for view in (batch.column("MW"), batch.validity("MW")):
        assert view.shape == (0,)
        _assert_no_writable_storage(view)


# ============================================================================
# kallisto segments
# ============================================================================


def test_kallisto_segment_views_are_snapshots(kallisto_molecules):
    batch = descriptor.kallisto_atom_batch(kallisto_molecules)
    segment = batch[0]
    indices = segment["atom_indices"].copy()
    assert segment["atom_indices"].size > 0
    _assert_no_writable_storage(segment["cn_erf"])
    _assert_no_writable_storage(segment["atom_indices"])

    batch.append(descriptor.AtomRow.empty(_atom_schema()))
    _descriptor_ext.AtomBatch_append(batch, descriptor.AtomRow.empty(_atom_schema()))
    assert len(batch) == 5
    np.testing.assert_array_equal(segment["atom_indices"], indices)
    assert segment["atom_indices"].size > 0


def test_kallisto_segment_views_outlive_the_batch(kallisto_molecules):
    batch = descriptor.kallisto_atom_batch(kallisto_molecules)
    segment = batch[0]
    values = {name: segment[name].copy() for name in batch.column_names}
    indices = segment["atom_indices"].copy()

    alive = weakref.ref(batch)
    del batch
    gc.collect()
    assert alive() is None
    for name, expected in values.items():
        np.testing.assert_array_equal(segment[name], expected)
    np.testing.assert_array_equal(segment["atom_indices"], indices)


def test_bond_segment_views_are_read_only_snapshots(kallisto_molecules):
    batch = descriptor.kallisto_bond_batch(kallisto_molecules)
    segment = batch[0]
    begin = segment["begin"].copy()
    for name in ("begin", "end", *batch.column_names):
        _assert_no_writable_storage(segment[name])

    batch.append(descriptor.BondRow.empty(descriptor.kallisto_bond_schema()))
    np.testing.assert_array_equal(segment["begin"], begin)


# ============================================================================
# No token, no address
# ============================================================================


def test_the_export_token_is_gone():
    assert not hasattr(_descriptor, "_export_token")
    assert not hasattr(_descriptor, "_export_count")


def test_no_raw_storage_address_is_reachable_from_python():
    # A raw address would let Python build a view that holds nothing, and read
    # freed memory once the batch grows.
    for cls in DESCRIPTOR_CLASSES:
        leaked = [name for name in dir(cls) if "address" in name.lower()]
        assert leaked == [], f"{cls.__name__} exposes {leaked}"
    names = {cls.__name__ for cls in DESCRIPTOR_CLASSES}
    flat = [
        name
        for name in dir(_descriptor_ext)
        if "address" in name.lower() and name.split("_")[0] in names
    ]
    assert flat == [], f"_descriptor_ext exposes {flat}"


def test_the_address_view_helper_is_gone():
    import importlib.util

    assert importlib.util.find_spec("vallis.chem._views") is None
