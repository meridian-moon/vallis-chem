"""Read-only numpy views over descriptor storage, and the guards that keep them valid.

``Row.counts``, ``Batch.counts``, ``Batch.offsets``, ``Batch.column`` for a
float column, ``Batch.validity`` and the kallisto batch segments read C++
storage in place. Like ``bytearray``, which cannot resize
while a buffer export exists, the wrappers that reallocate or free that storage
raise BufferError while a view is alive, whether they are reached through the
proxy method or the flat ``_descriptor_ext`` function.
"""

from __future__ import annotations

import gc
import weakref
from typing import Any

import numpy as np
import pytest

from vallis.chem import _descriptor_ext, descriptor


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
        # A ctypes array or any other exporter in the chain could hand out
        # write access, so only arrays, memoryviews and bytes may appear.
        assert isinstance(item, (np.ndarray, memoryview, bytes)), type(item)
        assert memoryview(item).readonly, type(item)
        assert not np.asarray(item).flags.writeable


def _atom_batch() -> Any:
    batch = descriptor.kallisto_atom_batch([])
    batch.append(descriptor.AtomRow.empty(descriptor.kallisto_atom_schema()))
    return batch


def test_row_counts_view_is_read_only_and_keeps_the_row_alive():
    row = _string_row("alpha", "beta", "alpha")
    counts = row.counts
    np.testing.assert_array_equal(counts, [2, 1])
    assert not counts.flags.writeable
    with pytest.raises(ValueError):
        counts.setflags(write=True)
    with pytest.raises(ValueError):
        counts[0] = 7

    alive = weakref.ref(row)
    del row
    gc.collect()
    assert alive() is not None
    np.testing.assert_array_equal(counts, [2, 1])
    del counts
    gc.collect()
    assert alive() is None


@pytest.mark.parametrize("view", ["counts", "offsets"])
def test_batch_append_refuses_while_a_view_is_alive(view):
    batch = _legacy_batch()
    held = getattr(batch, view)[1:]
    with pytest.raises(BufferError, match=r"Batch\.append\(\) cannot resize storage"):
        batch.append(_string_row("gamma"))
    with pytest.raises(BufferError, match=r"Batch\.append\(\) cannot resize storage"):
        _descriptor_ext.Batch_append(batch, _string_row("gamma"))
    assert batch.size == 1

    del held
    gc.collect()
    batch.append(_string_row("gamma"))
    assert batch.size == 2
    np.testing.assert_array_equal(batch.offsets, [0, 2, 3])


def test_delete_refuses_while_a_view_is_alive():
    batch = _legacy_batch()
    counts = batch.counts
    with pytest.raises(BufferError, match="Batch cannot be destroyed"):
        _descriptor_ext.delete_Batch(batch)
    # The refused call restored ownership, so the batch is intact and usable.
    assert batch.thisown
    np.testing.assert_array_equal(counts, [2, 1])
    assert batch.size == 1


def test_kallisto_segment_views_block_append_until_released():
    batch = _atom_batch()
    segment = batch[0]
    assert segment["atom_indices"].size == 0
    assert not segment["cn_erf"].flags.writeable
    with pytest.raises(BufferError, match=r"AtomBatch\.append\(\) cannot resize storage"):
        batch.append(descriptor.AtomRow.empty(descriptor.kallisto_atom_schema()))

    del segment
    gc.collect()
    batch.append(descriptor.AtomRow.empty(descriptor.kallisto_atom_schema()))
    assert len(batch) == 2


def test_schema_backed_rows_expose_no_counts_or_offsets():
    schema = descriptor.Schema([descriptor.Definition("MW", "float")])
    row = descriptor.Row(schema, {"MW": 1.0})
    with pytest.raises(TypeError, match="Schema-backed descriptor sets"):
        _ = row.counts
    batch = descriptor.Batch.from_descriptors([row])
    with pytest.raises(TypeError, match="Schema-backed descriptor batches"):
        _ = batch.offsets


@pytest.mark.parametrize(
    ("cls", "inherited"),
    [
        pytest.param(descriptor.Row, ["count_data_address"], id="Row"),
        pytest.param(
            descriptor.Batch,
            [
                "count_data_address",
                "row_offset_data_address",
                "integer_key_data_address",
                "float_key_data_address",
            ],
            id="Batch",
        ),
        pytest.param(
            descriptor.AtomBatch,
            [
                "row_offset_data_address",
                "atom_index_data_address",
                "column_data_address",
                "column_validity_address",
            ],
            id="AtomBatch",
        ),
        pytest.param(
            descriptor.BondBatch,
            [
                "row_offset_data_address",
                "bond_begin_data_address",
                "bond_end_data_address",
                "column_data_address",
                "column_validity_address",
            ],
            id="BondBatch",
        ),
    ],
)
def test_storage_addresses_are_not_public(cls, inherited):
    # A bare address carries no export token, so a buffer built from it would
    # escape the append and destructor guards; only the views may use one.
    public = [name for name in dir(cls) if "address" in name and not name.startswith("_")]
    assert public == []
    for name in inherited:
        assert hasattr(cls, f"_{name}")
    if cls is descriptor.Batch:
        assert not hasattr(cls, "float_column_data_address")
        assert not hasattr(cls, "column_validity_address")
        assert hasattr(cls, "_float_column_data_address")
        assert hasattr(cls, "_column_validity_address")


def test_float_column_and_validity_are_views_that_keep_the_batch_alive():
    batch = _typed_batch()
    values = batch.column("MW")
    validity = batch.validity("MW")
    assert values.dtype == np.float64
    assert values.shape == (3,)
    assert values.ctypes.data == batch._float_column_data_address("MW")
    assert validity.dtype == np.bool_
    assert validity.ctypes.data == batch._column_validity_address("MW")
    np.testing.assert_allclose(values[[0, 2]], [46.069, 78.114])
    np.testing.assert_array_equal(validity, np.array(batch._column_validity("MW"), dtype=bool))
    _assert_no_writable_storage(values)
    _assert_no_writable_storage(validity)

    alive = weakref.ref(batch)
    del batch
    gc.collect()
    assert alive() is not None
    np.testing.assert_allclose(values[[0, 2]], [46.069, 78.114])
    np.testing.assert_array_equal(validity, [True, False, True])
    del values, validity
    gc.collect()
    assert alive() is None


@pytest.mark.parametrize("name", ["nAtom", "Lipinski", "Source"])
def test_validity_is_a_view_for_every_scalar_kind(name):
    batch = _typed_batch()
    validity = batch.validity(name)
    assert validity.ctypes.data == batch._column_validity_address(name)
    np.testing.assert_array_equal(validity, np.array(batch._column_validity(name), dtype=bool))
    _assert_no_writable_storage(validity)


@pytest.mark.parametrize("accessor", ["column", "validity"])
def test_column_views_block_append_and_delete_until_released(accessor):
    batch = _typed_batch()
    held = getattr(batch, accessor)("MW")[1:]
    row = _typed_row(batch.schema)
    with pytest.raises(BufferError, match=r"Batch\.append\(\) cannot resize storage"):
        batch.append(row)
    with pytest.raises(BufferError, match=r"Batch\.append\(\) cannot resize storage"):
        _descriptor_ext.Batch_append(batch, row)
    with pytest.raises(BufferError, match="Batch cannot be destroyed"):
        _descriptor_ext.delete_Batch(batch)
    assert batch.thisown
    assert batch.size == 3

    del held
    gc.collect()
    batch.append(row)
    assert batch.size == 4
    np.testing.assert_allclose(batch.column("MW")[3], 18.015)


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
    # Copies hold no export, so the batch can still grow while they live.
    batch.append(_typed_row(batch.schema))
    assert batch.size == 4


def test_empty_batch_column_views_are_empty():
    batch = descriptor.Batch(schema=_typed_schema(), rows=[])
    assert batch.column("MW").shape == (0,)
    assert batch.validity("MW").shape == (0,)
