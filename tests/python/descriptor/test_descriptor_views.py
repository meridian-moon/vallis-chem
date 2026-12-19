"""Read-only numpy views over descriptor storage, and the guards that keep them valid.

``Row.counts``, ``Batch.counts``, ``Batch.offsets`` and the kallisto batch
segments read C++ storage in place. Like ``bytearray``, which cannot resize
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


def test_schema_backed_rows_expose_no_views():
    schema = descriptor.Schema([descriptor.Definition("MW", "float")])
    row = descriptor.Row(schema, {"MW": 1.0})
    with pytest.raises(TypeError, match="Schema-backed descriptor sets"):
        _ = row.counts
    batch = descriptor.Batch.from_descriptors([row])
    with pytest.raises(TypeError, match="Schema-backed descriptor batches"):
        _ = batch.offsets
