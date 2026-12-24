"""Fingerprint batches export to Arrow without copying and come back through from_arrow.

A batch is an Arrow C stream producer (``__arrow_c_stream__``): its columns are
``record_index`` (uint64), ``title`` (large_string) and the fingerprint data, which
point into the batch's own storage. The export holds that storage, so it stays
valid, and unchanged, whatever happens to the batch afterwards.
"""

from __future__ import annotations

import gc
from typing import Any

import pytest

from vallis.chem import fingerprint, io

pa = pytest.importorskip("pyarrow")

KINDS = ("dense", "sparse", "count", "count64")


@pytest.fixture
def mols(panel_mols, aspirin):
    titled = [*panel_mols, aspirin]
    for index, mol in enumerate(titled):
        mol.SetTitle(f"mol-{index}" if index != 2 else "")
    return titled


def build(kind: str, mols: list[Any]) -> Any:
    batch_type = {
        "dense": fingerprint.Batch,
        "sparse": fingerprint.SparseBatch,
        "count": fingerprint.CountBatch,
        "count64": fingerprint.CountBatch64,
    }[kind]
    if kind == "count64":
        return batch_type.from_reader(mols, fingerprint.TopologicalTorsionGenerator())
    return batch_type.from_reader(mols, fingerprint.MorganGenerator(radius=2, num_bits=1024))


def _address(view: Any) -> int:
    return int(view.__array_interface__["data"][0])


def storage_addresses(batch: Any) -> dict[str, int]:
    """Return the address of each data column's storage, read from the numpy views."""
    if isinstance(batch, fingerprint.Batch):
        return {"fingerprint.values": _address(batch.words)}
    addresses = {
        "indices.values": _address(batch.indices),
        "indices.offsets": _address(batch.row_offsets),
    }
    if isinstance(batch, (fingerprint.CountBatch, fingerprint.CountBatch64)):
        addresses["counts.values"] = _address(batch.counts)
        addresses["counts.offsets"] = _address(batch.row_offsets)
    return addresses


def buffer_address(table: Any, column: str) -> int:
    """Return the address of one buffer of a column of a single-chunk table."""
    name, part = column.split(".")
    chunks = table.column(name).chunks
    assert len(chunks) == 1
    array = chunks[0]
    if part == "values":
        # The values buffer of the list's child array.
        return int(array.values.buffers()[1].address)
    return int(array.buffers()[1].address)


@pytest.mark.parametrize("kind", KINDS)
def test_export_does_not_copy(kind, mols):
    batch = build(kind, mols)
    table = pa.table(batch)
    for column, address in storage_addresses(batch).items():
        assert buffer_address(table, column) == address, column


def _is_large_list(arrow_type: Any, value_type: Any) -> bool:
    return pa.types.is_large_list(arrow_type) and arrow_type.value_type == value_type


@pytest.mark.parametrize("kind", KINDS)
def test_export_layout(kind, mols):
    batch = build(kind, mols)
    table = pa.table(batch)

    assert table.num_rows == len(mols)
    assert table.schema.field("record_index").type == pa.uint64()
    assert table.schema.field("title").type == pa.large_string()
    assert table.column("record_index").to_pylist() == batch.record_indices()
    assert table.column("title").to_pylist() == batch.titles()
    if kind == "dense":
        assert table.schema.names == ["record_index", "title", "fingerprint"]
        fingerprint_type = table.schema.field("fingerprint").type
        assert pa.types.is_fixed_size_list(fingerprint_type)
        assert fingerprint_type.list_size == 16
        assert fingerprint_type.value_type == pa.uint64()
        assert table.column("fingerprint").to_pylist() == batch.words.tolist()
    else:
        index_type = pa.uint64() if kind == "count64" else pa.uint32()
        assert _is_large_list(table.schema.field("indices").type, index_type)
        offsets = batch.row_offsets.tolist()
        indices = batch.indices.tolist()
        expected = [indices[offsets[row] : offsets[row + 1]] for row in range(len(batch))]
        assert table.column("indices").to_pylist() == expected
    if kind in ("count", "count64"):
        assert table.schema.names == ["record_index", "title", "indices", "counts"]
        assert _is_large_list(table.schema.field("counts").type, pa.uint32())
    # No value is ever null, so no field is nullable.
    assert not any(field.nullable for field in table.schema)
    metadata = table.schema.metadata
    assert metadata[b"vallis.format_version"] == b"1"
    assert b"vallis.fingerprint_spec_json" in metadata


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("suffix", [".parquet", ".arrow"])
def test_round_trip_through_a_file(kind, suffix, mols, tmp_path):
    batch = build(kind, mols)
    io.write_table(tmp_path / f"t{suffix}", batch)
    assert type(batch).from_arrow(io.read_table(tmp_path / f"t{suffix}")) == batch


@pytest.mark.parametrize("kind", KINDS)
def test_round_trip_through_pyarrow(kind, mols):
    batch = build(kind, mols)
    back = type(batch).from_arrow(pa.table(batch))
    assert back == batch
    assert back.spec == batch.spec
    assert back.titles() == batch.titles()
    assert back.record_indices() == batch.record_indices()


def _polars_frame(kind, mols):
    pl = pytest.importorskip("polars")
    batch = build(kind, mols)
    frame = pl.DataFrame(batch)
    assert frame.height == len(mols)
    assert frame["record_index"].to_list() == batch.record_indices()
    assert frame["title"].to_list() == batch.titles()
    return batch, frame


def test_polars_consumes_the_dense_batch_stream(mols):
    batch, frame = _polars_frame("dense", mols)
    assert frame.columns == ["record_index", "title", "fingerprint"]
    assert frame["fingerprint"].to_list() == batch.words.tolist()


@pytest.mark.parametrize("kind", ["sparse", "count", "count64"])
def test_polars_consumes_the_sparse_and_count_batch_streams(kind, mols):
    batch, frame = _polars_frame(kind, mols)
    offsets = batch.row_offsets.tolist()

    def rows(values: list[int]) -> list[list[int]]:
        return [values[offsets[row] : offsets[row + 1]] for row in range(len(batch))]

    assert frame["indices"].to_list() == rows(batch.indices.tolist())
    if kind == "sparse":
        assert frame.columns == ["record_index", "title", "indices"]
    else:
        assert frame.columns == ["record_index", "title", "indices", "counts"]
        assert frame["counts"].to_list() == rows(batch.counts.tolist())


@pytest.mark.parametrize("kind", KINDS)
def test_empty_batch_round_trips(kind, mols, tmp_path):
    batch = type(build(kind, mols))(build(kind, mols).spec)
    path = tmp_path / "empty.parquet"
    io.write_table(path, batch)
    back = type(batch).from_arrow(io.read_table(path))
    assert back == batch
    assert len(back) == 0
    assert pa.table(batch).num_rows == 0


def test_batch_outlives_the_python_object(mols):
    table = pa.table(build("dense", mols))
    gc.collect()
    assert table.num_rows == len(mols)
    assert table.column("title").to_pylist()[0] == "mol-0"


@pytest.mark.parametrize("kind", KINDS)
def test_mutating_after_export_does_not_change_the_export(kind, mols, aspirin):
    batch = build(kind, mols)
    table = pa.table(batch)
    before = table.to_pylist()

    generator = fingerprint.MorganGenerator(radius=2, num_bits=1024)
    if kind == "dense":
        batch.append(generator.fingerprint(aspirin))
    elif kind == "sparse":
        batch.append(fingerprint.morgan_sparse(aspirin, radius=2))
    elif kind == "count64":
        batch.append(fingerprint.topological_torsion_sparse_count(aspirin))
    else:
        batch.append(fingerprint.morgan_count(aspirin, radius=2, num_bits=1024))

    assert len(batch) == len(mols) + 1
    assert table.to_pylist() == before
    assert table.num_rows == len(mols)


def test_from_arrow_without_metadata_raises(mols):
    table = pa.table(build("dense", mols)).replace_schema_metadata(None)
    with pytest.raises(ValueError, match=r"missing vallis\.fingerprint_spec_json metadata"):
        fingerprint.Batch.from_arrow(table)


def test_from_arrow_rejects_another_batch_types_table(mols):
    with pytest.raises(ValueError):
        fingerprint.SparseBatch.from_arrow(pa.table(build("count", mols)))
    with pytest.raises(ValueError):
        fingerprint.Batch.from_arrow(pa.table(build("sparse", mols)))


@pytest.mark.parametrize(
    ("batch_type", "kind"),
    [(fingerprint.CountBatch, "count64"), (fingerprint.CountBatch64, "count")],
    ids=["count-from-count64", "count64-from-count"],
)
def test_from_arrow_rejects_count_indices_of_another_width(batch_type, kind, mols):
    # The spec suits both count batch types, so the column type has to tell them apart.
    with pytest.raises(ValueError, match="'indices' has Arrow format"):
        batch_type.from_arrow(build(kind, mols))


def test_from_arrow_rejects_a_table_with_nulls(mols):
    table = pa.table(build("dense", mols))
    titles = pa.array([None] * table.num_rows, type=pa.large_string())
    with pytest.raises(ValueError, match="title"):
        fingerprint.Batch.from_arrow(table.set_column(1, "title", titles))


def test_from_arrow_rejects_a_dictionary_encoded_column(mols):
    # With uint64 indices the column has the format of a plain uint64 column, so
    # only its dictionary says that the values are indices.
    table = pa.table(build("dense", mols))
    encoded = (
        table.column("record_index")
        .dictionary_encode()
        .cast(pa.dictionary(pa.uint64(), pa.uint64()))
    )
    with pytest.raises(ValueError, match="record_index"):
        fingerprint.Batch.from_arrow(table.set_column(0, "record_index", encoded))


def test_from_arrow_needs_an_arrow_stream():
    with pytest.raises(TypeError, match="__arrow_c_stream__"):
        fingerprint.Batch.from_arrow(object())


def test_requested_schema_with_the_same_fields_is_accepted(mols):
    batch = build("sparse", mols)
    table = pa.table(batch)
    capsule = batch.__arrow_c_stream__(table.schema.__arrow_c_schema__())
    assert pa.RecordBatchReader._import_from_c_capsule(capsule).read_all().equals(table)


@pytest.mark.parametrize("kind", KINDS)
def test_batches_compare_by_value(kind, mols):
    first = build(kind, mols)
    second = build(kind, mols)
    assert first == second
    assert not (first != second)
    shorter = build(kind, mols[:-1])
    assert first != shorter
    assert first != object()
    with pytest.raises(TypeError):
        hash(first)


@pytest.mark.parametrize("kind", KINDS)
def test_from_arrow_reads_sliced_and_chunked_tables(kind, mols):
    # Slicing a concatenation gives chunks whose arrays start at an offset, so
    # from_arrow has to honour the offsets of every array it reads.
    batch = build(kind, mols)
    table = pa.table(batch)
    sliced = pa.concat_tables([table, table]).slice(2, len(mols))
    assert sliced.column("title").num_chunks == 2

    back = type(batch).from_arrow(sliced)

    assert len(back) == len(mols)
    assert pa.table(back).to_pylist() == sliced.to_pylist()
