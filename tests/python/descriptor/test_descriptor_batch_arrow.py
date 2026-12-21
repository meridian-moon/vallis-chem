"""Descriptor batches export to Arrow without copying and come back through from_arrow.

A descriptor, atom or bond batch is an Arrow C stream producer
(``__arrow_c_stream__``). A descriptor batch's columns are ``record_index``,
``title`` and one column per definition; an atom or bond batch has one row per
molecule, with list columns that share the batch's segment offsets. Values and
offsets point into the batch's copy-on-write storage, which the export holds.
"""

from __future__ import annotations

import gc
import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from vallis.chem import descriptor, io

pa = pytest.importorskip("pyarrow")

DATA = Path(__file__).resolve().parents[2] / "data" / "descriptor"
OEFP_ERA_FILE = DATA / "oefp-0.3-descriptors.arrow"


def _address(view: Any) -> int:
    return int(view.__array_interface__["data"][0])


def buffer_address(table: Any, column: str, *, values: bool = False, index: int = 1) -> int:
    """Return the address of one buffer of a column of a single-chunk table.

    :param values: Read the buffer of a list column's child array.
    :param index: The buffer's position (0 is the validity bitmap).
    """
    chunks = table.column(column).chunks
    assert len(chunks) == 1
    array = chunks[0]
    if values and pa.types.is_large_list(array.type):
        array = array.values
    buffer = array.buffers()[index]
    assert buffer is not None
    return int(buffer.address)


def _scalar_schema() -> Any:
    return descriptor.Schema(
        [
            descriptor.Definition("MW", "float", units="Da"),
            descriptor.Definition("nAtom", "int"),
            descriptor.Definition("Lipinski", "bool"),
            descriptor.Definition("Source", "string"),
            descriptor.Definition("AllNull", "int"),
        ]
    )


def _scalar_batch() -> Any:
    batch = descriptor.Batch.empty(_scalar_schema())
    rows = [
        {"MW": 46.069, "nAtom": 9, "Lipinski": True, "Source": "mordred"},
        {"MW": None, "nAtom": None, "Lipinski": None, "Source": None},
        {"MW": 78.114, "nAtom": 12, "Lipinski": False, "Source": "rdkit"},
    ]
    for index, values in enumerate(rows):
        batch.append(descriptor.Row(_scalar_schema(), values), f"mol-{index}", 10 * index)
    return batch


@pytest.fixture
def mordred_batch(panel_mols):
    return descriptor.Calculator([descriptor.MordredSource()]).calculate_batch(panel_mols)


@pytest.fixture
def empty_sdf(tmp_path):
    path = tmp_path / "empty.sdf"
    path.write_text("")
    return path


def build_from_reader(kind: str, source: Any) -> Any:
    if kind == "descriptor":
        return descriptor.Calculator([descriptor.PropertySource()]).calculate_batch(source)
    if kind == "atom":
        return descriptor.kallisto_atom_batch(source)
    return descriptor.kallisto_bond_batch(source)


def _empty_molecule(title: str) -> Any:
    from openeye import oechem

    mol = oechem.OEGraphMol()
    mol.SetTitle(title)
    return mol


@pytest.fixture
def batches(panel_mols, kallisto_molecules):
    """One batch of every kind the descriptor package builds."""
    return {
        "mordred": descriptor.Calculator([descriptor.MordredSource()]).calculate_batch(
            panel_mols
        ),
        "rdkit": descriptor.Calculator([descriptor.RDKitSource()]).calculate_batch(panel_mols),
        "property": descriptor.Calculator([descriptor.PropertySource()]).calculate_batch(
            panel_mols
        ),
        "scalar": _scalar_batch(),
        "atom": descriptor.kallisto_atom_batch(kallisto_molecules),
        "bond": descriptor.kallisto_bond_batch(kallisto_molecules),
    }


# ============================================================================
# The brief's tests
# ============================================================================


def test_descriptor_values_export_without_copy(mordred_batch):
    table = pa.table(mordred_batch)
    assert buffer_address(table, "MW", values=True) == _address(mordred_batch.column("MW"))


def test_atom_export_does_not_copy(kallisto_molecules):
    batch = descriptor.kallisto_atom_batch(kallisto_molecules)
    table = pa.table(batch)
    segment = batch[0]
    # The segment offsets are one contiguous uint64 array starting at 0, so
    # every list column uses them as its Arrow offsets.
    offsets = table.column("atom_index").chunks[0].offsets
    assert offsets[0].as_py() == 0
    assert offsets.to_pylist()[-1] == batch.atom_count
    for name in ("atom_index", *batch.column_names):
        assert buffer_address(table, name) == buffer_address(table, "atom_index"), name
    assert buffer_address(table, "atom_index", values=True) == _address(segment["atom_indices"])
    for name in batch.column_names:
        assert buffer_address(table, name, values=True) == _address(segment[name]), name


@pytest.mark.parametrize("kind", ["descriptor", "atom", "bond"])
@pytest.mark.parametrize("suffix", [".parquet", ".arrow"])
def test_empty_batch_round_trips_with_its_schema(kind, suffix, tmp_path, empty_sdf):
    batch = build_from_reader(kind, io.read(empty_sdf))
    assert batch.size == 0
    io.write_table(tmp_path / f"e{suffix}", batch)
    back = type(batch).from_arrow(io.read_table(tmp_path / f"e{suffix}"))
    assert back.size == 0
    assert back.schema == batch.schema
    assert back == batch


def test_atom_batch_with_empty_molecule_round_trips(tmp_path, kallisto_molecules):
    ethane, methanol, _ = kallisto_molecules
    batch = descriptor.kallisto_atom_batch([ethane, _empty_molecule("empty"), methanol])
    io.write_table(tmp_path / "a.parquet", batch)
    back = descriptor.AtomBatch.from_arrow(io.read_table(tmp_path / "a.parquet"))
    assert back == batch
    assert back.titles()[1] == "empty"
    assert back[1]["atom_indices"].size == 0


def test_oefp_era_file_reads_as_plain_table_only():
    table = pa.table(io.read_table(OEFP_ERA_FILE))
    assert table.num_rows > 0
    assert b"oefp.python_descriptor_schema" in table.schema.metadata
    with pytest.raises(ValueError, match=r"missing vallis\.descriptor_schema_json"):
        descriptor.Batch.from_arrow(io.read_table(OEFP_ERA_FILE))


@pytest.mark.parametrize("suffix", [".parquet", ".arrow"])
def test_every_descriptor_batch_round_trips(suffix, tmp_path, batches):
    for name, batch in batches.items():
        path = tmp_path / f"{name}{suffix}"
        io.write_table(path, batch)
        back = type(batch).from_arrow(io.read_table(path))
        assert back == batch, name
        assert back.schema == batch.schema, name
        assert back.titles() == batch.titles(), name
        assert list(back.record_indices()) == list(batch.record_indices()), name


# ============================================================================
# Layout, sharing and snapshots
# ============================================================================


def test_export_layout_and_metadata():
    batch = _scalar_batch()
    table = pa.table(batch)
    assert table.schema.names == ["record_index", "title", "MW", "nAtom", "Lipinski", "Source",
                                  "AllNull"]
    assert table.schema.field("record_index").type == pa.uint64()
    assert table.schema.field("title").type == pa.large_string()
    assert table.schema.field("MW").type == pa.float64()
    assert table.schema.field("nAtom").type == pa.int64()
    assert table.schema.field("Lipinski").type == pa.bool_()
    assert table.schema.field("Source").type == pa.large_string()
    assert not table.schema.field("record_index").nullable
    assert table.schema.field("MW").nullable
    assert table.column("nAtom").to_pylist() == [9, None, 12]
    assert table.column("AllNull").to_pylist() == [None, None, None]
    assert table.column("title").to_pylist() == ["mol-0", "mol-1", "mol-2"]
    assert table.column("record_index").to_pylist() == [0, 10, 20]

    metadata = table.schema.metadata
    assert metadata[b"vallis.format_version"] == b"1"
    assert metadata[b"vallis.schema_id"].decode() == batch.schema.schema_id
    definitions = json.loads(metadata[b"vallis.descriptor_schema_json"])
    assert [d["name"] for d in definitions] == list(batch.schema.names)
    assert definitions[0]["units"] == "Da"


def test_polars_consumes_the_batch_stream_directly():
    pl = pytest.importorskip("polars")
    frame = pl.DataFrame(_scalar_batch())
    assert frame.columns == ["record_index", "title", "MW", "nAtom", "Lipinski", "Source",
                             "AllNull"]
    assert frame.dtypes[:6] == [pl.UInt64, pl.String, pl.Float64, pl.Int64, pl.Boolean,
                                pl.String]
    assert frame["record_index"].to_list() == [0, 10, 20]
    assert frame["title"].to_list() == ["mol-0", "mol-1", "mol-2"]
    assert frame["MW"].to_list() == [46.069, None, 78.114]
    assert frame["nAtom"].to_list() == [9, None, 12]
    assert frame["Lipinski"].to_list() == [True, None, False]
    assert frame["Source"].to_list() == ["mordred", None, "rdkit"]
    assert frame["AllNull"].to_list() == [None, None, None]


def test_atom_and_bond_layouts(kallisto_molecules):
    atoms = pa.table(descriptor.kallisto_atom_batch(kallisto_molecules))
    assert atoms.schema.names[:3] == ["record_index", "title", "atom_index"]
    assert pa.types.is_large_list(atoms.schema.field("atom_index").type)
    assert atoms.schema.field("atom_index").type.value_type == pa.uint32()
    assert atoms.schema.field("cn_erf").type.value_type == pa.float64()
    assert atoms.column("title").to_pylist() == ["ethane", "methanol", "toluene"]

    bonds = pa.table(descriptor.kallisto_bond_batch(kallisto_molecules))
    assert bonds.schema.names[:4] == ["record_index", "title", "begin", "end"]
    for name in ("begin", "end"):
        assert pa.types.is_large_list(bonds.schema.field(name).type), name
        assert bonds.schema.field(name).type.value_type == pa.uint32(), name


def test_export_outlives_the_batch_and_ignores_later_appends():
    batch = _scalar_batch()
    table = pa.table(batch)
    expected = table.to_pylist()
    batch.append(descriptor.Row(_scalar_schema(), {"MW": 1.0}), "late", 99)
    del batch
    gc.collect()
    assert table.to_pylist() == expected
    assert table.num_rows == 3


def test_round_trip_keeps_values_nulls_titles_and_indices():
    batch = _scalar_batch()
    back = descriptor.Batch.from_arrow(pa.table(batch))
    assert back == batch
    assert back.int_column("nAtom").tolist() == [9, None, 12]
    assert back.bool_column("Lipinski").tolist() == [True, None, False]
    assert back.string_column("Source") == ("mordred", None, "rdkit")
    assert back.int_column("AllNull").tolist() == [None, None, None]
    assert back.titles() == ["mol-0", "mol-1", "mol-2"]
    assert list(back.record_indices()) == [0, 10, 20]


def test_row_ids_are_not_exported():
    batch = descriptor.Batch(schema=_scalar_schema(), rows=[{"MW": 1.0}], row_ids=["ethanol"])
    back = descriptor.Batch.from_arrow(pa.table(batch))
    assert back.row_ids == ("",)
    assert back.float_column("MW").tolist() == [1.0]


def test_from_arrow_reads_several_record_batches():
    batch = _scalar_batch()
    table = pa.table(batch)
    combined = pa.concat_tables([table.slice(0, 1), table.slice(1)])
    assert combined.column("MW").num_chunks == 2
    assert descriptor.Batch.from_arrow(combined) == batch


def test_from_arrow_reads_columns_by_name():
    batch = _scalar_batch()
    table = pa.table(batch)
    reordered = table.select(list(reversed(table.schema.names)))
    extra = reordered.append_column("note", pa.array(["x", "y", "z"]))
    assert descriptor.Batch.from_arrow(extra) == batch


def test_equality_of_segment_batches(kallisto_molecules):
    atoms = descriptor.kallisto_atom_batch(kallisto_molecules)
    assert atoms == descriptor.kallisto_atom_batch(kallisto_molecules)
    assert atoms != descriptor.kallisto_atom_batch(kallisto_molecules[:2])
    assert atoms != "atoms"
    with pytest.raises(TypeError):
        hash(atoms)


# ============================================================================
# Hostile input
# ============================================================================


def _with_metadata(table: Any, **changes: str | None) -> Any:
    metadata = dict(table.schema.metadata)
    for key, value in changes.items():
        name = ("vallis." + key).encode()
        if value is None:
            metadata.pop(name, None)
        else:
            metadata[name] = value.encode()
    return table.replace_schema_metadata(metadata)


def test_from_arrow_rejects_a_table_without_vallis_metadata():
    table = pa.table(_scalar_batch()).replace_schema_metadata({})
    with pytest.raises(ValueError, match=r"missing vallis\.descriptor_schema_json metadata"):
        descriptor.Batch.from_arrow(table)
    with pytest.raises(ValueError, match=r"missing vallis\.descriptor_schema_json metadata"):
        descriptor.AtomBatch.from_arrow(table)


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"format_version": None}, "missing vallis.format_version metadata"),
        ({"format_version": "2"}, "unsupported vallis.format_version '2'"),
        ({"schema_id": None}, "missing vallis.schema_id metadata"),
        ({"schema_id": "bogus"}, "vallis.schema_id"),
        ({"descriptor_schema_json": "not json"}, "vallis.descriptor_schema_json"),
    ],
)
def test_from_arrow_rejects_bad_metadata(changes, message):
    table = _with_metadata(pa.table(_scalar_batch()), **changes)
    with pytest.raises(ValueError, match=message):
        descriptor.Batch.from_arrow(table)


def test_from_arrow_rejects_a_dictionary_encoded_column():
    table = pa.table(_scalar_batch())
    index = table.schema.get_field_index("Source")
    field = table.schema.field(index)
    encoded = table.set_column(
        index, field.name, table.column(index).cast(pa.large_string()).dictionary_encode()
    ).replace_schema_metadata(table.schema.metadata)
    with pytest.raises(ValueError, match="dictionary"):
        descriptor.Batch.from_arrow(encoded)


@pytest.mark.parametrize(
    ("column", "arrow_type"),
    [
        ("MW", pa.float32()),
        ("nAtom", pa.int32()),
        ("Source", pa.string()),
        ("record_index", pa.int64()),
        ("title", pa.string()),
    ],
)
def test_from_arrow_rejects_a_mistyped_column(column, arrow_type):
    table = pa.table(_scalar_batch())
    index = table.schema.get_field_index(column)
    mistyped = table.set_column(
        index, pa.field(column, arrow_type), table.column(index).cast(arrow_type)
    ).replace_schema_metadata(table.schema.metadata)
    with pytest.raises(ValueError, match=f"'{column}' has Arrow format"):
        descriptor.Batch.from_arrow(mistyped)


def test_from_arrow_rejects_a_missing_column():
    table = pa.table(_scalar_batch())
    dropped = table.drop_columns(["nAtom"]).replace_schema_metadata(table.schema.metadata)
    with pytest.raises(ValueError, match="no 'nAtom' column"):
        descriptor.Batch.from_arrow(dropped)


def _drop_field(schema: Any, name: str) -> Any:
    return schema.remove(schema.get_field_index(name))


def _retype_field(schema: Any, name: str, arrow_type: Any) -> Any:
    return schema.set(schema.get_field_index(name), pa.field(name, arrow_type))


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda schema: _drop_field(schema, "nAtom"), "no 'nAtom' column"),
        (lambda schema: schema.append(pa.field("MW", pa.float64())), "'MW' appears more than once"),
        (lambda schema: _retype_field(schema, "MW", pa.float32()), "'MW' has Arrow format"),
        (
            lambda schema: _retype_field(
                schema, "Source", pa.dictionary(pa.int32(), pa.large_string())
            ),
            "dictionary",
        ),
    ],
)
def test_from_arrow_checks_the_columns_of_a_table_without_record_batches(change, message):
    schema = pa.table(_scalar_batch()).schema
    table = pa.Table.from_batches([], schema=change(schema).with_metadata(schema.metadata))
    assert table.to_batches() == []
    with pytest.raises(ValueError, match=message):
        descriptor.Batch.from_arrow(table)


def test_a_table_without_record_batches_reads_as_an_empty_batch():
    schema = pa.table(_scalar_batch()).schema
    back = descriptor.Batch.from_arrow(pa.Table.from_batches([], schema=schema))
    assert back.size == 0
    assert back.schema == _scalar_batch().schema


def test_from_arrow_rejects_a_descriptor_named_like_the_title_column():
    # Before the check, the descriptor resolved to the identity column and came back
    # holding each row's title.
    placeholder = descriptor.Batch.empty(descriptor.Schema([descriptor.Definition("p", "string")]))
    metadata = pa.table(placeholder).schema.metadata
    definitions = json.loads(metadata[b"vallis.descriptor_schema_json"])
    definitions[0]["name"] = "title"
    titled = descriptor.Schema([descriptor.Definition("title", "string")])
    metadata[b"vallis.descriptor_schema_json"] = json.dumps(definitions).encode()
    metadata[b"vallis.schema_id"] = titled.schema_id.encode()
    table = pa.table(
        {
            "record_index": pa.array([0], pa.uint64()),
            "title": pa.array(["identity"], pa.large_string()),
        }
    ).replace_schema_metadata(metadata)
    with pytest.raises(ValueError, match="'title' is required twice"):
        descriptor.Batch.from_arrow(table)


def test_from_arrow_rejects_an_object_without_an_arrow_stream():
    with pytest.raises(TypeError, match="__arrow_c_stream__"):
        descriptor.Batch.from_arrow([1, 2, 3])


def test_a_legacy_batch_cannot_be_exported():
    batch = descriptor.Batch.from_descriptors([descriptor.Row.from_strings(["a", "b"])])
    with pytest.raises(ValueError, match="counted-key"):
        pa.table(batch)


def test_a_consumed_stream_cannot_be_read_twice():
    stream = pa.table(_scalar_batch())
    capsule = stream.__arrow_c_stream__()

    class Once:
        def __arrow_c_stream__(self, requested_schema: Any = None) -> Any:
            return capsule

    descriptor.Batch.from_arrow(Once())
    with pytest.raises(ValueError, match="already consumed"):
        descriptor.Batch.from_arrow(Once())


def test_float_column_view_matches_the_exported_values():
    batch = _scalar_batch()
    table = pa.table(batch)
    exported = np.frombuffer(
        table.column("MW").chunks[0].buffers()[1], dtype=np.float64, count=len(batch)
    )
    np.testing.assert_array_equal(exported[[0, 2]], batch.column("MW")[[0, 2]])
