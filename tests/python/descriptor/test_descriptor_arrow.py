"""Arrow and Parquet round trips of descriptor batches.

These are oefp's pyarrow-based tests, rewritten from oefp's ``to_arrow``,
``from_arrow``, ``write_parquet`` and ``read_parquet`` to the batch export
(``__arrow_c_stream__``), :meth:`Batch.from_arrow` and the io table functions.
oefp stored row identifiers in ``oefp.row_ids_json`` metadata; the export
carries ``title`` and ``record_index`` columns instead.
"""

from __future__ import annotations

from typing import Any

import pytest

from vallis.chem import descriptor, io

pa = pytest.importorskip("pyarrow")


def test_batch_round_trips_through_pyarrow(tmp_path):
    schema = descriptor.Schema(
        [
            descriptor.Definition("MW", "float"),
            descriptor.Definition("nAtom", "int"),
        ]
    )
    batch = descriptor.Batch.from_descriptors([descriptor.Row(schema, {"MW": 46.069, "nAtom": 9})])

    table = pa.table(batch)
    restored = descriptor.Batch.from_arrow(table)
    assert restored.float_column("MW")[0] == 46.069

    path = tmp_path / "descriptors.parquet"
    io.write_table(path, batch)
    from_disk = descriptor.Batch.from_arrow(io.read_table(path))
    assert from_disk.int_column("nAtom")[0] == 9


def test_batch_arrow_preserves_nulls_types_and_titles(tmp_path):
    schema = descriptor.Schema(
        [
            descriptor.Definition("MW", "float"),
            descriptor.Definition("nAtom", "int"),
            descriptor.Definition("Lipinski", "bool"),
            descriptor.Definition("Source", "string"),
            descriptor.Definition("AllNull", "int"),
        ]
    )
    batch = descriptor.Batch.empty(schema)
    batch.append(
        descriptor.Row(
            schema,
            {
                "MW": 46.069,
                "nAtom": 9,
                "Lipinski": True,
                "Source": "mordred",
                "AllNull": None,
            },
        ),
        "ethanol",
        0,
    )
    batch.append(
        descriptor.Row(
            schema,
            {"MW": None, "nAtom": None, "Lipinski": None, "Source": None, "AllNull": None},
        ),
        "missing",
        1,
    )

    table = pa.table(batch)
    assert table.schema.field("MW").type == pa.float64()
    assert table.schema.field("nAtom").type == pa.int64()
    assert table.schema.field("Lipinski").type == pa.bool_()
    assert table.schema.field("Source").type == pa.large_string()
    assert table.schema.field("AllNull").type == pa.int64()

    restored = descriptor.Batch.from_arrow(table)
    assert restored.titles() == ["ethanol", "missing"]
    assert restored.int_column("nAtom").tolist() == [9, None]
    assert restored.bool_column("Lipinski").tolist() == [True, None]
    assert restored.string_column("Source") == ("mordred", None)
    assert restored.int_column("AllNull").tolist() == [None, None]

    path = tmp_path / "descriptors-with-nulls.parquet"
    io.write_table(path, batch)
    from_disk = descriptor.Batch.from_arrow(io.read_table(path))
    assert from_disk.titles() == ["ethanol", "missing"]
    assert from_disk.int_column("AllNull").tolist() == [None, None]


def test_empty_schema_batch_round_trips_through_arrow_and_parquet(tmp_path):
    # A zero-column batch with N>0 rows is a supported state (empty calculator).
    schema = descriptor.Schema([])
    batch = descriptor.Batch.empty(schema)
    for index, title in enumerate(("a", "b", "c")):
        batch.append(descriptor.Row(schema, {}), title, index)
    assert batch.size == 3

    restored = descriptor.Batch.from_arrow(pa.table(batch))
    assert len(restored.schema) == 0
    assert restored.size == 3
    assert restored.titles() == ["a", "b", "c"]
    assert list(restored) == [{}, {}, {}]

    path = tmp_path / "empty.parquet"
    io.write_table(path, batch)
    from_disk = descriptor.Batch.from_arrow(io.read_table(path))
    assert len(from_disk.schema) == 0
    assert from_disk.size == 3
    assert from_disk.titles() == ["a", "b", "c"]


def test_empty_calculator_batch_round_trips_through_arrow(panel_mols):
    calc = descriptor.Calculator([])
    batch = calc.calculate_batch(panel_mols)
    assert len(batch.schema) == 0
    assert batch.size == len(panel_mols)

    restored = descriptor.Batch.from_arrow(pa.table(batch))
    assert len(restored.schema) == 0
    assert restored.size == len(panel_mols)
    assert list(restored) == [{} for _ in panel_mols]


def _two_row_batch() -> Any:
    schema = descriptor.Schema(
        [
            descriptor.Definition("MW", "float"),
            descriptor.Definition("nAtom", "int"),
        ]
    )
    return descriptor.Batch.from_descriptors(
        [
            descriptor.Row(schema, {"MW": 46.069, "nAtom": 9}),
            descriptor.Row(schema, {"MW": 18.015, "nAtom": 3}),
        ]
    )


def test_canonical_id_round_trips_through_arrow():
    schema = descriptor.Schema(
        [
            descriptor.Definition(
                "MW", "float", canonical_id="quantity:exact_molecular_weight"
            )
        ]
    )
    batch = descriptor.Batch.from_descriptors([descriptor.Row(schema, {"MW": 46.069})])
    restored = descriptor.Batch.from_arrow(pa.table(batch))
    assert restored.schema.definitions[0].canonical_id == "quantity:exact_molecular_weight"


def test_from_arrow_rejects_empty_schema_metadata_with_physical_columns():
    # Take a non-empty batch's Arrow table (which has real descriptor columns)
    # and replace its schema metadata with an empty schema. from_arrow must
    # reject this tampered metadata instead of silently reading {} rows (data
    # loss): the schema no longer matches its recorded schema id.
    table = pa.table(_two_row_batch())
    metadata = dict(table.schema.metadata or {})
    metadata[b"vallis.descriptor_schema_json"] = b"[]"
    tampered = table.replace_schema_metadata(metadata)

    with pytest.raises(ValueError, match="schema_id"):
        descriptor.Batch.from_arrow(tampered)
