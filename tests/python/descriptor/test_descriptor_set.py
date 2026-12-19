import pytest

from vallis.chem import descriptor


def test_row_typed_access_and_subset():
    schema = descriptor.Schema(
        [
            descriptor.Definition("MW", "float", group="mordred:constitutional"),
            descriptor.Definition("nAtom", "int", group="mordred:atom_count"),
            descriptor.Definition("Lipinski", "bool", group="mordred:filter"),
        ]
    )
    row = descriptor.Row(schema, {"MW": 46.069, "nAtom": 9, "Lipinski": True})

    assert row["MW"] == 46.069
    assert row["nAtom"] == 9
    assert row["Lipinski"] is True
    subset = row.subset(["nAtom", "MW"])
    assert subset.schema.names == ("nAtom", "MW")


def test_row_preserves_missing_values():
    schema = descriptor.Schema(
        [
            descriptor.Definition("MW", "float"),
            descriptor.Definition("nAtom", "int"),
            descriptor.Definition("Lipinski", "bool"),
            descriptor.Definition("Source", "string"),
        ]
    )
    row = descriptor.Row(
        schema,
        {"MW": None, "nAtom": None, "Lipinski": None, "Source": None},
    )

    assert row["MW"] is None
    assert row["nAtom"] is None
    assert row["Lipinski"] is None
    assert row["Source"] is None


def test_prerequisite_bitmap_helpers():
    required = descriptor.PREREQUISITE_GRAPH | descriptor.PREREQUISITE_COORDINATES_3D

    assert descriptor.prerequisites_satisfied(required, required)
    assert not descriptor.prerequisites_satisfied(
        required,
        descriptor.PREREQUISITE_GRAPH,
    )
    assert (
        descriptor.missing_prerequisites(
            required,
            descriptor.PREREQUISITE_GRAPH,
        )
        == descriptor.PREREQUISITE_COORDINATES_3D
    )
    with pytest.raises(ValueError, match="uint32"):
        descriptor.Definition("bad", "float", prerequisites=-1)
    with pytest.raises(ValueError, match="uint32"):
        descriptor.prerequisites_satisfied(2**32, 0)


def test_row_rejects_bool_coercion_and_bool_int_overlap():
    bool_schema = descriptor.Schema([descriptor.Definition("Flag", "bool")])
    int_schema = descriptor.Schema([descriptor.Definition("Count", "int")])

    with pytest.raises(TypeError, match="must be a bool"):
        descriptor.Row(bool_schema, {"Flag": "False"})
    with pytest.raises(TypeError, match="must be an integer"):
        descriptor.Row(int_schema, {"Count": True})


def test_row_legacy_named_access_raises_clear_type_error():
    row = descriptor.Row.from_strings(["alpha"])

    with pytest.raises(TypeError, match="Legacy descriptor sets"):
        _ = row["alpha"]
