from vallis.chem import descriptor


def test_schema_lookup_and_group_selection():
    schema = descriptor.Schema(
        [
            descriptor.Definition("MW", "float", group="mordred:constitutional"),
            descriptor.Definition("nAtom", "int", group="mordred:atom_count"),
        ]
    )

    assert schema.index("MW") == 0
    assert schema.group("mordred:constitutional") == (0,)
    assert schema.names == ("MW", "nAtom")


def test_schema_equality_includes_definition_metadata():
    base = descriptor.Schema(
        [descriptor.Definition("MW", "float", group="mordred:constitutional")]
    )
    same = descriptor.Schema(
        [descriptor.Definition("MW", "float", group="mordred:constitutional")]
    )
    different_group = descriptor.Schema(
        [descriptor.Definition("MW", "float", group="mordred:atom_count")]
    )
    different_type = descriptor.Schema(
        [descriptor.Definition("MW", "int", group="mordred:constitutional")]
    )

    assert base == same
    assert base.schema_id == same.schema_id
    assert base != different_group
    assert base.schema_id != different_group.schema_id
    assert base != different_type


def test_canonical_id_changes_schema_id_and_round_trips():
    from vallis.chem.descriptor import Definition, Schema

    plain = Schema([Definition("MW", "float", group="g")])
    tagged = Schema(
        [Definition("MW", "float", group="g", canonical_id="quantity:exact_molecular_weight")]
    )
    assert plain.schema_id != tagged.schema_id
    assert tagged.definitions[0].canonical_id == "quantity:exact_molecular_weight"
