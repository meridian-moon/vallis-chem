"""The C++ descriptor schemas carry every field oefp read from its reference JSON.

oefp built ``mordred_schema()``, ``rdkit_schema()`` and the kallisto schemas in
Python from ``mordred_references.json``, ``rdkit_references.json`` and
``kallisto_references.json``, which it shipped inside the package. vallis-chem
builds every schema in C++, so these tests compare the C++ schemas with the
reference files field by field. While they pass, the package ships none of the
JSON files; the files live under ``tests/data/descriptor/`` as test fixtures.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from vallis.chem import descriptor

DATA = Path(__file__).resolve().parents[2] / "data" / "descriptor"

# The value-kind strings oefp's fixtures use, as api.py maps them at df00397.
_VALUE_KIND_NAMES = {
    descriptor.ValueKind_BOOL: "bool",
    descriptor.ValueKind_INT: "int",
    descriptor.ValueKind_FLOAT: "float",
    descriptor.ValueKind_STRING: "string",
}


def value_kind_name(value_kind: int) -> str:
    """Return the fixture string for a ``descriptor.ValueKind_*`` constant."""
    return _VALUE_KIND_NAMES[value_kind]


FIXTURE_FIELDS = ("group", "source_name", "source_type", "source_version", "parameters",
                  "units", "description", "prerequisites", "canonical_id")


@pytest.mark.parametrize("name,schema_fn", [("mordred", descriptor.mordred_schema),
                                            ("rdkit", descriptor.rdkit_schema)])
def test_cpp_schema_matches_the_reference_definitions(name, schema_fn):
    reference = json.loads((DATA / f"{name}_references.json").read_text())
    schema = schema_fn()
    assert schema.size() == len(reference["definitions"])
    for entry in reference["definitions"]:
        native = schema.definition(schema.index_of(entry["name"]))
        assert value_kind_name(native.value_kind) == entry["value_kind"]
        for field in FIXTURE_FIELDS:   # api.py's defaults when a key is absent: "" and 0
            expected = entry.get(field, 0 if field == "prerequisites" else "")
            assert getattr(native, field) == expected, (entry["name"], field)


# Ids of the ``vallis-descriptor-schema-v1`` serialization. The generators'
# ``_schema_id`` writes them into the reference files, so the C++ id and the
# file must agree.
@pytest.mark.parametrize("name,schema_fn,expected",
                         [("mordred", descriptor.mordred_schema, "14fa7b6777724488"),
                          ("rdkit", descriptor.rdkit_schema, "5d5409367cc23f62")])
def test_cpp_schema_id_matches_the_reference_file(name, schema_fn, expected):
    reference = json.loads((DATA / f"{name}_references.json").read_text())
    assert schema_fn().schema_id == expected
    assert reference["schema_id"] == expected


@pytest.mark.parametrize("key,schema_fn", [("atom_schema", descriptor.kallisto_atom_schema),
                                           ("bond_schema", descriptor.kallisto_bond_schema)])
def test_cpp_kallisto_schema_matches_the_reference(key, schema_fn):
    entries = json.loads((DATA / "kallisto_references.json").read_text())[key]
    metadata = {item["name"]: item for item in entries}
    schema = schema_fn()
    # same columns in the same order: 8 atom and 3 bond columns at df00397
    assert [schema.definition(i).name for i in range(schema.size())] == \
           [item["name"] for item in entries]
    for index in range(schema.size()):
        native = schema.definition(index)
        assert native.description == metadata[native.name].get("description", "")
        assert native.units == metadata[native.name].get("units", "")
        # the values oefp's api.py hard-codes for every kallisto column at df00397
        # (api.py:4278-4319, 4459-4500)
        assert value_kind_name(native.value_kind) == "float"
        assert (native.group, native.source_name, native.source_type, native.source_version) == \
               ("kallisto", "kallisto", "geometric", "kallisto-1.0.10")
        assert native.prerequisites == descriptor.PREREQUISITE_COORDINATES_3D
