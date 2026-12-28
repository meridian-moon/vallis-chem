"""Tests for the result classes' Python methods.

oemmpa built its result wrappers over stand-in objects; these build the real
classes, which Python can construct.
"""

import sys
import types

import pytest

from vallis.chem import mmpa


def _pair(source_id="tol", target_id="phenol"):
    pair = mmpa.MatchedPair(
        1,
        2,
        source_id,
        target_id,
        "Cc1ccccc1",
        "Oc1ccccc1",
        "c1ccccc1[*:1]",
        "C[*:1]",
        "O[*:1]",
        1,
        0,
        0,
    )
    pair.set_property("pIC50", 6.0, 7.0)
    return pair


def _transform():
    transform = mmpa.Transform("C[*:1]>>O[*:1]")
    transform.add_pair(_pair())
    transform.add_pair(_pair("cresol", "hydroxyphenol"))
    return transform


def _product():
    return mmpa.GeneratedProduct("c1ccc(cc1)O", "C[*:1]>>O[*:1]", 2)


def test_pair_to_dict_includes_expected_keys():
    result = _pair()

    assert result.get_source_external_id() == "tol"
    assert result.get_target_external_id() == "phenol"
    assert result.get_constant_smiles() == "c1ccccc1[*:1]"
    assert result.get_source_variable_smiles() == "C[*:1]"
    assert result.get_target_variable_smiles() == "O[*:1]"
    assert result.get_transform_smiles() == "C[*:1]>>O[*:1]"
    assert result.property_delta("pIC50") == 1.0
    assert result.to_dict() == {
        "source_id": "tol",
        "target_id": "phenol",
        "constant": "c1ccccc1[*:1]",
        "source_variable": "C[*:1]",
        "target_variable": "O[*:1]",
        "transform": "C[*:1]>>O[*:1]",
        "cut_count": 1,
        "heavy_atom_delta": 0,
        "heavy_bond_delta": 0,
        "environment_smirks": [],
    }


def test_pair_result_falls_back_to_internal_ids_when_external_ids_are_blank():
    result = _pair("", "")

    assert result.get_source_molecule_id() == 1
    assert result.get_target_molecule_id() == 2
    assert result.to_dict()["source_id"] == 1
    assert result.to_dict()["target_id"] == 2


def test_pair_collection_to_dicts():
    collection = mmpa.MatchedPairList([_pair()])

    assert collection.to_dicts() == [collection[0].to_dict()]


def test_pair_collection_to_dataframe_imports_pandas_lazily(monkeypatch):
    # pandas reads the collection's Arrow stream through pyarrow, so the
    # stand-in is pyarrow's table() and the frame is its to_pandas().
    calls = []
    fake_pyarrow = types.SimpleNamespace(
        table=lambda source: (
            calls.append(source)
            or types.SimpleNamespace(to_pandas=lambda: ("pandas-frame", source))
        )
    )
    monkeypatch.setitem(sys.modules, "pyarrow", fake_pyarrow)
    collection = mmpa.MatchedPairList([_pair()])

    assert collection.to_dataframe() == ("pandas-frame", collection)
    assert calls == [collection]


def test_pair_collection_to_dataframe_imports_polars_lazily(monkeypatch):
    calls = []
    fake_polars = types.SimpleNamespace(
        DataFrame=lambda source: calls.append(source) or ("polars-frame", source)
    )
    monkeypatch.setitem(sys.modules, "polars", fake_polars)
    collection = mmpa.MatchedPairList([_pair()])

    assert collection.to_dataframe(library="polars") == ("polars-frame", collection)
    assert calls == [collection]


def test_pair_collection_to_dataframe_can_return_molecule_columns():
    oepandas = pytest.importorskip("oepandas")
    from openeye import oechem  # type: ignore[import-untyped]

    collection = mmpa.MatchedPairList([_pair()])

    frame = collection.to_dataframe(molecules=True)

    assert isinstance(frame["constant"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame["source_variable"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame["target_variable"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame["transform"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame.loc[0, "source_variable"], oechem.OEMolBase)
    assert not isinstance(frame.loc[0, "source_variable"], str)
    assert isinstance(frame.loc[0, "transform"], oechem.OEMolBase)
    assert not isinstance(frame.loc[0, "transform"], str)


def test_transform_collection_to_dicts():
    collection = mmpa.TransformList([_transform()])

    assert collection[0].get_transform_smiles() == "C[*:1]>>O[*:1]"
    assert collection[0].get_evidence_count() == 2
    assert collection.to_dicts() == [
        {
            "transform": "C[*:1]>>O[*:1]",
            "evidence_count": 2,
        }
    ]


def test_transform_collection_to_dataframe_can_return_query_molecule_column():
    oepandas = pytest.importorskip("oepandas")
    from openeye import oechem  # type: ignore[import-untyped]

    collection = mmpa.TransformList([_transform()])

    frame = collection.to_dataframe(molecules=True)

    assert isinstance(frame["transform"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame.loc[0, "transform"], oechem.OEMolBase)
    assert not isinstance(frame.loc[0, "transform"], str)


def test_generated_product_collection_to_dataframe_can_return_molecule_columns():
    oepandas = pytest.importorskip("oepandas")
    from openeye import oechem  # type: ignore[import-untyped]

    collection = mmpa.GeneratedProductList([_product()])

    frame = collection.to_dataframe(molecules=True)

    assert isinstance(frame["smiles"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame["transform"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame.loc[0, "smiles"], oechem.OEMolBase)
    assert isinstance(frame.loc[0, "transform"], oechem.OEMolBase)


# Added for the vallis-chem port.


def test_generated_product_known_ids_unset_is_empty_tuple_and_absent_from_dict():
    product = _product()

    assert product.get_known_product_ids() == ()
    assert not product.is_known_product()
    assert product.to_dict() == {
        "smiles": "c1ccc(cc1)O",
        "transform": "C[*:1]>>O[*:1]",
        "evidence_count": 2,
    }
    assert product.predicted_delta() is None


def test_generated_product_known_ids_set_reach_to_dict():
    found = mmpa.GeneratedProduct("c1ccc(cc1)O", "C[*:1]>>O[*:1]", 2, None, ["phenol"])
    looked_up = mmpa.GeneratedProduct("c1ccc(cc1)O", "C[*:1]>>O[*:1]", 2, None, [])

    assert found.get_known_product_ids() == ("phenol",)
    assert found.to_dict()["is_known_product"] is True
    assert found.to_dict()["known_product_ids"] == ["phenol"]
    # An empty lookup is not the same as no lookup.
    assert looked_up.get_known_product_ids() == ()
    assert looked_up.to_dict()["is_known_product"] is False
    assert looked_up.to_dict()["known_product_ids"] == []


def test_generated_product_list_to_dicts_matches_each_to_dict():
    collection = mmpa.GeneratedProductList([_product(), _product()])

    assert collection.to_dicts() == [product.to_dict() for product in collection]
    assert repr(collection) == "GeneratedProductList(2 rows)"
