"""Tests for the Python query-layer API."""

import pytest

from vallis.chem import mmpa


def _potency_frame():
    return {
        "smiles": [
            "Cc1ccccc1",
            "Oc1ccccc1",
            "Cc1ccccn1",
            "Oc1ccccn1",
            "Nc1ccccc1",
        ],
        "id": [
            "toluene",
            "phenol",
            "methyl_pyridine",
            "hydroxy_pyridine",
            "aniline",
        ],
        "pIC50": [6.0, 7.0, 5.0, 8.0, 6.5],
    }


def _ic50_frame():
    return {
        "smiles": [
            "Cc1ccccc1",
            "Oc1ccccc1",
            "Cc1ccccn1",
            "Oc1ccccn1",
        ],
        "id": [
            "toluene",
            "phenol",
            "methyl_pyridine",
            "hydroxy_pyridine",
        ],
        "IC50": [10.0, 5.0, 12.0, 4.0],
    }


def _oe_mol(smiles):
    from openeye import oechem  # type: ignore[import-untyped]

    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, smiles)
    return mol


def _potency_molecule_frame():
    import pandas as pd

    frame = _potency_frame()
    return pd.DataFrame(
        {
            "mol": [_oe_mol(smiles) for smiles in frame["smiles"]],
            "id": frame["id"],
            "pIC50": frame["pIC50"],
        }
    )


def _potency_analysis():
    return mmpa.analyze_dataframe(_potency_frame(), smiles="smiles", id="id", properties=["pIC50"])


def _pair_between(pairs, source_id, target_id):
    for pair in pairs:
        ids = (pair.get_source_external_id(), pair.get_target_external_id())
        if ids == (source_id, target_id):
            return pair
    raise AssertionError(f"missing pair {source_id!r} -> {target_id!r}")


def test_empty_query_is_empty():
    query = mmpa.Analyzer().analyze().query_pairs().improves("p")

    assert len(query) == 0
    assert query.to_dicts() == []
    assert list(query) == []


def test_pair_query_is_a_sequence_with_delta_columns():
    query = _potency_analysis().query_pairs().improves("pIC50")
    pairs = list(query)

    assert len(query) == len(pairs) == 6
    assert [pair.to_dict() for pair in query[1:3]] == [pair.to_dict() for pair in pairs[1:3]]
    assert query[-1].to_dict() == pairs[-1].to_dict()
    with pytest.raises(IndexError):
        query[len(query)]
    rows = query.to_dicts()
    assert rows[0] == {**pairs[0].to_dict(), "pIC50_delta": pytest.approx(1.0)}
    assert all(row["pIC50_delta"] > 0 for row in rows)
    assert repr(query) == "PairQuery(6 rows)"


def test_transform_query_is_a_sequence_and_keeps_oemmpa_top():
    query = _potency_analysis().query_transforms().with_statistics("pIC50")

    assert len(query) == 8
    assert query.to_dicts()[0] == {
        "transform": "[*:1]C>>[*:1]N",
        "evidence_count": 1,
        "property": "pIC50",
        "predicted_delta": pytest.approx(0.5),
        "count": 1,
        "std": None,
        "p_value": None,
    }
    assert query[0].get_transform_smiles() == "[*:1]C>>[*:1]N"
    assert query.top(-1).to_dicts() == query.to_dicts()[:-1]
    assert len(query.top(-100)) == 0
    assert len(query.top(2)) == 2
    statistics = query.get_statistics()
    assert isinstance(statistics, mmpa.TransformStatisticsList)
    assert len(statistics) == 8
    assert mmpa.Analyzer().analyze().query_transforms().get_statistics() is None
    # oemmpa's argument order: property, min_count, direction, aggregation.
    # The transforms stay; only the four with two deltas get statistics, as
    # in oemmpa 6.0.0.
    by_two = query.with_statistics("pIC50", 2, True, "median")
    assert len(by_two) == 8
    assert len(by_two.get_statistics()) == 4


def test_invalid_smarts_is_a_value_error():
    query = _potency_analysis().query_pairs()

    with pytest.raises(ValueError, match="invalid SMARTS") as raised:
        query.where_constant_matches("[")
    assert isinstance(raised.value, mmpa.InvalidQueryError)


def test_pair_query_to_dataframe_can_return_molecule_columns():
    oepandas = pytest.importorskip("oepandas")
    from openeye import oechem  # type: ignore[import-untyped]

    frame = _potency_analysis().query_pairs().improves("pIC50").to_dataframe(molecules=True)

    assert isinstance(frame["constant"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame["source_variable"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame["target_variable"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame["transform"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame.loc[0, "source_variable"], oechem.OEMolBase)
    assert isinstance(frame.loc[0, "transform"], oechem.OEMolBase)


def test_transform_query_to_dataframe_can_return_query_molecule_columns():
    oepandas = pytest.importorskip("oepandas")
    from openeye import oechem  # type: ignore[import-untyped]

    frame = (
        _potency_analysis().query_transforms().with_statistics("pIC50").to_dataframe(molecules=True)
    )

    assert isinstance(frame["transform"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame.loc[0, "transform"], oechem.OEMolBase)
    assert not isinstance(frame.loc[0, "transform"], str)


def test_analyze_alias_supports_no_property_workflow_and_save_open(tmp_path):
    analysis = mmpa.analyze(_potency_frame(), smiles="smiles", id="id")

    products = analysis.generate("Cc1ccccc1", min_evidence=2).to_dicts()
    database_path = tmp_path / "analysis.oemmpa.duckdb"
    saved_store = analysis.save(database_path)
    saved_summary = saved_store.get_summary().to_dict()
    del saved_store
    reopened_store = mmpa.open(database_path)

    assert {row["smiles"] for row in products} >= {"c1ccc(cc1)O"}
    assert all("property" not in row for row in products)
    assert all("predicted_delta" not in row for row in products)
    assert saved_summary["rule_environment_statistics"] == 0
    assert reopened_store.get_summary().to_dict()["compounds"] == 5
    assert reopened_store.get_summary().to_dict()["rule_environment_statistics"] == 0


def test_objective_configures_direction_and_analysis_shortcut():
    analysis = mmpa.analyze(_ic50_frame(), smiles="smiles", id="id", properties=["IC50"])

    objective = mmpa.Objective("IC50", direction="decrease")
    improving_transforms = analysis.query_transforms(objective).improves()
    products = analysis.generate("Cc1ccccc1", objective=objective, min_evidence=2).to_dicts()
    opportunities = analysis.find_opportunities("toluene", objective=objective, min_evidence=2)

    assert objective.property_name == "IC50"
    assert objective.higher_is_better() is False
    # The ranking oemmpa 6.0.0 gave on these IC50 values.
    assert [row["transform"] for row in improving_transforms.to_dicts()] == [
        "[*:1]C>>[*:1]O",
        "[*:1]c1ccccn1>>[*:1]c1ccccc1",
    ]
    assert improving_transforms[0].get_transform_smiles() == "[*:1]C>>[*:1]O"
    assert [row["predicted_delta"] for row in improving_transforms.to_dicts()] == [
        pytest.approx(-6.5),
        pytest.approx(-0.5),
    ]
    assert opportunities.rules.improves().to_dicts() == opportunities.rules.to_dicts()
    assert products[0]["smiles"] == "c1ccc(cc1)O"
    assert products[0]["property"] == "IC50"
    assert products[0]["predicted_delta"] == pytest.approx(-6.5)
    assert _pair_between(opportunities.pairs, "toluene", "phenol").property_delta(
        "IC50"
    ) == pytest.approx(-5.0)


def test_low_level_generate_products_does_not_attach_known_product_metadata():
    rows = mmpa.generate_products(
        "Cc1ccccc1",
        _potency_analysis().get_transforms(),
        min_evidence=2,
    ).to_dicts()

    assert rows
    assert "is_known_product" not in rows[0]
    assert "known_product_ids" not in rows[0]


def test_analysis_generate_rejects_removed_min_support_keyword():
    with pytest.raises(TypeError, match="min_support"):
        _potency_analysis().generate("Cc1ccccc1", property_name="pIC50", min_support=2)


def test_opportunity_to_dict_and_summary():
    opportunity = _potency_analysis().find_opportunities(
        "toluene", property_name="pIC50", min_evidence=2
    )

    # The keys and counts oemmpa 6.0.0 gave for the same call.
    assert opportunity.summary() == {
        "molecule_id": "toluene",
        "source_smiles": "Cc1ccccc1",
        "rules": 1,
        "pairs": 1,
        "products": 1,
    }
    row = opportunity.to_dict()
    assert list(row) == ["molecule_id", "source_smiles", "pairs", "products", "rules"]
    assert row["pairs"] == opportunity.pairs.to_dicts()
    assert row["products"] == opportunity.products.to_dicts()
    assert row["rules"] == opportunity.rules.to_dicts()
    assert row["pairs"][0]["pIC50_delta"] == pytest.approx(1.0)
    assert row["rules"] == [
        {
            "transform": "[*:1]C>>[*:1]O",
            "evidence_count": 2,
            "property": "pIC50",
            "predicted_delta": pytest.approx(2.0),
            "count": 2,
            "std": pytest.approx(2**0.5),
            "p_value": pytest.approx(0.29516723530086664),
        }
    ]


def test_analysis_opportunities_supports_pandas_molecule_object_columns():
    analysis = mmpa.analyze_dataframe(
        _potency_molecule_frame(), smiles="mol", id="id", properties=["pIC50"]
    )

    opportunities = analysis.find_opportunities("toluene", property_name="pIC50", min_evidence=2)

    assert analysis.get_load_report().get_accepted_count() == 5
    assert analysis.get_load_report().get_rejected_count() == 0
    assert opportunities.source_smiles == "Cc1ccccc1"
    assert _pair_between(opportunities.pairs, "toluene", "phenol")
    assert opportunities.products.to_dicts()[0]["smiles"] == "c1ccc(cc1)O"


def test_analysis_opportunities_supports_oepandas_molecule_dtype_columns():
    oepandas = pytest.importorskip("oepandas")
    import pandas as pd

    frame = _potency_frame()
    molecule_array = oepandas.MoleculeArray([_oe_mol(smiles) for smiles in frame["smiles"]])
    molecule_frame = pd.DataFrame(
        {
            "mol": pd.Series(molecule_array, dtype=oepandas.MoleculeDtype()),
            "id": frame["id"],
            "pIC50": frame["pIC50"],
        }
    )

    analysis = mmpa.analyze_dataframe(molecule_frame, smiles="mol", id="id", properties=["pIC50"])

    opportunities = analysis.find_opportunities("toluene", property_name="pIC50", min_evidence=2)

    assert analysis.get_load_report().get_accepted_count() == 5
    assert analysis.get_load_report().get_rejected_count() == 0
    assert opportunities.source_smiles == "Cc1ccccc1"
    assert opportunities.products.to_dicts()[0]["smiles"] == "c1ccc(cc1)O"


def test_analysis_opportunities_supports_novel_molecule_object_sources():
    opportunities = _potency_analysis().find_opportunities(
        _oe_mol("Cc1cccc(c1)F"),
        property_name="pIC50",
        min_evidence=2,
        source_id="new_fluorotoluene",
    )

    assert opportunities.molecule_id == "new_fluorotoluene"
    assert opportunities.source_smiles == "Cc1cccc(c1)F"
    assert opportunities.rules.to_dicts()[0]["transform"] == "[*:1]C>>[*:1]O"
    assert {(row["source_id"], row["target_id"]) for row in opportunities.pairs.to_dicts()} == {
        ("toluene", "phenol"),
        ("methyl_pyridine", "hydroxy_pyridine"),
    }
    product_rows = opportunities.products.to_dicts()
    assert len(product_rows) == 1
    assert product_rows[0]["smiles"] == "c1cc(cc(c1)F)O"
    assert product_rows[0]["is_known_product"] is False


def test_analysis_opportunities_rejects_invalid_new_molecule_sources():
    with pytest.raises(mmpa.InvalidMoleculeError, match="invalid SMILES"):
        _potency_analysis().find_opportunities("missing", property_name="pIC50")
