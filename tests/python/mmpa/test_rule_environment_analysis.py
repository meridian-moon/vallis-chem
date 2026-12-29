"""Tests for rule-environment-aware statistics helpers."""

import pytest

from vallis.chem import _mmpa, mmpa


def _analyzer(molecules, property_name, values):
    analyzer = mmpa.Analyzer()
    for smiles, identifier in molecules:
        analyzer.add_molecule(smiles, identifier)
    for (_smiles, identifier), value in zip(molecules, values, strict=True):
        analyzer.add_property(identifier, property_name, value)
    return analyzer.analyze()


def _toluene_phenol_analyzer():
    return _analyzer([("Cc1ccccc1", "tol"), ("Oc1ccccc1", "phenol")], "pIC50", (6.0, 7.5))


def _store_with_toluene_phenol_statistics():
    return mmpa.DuckDBStore().save_analyzer(_toluene_phenol_analyzer())


def _store_with_openeye_native_toluene_phenol_statistics():
    return mmpa.DuckDBStore().save_analyzer(_toluene_phenol_analyzer(), index_mode="openeye-native")


def _store_with_multicut_ring_environment_statistics():
    analyzer = _analyzer(
        [("Nc1ccccc1O", "aminophenol"), ("Nc1ccncc1O", "aminopyridinol")], "pIC50", (6.0, 7.0)
    )
    scoring = _mmpa.ScoringOptions()
    scoring.set_mode(_mmpa.ScoringMode_KEEP_ALL)
    options = _mmpa.QueryOptions()
    options.set_symmetric(False)
    options.set_scoring_options(scoring)
    return mmpa.DuckDBStore().save_analyzer(analyzer, query_options=options)


def test_store_returns_wrapped_rule_environment_statistics():
    store = _store_with_toluene_phenol_statistics()

    rows = store.get_rule_environment_statistics("pIC50")

    assert len(rows) == store.get_rule_environment_statistics_count("pIC50")
    assert len(rows) == 6
    first = rows[0]
    assert first.get_property_name() == "pIC50"
    assert first.get_transform_smiles() == f"{first.get_from_smiles()}>>{first.get_to_smiles()}"
    assert first.get_radius() in range(6)
    assert first.get_rule_environment_id() > 0
    assert first.get_smarts()
    assert first.get_pseudo_smiles()
    assert first.get_count() == 1
    assert first.get_avg() == pytest.approx(1.5)
    assert not first.has_std()
    assert not first.has_p_value()

    row_dict = first.to_dict()
    assert row_dict["property"] == "pIC50"
    assert row_dict["transform"] == first.get_transform_smiles()
    assert row_dict["rule_environment_id"] == first.get_rule_environment_id()
    assert row_dict["radius"] == first.get_radius()
    assert row_dict["std"] is None
    assert row_dict["p_value"] is None


def test_rule_environment_statistics_to_dataframe_can_return_molecule_columns():
    oepandas = pytest.importorskip("oepandas")
    from openeye import oechem

    store = _store_with_toluene_phenol_statistics()
    rows = store.get_rule_environment_statistics("pIC50")

    frame = rows.to_dataframe(molecules=True)

    assert isinstance(frame["from_smiles"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame["to_smiles"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame["transform"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame.loc[0, "from_smiles"], oechem.OEMolBase)
    assert isinstance(frame.loc[0, "transform"], oechem.OEMolBase)


def test_rule_environment_statistics_list_looks_up_rows_by_transform():
    store = _store_with_openeye_native_toluene_phenol_statistics()
    rows = store.get_rule_environment_statistics("pIC50")

    forward = rows.get("[*:1]C>>[*:1]O")
    assert forward.get_transform_smiles() == "[*:1]C>>[*:1]O"
    assert rows["[*:1]O>>[*:1]C"].get_transform_smiles() == "[*:1]O>>[*:1]C"
    assert rows.get("[*:1]N>>[*:1]O") is None
    assert rows.get("[*:1]N>>[*:1]O", "missing") == "missing"
    with pytest.raises(KeyError, match=r"\[\*:1\]N>>\[\*:1\]O"):
        rows["[*:1]N>>[*:1]O"]

    assert len(rows) == 12
    assert len(rows.select_rule_view()) == 6
    assert {row.get_transform_smiles() for row in rows.select_rule_view()} == {"[*:1]C>>[*:1]O"}
    assert len(rows.select_rule_view("openeye-native")) == 12
    with pytest.raises(ValueError, match="unsupported rule_view: sideways"):
        rows.select_rule_view("sideways")


def test_rule_environment_statistics_predicted_delta_accepts_oemmpa_spellings():
    # Deltas of 1, 2 and 6 for one transform give avg 3 and median 2, so the
    # spellings are told apart.
    analyzer = _analyzer(
        [
            ("Cc1ccccc1", "tol"),
            ("Oc1ccccc1", "phenol"),
            ("Cc1ccncc1", "picoline"),
            ("Oc1ccncc1", "pyridinol"),
            ("Cc1ccc(F)cc1", "fluorotoluene"),
            ("Oc1ccc(F)cc1", "fluorophenol"),
        ],
        "pIC50",
        (5.0, 6.0, 5.0, 7.0, 5.0, 11.0),
    )
    rows = mmpa.DuckDBStore().save_analyzer(analyzer).get_rule_environment_statistics("pIC50")
    row = next(
        row
        for row in rows
        if row.get_transform_smiles() == "[*:1]C>>[*:1]O" and row.get_count() == 3
    )

    assert row.predicted_delta() == pytest.approx(3.0)
    assert row.predicted_delta("avg") == pytest.approx(3.0)
    assert row.predicted_delta("mean") == pytest.approx(3.0)
    assert row.predicted_delta(_mmpa.Aggregation_AVG) == pytest.approx(3.0)
    assert row.predicted_delta("median") == pytest.approx(2.0)
    assert row.predicted_delta(_mmpa.Aggregation_MEDIAN) == pytest.approx(2.0)
    with pytest.raises(ValueError, match="unsupported aggregation: mode"):
        row.predicted_delta("mode")


def test_invalid_where_is_a_value_error():
    rows = _store_with_toluene_phenol_statistics().get_rule_environment_statistics("pIC50")

    with pytest.raises(ValueError, match="unsupported where variable: avg") as raised:
        rows.filter(mmpa.RuleSelection(where="avg > 0"))
    assert isinstance(raised.value, mmpa.InvalidQueryError)


def test_filter_takes_a_transform_positionally_or_by_keyword():
    rows = _store_with_openeye_native_toluene_phenol_statistics().get_rule_environment_statistics(
        "pIC50"
    )
    selection = mmpa.RuleSelection(rule_view="openeye-native")
    transform = "[*:1]O>>[*:1]C"

    def ids(selected):
        return [row.get_rule_environment_id() for row in selected]

    every_row = rows.filter(selection)
    assert len(every_row) == 12
    expected = ids(row for row in every_row if row.get_transform_smiles() == transform)
    assert len(expected) == 6

    assert ids(rows.filter(selection, transform)) == expected
    assert ids(rows.filter(selection, transform=transform)) == expected
    assert ids(rows.filter(selection, None)) == ids(every_row)
    assert ids(rows.filter(selection, transform=None)) == ids(every_row)
    assert len(rows.filter(selection, "[*:1]N>>[*:1]O")) == 0
    with pytest.raises(TypeError):
        rows.filter(selection, 1)


def test_rule_environment_matches_default_to_mmpdb_compatible_product_view():
    store = _store_with_openeye_native_toluene_phenol_statistics()
    default_selection = mmpa.RuleSelection(property_name="pIC50")
    native_selection = mmpa.RuleSelection(property_name="pIC50", rule_view="openeye-native")

    default_matches = mmpa.find_transform_environments(store, selection=default_selection)
    native_matches = mmpa.find_transform_environments(store, selection=native_selection)
    default_products = mmpa.generate_products_from_rule_environments(
        "Cc1ccccc1", default_matches, store=store
    )
    native_products = mmpa.generate_products_from_rule_environments(
        "Cc1ccccc1", native_matches, store=store
    )

    assert {match.get_transform_smiles() for match in default_matches} == {"[*:1]C>>[*:1]O"}
    assert {match.get_transform_smiles() for match in native_matches} == {
        "[*:1]C>>[*:1]O",
        "[*:1]O>>[*:1]C",
    }
    assert default_products.to_dicts() == native_products.to_dicts()


def test_compute_query_environments_wraps_raw_rows():
    environments = mmpa.compute_query_environments("c1cccnc1O", 0, 2)

    assert len(environments) > 0
    assert {environment.get_radius() for environment in environments} >= {0, 1, 2}
    assert "[*:1]O" in {environment.get_variable_smiles() for environment in environments}
    assert all(environment.get_smarts() for environment in environments)
    assert all(environment.get_pseudo_smiles() for environment in environments)
    assert environments.to_dicts() == [environment.to_dict() for environment in environments]
    assert list(environments[0].to_dict()) == [
        "constant_smiles",
        "variable_smiles",
        "cut_count",
        "radius",
        "smarts",
        "pseudosmiles",
        "parent_smarts",
    ]


def test_find_query_environments_forwards_selection_keywords_to_the_store():
    store = _store_with_toluene_phenol_statistics()

    matches = mmpa.find_query_environments(
        store,
        "Cc1ccccc1",
        selection=mmpa.RuleSelection(property_name="pIC50"),
        max_radius=1,
        score=" -min-radius",
    )

    assert isinstance(matches, mmpa.QueryEnvironmentMatchList)
    assert len(matches) == 1
    match = matches[0]
    assert isinstance(match, mmpa.QueryEnvironmentMatch)
    assert match.query_environment.get_variable_smiles() == "[*:1]C"
    assert match.statistics.get_transform_smiles() == "[*:1]C>>[*:1]O"
    assert match.statistics.get_radius() == 0
    assert matches.to_dicts() == [
        {
            "query_environment": match.query_environment.to_dict(),
            "statistics": match.statistics.to_dict(),
        }
    ]
    with pytest.raises(ValueError, match="min_radius"):
        mmpa.find_query_environments(store, "Cc1ccccc1", min_radius=6)


def test_predict_query_property_delta_reports_both_environments():
    store = _store_with_toluene_phenol_statistics()

    prediction = mmpa.predict_query_property_delta(
        store, "Oc1ccccc1", "Cc1ccccc1", "pIC50", 6.0, max_radius=1, score=" -min-radius"
    )

    assert isinstance(prediction, mmpa.RuleEnvironmentPrediction)
    assert prediction.transform == "[*:1]C>>[*:1]O"
    assert prediction.predicted_value == pytest.approx(7.5)
    assert prediction.query_environment.get_variable_smiles() == "[*:1]O"
    assert prediction.reference_environment.get_variable_smiles() == "[*:1]C"
    row = prediction.to_dict()
    assert row["aggregation"] == "avg"
    assert row["predicted_delta"] == pytest.approx(1.5)
    assert row["query_environment"] == prediction.query_environment.to_dict()
    assert row["reference_environment"] == prediction.reference_environment.to_dict()
    with pytest.raises(KeyError, match=r"\[\*:1\]O>>\[\*:1\]C"):
        mmpa.predict_query_property_delta(store, "Cc1ccccc1", "Oc1ccccc1", "pIC50")

    by_transform = mmpa.predict_property_delta(store, "[*:1]C>>[*:1]O", "pIC50", value=6.0)
    assert by_transform.radius == 5
    assert by_transform.predicted_value == pytest.approx(7.5)
    assert "query_environment" not in by_transform.to_dict()
    with pytest.raises(ValueError, match="property_name is required"):
        mmpa.predict_property_delta(store, "[*:1]C>>[*:1]O")


def test_multicut_rule_environment_preserves_keys_and_transform_identity():
    store = _store_with_multicut_ring_environment_statistics()
    rows = store.get_rule_environment_statistics("pIC50")

    transform = "[*:1]c1ccccc1[*:2]>>[*:1]c1ccncc1[*:2]"
    multicut_rows = [row for row in rows if row.get_transform_smiles() == transform]

    assert len(multicut_rows) == 6
    assert {row.get_radius() for row in multicut_rows} == set(range(6))
    assert {row.get_from_smiles() for row in multicut_rows} == {"[*:1]c1ccccc1[*:2]"}
    assert {row.get_to_smiles() for row in multicut_rows} == {"[*:1]c1ccncc1[*:2]"}

    radius_zero = next(row for row in multicut_rows if row.get_radius() == 0)
    radius_one = next(row for row in multicut_rows if row.get_radius() == 1)
    assert radius_zero.get_smarts() == "A{0:[#0;X1;H0;+0;!R:1],1:[#0;X1;H0;+0;!R:2]};B{}"
    assert radius_zero.get_pseudo_smiles() == "A{0:[*:1],1:[*:2]};B{}"
    assert radius_zero.get_parent_smarts() == ""
    assert radius_one.get_pseudo_smiles() == "A{0:[*:1],1:N,2:[*:2],3:O};B{0-1,2-3}"
    assert radius_one.get_parent_smarts() == radius_zero.get_smarts()

    for row in multicut_rows:
        supporting_pairs = store.get_pairs_for_rule_environment(row.get_rule_environment_id())
        assert len(supporting_pairs) == 1
        pair = supporting_pairs[0].to_dict()
        assert pair["constant"] == "[*:1]N.[*:2]O"
        assert pair["source_variable"] == row.get_from_smiles()
        assert pair["target_variable"] == row.get_to_smiles()
        assert pair["transform"] == transform
        assert pair["cut_count"] == 2
        assert supporting_pairs[0].property_delta("pIC50") == pytest.approx(1.0)


def test_rule_environment_exposes_environment_smirks():
    # Fragmentation stores have no environment SMIRKS (pre-WizePairZ).
    fragmentation_store = _store_with_toluene_phenol_statistics()
    rows = fragmentation_store.get_rule_environment_statistics("pIC50")
    assert rows, "expected rule-environment statistics"

    # Fragmentation rows read the empty string.
    assert all(row.get_environment_smirks() == "" for row in rows)

    # to_dict includes the field.
    assert "environment_smirks" in rows[0].to_dict()


def test_wizepairz_store_surfaces_environment_smirks():
    # Build a wizepairz store with a numeric property so stats are computed.
    analyzer = mmpa.Analyzer(method="wizepairz")
    analyzer.add_molecule("Cc1ccccc1", "tol")
    analyzer.add_molecule("Oc1ccccc1", "phenol")
    analyzer.add_property("tol", "pIC50", 6.0)
    analyzer.add_property("phenol", "pIC50", 7.5)
    analyzer.analyze()

    store = mmpa.DuckDBStore().save_analyzer(analyzer)
    rows = store.get_rule_environment_statistics("pIC50")

    # WizePairZ stores should populate environment_smirks (from the dedicated
    # environment_smirks table, joined into the stats read).
    assert rows, "expected rule-environment statistics"
    smirks = [row.get_environment_smirks() for row in rows if row.get_environment_smirks()]
    assert smirks, "expected non-empty environment_smirks from wizepairz store"

    # The descriptive environment SMIRKS is '.'-joined, never a '>>' reaction.
    assert any("." in value for value in smirks), "expected environment_smirks to be '.'-joined"
    assert all(">>" not in value for value in smirks), (
        "environment_smirks must not contain a '>>' reaction arrow"
    )


# Moved here from test_transform_application.py by Task 20: they need
# find_transform_environments and generate_products_from_rule_environments.


def test_generate_products_can_use_selected_rule_environments():
    store = _store_with_toluene_phenol_statistics()
    selection = mmpa.RuleSelection(property_name="pIC50", min_radius=4, score="largest-radius")

    matches = mmpa.find_transform_environments(
        store, transform="[*:1]C>>[*:1]O", selection=selection
    )
    products = mmpa.generate_products_from_rule_environments(
        "Cc1ccccc1", store, transform="[*:1]C>>[*:1]O", selection=selection
    )
    products_from_matches = mmpa.generate_products_from_rule_environments(
        "Cc1ccccc1", matches, store=store
    )

    assert len(matches) == 1
    assert matches[0].get_radius() == 5
    supporting_pairs = store.get_pairs_for_rule_environment(matches[0].get_rule_environment_id())
    assert supporting_pairs[0].property_delta("pIC50") == pytest.approx(1.5)
    assert products.to_dicts() == [
        {
            "smiles": "c1ccc(cc1)O",
            "transform": "[*:1]C>>[*:1]O",
            "evidence_count": 1,
            "property": "pIC50",
            "predicted_delta": pytest.approx(1.5),
            "count": 1,
            "std": None,
            "p_value": None,
        }
    ]
    assert products_from_matches.to_dicts() == products.to_dicts()
    with pytest.raises(TypeError, match="store="):
        mmpa.generate_products_from_rule_environments("Cc1ccccc1", matches)


def test_generate_products_from_rule_environments_supports_multi_atom_transform():
    store = mmpa.DuckDBStore().save_analyzer(
        _analyzer([("CCc1ccccc1", "ethylbenzene"), ("Oc1ccccc1", "phenol")], "pIC50", (6.0, 7.0))
    )
    selection = mmpa.RuleSelection(property_name="pIC50", min_radius=2)
    matches = mmpa.find_transform_environments(
        store, transform="[*:1]CC>>[*:1]O", selection=selection
    )

    products = mmpa.generate_products_from_rule_environments("CCc1ccccc1", matches, store=store)

    assert len(matches) == 1
    assert matches[0].get_radius() == 5
    assert products.to_dicts() == [
        {
            "smiles": "c1ccc(cc1)O",
            "transform": "[*:1]CC>>[*:1]O",
            "evidence_count": 1,
            "property": "pIC50",
            "predicted_delta": pytest.approx(1.0),
            "count": 1,
            "std": None,
            "p_value": None,
        }
    ]


def test_generate_products_from_rule_environments_supports_multi_cut_transform():
    store = _store_with_multicut_ring_environment_statistics()
    transform = "[*:1]c1ccccc1[*:2]>>[*:1]c1ccncc1[*:2]"
    selection = mmpa.RuleSelection(property_name="pIC50", min_radius=1)
    matches = mmpa.find_transform_environments(store, transform=transform, selection=selection)

    products = mmpa.generate_products_from_rule_environments(
        "Nc1ccccc1O", store, transform=transform, selection=selection
    )
    products_from_matches = mmpa.generate_products_from_rule_environments(
        "Nc1ccccc1O", matches, store=store
    )

    assert len(matches) == 1
    assert matches[0].get_radius() == 5
    assert products.to_dicts() == products_from_matches.to_dicts()
    assert products.to_dicts() == [
        {
            "smiles": "c1cncc(c1N)O",
            "transform": transform,
            "evidence_count": 1,
            "property": "pIC50",
            "predicted_delta": pytest.approx(1.0),
            "count": 1,
            "std": None,
            "p_value": None,
        },
        {
            "smiles": "c1cncc(c1O)N",
            "transform": transform,
            "evidence_count": 1,
            "property": "pIC50",
            "predicted_delta": pytest.approx(1.0),
            "count": 1,
            "std": None,
            "p_value": None,
        },
    ]
