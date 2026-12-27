"""Tests for the Analyzer's Python surface, rewritten from oemmpa's facade tests."""

import pytest

from vallis.chem import _mmpa, mmpa


def _analyzer(*molecules, method="fragmentation"):
    analyzer = mmpa.Analyzer(method=method)
    for smiles, external_id in molecules:
        analyzer.add_molecule(smiles, id=external_id)
    return analyzer


def _tol_phenol(method="fragmentation"):
    return _analyzer(("Cc1ccccc1", "tol"), ("Oc1ccccc1", "phenol"), method=method)


def test_facade_pairs_and_transforms_default_to_ten_heavy_variables():
    analyzer = _analyzer(
        ("c1ccc(cc1)c1ccc2ccccc2c1", "phenylnaphthalene"),
        ("c1ccc(cc1)c1ccc2cc3ccccc3cc2c1", "phenylanthracene"),
    )
    analyzer.analyze()

    assert len(analyzer.get_pairs()) == 0
    assert len(analyzer.get_transforms()) == 0

    unlimited = _mmpa.QueryOptions()
    unlimited.set_max_variable_heavies(-1)
    assert len(analyzer.get_pairs(unlimited)) > 0
    assert len(analyzer.get_transforms(unlimited)) > 0


def _pair_between(pairs, source_id, target_id):
    for pair in pairs:
        ids = (pair.get_source_external_id(), pair.get_target_external_id())
        if ids == (source_id, target_id):
            return pair
    raise AssertionError(f"missing pair {source_id!r} -> {target_id!r}")


def test_facade_adds_smiles_and_returns_pairs():
    analyzer = mmpa.Analyzer()
    assert analyzer.get_method_name() == "fragmentation"
    assert analyzer.add_molecule("Cc1ccccc1", id="tol") == "tol"
    assert analyzer.add_molecule("Oc1ccccc1", id="phenol") == "phenol"

    result = analyzer.analyze()
    pairs = result.get_pairs()

    assert result is analyzer
    assert isinstance(pairs, mmpa.MatchedPairList)
    assert pairs
    assert all(isinstance(pair, mmpa.MatchedPair) for pair in pairs)
    assert _pair_between(pairs, "tol", "phenol").get_transform_smiles()


def test_explicit_fragmentation_method_uses_common_result_model():
    analyzer = _tol_phenol(method="fragmentation")

    pair = analyzer.analyze().get_pairs()[0]
    row = pair.to_dict()

    assert analyzer.get_method_name() == "fragmentation"
    assert "constant" in row
    assert "source_variable" in row
    assert "target_variable" in row
    assert "method" not in row
    assert "method_options" not in row


def test_dmcss_method_uses_common_result_model():
    analyzer = _tol_phenol(method="dmcss")

    pair = analyzer.analyze().get_pairs()[0]
    row = pair.to_dict()

    assert analyzer.get_method_name() == "dmcss"
    assert row["source_id"] in {"tol", "phenol"}
    assert row["target_id"] in {"tol", "phenol"}
    assert row["constant"]
    assert row["source_variable"]
    assert row["target_variable"]
    assert "method" not in row
    assert "method_options" not in row


def test_dmcss_method_builds_disconnected_constants_for_changed_linkers():
    analyzer = _analyzer(
        ("c1ccccc1CCc2ccccc2", "diphenylethane"),
        ("c1ccccc1Oc2ccccc2", "diphenyl_ether"),
        method="dmcss",
    )

    rows = analyzer.analyze().get_pairs().to_dicts()
    row = next(
        row
        for row in rows
        if row["source_id"] == "diphenylethane" and row["target_id"] == "diphenyl_ether"
    )

    assert row["cut_count"] == 2
    assert "." in row["constant"]
    assert row["heavy_atom_delta"] == -1
    assert row["source_variable"].count("[*:") == 2
    assert row["target_variable"].count("[*:") == 2


def test_oemedchem_method_uses_common_result_model():
    analyzer = _tol_phenol(method="oemedchem")

    rows = analyzer.analyze().get_pairs().to_dicts()
    row = next(row for row in rows if row["source_id"] == "tol" and row["target_id"] == "phenol")

    assert analyzer.get_method_name() == "oemedchem"
    assert row["constant"] == "[*:1]c1ccccc1"
    assert row["source_variable"] == "[*:1]C"
    assert row["target_variable"] == "[*:1]O"
    assert "method" not in row
    assert "method_options" not in row


def test_facade_property_delta_delegates_to_pair_wrapper():
    analyzer = _tol_phenol()
    analyzer.add_property("tol", "pIC50", 6.0)
    analyzer.add_property("phenol", "pIC50", 7.0)

    pair = _pair_between(analyzer.analyze().get_pairs(), "tol", "phenol")

    assert pair.property_delta("pIC50") == pytest.approx(1.0)


def test_facade_generated_ids_round_trip_through_properties_and_pairs():
    analyzer = mmpa.Analyzer()
    source_id = analyzer.add_molecule("Cc1ccccc1")
    target_id = analyzer.add_molecule("Oc1ccccc1")

    assert isinstance(source_id, str)
    assert isinstance(target_id, str)
    assert source_id != target_id

    analyzer.add_property(source_id, "pIC50", 6.0)
    analyzer.add_property(target_id, "pIC50", 7.0)

    pair = _pair_between(analyzer.analyze().get_pairs(), source_id, target_id)

    assert pair.get_source_external_id() == source_id
    assert pair.get_target_external_id() == target_id
    assert pair.property_delta("pIC50") == pytest.approx(1.0)


def test_facade_transforms_returns_wrapped_collection():
    transforms = _tol_phenol().analyze().get_transforms()

    assert isinstance(transforms, mmpa.TransformList)
    assert transforms
    assert all(isinstance(transform, mmpa.Transform) for transform in transforms)
    assert transforms[0].get_evidence_count() > 0


def test_fragmentation_controls_can_be_configured_from_python_facade():
    analyzer = _tol_phenol()

    assert analyzer.analyze().get_pairs()

    analyzer.configure_fragmentation(max_heavy_atoms=6)

    assert len(analyzer.analyze().get_pairs()) == 0


def test_fragmentation_controls_invalidate_existing_analysis():
    analyzer = _tol_phenol()

    assert analyzer.analyze().get_pairs()

    analyzer.configure_fragmentation(max_heavy_atoms=6)

    with pytest.raises(mmpa.AnalysisStateError, match="analysis has not been run"):
        analyzer.get_pairs()

    assert len(analyzer.analyze().get_pairs()) == 0


def _expected_error(option):
    # A zero cut count is refused by the C++ settings check, which raises
    # FragmentationError where oemmpa raised ValueError (API map,
    # Analyzer.configure_fragmentation). The other invalid options are
    # ValueError as before: InvalidQueryError is one.
    return mmpa.FragmentationError if option.get("max_cuts") == 0 else ValueError


@pytest.mark.parametrize(
    ("option", "message"),
    [
        ({"max_cuts": 0}, "max_cuts"),
        ({"rotatable_smarts": "["}, "invalid rotatable SMARTS"),
    ],
)
def test_failed_fragmentation_controls_keep_existing_analysis_queryable(option, message):
    analyzer = _tol_phenol()
    baseline = analyzer.analyze().get_pairs().to_dicts()

    with pytest.raises(_expected_error(option), match=message):
        analyzer.configure_fragmentation(**option)

    assert analyzer.get_pairs().to_dicts() == baseline


def test_failed_grouped_fragmentation_controls_do_not_partially_apply():
    analyzer = _tol_phenol()
    baseline = analyzer.analyze().get_pairs().to_dicts()

    with pytest.raises(ValueError, match="invalid rotatable SMARTS"):
        analyzer.configure_fragmentation(max_heavy_atoms=6, rotatable_smarts="[")

    assert analyzer.get_pairs().to_dicts() == baseline
    assert analyzer.analyze().get_pairs().to_dicts() == baseline


def test_fragmentation_controls_can_clear_max_heavy_atom_guard():
    analyzer = _tol_phenol()

    assert analyzer.analyze().get_pairs()

    analyzer.configure_fragmentation(max_heavy_atoms=6)
    assert len(analyzer.analyze().get_pairs()) == 0

    analyzer.configure_fragmentation(max_heavy_atoms=None)
    assert analyzer.analyze().get_pairs()


def test_fragmentation_controls_can_clear_max_rotatable_bond_guard():
    analyzer = _analyzer(
        ("c1ccccc1CCCCCCCC", "phenyl_octane"), ("c1ccccc1CCCCCCCO", "phenyl_heptanol")
    )

    assert analyzer.analyze().get_pairs()

    analyzer.configure_fragmentation(max_rotatable_bonds=6)
    assert len(analyzer.analyze().get_pairs()) == 0

    analyzer.configure_fragmentation(max_rotatable_bonds=None)
    assert analyzer.analyze().get_pairs()


def test_fragmentation_controls_reject_non_fragmentation_methods():
    analyzer = mmpa.Analyzer(method="dmcss")

    with pytest.raises(ValueError, match="fragmentation controls"):
        analyzer.configure_fragmentation(max_cuts=2)


@pytest.mark.parametrize(
    ("option", "message"),
    [
        ({"max_cuts": 0}, "max_cuts"),
        ({"max_cuts": -1}, "max_cuts"),
        ({"min_cuts": -1}, "min_cuts"),
        # Python clears a bound with None, so -1 is refused as oemmpa refused it.
        ({"max_heavy_atoms": -1}, "max_heavy_atoms"),
        ({"max_cuts": True}, "max_cuts"),
        ({"max_cuts": 1.5}, "max_cuts"),
        ({"max_cuts": object()}, "max_cuts"),
        ({"max_cuts": 2**40}, "max_cuts"),
        ({"rotatable_smarts": "["}, "invalid rotatable SMARTS"),
    ],
)
def test_fragmentation_controls_convert_invalid_options_to_value_error(option, message):
    analyzer = mmpa.Analyzer()

    with pytest.raises(_expected_error(option), match=message):
        analyzer.configure_fragmentation(**option)


def test_fragmentation_controls_allow_equal_min_and_max_cuts():
    analyzer = mmpa.Analyzer()

    assert analyzer.configure_fragmentation(min_cuts=4, max_cuts=4) is analyzer


def test_fragmentation_controls_allow_min_and_max_cut_window_transition():
    analyzer = mmpa.Analyzer()

    assert analyzer.configure_fragmentation(min_cuts=4, max_cuts=4) is analyzer
    assert analyzer.configure_fragmentation(min_cuts=1, max_cuts=3) is analyzer


def test_unsupported_method_raises_value_error():
    with pytest.raises(ValueError, match="unsupported analysis method"):
        mmpa.Analyzer(method="memory")


def test_top_level_analyzer_is_facade_and_raw_analyzer_remains_available():
    # There is no facade any more: the package's Analyzer is the SWIG class.
    assert mmpa.Analyzer is _mmpa.Analyzer
    assert hasattr(mmpa.Analyzer(), "add_molecule")


def test_raw_analyzer_does_not_expose_mutable_fragmenter_pointer():
    assert not hasattr(mmpa.Analyzer(), "get_fragmenter")
    assert not hasattr(_mmpa.FragmentationMethod(), "get_fragmenter")


def test_pair_exposes_environment_smirks():
    wz = _tol_phenol(method="wizepairz")
    wz.analyze()

    smirks_entries = [e for p in wz.get_pairs() for e in p.get_environment_smirks()]
    assert smirks_entries
    assert all(hasattr(e, "radius") for e in smirks_entries)
    assert all(hasattr(e, "smirks") for e in smirks_entries)
    assert all(isinstance(e.radius, int) for e in smirks_entries)
    # Descriptive environment SMIRKS is '.'-joined, never a '>>' reaction.
    assert all(isinstance(e.smirks, str) and "." in e.smirks for e in smirks_entries)
    assert all(">>" not in e.smirks for e in smirks_entries)

    frag = _analyzer(("Cc1ccccc1", "tol2"), ("Oc1ccccc1", "phenol2"))
    frag.analyze()

    assert all(not p.get_environment_smirks() for p in frag.get_pairs())


def test_bulk_to_dicts_includes_environment_smirks_without_crash():
    """The one-crossing to_dicts() on wizepairz pairs, whose environment SMIRKS are not empty.

    oemmpa's matched_pair_dicts() once released the SMIRKS list twice; this
    runs that path.
    """
    wz = _tol_phenol(method="wizepairz")
    wz.analyze()

    dicts = wz.get_pairs().to_dicts()

    assert dicts
    assert all("environment_smirks" in row for row in dicts)
    smirks_lists = [row["environment_smirks"] for row in dicts]
    assert any(smirks_lists), "Expected at least one pair with non-empty environment_smirks"

    for smirks_list in smirks_lists:
        if smirks_list:
            assert all("radius" in entry and "smirks" in entry for entry in smirks_list)
            assert all(isinstance(entry["radius"], int) for entry in smirks_list)
            assert all(
                isinstance(entry["smirks"], str) and "." in entry["smirks"] for entry in smirks_list
            )
            assert all(">>" not in entry["smirks"] for entry in smirks_list)


# Added for the vallis-chem port.


def test_configure_fragmentation_none_clears_bound():
    analyzer = mmpa.Analyzer()

    analyzer.configure_fragmentation(max_heavy_atoms=6, max_rotatable_bonds=3)
    settings = analyzer.get_fragmentation_settings()
    assert settings.max_heavy_atoms == 6
    assert settings.max_rotatable_bonds == 3

    analyzer.configure_fragmentation(max_heavy_atoms=None)
    settings = analyzer.get_fragmentation_settings()
    assert settings.max_heavy_atoms is None
    assert settings.max_rotatable_bonds == 3

    # An omitted keyword leaves its setting as it is.
    analyzer.configure_fragmentation(max_cuts=2)
    assert analyzer.get_fragmentation_settings().max_rotatable_bonds == 3


def test_configure_fragmentation_failure_changes_nothing():
    analyzer = _tol_phenol()
    baseline_pairs = analyzer.analyze().get_pairs().to_dicts()
    before = analyzer.get_fragmentation_settings()

    # The bound is valid and the SMARTS is not: neither may be applied.
    with pytest.raises(ValueError, match="invalid rotatable SMARTS"):
        analyzer.configure_fragmentation(max_heavy_atoms=6, max_cuts=2, rotatable_smarts="[")
    # The counts are out of order only against each other.
    with pytest.raises(mmpa.FragmentationError):
        analyzer.configure_fragmentation(max_heavy_atoms=6, min_cuts=3, max_cuts=2)

    after = analyzer.get_fragmentation_settings()
    assert (after.min_cuts, after.max_cuts, after.max_heavy_atoms, after.rotatable_smarts) == (
        before.min_cuts,
        before.max_cuts,
        before.max_heavy_atoms,
        before.rotatable_smarts,
    )
    assert analyzer.get_pairs().to_dicts() == baseline_pairs


def test_configure_fragmentation_rejects_none_for_min_cuts():
    analyzer = mmpa.Analyzer()

    with pytest.raises(TypeError, match="min_cuts"):
        analyzer.configure_fragmentation(min_cuts=None)
    with pytest.raises(TypeError, match="cut_smarts"):
        analyzer.configure_fragmentation(cut_smarts=None)
    with pytest.raises(TypeError, match="max_cutz"):
        analyzer.configure_fragmentation(max_cutz=2)


def test_struct_keyword_constructor_rejects_unknown_keyword():
    with pytest.raises(TypeError, match="property_nam"):
        mmpa.Objective(property_nam="p")


def test_struct_keyword_constructor_converts_oemmpa_strings():
    objective = mmpa.Objective(property_name="pIC50", direction="lower", aggregation="mean")

    assert objective.property_name == "pIC50"
    assert objective.direction == _mmpa.Direction_DECREASE
    assert objective.aggregation == _mmpa.Aggregation_AVG
    assert mmpa.Objective("pIC50").direction == _mmpa.Direction_INCREASE
    assert mmpa.RuleSelection(score="-min-radius").score == _mmpa.RuleScore_SMALLEST_RADIUS

    with pytest.raises(ValueError, match="unsupported objective direction: sideways"):
        mmpa.Objective(property_name="pIC50", direction="sideways")
    with pytest.raises(ValueError, match="unsupported aggregation: mode"):
        mmpa.Objective(property_name="pIC50", aggregation="mode")


def test_opportunity_keyword_constructor():
    analyzer = _tol_phenol().analyze()
    pairs = analyzer.query_pairs()
    rules = analyzer.query_transforms()

    opportunity = mmpa.Opportunity(
        molecule_id="tol", source_smiles="Cc1ccccc1", pairs=pairs, rules=rules
    )

    assert opportunity.molecule_id == "tol"
    assert opportunity.source_smiles == "Cc1ccccc1"
    assert opportunity.pairs.size() == pairs.size() == 2
    assert opportunity.rules.size() == rules.size() == 2
    assert len(opportunity.products) == 0
    assert mmpa.Opportunity().pairs.size() == 0
    with pytest.raises(TypeError, match="bogus"):
        mmpa.Opportunity(bogus=1)


def test_stripped_names_by_external_id():
    analyzer = mmpa.Analyzer()
    # The plan's "CC(=O)O.Cl" is refused whole: the bundled patterns match
    # acetic acid too. Aspirin keeps its acid and loses the chloride.
    analyzer.add_molecule("CC(=O)Oc1ccccc1C(=O)O.Cl", id="acid")

    assert analyzer.get_stripped_names("acid") == ["Halides"]
    with pytest.raises(KeyError):
        analyzer.get_stripped_names("missing")


def test_empty_analyzer_results_are_empty():
    analyzer = mmpa.Analyzer()
    analyzer.add_molecule("Cc1ccccc1", id="tol")
    analyzer.analyze()

    assert len(analyzer.get_pairs()) == 0
    assert analyzer.get_pairs().to_dicts() == []
    assert analyzer.get_transforms().to_dicts() == []
    assert repr(analyzer.get_pairs()) == "MatchedPairList(0 rows)"


def test_list_repr_counts_rows():
    analyzer = _tol_phenol().analyze()

    assert repr(analyzer.get_pairs()) == "MatchedPairList(2 rows)"
    assert repr(analyzer.get_transforms()) == "TransformList(2 rows)"


def test_input_smiles_are_a_dict_by_external_id():
    analyzer = _tol_phenol()

    assert analyzer.get_input_smiles() == {"tol": "Cc1ccccc1", "phenol": "Oc1ccccc1"}
