"""Tests for Python DuckDB storage helpers."""

from pathlib import Path

import pytest


DATA_DIR = Path(__file__).resolve().parents[1] / "data"


pytestmark = pytest.mark.skipif(
    not pytest.importorskip("oemmpa").duckdb_available(),
    reason="DuckDB storage helpers require a DuckDB-enabled build",
)


def test_duckdb_store_loads_molecules_and_properties_from_files(tmp_path):
    from oemmpa import DuckDBStore, LoadReport

    store = DuckDBStore(tmp_path / "analysis.duckdb")

    molecule_report = store.load_molecules_from_file(DATA_DIR / "mmpa_smiles.smi")
    property_report = store.load_properties_from_csv(
        DATA_DIR / "mmpa_properties.csv",
        id_column="id",
        property_columns=["pIC50", "logD"],
    )

    assert isinstance(molecule_report, LoadReport)
    assert molecule_report.accepted_ids == ["toluene", "phenol", "aniline"]
    assert property_report.accepted_ids == ["toluene", "phenol", "aniline"]
    assert property_report.rejected_count == 0
    assert store.row_count("compound") == 3
    assert store.row_count("property_name") == 2
    assert store.row_count("compound_property") == 6
    assert store.get_molecule_property(1, "pIC50") == pytest.approx(6.0)


def test_duckdb_store_load_properties_reports_row_errors(tmp_path):
    from oemmpa import DuckDBStore

    smiles_path = tmp_path / "molecules.smi"
    smiles_path.write_text("Cc1ccccc1 toluene\nOc1ccccc1 phenol\n", encoding="utf-8")
    properties_path = tmp_path / "properties.csv"
    properties_path.write_text(
        "id,pIC50,logD\n"
        "toluene,6.0,2.4\n"
        "missing,7.0,1.1\n"
        "phenol,not-numeric,1.2\n",
        encoding="utf-8",
    )

    store = DuckDBStore()
    store.load_molecules_from_file(smiles_path)

    report = store.load_properties_from_csv(properties_path)

    assert report.accepted_ids == ["toluene"]
    assert report.rejected_count == 2
    assert report.errors[0].row == 3
    assert "missing" in report.errors[0].message
    assert report.errors[1].row == 4
    assert "pIC50" in report.errors[1].message
    assert store.row_count("property_name") == 2
    assert store.row_count("compound_property") == 2


def test_duckdb_store_saves_analyzer_and_returns_wrapped_pairs():
    from oemmpa import Analyzer, DuckDBStore

    analyzer = Analyzer()
    analyzer.add_molecule("Cc1ccccc1", id="tol")
    analyzer.add_molecule("Oc1ccccc1", id="phenol")
    analyzer.add_property("tol", "pIC50", 6.0)
    analyzer.add_property("phenol", "pIC50", 7.0)
    analyzer.analyze()

    store = DuckDBStore()
    store.save_analyzer(analyzer)
    pairs = store.pairs()

    assert "fragmentations" not in store.table_names()
    assert "rule_environment" in store.table_names()
    assert "rule_environment_statistics" in store.table_names()
    assert store.row_count("compound") == 2
    assert store.row_count("rule") == 1
    # Normalized storage: one physical pair row per (compound1, compound2, rule,
    # constant); the six per-radius memberships live in rule_environment.
    assert store.row_count("pair") == 1
    assert store.row_count("rule_environment") == 6
    assert len(pairs) == 1
    assert any(
        pair.source_id == "tol"
        and pair.target_id == "phenol"
        and pair.property_delta("pIC50") == pytest.approx(1.0)
        for pair in pairs
    )


def test_duckdb_store_batched_property_read_attaches_multiple_properties():
    """Pairs from a multi-pair query carry every shared property correctly.

    Exercises the batched (non-N+1) property read: several pairs are fetched
    and each property is joined in memory, so all source/target deltas must
    match across more than one property.
    """
    from oemmpa import Analyzer, DuckDBStore

    analyzer = Analyzer()
    molecules = [
        ("Cc1ccccc1", "tol"),
        ("Oc1ccccc1", "phenol"),
        ("Nc1ccccc1", "aniline"),
        ("Clc1ccccc1", "chloro"),
    ]
    for smiles, identifier in molecules:
        analyzer.add_molecule(smiles, id=identifier)
    pic50 = {"tol": 6.0, "phenol": 7.0, "aniline": 6.5, "chloro": 5.0}
    logd = {"tol": 2.7, "phenol": 1.5, "aniline": 1.3, "chloro": 3.1}
    for identifier in pic50:
        analyzer.add_property(identifier, "pIC50", pic50[identifier])
        analyzer.add_property(identifier, "logD", logd[identifier])
    analyzer.analyze()

    store = DuckDBStore()
    store.save_analyzer(analyzer)
    pairs = store.pairs()

    assert len(pairs) > 1
    for pair in pairs:
        expected_pic50 = pic50[pair.target_id] - pic50[pair.source_id]
        expected_logd = logd[pair.target_id] - logd[pair.source_id]
        assert pair.property_delta("pIC50") == pytest.approx(expected_pic50)
        assert pair.property_delta("logD") == pytest.approx(expected_logd)


def test_duckdb_store_keeps_raw_fragment_storage_deferred():
    from oemmpa import Analyzer, DuckDBStore

    analyzer = Analyzer()
    analyzer.add_molecule("Cc1ccccc1", id="tol")
    analyzer.add_molecule("Oc1ccccc1", id="phenol")
    analyzer.analyze()

    store = DuckDBStore()
    store.save_analyzer(analyzer)
    table_names = set(store.table_names())

    assert "fragment" not in table_names
    assert "fragmentation" not in table_names
    assert "fragmentations" not in table_names
    assert {"compound", "rule", "rule_environment", "pair"} <= table_names
    assert len(store.pairs()) == 1


def test_duckdb_store_defaults_to_mmpdb_compatible_orientation():
    from oemmpa import Analyzer, DuckDBStore

    analyzer = Analyzer()
    analyzer.add_molecule("Cc1ccccc1", id="tol")
    analyzer.add_molecule("Oc1ccccc1", id="phenol")
    analyzer.add_property("tol", "pIC50", 6.0)
    analyzer.add_property("phenol", "pIC50", 7.0)
    analyzer.analyze()

    mmpdb_store = DuckDBStore()
    mmpdb_store.save_analyzer(analyzer)
    native_store = DuckDBStore()
    native_store.save_analyzer(analyzer, index_mode="openeye-native")

    assert len(analyzer.pairs()) == 2
    assert mmpdb_store.row_count("rule") == 1
    # Physical pair rows: one per distinct (compound1, compound2, rule, constant)
    # identity, no longer fanned across the six environment radii.
    assert mmpdb_store.row_count("pair") == 1
    assert native_store.row_count("rule") == 2
    assert native_store.row_count("pair") == 2


def test_duckdb_store_summary_and_statistics_refresh_use_rule_environments():
    from oemmpa import Analyzer, DuckDBStore

    analyzer = Analyzer()
    analyzer.add_molecule("Cc1ccccc1", id="tol")
    analyzer.add_molecule("Oc1ccccc1", id="phenol")
    analyzer.add_property("tol", "pIC50", 6.0)
    analyzer.add_property("phenol", "pIC50", 7.5)
    analyzer.analyze()

    store = DuckDBStore()
    store.save_analyzer(analyzer)

    summary = store.summary(recount=True)
    assert summary["compounds"] == 2
    assert summary["pairs"] == store.row_count("pair")
    assert summary["rule_environments"] == store.row_count("rule_environment")
    assert summary["rule_environment_statistics"] == store.row_count(
        "rule_environment_statistics"
    )
    assert store.rule_environment_statistics_count("pIC50") == summary[
        "rule_environment_statistics"
    ]
    assert len(store.pairs()) == 1
    # Normalization: pair now stores one physical row per distinct pair, so the
    # physical row count equals the number of distinct pairs (previously the
    # table was fanned six-fold across environment radii).
    assert store.row_count("pair") == len(store.pairs())


# A congeneric trio whose transforms straddle a variable-fragment size bound:
# swapping the decyl chain (10 heavy atoms) against methyl/ethyl produces two
# large-variable pairs, while the methyl<->ethyl pair has a tiny variable
# fragment. A ``max_variable_heavies`` bound below 10 keeps only the small one.
_VARIABLE_FILTER_MOLECULES = (
    ("c1ccc(CCCCCCCCCC)cc1", "decyl"),
    ("c1ccc(C)cc1", "methyl"),
    ("c1ccc(CC)cc1", "ethyl"),
)


def _variable_filter_analyzer():
    from oemmpa import Analyzer

    analyzer = Analyzer()
    for smiles, identifier in _VARIABLE_FILTER_MOLECULES:
        analyzer.add_molecule(smiles, id=identifier)
    analyzer.analyze()
    return analyzer


def test_save_analyzer_applies_max_variable_heavies_filter(tmp_path):
    from oemmpa import DuckDBStore

    analyzer = _variable_filter_analyzer()

    default_store = DuckDBStore(tmp_path / "default.duckdb")
    default_store.save_analyzer(analyzer)

    filtered = DuckDBStore(tmp_path / "filtered.duckdb")
    filtered.save_analyzer(analyzer, max_variable_heavies=3)

    # Normalized storage: one physical pair row per base pair. The default
    # bound of 10 keeps the decyl pairs (exactly 10 heavy atoms), so all three
    # survive; one remains when the bound is lowered to 3.
    assert default_store.row_count("pair") == 3
    assert filtered.row_count("pair") == 1
    assert len(filtered.pairs()) == 1


def test_analysis_result_save_applies_variable_fragment_filters(tmp_path):
    import oemmpa

    frame = [
        {"compound_id": identifier, "smiles": smiles}
        for smiles, identifier in _VARIABLE_FILTER_MOLECULES
    ]
    result = oemmpa.analyze_dataframe(frame, smiles="smiles", id="compound_id")

    # The default bound of 10 keeps the decyl pairs (exactly 10 heavy atoms).
    default_store = result.save(tmp_path / "default.duckdb")
    filtered = result.save(
        tmp_path / "filtered.duckdb",
        max_variable_heavies=3,
    )

    # Normalized storage: one physical pair row per base pair (previously fanned
    # six-fold across environment radii: 18 and 6).
    assert default_store.row_count("pair") == 3
    assert filtered.row_count("pair") == 1


def test_save_analyzer_rejects_variable_filter_with_explicit_query_options(tmp_path):
    from oemmpa import DuckDBStore, _oemmpa

    analyzer = _variable_filter_analyzer()
    options = _oemmpa.QueryOptions()

    store = DuckDBStore(tmp_path / "conflict.duckdb")
    with pytest.raises(ValueError):
        store.save_analyzer(
            analyzer,
            query_options=options,
            max_variable_heavies=3,
        )


# Variable fragments of 11 and more heavy atoms, so the default bound of 10
# drops every pair.
_LARGE_VARIABLE_MOLECULES = (
    ("c1ccc(cc1)c1ccc2ccccc2c1", "phenylnaphthalene"),
    ("c1ccc(cc1)c1ccc2cc3ccccc3cc2c1", "phenylanthracene"),
)


def _large_variable_analyzer():
    from oemmpa import Analyzer

    analyzer = Analyzer()
    for smiles, identifier in _LARGE_VARIABLE_MOLECULES:
        analyzer.add_molecule(smiles, id=identifier)
    analyzer.analyze()
    return analyzer


def _save_via_save_analyzer(path, **kwargs):
    from oemmpa import DuckDBStore

    store = DuckDBStore(path)
    store.save_analyzer(_large_variable_analyzer(), **kwargs)
    return store


def _save_via_analysis_result(path, **kwargs):
    import oemmpa

    frame = [
        {"compound_id": identifier, "smiles": smiles}
        for smiles, identifier in _LARGE_VARIABLE_MOLECULES
    ]
    result = oemmpa.analyze_dataframe(frame, smiles="smiles", id="compound_id")
    return result.save(path, **kwargs)


_save_surface = pytest.mark.parametrize(
    "save",
    [_save_via_save_analyzer, _save_via_analysis_result],
    ids=["save_analyzer", "analysis_result_save"],
)


@_save_surface
def test_save_omitted_max_variable_heavies_persists_bounded_set(save, tmp_path):
    store = save(tmp_path / "omitted.duckdb")

    assert store.row_count("pair") == 0


@_save_surface
def test_save_max_variable_heavies_none_persists_unlimited_set(save, tmp_path):
    store = save(tmp_path / "unlimited.duckdb", max_variable_heavies=None)

    assert store.row_count("pair") > 0


@_save_surface
def test_save_query_options_with_omitted_max_is_accepted_and_bounded(save, tmp_path):
    from oemmpa import _oemmpa

    store = save(tmp_path / "options.duckdb", query_options=_oemmpa.QueryOptions())

    assert store.row_count("pair") == 0


@_save_surface
def test_save_query_options_with_max_none_raises(save, tmp_path):
    from oemmpa import _oemmpa

    with pytest.raises(ValueError):
        save(
            tmp_path / "conflict.duckdb",
            query_options=_oemmpa.QueryOptions(),
            max_variable_heavies=None,
        )


@_save_surface
@pytest.mark.parametrize("minimum", [9, 10, 11])
def test_save_min_variable_heavies_against_default_max(save, minimum, tmp_path):
    path = tmp_path / "minimum.duckdb"
    if minimum <= 10:
        save(path, min_variable_heavies=minimum)
        return
    with pytest.raises(ValueError, match="max_variable_heavies=None") as excinfo:
        save(path, min_variable_heavies=minimum)
    assert "10" in str(excinfo.value)


@_save_surface
def test_save_min_eleven_with_max_none_is_accepted(save, tmp_path):
    # Only acceptance is asserted: the fixture's pairs need not all clear a
    # minimum of 11 on both sides.
    save(
        tmp_path / "min_eleven.duckdb",
        min_variable_heavies=11,
        max_variable_heavies=None,
    )


@_save_surface
def test_save_openeye_native_default_is_bounded(save, tmp_path):
    bounded = save(tmp_path / "bounded.duckdb", index_mode="openeye-native")
    unlimited = save(
        tmp_path / "unlimited.duckdb",
        index_mode="openeye-native",
        max_variable_heavies=None,
    )

    assert bounded.row_count("pair") == 0
    assert unlimited.row_count("pair") > 0


def test_open_store_read_only_allows_concurrent_readers(tmp_path):
    import gc

    import oemmpa

    database_path = tmp_path / "read_only.duckdb"
    writer = oemmpa.DuckDBStore(database_path)
    writer.load_molecules_from_file(DATA_DIR / "mmpa_smiles.smi")
    del writer
    gc.collect()

    # Two read-only handles to the same file must coexist -- a read-write open
    # holds an exclusive lock, whereas read-only handles share the file.
    reader_a = oemmpa.open_store(database_path, read_only=True)
    reader_b = oemmpa.open_store(database_path, read_only=True)
    assert reader_a.row_count("compound") == 3
    assert reader_b.row_count("compound") == 3


def test_open_store_read_only_rejects_writes(tmp_path):
    import gc

    import oemmpa

    database_path = tmp_path / "read_only.duckdb"
    writer = oemmpa.DuckDBStore(database_path)
    del writer
    gc.collect()

    reader = oemmpa.open_store(database_path, read_only=True)
    with pytest.raises(RuntimeError):
        reader.execute("create table readonly_probe (x integer)")


def test_store_reads_apply_default_bound_to_unlimited_store(tmp_path):
    import oemmpa
    from oemmpa import _oemmpa

    unlimited = _oemmpa.QueryOptions()
    unlimited.SetMaxVariableHeavies(-1)

    store = _save_via_save_analyzer(
        tmp_path / "reads.duckdb", max_variable_heavies=None
    )
    assert len(store.pairs()) == 0
    assert len(store.transforms()) == 0
    assert len(store.pairs(unlimited)) > 0
    assert len(store.transforms(unlimited)) > 0

    frame = [
        {"compound_id": identifier, "smiles": smiles, "pIC50": value}
        for (smiles, identifier), value in zip(_LARGE_VARIABLE_MOLECULES, (6.0, 7.0))
    ]
    result = oemmpa.analyze_dataframe(
        frame, smiles="smiles", id="compound_id", properties=["pIC50"]
    )
    property_store = result.save(
        tmp_path / "environments.duckdb", max_variable_heavies=None
    )
    row = property_store.rule_environment_statistics("pIC50")[0]
    # The per-environment read exposes the stored statistics, so the default
    # bound must not hide the pairs behind them.
    assert len(property_store.pairs_for_rule_environment(row.rule_environment_id)) > 0

