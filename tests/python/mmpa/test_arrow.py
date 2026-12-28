"""Every exported mmpa collection is an Arrow C stream whose columns are its to_dicts() keys.

The collections are built from the parity fixture (``surechembl_mmp_fixture.smi``
with the synthetic pIC50 ``5.0 + (k % 7) * 0.1``) and read back by pyarrow,
polars and ``to_dataframe()``.
"""

from __future__ import annotations

import math
from pathlib import Path

import pytest

from vallis.chem import _mmpa, mmpa

pyarrow = pytest.importorskip("pyarrow")

FIXTURE = Path(__file__).resolve().parents[2] / "data" / "mmpa" / "surechembl_mmp_fixture.smi"
# Task 16's generation source, which the fixture's transforms reach.
SOURCE = "C[C@H](CS)C(=O)N1CCC[C@H]1C(=O)O"


@pytest.fixture(scope="module")
def analyzer():
    analyzer = mmpa.Analyzer()
    for k, line in enumerate(FIXTURE.read_text(encoding="utf-8").splitlines()):
        smiles, name = line.split()
        analyzer.add_molecule(smiles, id=name)
        analyzer.add_property(name, "pIC50", 5.0 + (k % 7) * 0.1)
    analyzer.analyze()
    return analyzer


@pytest.fixture(scope="module")
def store(analyzer, tmp_path_factory):
    store = mmpa.DuckDBStore(str(tmp_path_factory.mktemp("arrow") / "parity.duckdb"))
    store.save_analyzer(analyzer)
    return store


def _query_rgroups(store):
    """Distinct values for the first four R-groups of the longest stored series."""
    longest = max(store.get_series(), key=lambda series: series.size())
    members = longest.get_members()[:4]
    return {member.get_variable_smiles(): float(i) for i, member in enumerate(members)}


def _ranking(analyzer, store):
    return mmpa.rank_next_substituents(
        store, "pIC50", "higher", rgroups=_query_rgroups(store), support_ladder=(1,),
        min_query_length=2, evidence=True)


def _similarity(analyzer, store):
    return mmpa.find_similar_series(
        store, "pIC50", rgroups=_query_rgroups(store), min_overlap=2, evidence=True)


def _kramer_statistics(analyzer, store):
    statistics = mmpa.compute_transform_statistics(analyzer.get_transforms(), "pIC50")
    return mmpa.annotate_kramer_statistics(
        statistics, mmpa.ExperimentalUncertainty.from_sigma(0.3, "pIC50"))


COLLECTIONS = {
    "MatchedPairList": lambda analyzer, store: analyzer.get_pairs(),
    "TransformList": lambda analyzer, store: analyzer.get_transforms(),
    "GeneratedProductList": lambda analyzer, store: analyzer.generate(
        SOURCE, property_name="pIC50", min_evidence=1),
    "TransformStatisticsList": lambda analyzer, store: mmpa.compute_transform_statistics(
        analyzer.get_transforms(), "pIC50"),
    "TransformStatisticsList-kramer": _kramer_statistics,
    "RuleEnvironmentStatisticsList": lambda analyzer, store: (
        store.get_rule_environment_statistics("pIC50")),
    "SeriesList": lambda analyzer, store: analyzer.get_series(),
    "SubstituentRankingResult": _ranking,
    "SubstituentRankingEvidenceVector": lambda analyzer, store: _ranking(analyzer, store).evidence,
    "SeriesSimilarityResult": _similarity,
    "SeriesSimilarityEvidenceVector": lambda analyzer, store: _similarity(analyzer, store).evidence,
    "SeriesNetworkResult": lambda analyzer, store: mmpa.series_network(
        store, "pIC50", min_overlap=2),
    "SeriesNetworkNodeVector": lambda analyzer, store: mmpa.series_network(
        store, "pIC50", min_overlap=2).nodes,
    "PairQuery": lambda analyzer, store: analyzer.query_pairs().with_delta("pIC50"),
    "TransformQuery": lambda analyzer, store: analyzer.query_transforms().with_statistics("pIC50"),
}


@pytest.fixture(params=sorted(COLLECTIONS))
def collection(request, analyzer, store):
    built = COLLECTIONS[request.param](analyzer, store)
    assert len(built) > 0, f"the parity fixture gives no {request.param} rows"
    return built


def _keys(collection):
    rows = collection.to_dicts()
    return list(rows[0])


def _plain(value):
    """A cell as to_dicts() gives it: lists for list cells, None for a missing number."""
    if hasattr(value, "tolist"):
        value = value.tolist()
    if isinstance(value, list):
        return [_plain(item) for item in value]
    if isinstance(value, dict):
        return {key: _plain(item) for key, item in value.items()}
    if isinstance(value, float) and math.isnan(value):
        return None
    return value


def _records(frame):
    return [{key: _plain(value) for key, value in row.items()} for row in frame.to_dict("records")]


def test_collection_read_by_pyarrow(collection):
    table = pyarrow.table(collection)
    assert table.num_rows == len(collection.to_dicts())
    assert table.column_names == _keys(collection)
    assert table.to_pylist() == collection.to_dicts()


def test_collection_read_by_polars(collection):
    polars = pytest.importorskip("polars")
    frame = polars.from_arrow(pyarrow.table(collection))
    assert frame.height == len(collection.to_dicts())
    assert frame.columns == _keys(collection)
    # polars reads the stream itself, without pyarrow, too.
    assert polars.DataFrame(collection).columns == _keys(collection)


def test_to_dataframe_matches_to_dicts(collection):
    pandas = pytest.importorskip("pandas")
    frame = collection.to_dataframe()
    expected = pandas.DataFrame(collection.to_dicts())
    assert isinstance(frame, pandas.DataFrame)
    assert list(frame.columns) == list(expected.columns)
    assert _records(frame.sort_index(axis=1)) == _records(expected.sort_index(axis=1))


def test_to_dataframe_builds_polars(collection):
    polars = pytest.importorskip("polars")
    frame = collection.to_dataframe(library="polars")
    assert isinstance(frame, polars.DataFrame)
    assert frame.columns == _keys(collection)
    assert frame.to_dicts() == collection.to_dicts()


def test_to_dataframe_rejects_an_unknown_library(analyzer):
    with pytest.raises(ValueError, match="unsupported dataframe library"):
        analyzer.get_pairs().to_dataframe(library="spark")


EMPTY = {
    "MatchedPairList": (mmpa.MatchedPairList, (
        "source_id", "target_id", "constant", "source_variable", "target_variable",
        "transform", "cut_count", "heavy_atom_delta", "heavy_bond_delta", "environment_smirks")),
    "TransformList": (mmpa.TransformList, ("transform", "evidence_count")),
    "GeneratedProductList": (mmpa.GeneratedProductList, ("smiles", "transform", "evidence_count")),
    "TransformStatisticsList": (mmpa.TransformStatisticsList, (
        "transform", "property", "count", "avg", "std", "kurtosis", "skewness", "min", "q1",
        "median", "q3", "max", "paired_t", "p_value")),
    "RuleEnvironmentStatisticsList": (mmpa.RuleEnvironmentStatisticsList, (
        "rule_environment_id", "property", "from_smiles", "to_smiles", "transform", "radius",
        "smarts", "pseudosmiles", "parent_smarts", "count", "avg", "std", "kurtosis",
        "skewness", "min", "q1", "median", "q3", "max", "paired_t", "p_value",
        "environment_smirks")),
    "SeriesList": (mmpa.SeriesList, _mmpa.SERIES_ROW_COLUMNS),
    "SubstituentRankingResult": (mmpa.SubstituentRankingResult, _mmpa.RANKING_ROW_COLUMNS),
    "SubstituentRankingEvidenceVector": (
        _mmpa.SubstituentRankingEvidenceVector, _mmpa.RANKING_EVIDENCE_COLUMNS),
    "SeriesSimilarityResult": (mmpa.SeriesSimilarityResult, _mmpa.SIMILARITY_ROW_COLUMNS),
    "SeriesSimilarityEvidenceVector": (
        _mmpa.SeriesSimilarityEvidenceVector, _mmpa.SIMILARITY_EVIDENCE_COLUMNS),
    "SeriesNetworkResult": (mmpa.SeriesNetworkResult, _mmpa.NETWORK_EDGE_COLUMNS),
    "SeriesNetworkNodeVector": (_mmpa.SeriesNetworkNodeVector, _mmpa.NETWORK_NODE_COLUMNS),
}


@pytest.mark.parametrize("name", sorted(EMPTY))
def test_empty_collection_exports_schema(name):
    cls, columns = EMPTY[name]
    empty = cls()
    table = pyarrow.table(empty)
    assert table.num_rows == 0
    assert table.column_names == list(columns)
    assert list(empty.to_dataframe().columns) == list(columns)
    pytest.importorskip("polars")
    assert empty.to_dataframe(library="polars").columns == list(columns)


def test_empty_queries_export_schema(analyzer):
    pairs = analyzer.query_pairs().with_delta("pIC50").where_constant_matches("[U]")
    assert len(pairs) == 0
    assert pyarrow.table(pairs).column_names == [*EMPTY["MatchedPairList"][1], "pIC50_delta"]
    transforms = analyzer.query_transforms().top(0)
    assert pyarrow.table(transforms).column_names == ["transform", "evidence_count"]


def test_query_export_has_delta_columns(analyzer):
    # oemmpa's _delta_key (_query.py:27-30) names the column <property>_delta.
    query = analyzer.query_pairs().with_delta("pIC50")
    table = pyarrow.table(query)
    assert table.column_names[-1] == "pIC50_delta"
    assert table.schema.field("pIC50_delta").type == pyarrow.float64()
    assert table.column("pIC50_delta").to_pylist() == [
        row["pIC50_delta"] for row in query.to_dicts()]
    assert "pIC50_delta" not in pyarrow.table(analyzer.query_pairs()).column_names


@pytest.mark.parametrize("prop", ["heavy_atom", "heavy_bond"])
def test_delta_named_as_a_pair_column_replaces_it(prop):
    # oemmpa's to_dicts() sets <property>_delta on the pair's dict, so this
    # delta takes the pair column's place and value; every export must agree.
    analyzer = mmpa.Analyzer()
    for k, smiles in enumerate(("Cc1ccccc1", "Oc1ccccc1", "Nc1ccccc1", "CCc1ccccc1")):
        analyzer.add_molecule(smiles, id=f"m{k}")
        analyzer.add_property(f"m{k}", prop, 1.0 + 0.5 * k)
    analyzer.analyze()
    query = analyzer.query_pairs().with_delta(prop)
    keys = list(query.to_dicts()[0])
    assert keys == list(EMPTY["MatchedPairList"][1])

    table = pyarrow.table(query)
    assert table.column_names == keys
    assert table.schema.field(f"{prop}_delta").type == pyarrow.float64()
    assert table.to_pylist() == query.to_dicts()
    assert list(query.to_dataframe().columns) == keys
    empty = query.where_constant_matches("[U]")
    assert pyarrow.table(empty).column_names == keys
    pytest.importorskip("polars")
    assert query.to_dataframe(library="polars").columns == keys


def test_stream_outlives_the_collection(analyzer):
    pairs = analyzer.get_pairs()
    expected = pairs.to_dicts()
    capsule = pairs.__arrow_c_stream__()
    del pairs
    assert pyarrow.RecordBatchReader._import_from_c_capsule(capsule).read_all().to_pylist() == (
        expected)


def test_requested_schema_with_other_fields_is_refused(analyzer):
    other = pyarrow.schema([("x", pyarrow.int64())])
    with pytest.raises(ValueError, match="requested_schema"):
        analyzer.get_transforms().__arrow_c_stream__(other.__arrow_c_schema__())


def test_column_types(analyzer, store):
    pairs = pyarrow.table(analyzer.get_pairs()).schema
    assert pairs.field("source_id").type == pyarrow.large_string()
    assert pairs.field("cut_count").type == pyarrow.int64()
    # A column the rows always fill is not nullable; a list cell's items are not either.
    assert not pairs.field("source_id").nullable
    smirks = pairs.field("environment_smirks").type
    assert pyarrow.types.is_large_list(smirks)
    assert smirks.value_type.field("radius").type == pyarrow.int64()
    assert smirks.value_type.field("smirks").type == pyarrow.large_string()
    rule_environments = pyarrow.table(store.get_rule_environment_statistics("pIC50")).schema
    assert rule_environments.field("rule_environment_id").type == pyarrow.uint64()
    assert rule_environments.field("std").type == pyarrow.float64()
    assert rule_environments.field("std").nullable
    kramer = pyarrow.table(_kramer_statistics(analyzer, store)).schema
    assert kramer.field("significant").type == pyarrow.bool_()


def test_to_dataframe_molecules_makes_molecule_columns(analyzer):
    oepandas = pytest.importorskip("oepandas")
    frame = analyzer.get_pairs().to_dataframe(molecules=True)
    for column in ("constant", "source_variable", "target_variable", "transform"):
        assert isinstance(frame[column].dtype, oepandas.MoleculeDtype)
    rows = analyzer.get_pairs().to_dicts()
    assert frame["source_id"].tolist() == [row["source_id"] for row in rows]
