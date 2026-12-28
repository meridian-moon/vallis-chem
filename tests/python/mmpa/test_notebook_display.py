"""Tests for notebook display helpers."""

import sys

from vallis.chem import mmpa


def test_preview_table_escapes_user_values_and_truncates():
    from vallis.chem.mmpa._display import html_preview_table

    rows = [
        {"smiles": "C<bad>", "transform": "[*:1]C>>[*:1]O"},
        {"smiles": "O&N", "transform": "[*:1]O>>[*:1]N"},
        {"smiles": "N", "transform": "[*:1]N>>[*:1]C"},
    ]

    html = html_preview_table(rows, max_rows=2)

    assert "C&lt;bad&gt;" in html
    assert "O&amp;N" in html
    assert "[*:1]N&gt;&gt;[*:1]C" not in html
    assert "1 more row" in html


def test_summary_card_escapes_values():
    from vallis.chem.mmpa._display import html_summary_card

    html = html_summary_card(
        "Analysis<Result>",
        {"property": "pIC50<script>", "pairs": 12},
        actions=["analysis.pairs.to_dataframe()"],
    )

    assert "Analysis&lt;Result&gt;" in html
    assert "pIC50&lt;script&gt;" in html
    assert "analysis.pairs.to_dataframe()" in html


def test_preview_helpers_handle_mappings_and_to_dicts_objects():
    from vallis.chem.mmpa._display import (
        html_collection_preview,
        html_preview_table,
        text_collection_summary,
        text_summary,
    )

    class RowSource:
        def to_dicts(self):
            return [{"label": "A&B"}, {"label": "C<D>"}]

    mapping_html = html_preview_table({"label": "A<B"})
    collection_html = html_collection_preview("Rows<2>", RowSource(), max_rows=1)

    assert text_summary("Result", {"pairs": 2}) == "Result(pairs=2)"
    assert text_collection_summary("Pairs", 3) == "Pairs(3 rows)"
    assert "A&lt;B" in mapping_html
    assert "Rows&lt;2&gt; (2 rows)" in collection_html
    assert "A&amp;B" in collection_html
    assert "C&lt;D&gt;" not in collection_html
    assert "1 more row" in collection_html


def test_collection_preview_falls_back_when_row_serialization_fails():
    from vallis.chem.mmpa._display import html_collection_preview

    class BrokenRows:
        def __len__(self):
            return 7

        def to_dicts(self):
            raise RuntimeError("cannot serialize display rows")

    html = html_collection_preview("Broken", BrokenRows())

    assert "Broken (7 rows)" in html
    assert "Preview unavailable" in html
    assert "<table>" not in html


def test_collection_preview_serializes_only_visible_rows():
    from vallis.chem.mmpa._display import html_collection_preview

    serialized = []

    class Row:
        def __init__(self, label):
            self.label = label

        def to_dict(self):
            serialized.append(self.label)
            return {"label": self.label}

    class RowCollection:
        def __len__(self):
            return 3

        def __iter__(self):
            return iter([Row("shown-a"), Row("shown-b"), Row("hidden")])

        def to_dicts(self):
            raise AssertionError("display preview should not serialize every row")

    html = html_collection_preview("Rows", RowCollection(), max_rows=2)

    assert serialized == ["shown-a", "shown-b"]
    assert "shown-a" in html
    assert "shown-b" in html
    assert "hidden" not in html
    assert "1 more row" in html


def test_display_module_does_not_import_optional_notebook_packages(monkeypatch):
    forbidden = {
        "IPython",
        "marimo",
        "pandas",
        "polars",
        "oepandas",
        "oepolars",
        "cnotebook",
    }
    for name in forbidden:
        monkeypatch.delitem(sys.modules, name, raising=False)

    import vallis.chem.mmpa._display  # noqa: F401

    assert forbidden.isdisjoint(sys.modules)


def _frame():
    return {
        "smiles": ["Cc1ccccc1", "Oc1ccccc1", "Nc1ccccc1"],
        "id": ["tol<script>", "phenol", "aniline"],
        "pIC50": [6.0, 7.0, 6.5],
    }


# oemmpa's AnalysisResult is the Analyzer that analyze() returns; its
# ObjectiveAnalysis view, removed by the spec, has no card to check.
def test_analysis_repr_html_summary_escapes_and_reports_counts():
    analysis = mmpa.analyze(_frame(), smiles="smiles", id="id", properties=["pIC50"])

    summary = analysis.get_summary().to_dict()
    text = repr(analysis.get_summary())
    html = analysis._repr_html_()

    assert summary["molecules"] == 3
    assert summary["properties"] == ["pIC50"]
    assert "AnalysisSummary" in text
    assert "molecules=3" in text
    assert "Analyzer" in html
    assert "analyzer.get_pairs().to_dataframe()" in html
    assert "analyzer.generate(..., property_name=&quot;pIC50&quot;)" in html


def test_analysis_repr_html_handles_no_property_analysis():
    analysis = mmpa.analyze(_frame(), smiles="smiles", id="id")
    html = analysis._repr_html_()

    assert analysis.get_summary().to_dict()["properties"] == []
    assert "properties are optional" in html
    assert "property_name" not in html


def test_analysis_repr_html_before_analysis_shows_the_method():
    html = mmpa.Analyzer()._repr_html_()

    assert "fragmentation" in html
    assert "analyzer.analyze()" in html


def test_opportunity_repr_html_groups_rules_pairs_and_products():
    analysis = mmpa.analyze(_frame(), smiles="smiles", id="id", properties=["pIC50"])
    opportunities = analysis.find_opportunities(
        "tol<script>", property_name="pIC50", min_evidence=1
    )

    text = repr(opportunities)
    html = opportunities._repr_html_()

    assert opportunities.summary()["molecule_id"] == "tol<script>"
    assert "Opportunity" in text
    assert "tol&lt;script&gt;" in html
    assert "Rules" in html
    assert "Pairs" in html
    assert "Products" in html


def test_result_collection_repr_html_preview_is_bounded():
    analysis = mmpa.analyze(
        {
            "smiles": [
                "Cc1ccccc1",
                "Oc1ccccc1",
                "Nc1ccccc1",
                "Cc1ccccn1",
                "Oc1ccccn1",
                "Nc1ccccn1",
            ],
            "id": ["a", "b", "c", "d", "e", "f"],
            "pIC50": [1, 2, 3, 4, 5, 6],
        },
        smiles="smiles",
        id="id",
        properties=["pIC50"],
    )

    pairs_html = analysis.query_pairs()._repr_html_()
    transforms_html = analysis.query_transforms()._repr_html_()
    products_html = analysis.generate("Cc1ccccc1")._repr_html_()

    assert "PairQuery" in pairs_html
    assert "TransformQuery" in transforms_html
    assert "GeneratedProductList" in products_html
    assert "more rows" in pairs_html
    assert "source_id" in pairs_html
    assert "transform" in transforms_html


def test_statistics_and_rule_environment_collections_have_repr_html(tmp_path):
    analysis = mmpa.analyze(_frame(), smiles="smiles", id="id", properties=["pIC50"])
    statistics = mmpa.compute_transform_statistics(analysis.get_transforms(), "pIC50")
    store = mmpa.DuckDBStore(str(tmp_path / "analysis.duckdb"))
    store.save_analyzer(analysis)
    rows = store.get_rule_environment_statistics("pIC50")
    matches = mmpa.find_transform_environments(
        store, transform="[*:1]C>>[*:1]O", property_name="pIC50", min_pairs=0
    )

    assert "TransformStatisticsList" in repr(statistics)
    assert "TransformStatisticsList" in statistics._repr_html_()
    assert "RuleEnvironmentStatisticsList" in repr(rows)
    assert "RuleEnvironmentStatisticsList" in rows._repr_html_()
    assert "RuleEnvironmentStatisticsList" in repr(matches)
    assert "RuleEnvironmentStatisticsList" in matches._repr_html_()


# Moved here from test_series.py by Task 24.
def test_series_query_preview_bounds_materialization():
    # Create a large enough dataset that preview would show only a subset.
    analyzer = mmpa.Analyzer()
    for i in range(10):
        analyzer.add_molecule(f"{'C' * (i + 1)}c1ccccc1", id=f"mol_{i}")
    analyzer.analyze()

    query = analyzer.get_series()
    all_rows = query.to_dicts()
    # The phenyl core with 10 different alkyl chains = 10 member rows.
    assert len(all_rows) >= 10

    html = query._repr_html_()
    assert isinstance(html, str)

    # The preview shows at most 5 rows (with "has more" detection).
    mol_ids_in_html = sum(1 for i in range(10) if f"mol_{i}" in html)
    assert mol_ids_in_html <= 6
    assert mol_ids_in_html < 10


def test_series_preview_converts_only_the_series_it_shows(monkeypatch):
    analyzer = mmpa.Analyzer()
    for i in range(12):
        for group in ("C", "O", "N"):
            analyzer.add_molecule(f"{group}c1ccc({'C' * (i + 1)})cc1", id=f"m{i}-{group}")
    analyzer.analyze()
    query = analyzer.get_series()
    assert len(query) >= 12
    converted = []
    original = mmpa.SeriesList._series_dicts

    def counting(self, index):
        rows = original(self, index)
        converted.append(len(rows))
        return rows

    monkeypatch.setattr(mmpa.SeriesList, "_series_dicts", counting)
    html = query._repr_html_()
    assert "SeriesList" in html
    # The preview shows a bounded number of rows, so it must not convert every series.
    assert len(converted) < len(query)
