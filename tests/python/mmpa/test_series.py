"""Series exposure: Analyzer.get_series(), the store read, the summary and the selection."""

from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import pytest

from vallis.chem import _mmpa, mmpa
from vallis.chem._mmpa import SERIES_ROW_COLUMNS
from vallis.chem.mmpa import Analyzer, SeriesList, SeriesSelection

# tests/python is not a package, and site-packages ships an unrelated ``tests``
# package that wins the dotted lookup, so the shared fixture is imported the way
# test_series_oracle.py imports _series_oracle.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _series_fixture import CREATED_STEREOCENTRE, without_column  # type: ignore[import-not-found]


def _phenyl_analyzer():
    analyzer = Analyzer()
    analyzer.add_molecule("c1ccccc1", id="benzene")
    analyzer.add_molecule("Oc1ccccc1", id="phenol")
    analyzer.add_molecule("Cc1ccccc1", id="toluene")
    analyzer.analyze()
    return analyzer


def _phenyl_rows(rows):
    return [row for row in rows if row["constant"] == "[*:1]c1ccccc1"]


def test_analyzer_series_reports_one_row_per_member_compound():
    analyzer = _phenyl_analyzer()
    assert analyzer.produces_series() is True
    query = analyzer.get_series()
    assert isinstance(query, SeriesList)
    rows = _phenyl_rows(query.to_dicts())
    assert tuple(rows[0]) == SERIES_ROW_COLUMNS
    assert [(row["rgroup"], row["rgroup_num_heavies"], row["compound_id"]) for row in rows] == [
        ("[*:1]C", 1, "toluene"),
        ("[*:1]O", 1, "phenol"),
        ("[*:1][H]", 0, "benzene"),
    ]
    assert {row["cut_count"] for row in rows} == {1}
    assert {row["constant_num_heavies"] for row in rows} == {6}
    assert {row["num_members"] for row in rows} == {3}
    assert {row["series_id"] for row in rows} == {0}
    assert {row["molecule_id"] for row in rows} == {1, 2, 3}


def test_series_query_filters_by_constant_cut_count_and_length():
    analyzer = _phenyl_analyzer()
    assert len(analyzer.get_series(SeriesSelection(constant="[*:1]c1ccccc1"))) == 1
    assert len(analyzer.get_series(SeriesSelection(constant="[*:1]NOPE"))) == 0
    assert len(analyzer.get_series(SeriesSelection(cut_count=3))) == 0
    assert len(analyzer.get_series(SeriesSelection(min_series_length=4))) == 0
    assert all(series.size() >= 2 for series in analyzer.get_series())


def _constant_ids(series):
    return [
        external_id
        for entry in series
        for member in entry.get_members()
        for external_id in member.get_external_ids()
    ]


def test_series_selection_constant_filter(tmp_path):
    # oemmpa's SeriesQuery.filter(constant=...) kept exactly the series under the
    # constant as spelled; the selection keeps the same series, and the store read
    # agrees with the in-memory one.
    analyzer = _phenyl_analyzer()
    phenyl = analyzer.get_series(SeriesSelection(constant="[*:1]c1ccccc1"))
    assert [entry.get_constant_smiles() for entry in phenyl] == ["[*:1]c1ccccc1"]
    assert _constant_ids(phenyl) == ["toluene", "phenol", "benzene"]
    assert len(analyzer.get_series(SeriesSelection(constant="c1ccccc1[*:1]"))) == 0
    # None and "" both mean any constant.
    assert SeriesSelection(constant=None).constant == ""
    assert len(analyzer.get_series(SeriesSelection(constant=""))) == len(analyzer.get_series())

    store = mmpa.DuckDBStore(tmp_path / "constant.duckdb").save_analyzer(analyzer)
    stored = store.get_series(SeriesSelection(constant="[*:1]c1ccccc1"))
    assert _constant_ids(stored) == ["toluene", "phenol", "benzene"]
    assert stored[0].get_series_id() > 0
    # The queries match R-groups against every profile, so they refuse the bound.
    request = _mmpa.SeriesNetworkRequest()
    request.property_name = "act"
    request.selection.constant = "[*:1]c1ccccc1"
    with pytest.raises(ValueError, match=r"selection\.constant applies to GetSeries only"):
        store.build_series_network(request)


def test_series_query_dataframe_has_the_documented_columns():
    pandas = pytest.importorskip("pandas")
    frame = _phenyl_analyzer().get_series().to_dataframe()
    assert isinstance(frame, pandas.DataFrame)
    assert list(frame.columns) == [
        "series_id",
        "constant",
        "cut_count",
        "constant_num_heavies",
        "num_members",
        "rgroup",
        "rgroup_num_heavies",
        "molecule_id",
        "compound_id",
        "enumeration_label",
    ]


def test_analysis_result_exposes_series():
    pandas = pytest.importorskip("pandas")
    frame = pandas.DataFrame(
        {
            "smiles": ["c1ccccc1", "Oc1ccccc1", "Cc1ccccc1"],
            "id": ["benzene", "phenol", "toluene"],
        }
    )
    result = mmpa.analyze_dataframe(frame, smiles="smiles", id="id")
    assert len(_phenyl_rows(result.get_series().to_dicts())) == 3
    assert result.get_summary().to_dict()["series"] == len(result.get_series())


def test_analysis_summary_to_dict():
    analyzer = Analyzer()
    analyzer.add_molecule("Cc1ccccc1", id="toluene")
    analyzer.add_molecule("Oc1ccccc1", id="phenol")
    analyzer.add_property("toluene", "pIC50", 6.0)
    analyzer.add_property("phenol", "pIC50", 7.0)
    analyzer.analyze()
    summary = analyzer.get_summary()
    # The keys of oemmpa's AnalysisResult.summary() (_query.py:618-631), in its order.
    assert list(summary.to_dict()) == [
        "method", "molecules", "pairs", "transforms", "series", "properties"]
    assert summary.to_dict() == {
        "method": summary.method,
        "molecules": 2,
        "pairs": summary.pairs,
        "transforms": summary.transforms,
        "series": summary.series,
        "properties": ["pIC50"],
    }


def test_mcs_analyzer_produces_no_series():
    analyzer = Analyzer(method="dmcss")
    analyzer.add_molecule("Cc1ccccc1", id="toluene")
    analyzer.add_molecule("Oc1ccccc1", id="phenol")
    analyzer.analyze()
    assert analyzer.produces_series() is False
    assert len(analyzer.get_series()) == 0


def test_selection_options_validate_and_convert():
    selection = SeriesSelection(min_series_length=3, max_variable_heavy_atoms=12)
    assert selection.min_series_length == 3
    assert selection.max_variable_heavy_atoms == 12
    # Zero is a valid minimum -- unbounded, and equivalent to one -- and reaches
    # the struct unchanged; only a negative bound is rejected.
    assert SeriesSelection(min_series_length=0).min_series_length == 0
    with pytest.raises(ValueError):
        SeriesSelection(min_series_length=-1)
    with pytest.raises(ValueError):
        SeriesSelection(cut_count=-1)


def test_series_members_counts_rows_not_distinct_rgroups():
    analyzer = Analyzer()
    analyzer.add_molecule("c1ccccc1", id="benzene")
    analyzer.add_molecule("Oc1ccccc1", id="phenol")
    analyzer.add_molecule("Oc1ccccc1", id="phenol_dup")
    analyzer.add_molecule("Cc1ccccc1", id="toluene")
    analyzer.analyze()

    rows = _phenyl_rows(analyzer.get_series().to_dicts())
    # Four compound memberships: benzene, phenol, phenol_dup, toluene.
    assert len(rows) == 4
    # Three distinct R-groups: [H], O, C.
    assert len({row["rgroup"] for row in rows}) == 3
    # The series reports 3 members (distinct R-groups).
    assert {row["num_members"] for row in rows} == {3}

    # [*:1]O member has two rows (phenol and phenol_dup).
    oxygen_rows = [row for row in rows if row["rgroup"] == "[*:1]O"]
    assert len(oxygen_rows) == 2
    assert {row["compound_id"] for row in oxygen_rows} == {"phenol", "phenol_dup"}


def test_store_series_round_trips_with_ids_and_selection(tmp_path):
    analyzer = _phenyl_analyzer()
    store = mmpa.DuckDBStore(str(tmp_path / "series.duckdb"))
    store.save_analyzer(analyzer)

    stored = _phenyl_rows(store.get_series().to_dicts())
    in_memory = _phenyl_rows(analyzer.get_series().to_dicts())
    assert [row["rgroup"] for row in stored] == [row["rgroup"] for row in in_memory]
    assert all(row["series_id"] > 0 for row in stored)
    assert [row["compound_id"] for row in stored] == ["toluene", "phenol", "benzene"]
    assert store.get_series_count() == len(store.get_series())
    assert len(store.get_series(SeriesSelection(min_series_length=4))) == 0
    # Zero and one are the same length bound: a series with no surviving member
    # is never returned, so the two can only differ on a series the member
    # filter trimmed to one member. No member filter can trim this store's one
    # series -- its R-groups carry 0, 1 and 1 heavy atoms, and the bound 0 means
    # unbounded -- so the equivalence is asserted on the unfiltered read.
    unbounded = store.get_series(SeriesSelection(min_series_length=0)).to_dicts()
    single = store.get_series(SeriesSelection(min_series_length=1)).to_dicts()
    assert unbounded == single
    assert unbounded

    summary = store.get_summary().to_dict()
    assert summary["series"] == len(store.get_series())
    # One row per (member, compound) is exactly one series_member row.
    assert summary["series_members"] == len(store.get_series().to_dicts())
    assert summary["series_source"] == "fragmentation"
    assert store.get_summary(True).to_dict()["series_source"] == "fragmentation"


def test_store_series_members_counts_compound_memberships(tmp_path):
    analyzer = Analyzer()
    analyzer.add_molecule("c1ccccc1", id="benzene")
    analyzer.add_molecule("Oc1ccccc1", id="phenol")
    analyzer.add_molecule("Oc1ccccc1", id="phenol_dup")
    analyzer.add_molecule("Cc1ccccc1", id="toluene")
    analyzer.analyze()

    store = mmpa.DuckDBStore(str(tmp_path / "dup.duckdb"))
    store.save_analyzer(analyzer)

    summary = store.get_summary().to_dict()
    # One series (the phenyl constant).
    assert summary["series"] == 1
    # Four series_member rows (compound memberships), not 3 (distinct R-groups).
    assert summary["series_members"] == 4
    assert summary["series_members"] == len(store.get_series().to_dicts())


def test_empty_series_dataframe_has_schema_for_pandas():
    pandas = pytest.importorskip("pandas")
    # MCS analyzer produces no series.
    analyzer = Analyzer(method="dmcss")
    analyzer.add_molecule("Cc1ccccc1", id="toluene")
    analyzer.add_molecule("Oc1ccccc1", id="phenol")
    analyzer.analyze()

    frame = analyzer.get_series().to_dataframe()
    assert isinstance(frame, pandas.DataFrame)
    assert list(frame.columns) == list(SERIES_ROW_COLUMNS)
    assert len(frame) == 0

    # A selection with no match.
    analyzer2 = _phenyl_analyzer()
    frame2 = analyzer2.get_series(SeriesSelection(cut_count=3)).to_dataframe()
    assert list(frame2.columns) == list(SERIES_ROW_COLUMNS)
    assert len(frame2) == 0


def test_empty_series_dataframe_has_schema_for_polars():
    pytest.importorskip("polars")
    # MCS analyzer produces no series.
    analyzer = Analyzer(method="dmcss")
    analyzer.add_molecule("Cc1ccccc1", id="toluene")
    analyzer.add_molecule("Oc1ccccc1", id="phenol")
    analyzer.analyze()

    frame = analyzer.get_series().to_dataframe(library="polars")
    assert frame.columns == list(SERIES_ROW_COLUMNS)
    assert len(frame) == 0

    # A selection with no match.
    analyzer2 = _phenyl_analyzer()
    frame2 = analyzer2.get_series(SeriesSelection(cut_count=3)).to_dataframe(library="polars")
    assert frame2.columns == list(SERIES_ROW_COLUMNS)
    assert len(frame2) == 0


def test_selection_options_reject_non_integral_values():
    with pytest.raises(ValueError, match="cut_count must be an integer"):
        SeriesSelection(cut_count=-0.5)
    with pytest.raises(ValueError, match="max_variable_heavy_atoms must be an integer"):
        SeriesSelection(max_variable_heavy_atoms=2.5)
    with pytest.raises(ValueError, match="min_series_length must be an integer, not bool"):
        SeriesSelection(min_series_length=True)


def _reference_rows(series):
    rows = []
    for entry in series:
        for member in entry.get_members():
            for molecule_id, external_id, label in zip(
                member.get_molecule_ids(),
                member.get_external_ids(),
                member.get_enumeration_label_names(),
                strict=True,
            ):
                rows.append(
                    {
                        "series_id": entry.get_series_id(),
                        "constant": entry.get_constant_smiles(),
                        "cut_count": entry.get_cut_count(),
                        "constant_num_heavies": entry.get_constant_heavy_atom_count(),
                        "num_members": entry.size(),
                        "rgroup": member.get_variable_smiles(),
                        "rgroup_num_heavies": member.get_heavy_atom_count(),
                        "molecule_id": molecule_id,
                        "compound_id": external_id,
                        "enumeration_label": label,
                    }
                )
    return rows


def test_series_row_dicts_matches_the_per_member_reference():
    analyzer = Analyzer()
    groups = ["C", "O", "N", "F", "Cl", "CC"]
    for index, (left, right) in enumerate(itertools.combinations_with_replacement(groups, 2)):
        analyzer.add_molecule(f"{left}c1ccc({right})cc1", id=f"m{index}")
    analyzer.add_molecule("Cc1ccc(C)cc1", id="dup")  # A member realized twice.
    analyzer.analyze()
    series = analyzer.get_series()
    assert len(series) > 0
    assert series.to_dicts() == _reference_rows(series)
    assert SeriesList().to_dicts() == []
    # Every label above is "none", so the label column is also compared on a
    # labelled view whose guessed rows carry both up-enumeration labels.
    labelled = _created_stereocentre_analyzer().get_series(
        SeriesSelection(include_up_enumerated=True)
    )
    reference = _reference_rows(labelled)
    assert {row["enumeration_label"] for row in reference} == {"none", "constant-up", "variable-up"}
    assert labelled.to_dicts() == reference


def _created_stereocentre_analyzer(**kwargs):
    analyzer = Analyzer(**kwargs)
    for smiles, name in CREATED_STEREOCENTRE:
        analyzer.add_molecule(smiles, id=name)
    analyzer.analyze()
    return analyzer


def test_series_rows_carry_the_enumeration_label_column():
    rows = _phenyl_rows(_phenyl_analyzer().get_series().to_dicts())
    assert SERIES_ROW_COLUMNS[-1] == "enumeration_label"
    assert {row["enumeration_label"] for row in rows} == {"none"}


def test_analyzer_series_includes_guessed_rows_only_when_asked():
    analyzer = _created_stereocentre_analyzer()
    observed = analyzer.get_series().to_dicts()
    labelled = analyzer.get_series(SeriesSelection(include_up_enumerated=True)).to_dicts()
    assert {row["enumeration_label"] for row in observed} == {"none"}
    guessed = [row for row in labelled if row["enumeration_label"] != "none"]
    assert guessed
    assert {row["compound_id"] for row in guessed} == {"iso"}
    # The observed rows are the same in both views; num_members differs where a
    # member only guesses realize joins a series.
    assert without_column(
        [row for row in labelled if row["enumeration_label"] == "none"], "num_members"
    ) == without_column(observed, "num_members")
    with pytest.raises(ValueError, match="include_up_enumerated"):
        SeriesSelection(include_up_enumerated=1)
    # oemmpa's flag argument is now the selection's field, so a bare flag is refused.
    with pytest.raises(TypeError, match="selection must be a SeriesSelection"):
        analyzer.get_series(True)


def test_store_series_reads_guessed_rows_under_the_selection_flag(tmp_path):
    store = mmpa.DuckDBStore(str(tmp_path / "labelled.duckdb"))
    store.save_analyzer(_created_stereocentre_analyzer())
    observed = store.get_series().to_dicts()
    labelled = store.get_series(SeriesSelection(include_up_enumerated=True)).to_dicts()
    assert {row["enumeration_label"] for row in observed} == {"none"}
    summary = store.get_summary().to_dict()
    assert summary["series_members"] == len(observed)
    assert len(labelled) - len(observed) == summary["series_variant_members"]


def test_selection_options_carry_the_include_flag():
    assert SeriesSelection().include_up_enumerated is False
    assert SeriesSelection(include_up_enumerated=True).include_up_enumerated is True
    with pytest.raises(ValueError, match="include_up_enumerated must be a bool"):
        SeriesSelection(include_up_enumerated=1)


def test_analyzer_series_flag_follows_the_method():
    assert Analyzer().produces_series() is True
    assert Analyzer(series=True).produces_series() is True
    with pytest.raises(ValueError, match="always enumerates series"):
        Analyzer(series=False)
    with pytest.raises(ValueError, match="must be True or False"):
        Analyzer(method="dmcss", series="yes")
    assert Analyzer(method="dmcss", series=False).produces_series() is False
    mcs = Analyzer(method="dmcss")
    assert mcs.produces_series() is False
    with pytest.raises(ValueError, match="fragmentation controls require the fragmentation method"):
        mcs.configure_fragmentation(max_cuts=1)
    assert mcs.set_series_enumeration(True) is mcs
    assert mcs.produces_series() is True
    # Accepted while the flag is on: it configures the auxiliary pass.
    mcs.configure_fragmentation(max_cuts=1)
    for smiles, name in (
        ("Cc1ccccc1", "toluene"),
        ("Oc1ccccc1", "phenol"),
        ("c1ccccc1", "benzene"),
        ("Cc1ccc(C)cc1", "p-xylene"),
        ("Cc1cccc(C)c1", "m-xylene"),
    ):
        mcs.add_molecule(smiles, id=name)
    mcs.analyze()
    series = mcs.get_series()
    assert len(series) > 0
    assert all(entry.get_cut_count() == 1 for entry in series)


def test_store_fragment_options_parse_into_a_dict(tmp_path):
    store = mmpa.DuckDBStore(str(tmp_path / "default.duckdb"))
    store.save_analyzer(_phenyl_analyzer())
    assert store.get_fragment_options().to_dict() == {
        "cut_smarts": None,
        "max_cut_bonds": 20,
        "max_cuts": 3,
        "max_heavy_atoms": None,
        "max_rotatable_bonds": None,
        "max_up_enumerations": 1000,
        "min_cuts": 1,
        "ring_perception": "consulted",
        "rotatable_smarts": "[!$([NH]!@C(=O))&!D1&!$(*#*)]-&!@[!$([NH]!@C(=O))&!D1&!$(*#*)]",
    }
    raw = _mmpa._mmpa_ext.DuckDBStore_get_fragment_options(store)
    assert json.dumps(json.loads(raw), sort_keys=True, separators=(",", ":")) == raw

    for series, expected in ((None, {}), (True, 3)):
        mcs = Analyzer(method="dmcss", series=series)
        mcs.add_molecule("Cc1ccccc1", id="toluene")
        mcs.add_molecule("Oc1ccccc1", id="phenol")
        mcs.analyze()
        mcs_store = mmpa.DuckDBStore(str(tmp_path / f"mcs-{series}.duckdb"))
        mcs_store.save_analyzer(mcs)
        options = mcs_store.get_fragment_options()
        # A store without settings reads None where oemmpa read an empty dict.
        if series is None:
            assert options is None
        else:
            assert options.to_dict()["max_cuts"] == expected
    assert mcs_store.get_summary().to_dict()["series_source"] == "dmcss+fragmentation"

    pytest.importorskip("rdkit")  # cut_rgroups converts through RDKit.
    from vallis.chem.mmpa import rgroups_to_recursive_smarts

    converted = (
        Analyzer().configure_fragmentation(cut_rgroups=["*O"]).set_ring_perception_policy("strict")
    )
    converted.add_molecule("Oc1ccccc1", id="phenol")
    converted.add_molecule("Cc1ccccc1", id="toluene")
    converted.analyze()
    converted_store = mmpa.DuckDBStore(str(tmp_path / "converted.duckdb"))
    converted_store.save_analyzer(converted)
    recorded = converted_store.get_fragment_options().to_dict()
    assert recorded["cut_smarts"] == [rgroups_to_recursive_smarts(["*O"])]
    assert recorded["ring_perception"] == "strict"


def test_summary_reports_guessed_rows_beside_the_observed_ones(tmp_path):
    store = mmpa.DuckDBStore(str(tmp_path / "labelled.duckdb"))
    store.save_analyzer(_created_stereocentre_analyzer())
    summary = store.get_summary().to_dict()
    assert list(summary) == [
        "compounds",
        "rules",
        "pairs",
        "rule_environments",
        "rule_environment_statistics",
        "series",
        "series_members",
        "series_variant_members",
        "series_source",
    ]
    assert summary["series_variant_members"] > 0
    assert (
        store.get_summary(True).to_dict()["series_variant_members"]
        == summary["series_variant_members"]
    )
    plain = mmpa.DuckDBStore(str(tmp_path / "plain.duckdb"))
    plain.save_analyzer(_phenyl_analyzer())
    assert plain.get_summary().to_dict()["series_variant_members"] == 0
