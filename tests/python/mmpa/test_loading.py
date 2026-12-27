"""Tests for loading molecules from Python rows, dataframes and SMILES files.

oemmpa's tests of the SMILES-file reader's delimiters, headers and gzip moved
to the C++ tests of Analyzer::AddMoleculesFromSmilesFile; the ones here check
the Python arguments that reach it.
"""

import csv
from pathlib import Path

import pytest

from vallis.chem import mmpa

DATA_DIR = Path(__file__).resolve().parents[2] / "data" / "mmpa"


def _pair_between(pairs, source_id, target_id):
    for pair in pairs:
        if (pair.get_source_external_id(), pair.get_target_external_id()) == (source_id, target_id):
            return pair
    raise AssertionError(f"missing pair {source_id!r} -> {target_id!r}")


def _read_property_rows():
    with (DATA_DIR / "mmpa_properties.csv").open(newline="") as handle:
        return list(csv.DictReader(handle))


def test_add_molecules_accepts_tuples_and_reports_facade_ids():
    analyzer = mmpa.Analyzer()

    report = analyzer.add_molecules(
        [
            ("Cc1ccccc1", "toluene"),
            ("Oc1ccccc1", None),
        ]
    )

    assert isinstance(report, mmpa.LoadReport)
    assert report.get_accepted_count() == 2
    assert report.get_rejected_count() == 0
    accepted_ids = report.get_accepted_ids()
    assert accepted_ids[0] == "toluene"
    assert accepted_ids[1].startswith("molecule_")

    generated_id = accepted_ids[1]
    analyzer.add_property("toluene", "pIC50", 6.0)
    analyzer.add_property(generated_id, "pIC50", 7.0)

    pair = _pair_between(analyzer.analyze().get_pairs(), "toluene", generated_id)
    assert pair.property_delta("pIC50") == pytest.approx(1.0)


def test_add_molecules_from_file_reads_whitespace_smiles_id_files():
    analyzer = mmpa.Analyzer()

    report = analyzer.add_molecules_from_smiles_file(DATA_DIR / "mmpa_smiles.smi")

    assert report.get_accepted_ids() == ("toluene", "phenol", "aniline")
    assert report.get_accepted_count() == 3
    assert report.get_rejected_count() == 0
    pair = _pair_between(analyzer.analyze().get_pairs(), "toluene", "phenol")
    assert pair.get_transform_smiles()


def test_add_molecules_records_rejected_rows_and_continues():
    analyzer = mmpa.Analyzer()

    report = analyzer.add_molecules(
        [
            ("Cc1ccccc1", "toluene"),
            ("not-a-smiles", "bad"),
            ("Oc1ccccc1", "phenol"),
        ]
    )

    assert report.get_accepted_ids() == ("toluene", "phenol")
    assert report.get_accepted_count() == 2
    assert report.get_rejected_count() == 1
    errors = report.get_errors()
    assert len(errors) == 1
    assert isinstance(errors[0], mmpa.LoadError)
    assert errors[0].row == 2
    assert "bad" in errors[0].message or "smiles" in errors[0].message.lower()
    pair = _pair_between(analyzer.analyze().get_pairs(), "toluene", "phenol")
    assert pair.get_transform_smiles()


def _assert_one_rejected_row(report, row, accepted_ids):
    assert report.get_accepted_ids() == accepted_ids
    assert report.get_rejected_count() == 1
    error = report.get_errors()[0]
    assert error.row == row
    assert "not-a-smiles" in error.message or "smiles" in error.message.lower()


def test_add_molecules_records_rejected_rows_in_analyzer_load_report():
    analyzer = mmpa.Analyzer()

    analyzer.add_molecules([("Cc1ccccc1", "toluene"), ("not-a-smiles", "bad"), "Oc1ccccc1"])

    _assert_one_rejected_row(analyzer.get_load_report(), 2, ("toluene", "molecule_1"))


def test_add_molecules_iterator_errors_propagate():
    # oemmpa's add_molecules let a failing iterable's error escape; only the
    # dataframe loaders record it as a row.
    def rows():
        yield "Cc1ccccc1"
        raise RuntimeError("late iterator failure")

    analyzer = mmpa.Analyzer()

    with pytest.raises(RuntimeError, match="late iterator failure"):
        analyzer.add_molecules(rows())
    assert analyzer.get_load_report().get_accepted_ids() == ("molecule_1",)


def test_analyze_dataframe_records_rejected_rows_in_analyzer_load_report():
    frame = {
        "smiles": ["Cc1ccccc1", "Oc1ccccc1", "not-a-smiles"],
        "id": ["toluene", "phenol", "bad"],
        "pIC50": [6.0, 7.0, 5.0],
    }

    analyzer = mmpa.analyze_dataframe(frame, smiles="smiles", id="id", properties=["pIC50"])

    _assert_one_rejected_row(analyzer.get_load_report(), 3, ("toluene", "phenol"))
    assert len(analyzer.get_pairs()) == 2


def test_add_molecules_from_dataframe_loads_mapping_of_columns_and_properties():
    rows = _read_property_rows()
    frame = {
        "smiles": [row["smiles"] for row in rows],
        "id": [row["id"] for row in rows],
        "pIC50": [row["pIC50"] for row in rows],
        "logD": [row["logD"] for row in rows],
    }
    analyzer = mmpa.Analyzer()

    report = analyzer.add_molecules_from_dataframe(
        frame,
        smiles_column="smiles",
        id_column="id",
        property_columns=["pIC50", "logD"],
    )

    assert report.get_accepted_ids() == ("toluene", "phenol", "aniline")
    assert report.get_accepted_count() == 3
    assert report.get_rejected_count() == 0

    pair = _pair_between(analyzer.analyze().get_pairs(), "toluene", "phenol")
    assert pair.property_delta("pIC50") == pytest.approx(1.0)
    assert pair.property_delta("logD") == pytest.approx(-1.2)


def test_add_molecules_from_dataframe_supports_pandas_like_iterrows():
    class PandasLikeFrame:
        def iterrows(self):
            yield 10, {"smiles": "Cc1ccccc1", "id": "toluene", "pIC50": 6.0}
            yield 20, {"smiles": "Oc1ccccc1", "id": "phenol", "pIC50": 7.0}

    analyzer = mmpa.Analyzer()

    report = analyzer.add_molecules_from_dataframe(
        PandasLikeFrame(),
        smiles_column="smiles",
        id_column="id",
        property_columns=["pIC50"],
    )

    assert report.get_accepted_ids() == ("toluene", "phenol")
    assert report.get_accepted_count() == 2
    pair = _pair_between(analyzer.analyze().get_pairs(), "toluene", "phenol")
    assert pair.property_delta("pIC50") == pytest.approx(1.0)


def test_add_molecules_from_dataframe_supports_polars_like_iter_rows():
    class PolarsLikeFrame:
        columns = ("smiles", "pIC50")

        def iter_rows(self):
            yield ("Cc1ccccc1", 6.0)
            yield ("Oc1ccccc1", 7.0)

    analyzer = mmpa.Analyzer()

    report = analyzer.add_molecules_from_dataframe(
        PolarsLikeFrame(),
        smiles_column="smiles",
        property_columns=["pIC50"],
    )

    accepted_ids = report.get_accepted_ids()
    assert report.get_accepted_count() == 2
    assert accepted_ids[0].startswith("molecule_")
    assert accepted_ids[1].startswith("molecule_")
    assert accepted_ids[0] != accepted_ids[1]

    pair = _pair_between(analyzer.analyze().get_pairs(), accepted_ids[0], accepted_ids[1])
    assert pair.property_delta("pIC50") == pytest.approx(1.0)


def test_dataframe_property_failures_are_reported_without_accepting_molecule():
    frame = [
        {"smiles": "Cc1ccccc1", "id": "toluene", "pIC50": "6.0"},
        {"smiles": "Oc1ccccc1", "id": "phenol", "pIC50": "not-numeric"},
    ]
    analyzer = mmpa.Analyzer()

    report = analyzer.add_molecules_from_dataframe(
        frame,
        smiles_column="smiles",
        id_column="id",
        property_columns=["pIC50"],
    )

    assert report.get_accepted_ids() == ("toluene",)
    assert report.get_accepted_count() == 1
    assert report.get_rejected_count() == 1
    assert report.get_errors()[0].row == 2
    assert "pIC50" in report.get_errors()[0].message


def test_dataframe_iterator_errors_preserve_already_accepted_rows():
    class FailingFrame:
        def iterrows(self):
            yield 10, {"smiles": "Cc1ccccc1", "id": "toluene"}
            raise RuntimeError("late iterator failure")

    analyzer = mmpa.Analyzer()

    report = analyzer.add_molecules_from_dataframe(
        FailingFrame(),
        smiles_column="smiles",
        id_column="id",
    )

    assert report.get_accepted_ids() == ("toluene",)
    assert report.get_accepted_count() == 1
    assert report.get_rejected_count() == 1
    assert report.get_errors()[0].row == 2
    assert "late iterator failure" in report.get_errors()[0].message
    assert analyzer.get_load_report().get_errors()[0].row == 2


def test_dataframe_missing_explicit_id_column_rejects_rows():
    analyzer = mmpa.Analyzer()

    report = analyzer.add_molecules_from_dataframe(
        {"smiles": ["Cc1ccccc1"]},
        smiles_column="smiles",
        id_column="missing_id",
    )

    assert report.get_accepted_count() == 0
    assert report.get_rejected_count() == 1
    assert "missing_id" in report.get_errors()[0].message


def test_dataframe_blank_explicit_id_value_rejects_row():
    analyzer = mmpa.Analyzer()

    report = analyzer.add_molecules_from_dataframe(
        {
            "smiles": ["Cc1ccccc1"],
            "id": [""],
        },
        smiles_column="smiles",
        id_column="id",
    )

    assert report.get_accepted_count() == 0
    assert report.get_rejected_count() == 1
    assert "id" in report.get_errors()[0].message


def test_dataframe_missing_property_column_rejects_without_mutating_analyzer():
    analyzer = mmpa.Analyzer()

    report = analyzer.add_molecules_from_dataframe(
        {
            "smiles": ["Cc1ccccc1"],
            "id": ["toluene"],
        },
        smiles_column="smiles",
        id_column="id",
        property_columns=["pIC50"],
    )

    assert report.get_accepted_count() == 0
    assert report.get_rejected_count() == 1
    assert "pIC50" in report.get_errors()[0].message

    analyzer.add_molecule("Oc1ccccc1", id="phenol")
    assert len(analyzer.analyze().get_pairs()) == 0


def test_dataframe_invalid_property_value_rejects_without_mutating_analyzer():
    analyzer = mmpa.Analyzer()

    report = analyzer.add_molecules_from_dataframe(
        {
            "smiles": ["Cc1ccccc1"],
            "id": ["toluene"],
            "pIC50": ["6.0"],
            "logD": ["not-numeric"],
        },
        smiles_column="smiles",
        id_column="id",
        property_columns=["pIC50", "logD"],
    )

    assert report.get_accepted_count() == 0
    assert report.get_rejected_count() == 1
    assert "logD" in report.get_errors()[0].message

    analyzer.add_molecule("Oc1ccccc1", id="phenol")
    assert len(analyzer.analyze().get_pairs()) == 0


def test_load_report_counts_are_derived_from_rows():
    report = mmpa.LoadReport()
    report.record_accepted("toluene")
    assert report.get_accepted_count() == 1
    assert report.get_rejected_count() == 0

    report.record_accepted("phenol")
    report.record_rejected(3, "bad row")

    assert report.get_accepted_count() == 2
    assert report.get_rejected_count() == 1

    with pytest.raises(TypeError):
        mmpa.LoadReport(accepted_count=99)  # pyright: ignore[reportCallIssue]


def test_add_molecules_from_file_default_whitespace_generates_ids_for_missing_ids(tmp_path):
    smiles_path = tmp_path / "single_column.smi"
    smiles_path.write_text("Cc1ccccc1\nOc1ccccc1\n", encoding="utf-8")
    analyzer = mmpa.Analyzer()

    report = analyzer.add_molecules_from_smiles_file(smiles_path)

    assert report.get_accepted_ids() == ("molecule_1", "molecule_2")
    assert report.get_rejected_count() == 0


def test_add_molecules_from_file_rejects_unknown_delimiter():
    analyzer = mmpa.Analyzer()

    with pytest.raises(ValueError, match="unsupported SMILES file delimiter: pipe"):
        analyzer.add_molecules_from_smiles_file(
            DATA_DIR / "mmpdb" / "fragment" / "space.smi",
            delimiter="pipe",
        )


# Added for the vallis-chem port.


@pytest.mark.parametrize(
    ("delimiter", "row", "expected_id"),
    [
        ("whitespace", "Cc1ccccc1 toluene one", "toluene"),
        ("space", "Cc1ccccc1 toluene one", "toluene"),
        ("tab", "Cc1ccccc1\ttoluene one", "toluene one"),
        ("comma", "Cc1ccccc1,toluene one", "toluene one"),
        ("to-eol", "Cc1ccccc1 toluene\tone", "toluene\tone"),
    ],
)
def test_add_molecules_from_smiles_file_passes_each_delimiter(
    tmp_path, delimiter, row, expected_id
):
    smiles_path = tmp_path / "molecules.smi"
    smiles_path.write_text(f"smiles id\n{row}\n", encoding="utf-8")
    analyzer = mmpa.Analyzer()

    report = analyzer.add_molecules_from_smiles_file(
        smiles_path, delimiter=delimiter, has_header=True
    )

    assert report.get_accepted_ids() == (expected_id,)


def test_add_molecules_from_smiles_file_missing_file_raises_file_not_found(tmp_path):
    analyzer = mmpa.Analyzer()

    with pytest.raises(FileNotFoundError):
        analyzer.add_molecules_from_smiles_file(tmp_path / "absent.smi")
