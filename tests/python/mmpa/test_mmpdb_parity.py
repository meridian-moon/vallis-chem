"""Parity checks derived from the MMPDB test corpus."""

import csv
import re
import subprocess
import sys
from pathlib import Path

import pytest

from vallis.chem import mmpa

DATA_DIR = Path(__file__).resolve().parents[3] / "tests" / "data" / "mmpa" / "mmpdb"
MMPDB_SUBPROCESS_TIMEOUT_SECONDS = 30
PHASE13_6_CASES_PATH = DATA_DIR / "phase13_6_multicut_hydrogen_cases.tsv"
PHASE13_6_COLUMNS = [
    "case_id",
    "component",
    "reference_api",
    "constant_smiles",
    "target_variable_smiles",
    "mmpdb_result",
    "oemmpa_current_result",
    "decision",
    "notes",
]
PHASE13_6_ALLOWED_DECISIONS = {
    "already_supported",
    "keep_unsupported",
    "keep_existing_connected_boundary",
}

EXPECTED_IDS = [
    "phenol",
    "catechol",
    "2-aminophenol",
    "2-chlorophenol",
    "o-phenylenediamine",
    "amidol",
    "hydroxyquinol",
    "phenylamine",
    "cyclopentanol",
]

EXPECTED_UNORDERED_MMPDB_PAIRS = {
    ("2-aminophenol", "2-chlorophenol"),
    ("2-aminophenol", "amidol"),
    ("2-aminophenol", "catechol"),
    ("2-aminophenol", "cyclopentanol"),
    ("2-aminophenol", "hydroxyquinol"),
    ("2-aminophenol", "o-phenylenediamine"),
    ("2-aminophenol", "phenol"),
    ("2-aminophenol", "phenylamine"),
    ("2-chlorophenol", "amidol"),
    ("2-chlorophenol", "catechol"),
    ("2-chlorophenol", "hydroxyquinol"),
    ("2-chlorophenol", "phenol"),
    ("amidol", "catechol"),
    ("amidol", "cyclopentanol"),
    ("amidol", "hydroxyquinol"),
    ("amidol", "o-phenylenediamine"),
    ("amidol", "phenol"),
    ("amidol", "phenylamine"),
    ("catechol", "hydroxyquinol"),
    ("catechol", "phenol"),
    ("cyclopentanol", "o-phenylenediamine"),
    ("cyclopentanol", "phenylamine"),
    ("hydroxyquinol", "phenol"),
    ("o-phenylenediamine", "phenylamine"),
    ("phenol", "phenylamine"),
}

MMPDB_PHASE9_REFERENCE_COUNTS = {
    "compound": 9,
    "rule": 47,
    "pair": 342,
    "environment_fingerprint": 21,
    "rule_environment": 321,
    "rule_environment_statistics": 533,
    "constant_smiles": 10,
    "property_name": 2,
    "compound_property": 17,
}

MMPDB_PHASE9_REFERENCE_RADIUS_COUNTS = {
    0: 47,
    1: 51,
    2: 53,
    3: 56,
    4: 57,
    5: 57,
}

MMPDB_PHASE9_REFERENCE_STATS_BY_PROPERTY = {
    "MP": 212,
    "MW": 321,
}

# Every entry but environment_fingerprint and the normalized pair count now
# equals the mmpdb reference above. Canonical multi-cut attachment labels closed
# the last gap: before them two spellings of one constant landed in different
# buckets, which cost one rule, one pair and six rule environments.
OEMMPA_PHASE9_OBSERVED_COUNTS = {
    "compound": 9,
    "rule": 47,
    # Physical pairs: one row per distinct (compound1, compound2, rule, constant)
    # identity. Previously the pair table was fanned six-fold across environment
    # radii (342 = 57 x 6); normalized storage keeps the 57 physical rows and
    # derives per-radius membership via constant_environment/rule_environment.
    "pair": 57,
    "environment_fingerprint": 29,
    "rule_environment": 321,
    "rule_environment_statistics": 533,
    "constant_smiles": 10,
    "property_name": 2,
    "compound_property": 17,
}

OEMMPA_PHASE9_OBSERVED_STATS_BY_PROPERTY = {
    "MP": 212,
    "MW": 321,
}


def _unordered_pair_ids(pairs):
    return {
        tuple(sorted((pair.get_source_external_id(), pair.get_target_external_id())))
        for pair in pairs
    }


def _read_mmpdb_smiles_rows():
    rows = []
    with (DATA_DIR / "test_data.smi").open(encoding="utf-8") as handle:
        for line in handle:
            smiles, molecule_id = line.strip().split(maxsplit=1)
            rows.append({"smiles": smiles, "id": molecule_id})
    return rows


def _read_mmpdb_property_rows():
    with (DATA_DIR / "test_data.csv").open(newline="", encoding="utf-8") as handle:
        return {row["ID"]: row for row in csv.DictReader(handle, delimiter="\t")}


def _read_mmpdb_generate_rows():
    with (DATA_DIR / "generate_pyridinol.tsv").open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _read_phase13_6_cases():
    with PHASE13_6_CASES_PATH.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        assert reader.fieldnames == PHASE13_6_COLUMNS
        return list(reader)


def _phase13_6_case(case_id):
    for row in _read_phase13_6_cases():
        if row["case_id"] == case_id:
            return row
    raise AssertionError(f"missing Phase 13.6 case {case_id!r}")


def _tsv_rows(output):
    lines = output.rstrip("\n").splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def _run_mmpdb_python(script, *args):
    # mmpdb is installed beside this interpreter, as mmpdblib.
    return subprocess.run(
        [sys.executable, "-c", script, *args],
        check=True,
        text=True,
        capture_output=True,
        timeout=MMPDB_SUBPROCESS_TIMEOUT_SECONDS,
    )


def _run_mmpdb_cli(*args):
    return _run_mmpdb_python("from mmpdblib.cli import main; main()", *args)


def _mmpdb_weld_smiles(constant_smiles, target_variable_smiles):
    result = _run_mmpdb_python(
        (
            "import sys\n"
            "from mmpdblib.analysis_algorithms import weld_fragments\n"
            "print(weld_fragments(sys.argv[1], sys.argv[2])[0])\n"
        ),
        constant_smiles,
        target_variable_smiles,
    )
    return result.stdout.strip()


@pytest.fixture(scope="module")
def mmpdb_test_database(tmp_path_factory):
    """Build mmpdb's test database from the committed mmpdb test SMILES.

    oemmpa read ``tests/test_data_2019.mmpdb`` from an mmpdb source checkout,
    and the mmpdb package does not ship it. The installed mmpdb indexes the
    same ``test_data.smi`` into a database with the same rules.
    """
    directory = tmp_path_factory.mktemp("mmpdb")
    fragments = directory / "test_data.fragdb"
    database = directory / "test_data.mmpdb"
    _run_mmpdb_cli("--quiet", "fragment", str(DATA_DIR / "test_data.smi"), "-o", str(fragments))
    _run_mmpdb_cli("--quiet", "index", str(fragments), "-o", str(database))
    return database


def _run_mol_mmpa(*args):
    return subprocess.run(
        [sys.executable, "-m", "vallis.chem.mmpa.cli", *args],
        check=True,
        text=True,
        capture_output=True,
    )


def _mmpdb_reference_analyzer(property_names=("MW", "MP")):
    properties_by_id = _read_mmpdb_property_rows()
    analyzer = mmpa.Analyzer()
    report = analyzer.add_molecules_from_smiles_file(DATA_DIR / "test_data.smi")
    assert report.get_rejected_count() == 0

    for molecule_id, row in properties_by_id.items():
        for property_name in property_names:
            value = row[property_name]
            if value != "*":
                analyzer.add_property(molecule_id, property_name, float(value))

    return analyzer.analyze()


def _mmpdb_reference_transform(row, evidence_count=None):
    source_variable = row["from_smiles"]
    target_variable = row["to_smiles"]
    transform = mmpa.Transform(f"{source_variable}>>{target_variable}")
    for pair_index in range(evidence_count or int(row["#pairs"])):
        transform.add_pair(
            mmpa.MatchedPair(
                pair_index + 1,
                pair_index + 2,
                f"mmpdb_source_{row['rule_id']}_{pair_index}",
                f"mmpdb_target_{row['rule_id']}_{pair_index}",
                row["start"],
                row["final"],
                row["constant"],
                source_variable,
                target_variable,
                1,
                int(row["heavies_diff"]),
                0,
            )
        )
    return transform


def _mmpdb_reference_store(property_names=("MW", "MP"), index_mode="mmpdb"):
    analyzer = _mmpdb_reference_analyzer(property_names=property_names)
    return mmpa.DuckDBStore().save_analyzer(analyzer, index_mode=index_mode)


def _rows_with_transform(rows, transform):
    # oemmpa's filter(transform=...). RuleEnvironmentStatisticsList.filter
    # declares a transform argument, but SWIG does not bind it from Python, so
    # the rows of one transform are picked here.
    return [row for row in rows if row.get_transform_smiles() == transform]


def _rdkit_canonical_smiles(smiles):
    pytest.importorskip("rdkit")
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, smiles
    return Chem.MolToSmiles(mol)


def _pair_between(pairs, source_id, target_id):
    for pair in pairs:
        if (
            pair.get_source_external_id() == source_id
            and pair.get_target_external_id() == target_id
        ):
            return pair
    raise AssertionError(f"missing pair {source_id!r} -> {target_id!r}")


def _phase13_6_transform_for_case(row):
    source_variable = "C([*:1])[*:2]"
    return f"{source_variable}>>{row['target_variable_smiles']}"


def _supporting_pair_key(pair):
    row = pair.to_dict()
    return (
        row["source_id"],
        row["target_id"],
        row["constant"],
        row["source_variable"],
        row["target_variable"],
        row["transform"],
        row["cut_count"],
    )


def _supporting_pair_keys_by_environment(store):
    keys_by_environment = {}
    for row in store.get_rule_environment_statistics():
        rule_environment_id = row.get_rule_environment_id()
        if rule_environment_id in keys_by_environment:
            continue
        keys_by_environment[rule_environment_id] = tuple(
            sorted(
                _supporting_pair_key(pair)
                for pair in store.get_pairs_for_rule_environment(rule_environment_id)
            )
        )
    return keys_by_environment


def _rule_environment_statistics_keys(store):
    supporting_pairs = _supporting_pair_keys_by_environment(store)
    return [
        (
            row.get_property_name(),
            row.get_transform_smiles(),
            row.get_radius(),
            row.get_smarts(),
            row.get_pseudo_smiles(),
            row.get_parent_smarts(),
            supporting_pairs[row.get_rule_environment_id()],
        )
        for row in store.get_rule_environment_statistics()
    ]


def _statistics_attachment_classes(store):
    classes = {"single_attachment": 0, "multi_attachment": 0}
    for row in store.get_rule_environment_statistics():
        if "[*:2]" in row.get_from_smiles() or "[*:2]" in row.get_to_smiles():
            classes["multi_attachment"] += 1
        else:
            classes["single_attachment"] += 1
    return classes


def test_mmpdb_reference_data_loads_expected_ids():
    analyzer = mmpa.Analyzer()

    report = analyzer.add_molecules_from_smiles_file(DATA_DIR / "test_data.smi")

    assert list(report.get_accepted_ids()) == EXPECTED_IDS
    assert report.get_accepted_count() == len(EXPECTED_IDS)
    assert report.get_rejected_count() == 0


def test_mmpdb_reference_unique_molecule_pairs_match():
    analyzer = mmpa.Analyzer()
    report = analyzer.add_molecules_from_smiles_file(DATA_DIR / "test_data.smi")
    assert report.get_rejected_count() == 0

    pairs = analyzer.analyze().get_pairs()

    assert _unordered_pair_ids(pairs) == EXPECTED_UNORDERED_MMPDB_PAIRS


def test_mmpdb_reference_properties_can_be_loaded_with_molecules():
    properties_by_id = _read_mmpdb_property_rows()
    rows = []
    for row in _read_mmpdb_smiles_rows():
        property_row = properties_by_id[row["id"]]
        rows.append({**row, "MW": property_row["MW"]})

    analyzer = mmpa.Analyzer()
    report = analyzer.add_molecules_from_dataframe(
        rows,
        smiles_column="smiles",
        id_column="id",
        property_columns=["MW"],
    )
    assert report.get_rejected_count() == 0

    pair = _pair_between(analyzer.analyze().get_pairs(), "phenol", "catechol")

    assert pair.property_delta("MW") == 16.0


def test_mmpdb_generate_reference_products_match_observed_transform_application():
    rows = _read_mmpdb_generate_rows()

    assert [row["to_smiles"] for row in rows] == [
        "[*:1][H]",
        "[*:1]N",
        "[*:1]Cl",
    ]

    for row in rows:
        transform = f"{row['from_smiles']}>>{row['to_smiles']}"
        products = mmpa.apply_variable_transform(row["start"], transform)
        expected = _rdkit_canonical_smiles(row["final"])

        assert expected in {
            _rdkit_canonical_smiles(product)
            for product in products
        }


def test_mmpdb_generate_min_pairs_matches_collection_generation_evidence_filter():
    rows = _read_mmpdb_generate_rows()
    transforms = [_mmpdb_reference_transform(row) for row in rows]

    products = mmpa.generate_products(rows[0]["start"], transforms, min_evidence=2)
    expected_rows = [row for row in rows if int(row["#pairs"]) >= 2]

    observed = {
        (
            _rdkit_canonical_smiles(product.get_smiles()),
            product.get_transform_smiles(),
            product.get_evidence_count(),
        )
        for product in products
    }
    expected = {
        (
            _rdkit_canonical_smiles(row["final"]),
            f"{row['from_smiles']}>>{row['to_smiles']}",
            int(row["#pairs"]),
        )
        for row in expected_rows
    }

    assert observed == expected


def test_phase13_6_multicut_hydrogen_case_table_has_required_decisions():
    rows = _read_phase13_6_cases()

    assert [row["case_id"] for row in rows] == [
        "one_cut_hydrogen_delete",
        "two_cut_disconnected_constant_h_delete",
        "two_cut_connected_constant_h_delete",
        "two_cut_second_label_h_delete",
        "two_cut_no_hydrogen_disconnected_control",
    ]
    for row in rows:
        assert row["decision"] in PHASE13_6_ALLOWED_DECISIONS, row
        assert row["mmpdb_result"], row
        assert row["oemmpa_current_result"], row
        assert row["notes"].endswith("."), row


def test_phase13_6_mmpdb_generate_confirms_one_cut_hydrogen_control(mmpdb_test_database):
    result = _run_mmpdb_cli(
        "--quiet",
        "generate",
        "--smiles",
        "c1cccnc1O",
        str(mmpdb_test_database),
    )
    rows = _tsv_rows(result.stdout)
    hydrogen_row = next(
        row
        for row in rows
        if row["from_smiles"] == "[*:1]O" and row["to_smiles"] == "[*:1][H]"
    )
    case = _phase13_6_case("one_cut_hydrogen_delete")

    assert hydrogen_row["constant"] == case["constant_smiles"]
    assert hydrogen_row["final"] == case["mmpdb_result"]
    assert hydrogen_row["#pairs"] == "4"


def test_phase13_6_mmpdb_lower_level_weld_cases_match_decision_table():
    weld_rows = [
        row
        for row in _read_phase13_6_cases()
        if row["component"] == "weld"
    ]
    assert [row["case_id"] for row in weld_rows] == [
        "two_cut_disconnected_constant_h_delete",
        "two_cut_connected_constant_h_delete",
        "two_cut_second_label_h_delete",
        "two_cut_no_hydrogen_disconnected_control",
    ]

    for row in weld_rows:
        assert (
            _mmpdb_weld_smiles(
                row["constant_smiles"],
                row["target_variable_smiles"],
            )
            == row["mmpdb_result"]
        )


def test_mmpdb_generate_multi_cut_hydrogen_boundary_is_explicitly_unsupported():
    unsupported_rows = [
        row
        for row in _read_phase13_6_cases()
        if row["oemmpa_current_result"] == "strict_error_permissive_skip"
    ]
    assert unsupported_rows

    for row in unsupported_rows:
        transform = _phase13_6_transform_for_case(row)
        escaped_target = re.escape(row["target_variable_smiles"])
        error = rf"variable transform components must be connected: {escaped_target}"

        # The error is an InvalidQueryError, which is a ValueError.
        with pytest.raises(ValueError, match=error):
            mmpa.build_variable_transform_smirks(transform)

        unsupported = mmpa.Transform(transform)
        assert len(mmpa.generate_products("CCO", [unsupported], min_evidence=0)) == 0

        with pytest.raises(ValueError, match=error):
            mmpa.generate_products(
                "CCO",
                [unsupported],
                min_evidence=0,
                skip_unsupported=False,
            )


def test_mmpdb_reference_mw_statistics_match_supported_transform_rows():
    analyzer = _mmpdb_reference_analyzer(property_names=("MW",))

    statistics = mmpa.compute_transform_statistics(analyzer.get_transforms(), "MW")

    chlorine = statistics["[*:1]O>>[*:1]Cl"]
    assert chlorine.count == 1
    assert chlorine.avg == pytest.approx(18.5)
    assert chlorine.std is None
    assert chlorine.min == pytest.approx(18.5)
    assert chlorine.q1 == pytest.approx(18.5)
    assert chlorine.median == pytest.approx(18.5)
    assert chlorine.q3 == pytest.approx(18.5)
    assert chlorine.max == pytest.approx(18.5)

    amine = statistics["[*:1]O>>[*:1]N"]
    assert amine.count == 3
    assert amine.avg == pytest.approx(-1.0)
    assert amine.std == pytest.approx(0.0)
    assert amine.skewness == pytest.approx(0.0)
    assert amine.min == pytest.approx(-1.0)
    assert amine.q1 == pytest.approx(-1.0)
    assert amine.median == pytest.approx(-1.0)
    assert amine.q3 == pytest.approx(-1.0)
    assert amine.max == pytest.approx(-1.0)
    assert amine.paired_t == pytest.approx(100000000.0)


def test_mmpdb_reference_mp_statistics_preserve_directional_moments():
    analyzer = _mmpdb_reference_analyzer(property_names=("MP",))

    statistics = mmpa.compute_transform_statistics(analyzer.get_transforms(), "MP")
    amine = statistics["[*:1]O>>[*:1]N"]

    assert amine.count == 3
    assert amine.avg == pytest.approx(-16.6666666667)
    assert amine.std == pytest.approx(75.2351868033)
    assert amine.kurtosis == pytest.approx(-1.5)
    # MMPDB can report this row through a reversed stored rule and negates
    # averages/quartiles but not shape statistics. OEMMPA recomputes from the
    # requested directional deltas, so these signs are intentionally directional.
    assert amine.skewness == pytest.approx(0.33764150595)
    assert amine.min == pytest.approx(-72.0)
    assert amine.q1 == pytest.approx(-65.75)
    assert amine.median == pytest.approx(-47.0)
    assert amine.q3 == pytest.approx(40.0)
    assert amine.max == pytest.approx(69.0)
    assert amine.paired_t == pytest.approx(-0.383696973265)
    assert amine.p_value == pytest.approx(0.738151698615)


def test_mmpdb_phase9_reference_counts_are_known():
    assert MMPDB_PHASE9_REFERENCE_COUNTS["rule_environment"] == 321
    assert sum(MMPDB_PHASE9_REFERENCE_RADIUS_COUNTS.values()) == 321
    assert sum(MMPDB_PHASE9_REFERENCE_STATS_BY_PROPERTY.values()) == 533


def test_oemmpa_phase9_storage_uses_environment_pair_rows_for_mmpdb_fixture():
    analyzer = _mmpdb_reference_analyzer(property_names=("MW", "MP"))
    store = mmpa.DuckDBStore().save_analyzer(analyzer)

    tables = [
        "compound",
        "rule",
        "pair",
        "environment_fingerprint",
        "rule_environment",
        "rule_environment_statistics",
        "constant_smiles",
        "property_name",
        "compound_property",
    ]
    observed_counts = {table: store.get_row_count(table) for table in tables}
    summary = store.get_summary(recount=True).to_dict()

    assert observed_counts == OEMMPA_PHASE9_OBSERVED_COUNTS
    # Counted from the analyzer's own labelled view, never from the store the
    # summary below is read from.
    guessed_compounds = sum(
        label != "none"
        for series in analyzer.get_series(mmpa.SeriesSelection(include_up_enumerated=True))
        for member in series.get_members()
        for label in member.get_enumeration_label_names()
    )
    assert summary == {
        "compounds": observed_counts["compound"],
        "rules": observed_counts["rule"],
        "pairs": observed_counts["pair"],
        "rule_environments": observed_counts["rule_environment"],
        "rule_environment_statistics": observed_counts[
            "rule_environment_statistics"
        ],
        "series": 10,
        "series_members": 36,
        "series_variant_members": guessed_compounds,
        "series_source": "fragmentation",
    }
    assert {
        "MW": store.get_rule_environment_statistics_count("MW"),
        "MP": store.get_rule_environment_statistics_count("MP"),
    } == OEMMPA_PHASE9_OBSERVED_STATS_BY_PROPERTY
    assert observed_counts["compound"] == MMPDB_PHASE9_REFERENCE_COUNTS["compound"]
    assert observed_counts["compound_property"] == MMPDB_PHASE9_REFERENCE_COUNTS[
        "compound_property"
    ]
    # Physical-pair meaning after normalization: the pair table holds one row
    # per distinct stored pair (57 == len(store.get_pairs())), no longer fanned
    # across radii. analyzer.get_pairs() is 114 (both directional orientations);
    # the mmpdb-mode store dedups them 2:1, asserted below.
    assert observed_counts["pair"] == len(store.get_pairs())
    assert observed_counts["rule_environment"] >= observed_counts["rule"]
    assert len(store.get_pairs()) * 2 == len(analyzer.get_pairs())
    assert observed_counts != MMPDB_PHASE9_REFERENCE_COUNTS


def test_mmpdb_phase9_count_surplus_is_unique_openeye_native_rows():
    analyzer = _mmpdb_reference_analyzer(property_names=("MW", "MP"))
    store = mmpa.DuckDBStore().save_analyzer(analyzer, index_mode="openeye-native")

    statistics_keys = _rule_environment_statistics_keys(store)
    supporting_pair_keys = _supporting_pair_keys_by_environment(store)

    assert store.get_row_count("compound") == MMPDB_PHASE9_REFERENCE_COUNTS["compound"]
    assert store.get_row_count("compound_property") == MMPDB_PHASE9_REFERENCE_COUNTS[
        "compound_property"
    ]
    assert len(statistics_keys) == store.get_row_count("rule_environment_statistics")
    assert len(statistics_keys) == len(set(statistics_keys))
    assert all(len(keys) == len(set(keys)) for keys in supporting_pair_keys.values())
    assert len(store.get_pairs()) == len(analyzer.get_pairs())

    attachment_classes = _statistics_attachment_classes(store)
    assert attachment_classes == {
        "single_attachment": 960,
        "multi_attachment": 106,
    }


def test_mmpdb_phase10_rule_environment_statistics_expose_transform_metadata():
    store = _mmpdb_reference_store(property_names=("MW", "MP"))

    mw_rows = store.get_rule_environment_statistics("MW")
    chlorine_to_oxygen = _rows_with_transform(mw_rows, "[*:1]Cl>>[*:1]O")

    assert len(chlorine_to_oxygen) == 6
    assert {row.get_radius() for row in chlorine_to_oxygen} == set(range(6))
    assert {row.get_from_smiles() for row in chlorine_to_oxygen} == {"[*:1]Cl"}
    assert {row.get_to_smiles() for row in chlorine_to_oxygen} == {"[*:1]O"}
    assert {row.get_count() for row in chlorine_to_oxygen} == {1}
    assert {row.get_avg() for row in chlorine_to_oxygen} == {-18.5}
    assert all(row.get_smarts() and row.get_pseudo_smiles() for row in chlorine_to_oxygen)

    mp_prediction = mmpa.predict_rule_environment_delta(
        store.get_rule_environment_statistics("MP"),
        "[*:1]Cl>>[*:1]O",
        mmpa.RuleSelection(),
        1.23,
    )
    assert mp_prediction.predicted_delta == pytest.approx(97.0)
    assert mp_prediction.predicted_value == pytest.approx(98.23)


def test_mmpdb_phase10_rule_environment_filters_cover_min_pairs_where_and_score():
    store = _mmpdb_reference_store(property_names=("MW",))
    rows = store.get_rule_environment_statistics("MW")

    def nitrogen_to_oxygen(**selection):
        selected = rows.filter(mmpa.RuleSelection(**selection))
        return _rows_with_transform(selected, "[*:1]N>>[*:1]O")

    assert {row.get_count() for row in nitrogen_to_oxygen(min_pairs=3)} == {3}
    assert {row.get_count() for row in nitrogen_to_oxygen(where="count > 2")} == {3}
    assert nitrogen_to_oxygen(where="count > 3") == []
    assert {row.get_radius() for row in nitrogen_to_oxygen(min_radius=0, max_radius=1)} == {0, 1}

    smallest_radius = mmpa.predict_rule_environment_delta(
        rows,
        "[*:1]N>>[*:1]O",
        mmpa.RuleSelection(score="smallest-radius"),
    )
    largest_count = mmpa.predict_rule_environment_delta(
        rows,
        "[*:1]N>>[*:1]O",
        mmpa.RuleSelection(score="largest-count"),
    )

    assert smallest_radius.radius == 0
    assert smallest_radius.count == 3
    assert largest_count.count == 3
    assert largest_count.predicted_delta == pytest.approx(1.0)

    with pytest.raises(KeyError, match=r"\[\*:1\]N>>\[\*:1\]O"):
        mmpa.predict_rule_environment_delta(
            rows,
            "[*:1]N>>[*:1]O",
            mmpa.RuleSelection(where="count > 10"),
        )


def test_mmpdb_phase10_query_environment_matching_uses_source_smiles_context():
    store = _mmpdb_reference_store(property_names=("MW",), index_mode="openeye-native")

    radius_one_matches = mmpa.find_query_environments(
        store,
        "c1cccnc1O",
        selection=mmpa.RuleSelection(
            property_name="MW",
            min_radius=1,
            max_radius=1,
        ),
    )
    by_transform = {
        match.statistics.get_transform_smiles(): match.statistics
        for match in radius_one_matches
    }

    assert set(by_transform) == {
        "[*:1]O>>[*:1]Cl",
        "[*:1]O>>[*:1][H]",
        "[*:1]O>>[*:1]N",
    }
    assert by_transform["[*:1]O>>[*:1]Cl"].get_avg() == pytest.approx(18.5)
    assert by_transform["[*:1]O>>[*:1][H]"].get_avg() == pytest.approx(-16.0)
    assert by_transform["[*:1]O>>[*:1]N"].get_avg() == pytest.approx(-1.0)

    assert (
        len(
            mmpa.find_query_environments(
                store,
                "c1cccnc1O",
                selection=mmpa.RuleSelection(property_name="MW", min_radius=2),
            )
        )
        == 0
    )


def test_mmpdb_phase10_query_environment_matching_applies_selection_options():
    store = _mmpdb_reference_store(property_names=("MW",), index_mode="openeye-native")

    matches = mmpa.find_query_environments(
        store,
        "c1cccnc1O",
        selection=mmpa.RuleSelection(
            property_name="MW",
            min_pairs=3,
            where="count > 2",
            score=" -min-radius",
        ),
    )

    by_transform = {
        match.statistics.get_transform_smiles(): match.statistics
        for match in matches
    }

    assert set(by_transform) == {
        "[*:1]O>>[*:1][H]",
        "[*:1]O>>[*:1]N",
    }
    assert by_transform["[*:1]O>>[*:1][H]"].get_radius() == 0
    assert by_transform["[*:1]O>>[*:1][H]"].get_count() == 4
    assert by_transform["[*:1]O>>[*:1]N"].get_radius() == 0
    assert by_transform["[*:1]O>>[*:1]N"].get_count() == 3


def test_mmpdb_phase10_smarts_substructure_filtering_uses_target_fragment():
    store = _mmpdb_reference_store(property_names=("MW",), index_mode="openeye-native")

    chlorine_matches = mmpa.find_query_environments(
        store,
        "c1cccnc1O",
        selection=mmpa.RuleSelection(
            property_name="MW",
            min_radius=0,
            max_radius=1,
            variable_smarts="Cl",
        ),
    )
    assert {match.statistics.get_to_smiles() for match in chlorine_matches} == {"[*:1]Cl"}
    assert {match.statistics.get_transform_smiles() for match in chlorine_matches} == {
        "[*:1]O>>[*:1]Cl"
    }

    nitrogen_matches = mmpa.find_query_environments(
        store,
        "c1cccnc1O",
        property_name="MW",
        min_radius=0,
        max_radius=1,
        variable_smarts="N",
    )
    assert {match.statistics.get_to_smiles() for match in nitrogen_matches} == {"[*:1]N"}
    assert {match.statistics.get_transform_smiles() for match in nitrogen_matches} == {
        "[*:1]O>>[*:1]N"
    }


def test_mmpdb_phase10_reference_based_prediction_matches_supported_transform():
    store = _mmpdb_reference_store(property_names=("MW",))

    prediction = mmpa.predict_query_property_delta(
        store,
        smiles="c1cccnc1O",
        reference="Clc1ccccn1",
        property_name="MW",
        value=20.1,
    )

    assert prediction.transform == "[*:1]Cl>>[*:1]O"
    assert prediction.predicted_delta == pytest.approx(-18.5)
    assert prediction.predicted_value == pytest.approx(1.6)
    assert prediction.radius == 1
    assert prediction.count == 1
    assert prediction.query_environment.get_variable_smiles() == "[*:1]O"
    assert prediction.reference_environment.get_variable_smiles() == "[*:1]Cl"

    pairs = store.get_pairs_for_rule_environment(prediction.rule_environment_id)
    assert len(pairs) == 1
    assert pairs[0].get_transform_smiles() == prediction.transform
    assert pairs[0].property_delta("MW") == pytest.approx(-18.5)

    with pytest.raises(KeyError, match=r"\[\*:1\]Cl>>\[\*:1\]O"):
        mmpa.predict_query_property_delta(
            store,
            smiles="c1cccnc1O",
            reference="Clc1ccccn1",
            property_name="MW",
            where="count > 10",
        )


def test_mmpdb_phase10_prediction_details_expose_selected_rule_pairs():
    store = _mmpdb_reference_store(property_names=("MW",))
    prediction = mmpa.predict_rule_environment_delta(
        store.get_rule_environment_statistics("MW"),
        "[*:1]Cl>>[*:1]O",
    )
    pairs = store.get_pairs_for_rule_environment(prediction.rule_environment_id)

    assert prediction.predicted_delta == pytest.approx(-18.5)
    assert prediction.radius == 5
    assert len(pairs) == 1
    assert pairs[0].get_source_external_id() == "2-chlorophenol"
    assert pairs[0].get_target_external_id() == "catechol"
    assert pairs[0].get_transform_smiles() == "[*:1]Cl>>[*:1]O"
    assert pairs[0].property_delta("MW") == pytest.approx(-18.5)


def test_mmpdb_hydrogen_deletion_transform_is_supported():
    analyzer = _mmpdb_reference_analyzer(property_names=("MW",))

    statistics = mmpa.compute_transform_statistics(analyzer.get_transforms(), "MW")

    hydrogen_deletion = statistics["[*:1]O>>[*:1][H]"]
    assert hydrogen_deletion.count == 4
    assert hydrogen_deletion.avg == pytest.approx(-16.0)
    assert hydrogen_deletion.std == pytest.approx(0.0)


def test_mmpdb_hydrogen_deletion_matches_reference_query_at_radius_one():
    store = _mmpdb_reference_store(property_names=("MW",))

    matches = mmpa.find_query_environments(
        store,
        "c1cccnc1O",
        selection=mmpa.RuleSelection(
            property_name="MW",
            min_radius=1,
            max_radius=1,
        ),
    )
    by_transform = {
        match.statistics.get_transform_smiles(): match.statistics
        for match in matches
    }

    hydrogen = by_transform["[*:1]O>>[*:1][H]"]
    assert hydrogen.get_radius() == 1
    assert hydrogen.get_avg() == pytest.approx(-16.0)


def test_mmpdb_hydrogen_deletion_does_not_match_reference_query_at_radius_two():
    store = _mmpdb_reference_store(property_names=("MW",))

    matches = mmpa.find_query_environments(
        store,
        "c1cccnc1O",
        selection=mmpa.RuleSelection(
            property_name="MW",
            min_radius=2,
            max_radius=2,
        ),
    )

    assert {
        match.statistics.get_transform_smiles()
        for match in matches
    }.isdisjoint({"[*:1]O>>[*:1][H]"})


def test_mmpdb_hydrogen_deletion_mp_delta_matches_reference_fixture_when_present():
    store = _mmpdb_reference_store(property_names=("MP",))
    rows = _rows_with_transform(
        store.get_rule_environment_statistics("MP").filter(
            mmpa.RuleSelection(min_radius=1, max_radius=1)
        ),
        "[*:1]O>>[*:1][H]",
    )
    if not rows:
        pytest.skip("MMPDB reference fixture does not provide MP for O>>H")

    assert rows[0].get_avg() == pytest.approx(-93.0)


def test_mmpdb_hydrogen_reference_prediction_matches_deletion_delta():
    store = _mmpdb_reference_store(property_names=("MW",), index_mode="openeye-native")

    prediction = mmpa.predict_query_property_delta(
        store,
        smiles="c1cccnc1O",
        reference="c1ccncc1",
        property_name="MW",
        value=20.1,
        selection=mmpa.RuleSelection(
            property_name="MW",
            min_radius=1,
            max_radius=1,
            min_pairs=1,
        ),
    )

    assert prediction.transform == "[*:1][H]>>[*:1]O"
    assert prediction.predicted_delta == pytest.approx(16.0)
    assert prediction.predicted_value == pytest.approx(36.1)


def test_mmpdb_hydrogen_reference_prediction_matches_insertion_delta():
    store = _mmpdb_reference_store(property_names=("MW",))

    prediction = mmpa.predict_query_property_delta(
        store,
        smiles="c1ccncc1",
        reference="c1cccnc1O",
        property_name="MW",
        selection=mmpa.RuleSelection(
            property_name="MW",
            min_radius=1,
            max_radius=1,
            min_pairs=1,
        ),
    )

    assert prediction.transform == "[*:1]O>>[*:1][H]"
    assert prediction.predicted_delta == pytest.approx(-16.0)


def test_mmpdb_hydrogen_reference_prediction_rejects_unrelated_reference():
    store = _mmpdb_reference_store(property_names=("MW",))

    with pytest.raises(KeyError):
        mmpa.predict_query_property_delta(
            store,
            smiles="c1cccnc1O",
            reference="c1ccccc1",
            property_name="MW",
            selection=mmpa.RuleSelection(
                property_name="MW",
                min_radius=1,
                max_radius=1,
                min_pairs=1,
            ),
        )


def test_cli_refresh_stats_accepts_mmpdb_property_file_conventions():
    result = _run_mol_mmpa(
        "refresh-stats",
        "--smiles",
        str(DATA_DIR / "test_data.smi"),
        "--properties",
        str(DATA_DIR / "test_data.csv"),
        "--property",
        "MW",
    )

    rows = _tsv_rows(result.stdout)
    by_transform = {row["transform"]: row for row in rows}

    assert by_transform["[*:1]O>>[*:1]Cl"]["count"] == "1"
    assert by_transform["[*:1]O>>[*:1]Cl"]["avg"] == "18.5"
    assert by_transform["[*:1]O>>[*:1]N"]["count"] == "3"
    assert by_transform["[*:1]O>>[*:1]N"]["avg"] == "-1"
    assert by_transform["[*:1]O>>[*:1]N"]["paired_t"] == "1e+08"


def test_cli_predict_matches_mmpdb_predict_basic_examples():
    mw_result = _run_mol_mmpa(
        "predict",
        "--smiles",
        str(DATA_DIR / "test_data.smi"),
        "--properties",
        str(DATA_DIR / "test_data.csv"),
        "--property",
        "MW",
        "--transform",
        "[*:1]Cl>>[*:1]O",
    )
    mp_result = _run_mol_mmpa(
        "predict",
        "--smiles",
        str(DATA_DIR / "test_data.smi"),
        "--properties",
        str(DATA_DIR / "test_data.csv"),
        "--property",
        "MP",
        "--transform",
        "[*:1]Cl>>[*:1]O",
    )

    assert _tsv_rows(mw_result.stdout)[0]["predicted_delta"] == "-18.5"
    assert _tsv_rows(mp_result.stdout)[0]["predicted_delta"] == "97"
