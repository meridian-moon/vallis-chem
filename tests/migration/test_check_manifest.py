"""Tests for the migration manifest reconciliation script."""

import importlib
import json
import sys
from pathlib import Path

import pytest

SCRIPTS_DIR = Path(__file__).resolve().parents[2] / "scripts" / "migration"
sys.path.insert(0, str(SCRIPTS_DIR))
check_manifest = importlib.import_module("check_manifest")

BASELINE_HEADER = "source\ttest_id\toutcome\n"
DISPOSITION_HEADER = "source\told_test_id\tdestination\tnew_test_ids\tstage\treason\n"


def write_baseline(path: Path, rows: list[tuple[str, str, str]]) -> Path:
    """Write a baseline TSV with a header row.

    :param path: File to write.
    :param rows: ``(source, test_id, outcome)`` rows.
    :returns: ``path``.
    """
    path.write_text(BASELINE_HEADER + "".join("\t".join(row) + "\n" for row in rows))
    return path


def write_disposition(path: Path, rows: list[tuple[str, str, str, str, str, str]]) -> Path:
    """Write a disposition TSV with a header row.

    :param path: File to write.
    :param rows: ``(source, old_test_id, destination, new_test_ids, stage, reason)`` rows.
    :returns: ``path``.
    """
    path.write_text(DISPOSITION_HEADER + "".join("\t".join(row) + "\n" for row in rows))
    return path


def write_gtest_xml(path: Path, cases: list[tuple[str, str, str]]) -> Path:
    """Write a GoogleTest XML report.

    :param path: File to write.
    :param cases: ``(classname, name, outcome)`` with outcome ``passed``,
        ``failed`` or ``skipped``.
    :returns: ``path``.
    """
    body = []
    for classname, name, outcome in cases:
        if outcome == "failed":
            inner = '<failure message="boom" type=""/>'
            result = "completed"
        elif outcome == "skipped":
            inner = '<skipped message="skip"/>'
            result = "skipped"
        else:
            inner = ""
            result = "completed"
        body.append(
            f'<testcase name="{name}" status="run" result="{result}" '
            f'time="0" classname="{classname}">{inner}</testcase>'
        )
    path.write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n<testsuites name="AllTests">'
        f'<testsuite name="S">{"".join(body)}</testsuite></testsuites>\n'
    )
    return path


def write_report_log(path: Path, phases: list[tuple[str, str, str]]) -> Path:
    """Write a pytest-reportlog JSON Lines file.

    :param path: File to write.
    :param phases: ``(nodeid, when, outcome)`` for each TestReport line.
    :returns: ``path``.
    """
    lines = [json.dumps({"pytest_version": "8.0.0", "$report_type": "SessionStart"})]
    for nodeid, when, outcome in phases:
        lines.append(
            json.dumps(
                {"nodeid": nodeid, "when": when, "outcome": outcome, "$report_type": "TestReport"}
            )
        )
    lines.append(json.dumps({"exitstatus": 0, "$report_type": "SessionFinish"}))
    path.write_text("\n".join(lines) + "\n")
    return path


def passing_phases(nodeid: str) -> list[tuple[str, str, str]]:
    """Return the three report-log phases of a passing pytest test.

    :param nodeid: The pytest node ID.
    :returns: Setup, call and teardown phases, all passed.
    """
    return [(nodeid, "setup", "passed"), (nodeid, "call", "passed"), (nodeid, "teardown", "passed")]


def make_argv(
    tmp_path: Path,
    baseline: list[tuple[str, str, str]],
    disposition: list[tuple[str, str, str, str, str, str]],
    *,
    repo: str = "chem",
    through_stage: int = 4,
) -> list[str]:
    """Build the argv for a check run over files in ``tmp_path``.

    The results directory is ``tmp_path / "results"``; callers fill it first.

    :param tmp_path: Scratch directory.
    :param baseline: Baseline rows.
    :param disposition: Disposition rows.
    :param repo: Value for ``--repo``.
    :param through_stage: Value for ``--through-stage``.
    :returns: The argv list for ``check_manifest.main``.
    """
    results = tmp_path / "results"
    results.mkdir(exist_ok=True)
    return [
        "--baseline",
        str(write_baseline(tmp_path / "baseline.tsv", baseline)),
        "--disposition",
        str(write_disposition(tmp_path / "disposition.tsv", disposition)),
        "--repo",
        repo,
        "--through-stage",
        str(through_stage),
        "--results",
        str(results),
    ]


def test_all_moved_and_passing_returns_zero(tmp_path: Path) -> None:
    argv = make_argv(
        tmp_path,
        [("oeio", "Registry.Finds", "passed")],
        [("oeio", "Registry.Finds", "chem", "Registry.Finds", "1", "")],
    )
    write_gtest_xml(tmp_path / "results" / "a-cpp.xml", [("Registry", "Finds", "passed")])
    assert check_manifest.main(argv) == 0


def test_missing_new_test_reports_missing(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    new_id = "tests/python/MolIO/test_cube.py::test_read"
    argv = make_argv(
        tmp_path,
        [("oeio", "tests/python/test_cube.py::test_read", "passed")],
        [("oeio", "tests/python/test_cube.py::test_read", "chem", new_id, "1", "")],
    )
    write_report_log(tmp_path / "results" / "a-py.jsonl", passing_phases("tests/other.py::test_x"))
    assert check_manifest.main(argv) == 1
    assert f"missing: {new_id}" in capsys.readouterr().out


def test_baseline_failure_is_expected_to_fail(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    baseline = [("oehealth", "Clash.Detects", "failed")]
    disposition = [("oehealth", "Clash.Detects", "chem", "Clash.Detects", "1", "")]
    argv = make_argv(tmp_path, baseline, disposition)
    xml = tmp_path / "results" / "a-cpp.xml"

    write_gtest_xml(xml, [("Clash", "Detects", "failed")])
    assert check_manifest.main(argv) == 0

    write_gtest_xml(xml, [("Clash", "Detects", "passed")])
    assert check_manifest.main(argv) == 1
    assert "unexpected-outcome: Clash.Detects" in capsys.readouterr().out


def test_pytest_node_ids_are_exact(tmp_path: Path) -> None:
    param_id = "tests/python/test_a.py::TestB::test_c[x-1]"
    plain_id = "tests/python/test_a.py::test_d"
    write_report_log(
        tmp_path / "a-py.jsonl",
        [
            (param_id, "setup", "passed"),
            (param_id, "call", "failed"),
            (param_id, "teardown", "passed"),
            *passing_phases(plain_id),
        ],
    )
    outcomes = check_manifest.read_results([tmp_path])
    assert outcomes == {param_id: "failed", plain_id: "passed"}


def test_gtest_parameterized_id(tmp_path: Path) -> None:
    write_gtest_xml(tmp_path / "a-cpp.xml", [("Inst/Suite", "Case/0", "passed")])
    assert check_manifest.read_results([tmp_path]) == {"Inst/Suite.Case/0": "passed"}


def test_undisposed_baseline_test(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    argv = make_argv(
        tmp_path,
        [("oeio", "A.One", "passed"), ("oeio", "A.Two", "passed")],
        [("oeio", "A.One", "chem", "A.One", "1", "")],
        through_stage=0,
    )
    assert check_manifest.main(argv) == 1
    assert "undisposed: A.Two" in capsys.readouterr().out


def test_duplicate_disposition_row(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    # The same destination twice is a duplicate even when both reasons say split.
    argv = make_argv(
        tmp_path,
        [("oeio", "A.One", "passed")],
        [
            ("oeio", "A.One", "chem", "A.One", "1", "split: first half"),
            ("oeio", "A.One", "chem", "A.Two", "1", "split: second half"),
        ],
        through_stage=0,
    )
    assert check_manifest.main(argv) == 1
    assert "duplicate: A.One" in capsys.readouterr().out


def test_cross_repo_split_pair(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    old_id = "tests/python/test_t.py::test_mixed"
    chem_id = "tests/python/MolHealth/test_t.py::test_mixed"
    bio_id = "tests/python/StructureHealth/test_t.py::test_mixed"
    # A skipped baseline test: the halves of a split are expected to pass.
    baseline = [("oehealth", old_id, "skipped")]
    pair = [
        ("oehealth", old_id, "chem", chem_id, "1", "split: chem keeps the clash case"),
        ("oehealth", old_id, "bio", bio_id, "4", "split: bio keeps the bond-length case"),
    ]
    results = tmp_path / "results" / "a-py.jsonl"

    # Each row is checked only under its own repository and its own stage.
    argv = make_argv(tmp_path, baseline, pair, repo="chem", through_stage=1)
    assert check_manifest.main(argv) == 1
    assert capsys.readouterr().out.splitlines() == [f"missing: {chem_id}"]
    write_report_log(results, passing_phases(chem_id))
    assert check_manifest.main(argv) == 0
    assert capsys.readouterr().out == ""
    argv = make_argv(tmp_path, baseline, pair, repo="bio", through_stage=3)
    assert check_manifest.main(argv) == 0
    argv = make_argv(tmp_path, baseline, pair, repo="bio", through_stage=4)
    assert check_manifest.main(argv) == 1
    assert capsys.readouterr().out.splitlines() == [f"missing: {bio_id}"]
    write_report_log(results, passing_phases(bio_id))
    assert check_manifest.main(argv) == 0

    # Any other repeated row is a duplicate.
    not_a_pair = [
        [pair[0], ("oehealth", old_id, "both", bio_id, "4", "split: bio keeps it")],
        [pair[0], ("oehealth", old_id, "bio", bio_id, "4", "bio keeps the bond-length case")],
        [pair[0], pair[1], pair[1]],
    ]
    for rows in not_a_pair:
        argv = make_argv(tmp_path, baseline, rows, through_stage=0)
        assert check_manifest.main(argv) == 1
        assert f"duplicate: {old_id}" in capsys.readouterr().out


def test_later_stage_rows_are_ignored(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    argv = make_argv(
        tmp_path,
        [("oehealth", "tests/python/test_cli.py::test_list", "passed")],
        [
            (
                "oehealth",
                "tests/python/test_cli.py::test_list",
                "chem",
                "tests/python/MolHealth/test_cli.py::test_list",
                "3",
                "",
            )
        ],
        through_stage=1,
    )
    assert check_manifest.main(argv) == 0
    assert capsys.readouterr().out == ""


def test_both_destination_checked_in_each_repo(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    baseline = [("oehealth", "Helpers.Load", "passed")]
    disposition = [("oehealth", "Helpers.Load", "both", "Helpers.Load", "1", "")]
    for repo in ("chem", "bio"):
        argv = make_argv(tmp_path, baseline, disposition, repo=repo)
        assert check_manifest.main(argv) == 1
        assert "missing: Helpers.Load" in capsys.readouterr().out

    write_gtest_xml(tmp_path / "results" / "a-cpp.xml", [("Helpers", "Load", "passed")])
    for repo in ("chem", "bio"):
        argv = make_argv(tmp_path, baseline, disposition, repo=repo)
        assert check_manifest.main(argv) == 0


def test_removed_row_needs_reason(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    baseline = [("oeio", "Sample.Weight", "passed")]
    argv = make_argv(
        tmp_path, baseline, [("oeio", "Sample.Weight", "removed", "", "1", "")], through_stage=0
    )
    assert check_manifest.main(argv) == 1
    assert "invalid: Sample.Weight" in capsys.readouterr().out

    argv = make_argv(
        tmp_path,
        baseline,
        [("oeio", "Sample.Weight", "removed", "", "1", "cookiecutter sample")],
        through_stage=0,
    )
    assert check_manifest.main(argv) == 0


def test_split_ids_keep_commas_inside_brackets(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # A real oehealth parameter ID holds a SMARTS pattern with a comma.
    old_id = "tests/python/test_t.py::test_p[[#7,#8]-x]"
    chem_id = "tests/python/MolHealth/test_t.py::test_p[[#7,#8]-x]"
    bio_id = "tests/python/StructureHealth/test_t.py::test_q"
    baseline = [("oehealth", old_id, "skipped")]
    disposition = [
        ("oehealth", old_id, "both", f"{chem_id},{bio_id}", "1", "split by protein content")
    ]
    argv = make_argv(tmp_path, baseline, disposition)
    write_report_log(tmp_path / "results" / "a-py.jsonl", passing_phases(chem_id))
    assert check_manifest.main(argv) == 1
    assert capsys.readouterr().out.splitlines() == [f"missing: {bio_id}"]

    # A split's replacements are expected to pass, even from a skipped test.
    write_report_log(
        tmp_path / "results" / "a-py.jsonl", passing_phases(chem_id) + passing_phases(bio_id)
    )
    assert check_manifest.main(argv) == 0
