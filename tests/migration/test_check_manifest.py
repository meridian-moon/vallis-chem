"""Tests for the migration manifest reconciliation script."""

import importlib
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPTS_DIR = REPO_ROOT / "scripts" / "migration"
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


def write_report_log(
    path: Path,
    phases: list[tuple[str, str, str]],
    *,
    exitstatus: int | None = None,
    collect_failures: tuple[str, ...] = (),
) -> Path:
    """Write a pytest-reportlog JSON Lines file.

    :param path: File to write.
    :param phases: ``(nodeid, when, outcome)`` for each TestReport line.
    :param exitstatus: The SessionFinish exit status; ``-1`` omits the
        SessionFinish line. By default 1 when any phase failed, else 0.
    :param collect_failures: Node IDs that get a failed CollectReport line.
    :returns: ``path``.
    """
    lines = [json.dumps({"pytest_version": "8.0.0", "$report_type": "SessionStart"})]
    for nodeid in collect_failures:
        lines.append(
            json.dumps({"nodeid": nodeid, "outcome": "failed", "$report_type": "CollectReport"})
        )
    for nodeid, when, outcome in phases:
        lines.append(
            json.dumps(
                {"nodeid": nodeid, "when": when, "outcome": outcome, "$report_type": "TestReport"}
            )
        )
    if exitstatus is None:
        exitstatus = 1 if any(outcome == "failed" for _, _, outcome in phases) else 0
    if exitstatus != -1:
        lines.append(json.dumps({"exitstatus": exitstatus, "$report_type": "SessionFinish"}))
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


def test_fixed_row_expects_a_pass(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    baseline = [("oehealth", "Clash.Detects", "failed")]
    disposition = [
        ("oehealth", "Clash.Detects", "chem", "Clash.Detects", "1", "fixed: path-independent")
    ]
    argv = make_argv(tmp_path, baseline, disposition)
    xml = tmp_path / "results" / "a-cpp.xml"

    write_gtest_xml(xml, [("Clash", "Detects", "passed")])
    assert check_manifest.main(argv) == 0

    write_gtest_xml(xml, [("Clash", "Detects", "failed")])
    assert check_manifest.main(argv) == 1
    assert "unexpected-outcome: Clash.Detects expected passed, got failed" in (
        capsys.readouterr().out
    )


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
    outcomes, invalid = check_manifest.read_results([tmp_path])
    assert outcomes == {param_id: "failed", plain_id: "passed"}
    assert invalid == []


def test_gtest_parameterized_id(tmp_path: Path) -> None:
    write_gtest_xml(tmp_path / "a-cpp.xml", [("Inst/Suite", "Case/0", "passed")])
    assert check_manifest.read_results([tmp_path]) == ({"Inst/Suite.Case/0": "passed"}, [])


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


REQUIRED_ID = "tests/python/MolIO/test_cube.py::test_read"


def required_test_argv(tmp_path: Path) -> list[str]:
    """Build the argv for a check whose only required test is ``REQUIRED_ID``.

    :param tmp_path: Scratch directory.
    :returns: The argv list for ``check_manifest.main``.
    """
    return make_argv(
        tmp_path,
        [("oeio", "tests/python/test_cube.py::test_read", "passed")],
        [("oeio", "tests/python/test_cube.py::test_read", "chem", REQUIRED_ID, "1", "")],
        through_stage=1,
    )


def test_untracked_failed_test_is_unexpected_failure(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # A new test with no disposition row, a test of a later stage and a test of
    # the other repository still fail the check when they fail.
    new_id = "tests/python/test_cross_repo.py::test_links"
    argv = required_test_argv(tmp_path)
    write_report_log(
        tmp_path / "results" / "a-py.jsonl",
        [
            *passing_phases(REQUIRED_ID),
            (new_id, "setup", "passed"),
            (new_id, "call", "failed"),
            (new_id, "teardown", "passed"),
            ("tests/python/test_new.py::test_skip", "setup", "skipped"),
            ("tests/python/test_new.py::test_skip", "teardown", "passed"),
        ],
    )
    write_gtest_xml(tmp_path / "results" / "a-cpp.xml", [("Golden", "Matches", "failed")])
    assert check_manifest.main(argv) == 1
    assert capsys.readouterr().out.splitlines() == [
        "unexpected-failure: Golden.Matches (failed)",
        f"unexpected-failure: {new_id} (failed)",
    ]


def test_collection_error_invalidates_results(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    argv = required_test_argv(tmp_path)
    log = write_report_log(
        tmp_path / "results" / "a-py.jsonl",
        passing_phases(REQUIRED_ID),
        exitstatus=1,
        collect_failures=("tests/python/MolIO/test_broken.py",),
    )
    assert check_manifest.main(argv) == 1
    out = capsys.readouterr().out.splitlines()
    assert len(out) == 1
    assert out[0].startswith(f"invalid-results: {log}: ")
    assert "tests/python/MolIO/test_broken.py" in out[0]


def test_missing_session_finish_invalidates_results(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    argv = required_test_argv(tmp_path)
    log = write_report_log(
        tmp_path / "results" / "a-py.jsonl", passing_phases(REQUIRED_ID), exitstatus=-1
    )
    assert check_manifest.main(argv) == 1
    out = capsys.readouterr().out.splitlines()
    assert len(out) == 1
    assert out[0].startswith(f"invalid-results: {log}: ")
    assert "SessionFinish" in out[0]


def test_abnormal_exit_status_invalidates_results(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # pytest exits 2 when interrupted; 0 and 1 are the only finished runs.
    argv = required_test_argv(tmp_path)
    log = write_report_log(
        tmp_path / "results" / "a-py.jsonl", passing_phases(REQUIRED_ID), exitstatus=2
    )
    assert check_manifest.main(argv) == 1
    out = capsys.readouterr().out.splitlines()
    assert len(out) == 1
    assert out[0].startswith(f"invalid-results: {log}: ")
    assert "exit status 2" in out[0]


def test_setup_only_node_invalidates_results(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    argv = required_test_argv(tmp_path)
    log = write_report_log(
        tmp_path / "results" / "a-py.jsonl",
        [(REQUIRED_ID, "setup", "passed"), (REQUIRED_ID, "teardown", "passed")],
    )
    assert check_manifest.main(argv) == 1
    out = capsys.readouterr().out.splitlines()
    assert len(out) == 1
    assert out[0].startswith(f"invalid-results: {log}: ")
    assert REQUIRED_ID in out[0]
    assert "call" in out[0]


def test_missing_teardown_invalidates_results(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    argv = required_test_argv(tmp_path)
    log = write_report_log(
        tmp_path / "results" / "a-py.jsonl",
        [(REQUIRED_ID, "setup", "passed"), (REQUIRED_ID, "call", "passed")],
    )
    assert check_manifest.main(argv) == 1
    out = capsys.readouterr().out.splitlines()
    assert len(out) == 1
    assert out[0].startswith(f"invalid-results: {log}: ")
    assert REQUIRED_ID in out[0]
    assert "teardown" in out[0]


def test_unreadable_gtest_xml_invalidates_results(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    argv = make_argv(
        tmp_path,
        [("oeio", "Registry.Finds", "passed")],
        [("oeio", "Registry.Finds", "chem", "Registry.Finds", "1", "")],
    )
    xml = tmp_path / "results" / "a-cpp.xml"
    write_gtest_xml(xml, [("Registry", "Finds", "passed")])
    xml.write_text(xml.read_text()[:-40])
    assert check_manifest.main(argv) == 1
    assert capsys.readouterr().out.startswith(f"invalid-results: {xml}: ")

    # An error GoogleTest counted outside any test case.
    write_gtest_xml(xml, [("Registry", "Finds", "passed")])
    xml.write_text(xml.read_text().replace('name="AllTests"', 'name="AllTests" errors="1"'))
    assert check_manifest.main(argv) == 1
    out = capsys.readouterr().out.splitlines()
    assert len(out) == 1
    assert out[0].startswith(f"invalid-results: {xml}: ")


def test_emit_baseline_refuses_invalid_log(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    results = tmp_path / "results"
    results.mkdir()
    log = write_report_log(results / "a-py.jsonl", passing_phases(REQUIRED_ID), exitstatus=-1)
    assert check_manifest.main(["--emit-baseline", "oeio", "--results", str(results)]) == 1
    captured = capsys.readouterr()
    assert captured.out == ""
    assert captured.err.startswith(f"invalid-results: {log}: ")

    write_report_log(log, passing_phases(REQUIRED_ID))
    assert check_manifest.main(["--emit-baseline", "oeio", "--results", str(results)]) == 0
    assert capsys.readouterr().out == f"source\ttest_id\toutcome\noeio\t{REQUIRED_ID}\tpassed\n"


def truncated_report_log(path: Path) -> tuple[Path, int]:
    """Write a report log cut off partway through its final TestReport line.

    :param path: File to write.
    :returns: ``path`` and the 1-based number of the truncated line.
    """
    write_report_log(path, passing_phases(REQUIRED_ID), exitstatus=-1)
    text = path.read_text()
    path.write_text(text[: len(text) - 20])
    return path, len(text.splitlines())


def test_truncated_report_log_invalidates_results(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    argv = required_test_argv(tmp_path)
    log, line = truncated_report_log(tmp_path / "results" / "a-py.jsonl")
    assert check_manifest.main(argv) == 1
    out = capsys.readouterr().out.splitlines()
    assert f"invalid-results: {log}: line {line} is not valid JSON" in [
        problem.split(" (")[0] for problem in out
    ]
    assert all(problem.startswith(f"invalid-results: {log}: ") for problem in out)

    # A line that parses but is not a JSON object is no report record either.
    write_report_log(log, passing_phases(REQUIRED_ID))
    log.write_text("42\n" + log.read_text())
    assert check_manifest.main(argv) == 1
    assert capsys.readouterr().out.splitlines() == [
        f"invalid-results: {log}: line 1 is not a JSON object"
    ]


def test_emit_baseline_refuses_truncated_report_log(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    results = tmp_path / "results"
    results.mkdir()
    log, line = truncated_report_log(results / "a-py.jsonl")
    assert check_manifest.main(["--emit-baseline", "oeio", "--results", str(results)]) == 1
    captured = capsys.readouterr()
    assert captured.out == ""
    assert f"invalid-results: {log}: line {line} is not valid JSON" in captured.err


def test_extra_cells_are_an_error(tmp_path: Path) -> None:
    # A tab inside a reason would otherwise be dropped silently.
    disposition = write_disposition(
        tmp_path / "disposition.tsv",
        [("oeio", "old", "chem", "new", "1", "reason\twith a tab")],
    )
    with pytest.raises(ValueError, match=r"line 2 has 7 cells, expected 6"):
        check_manifest.read_disposition(disposition)

    baseline = tmp_path / "baseline.tsv"
    baseline.write_text(BASELINE_HEADER + "oeio\told\tpassed\textra\n")
    with pytest.raises(ValueError, match=r"line 2 has 4 cells, expected 3"):
        check_manifest.read_baseline([baseline])


def test_incomplete_test_report_invalidates_results(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    argv = required_test_argv(tmp_path)
    log = write_report_log(tmp_path / "results" / "a-py.jsonl", passing_phases(REQUIRED_ID))
    lines = log.read_text().splitlines()
    # Line 3 is the call report; drop its "when".
    record = json.loads(lines[2])
    del record["when"]
    lines[2] = json.dumps(record)
    log.write_text("\n".join(lines) + "\n")
    assert check_manifest.main(argv) == 1
    out = capsys.readouterr().out.splitlines()
    assert f"invalid-results: {log}: line 3 TestReport lacks when" in out


def test_stages_five_to_seven_are_valid(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    baseline = [("oefp", "Arrow.Exports", "passed")]
    stage_7 = [("oefp", "Arrow.Exports", "chem", "Arrow.Exports", "7", "")]
    # A stage 7 row is valid: ignored through stage 6, checked from stage 7.
    assert check_manifest.main(make_argv(tmp_path, baseline, stage_7, through_stage=6)) == 0
    argv = make_argv(tmp_path, baseline, stage_7, through_stage=7)
    assert check_manifest.main(argv) == 1
    assert capsys.readouterr().out.splitlines() == ["missing: Arrow.Exports"]
    write_gtest_xml(tmp_path / "results" / "a-cpp.xml", [("Arrow", "Exports", "passed")])
    assert check_manifest.main(argv) == 0

    stage_8 = [("oefp", "Arrow.Exports", "chem", "Arrow.Exports", "8", "")]
    assert check_manifest.main(make_argv(tmp_path, baseline, stage_8, through_stage=8)) == 1
    assert capsys.readouterr().out.splitlines() == [
        "invalid: Arrow.Exports: stage must be 1-7, found '8'"
    ]


def run_check(args: list[str]) -> subprocess.CompletedProcess[str]:
    """Run ``check_manifest.py`` from the repository root.

    :param args: Command-line arguments; relative paths resolve from the root.
    :returns: The completed process, with text output captured.
    """
    return subprocess.run(
        [sys.executable, str(SCRIPTS_DIR / "check_manifest.py"), *args],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )


FINGERPRINT_BASELINES = (
    REPO_ROOT / "docs/migration/baseline-oefp.tsv",
    REPO_ROOT / "docs/migration/baseline-vallis-chem-0.1.tsv",
)
FINGERPRINT_DISPOSITION = REPO_ROOT / "docs/migration/disposition-fingerprint.tsv"
CLUSTER_BASELINES = (REPO_ROOT / "docs/migration/baseline-oecluster.tsv",)
CLUSTER_DISPOSITION = REPO_ROOT / "docs/migration/disposition-cluster.tsv"


def synthesized_results(tmp_path: Path, disposition: Path, baselines: tuple[Path, ...]) -> Path:
    """Write results in which every replacement test has its baseline outcome.

    GoogleTest IDs go to one XML report and pytest node IDs to one report log,
    named as ``run_tests.sh`` names them in this worktree; ``check_manifest.py``
    reads every ``*.xml`` and ``*.jsonl`` whatever its name.

    :param tmp_path: Scratch directory.
    :param disposition: Disposition TSV naming the replacement tests.
    :param baselines: Baseline TSVs giving the outcomes.
    :returns: The results directory.
    """
    baseline = check_manifest.read_baseline(baselines)
    rows, problems = check_manifest.read_disposition(disposition)
    assert problems == []
    cases: list[tuple[str, str, str]] = []
    phases: list[tuple[str, str, str]] = []
    for row in rows:
        if row.destination == "removed":
            continue
        outcome = baseline[(row.source, row.old_test_id)]
        if row.reason.startswith(check_manifest.FIXED_PREFIX):
            outcome = "passed"
        for new_id in row.new_test_ids:
            if "::" in new_id:
                if outcome == "failed":
                    phases += [
                        (new_id, "setup", "passed"),
                        (new_id, "call", "failed"),
                        (new_id, "teardown", "passed"),
                    ]
                elif outcome == "skipped":
                    phases += [(new_id, "setup", "skipped"), (new_id, "teardown", "passed")]
                else:
                    phases += passing_phases(new_id)
            else:
                classname, name = new_id.split(".", 1)
                cases.append((classname, name, outcome))
    results = tmp_path / "results"
    results.mkdir()
    write_gtest_xml(results / "vallis_chem_fingerprint_tests-cpp.xml", cases)
    write_report_log(results / "fingerprint-integration-py.jsonl", phases)
    return results


def test_fingerprint_disposition_covers_both_baselines(tmp_path: Path) -> None:
    # The results are synthesized from the disposition itself, so this checks
    # the manifest's shape (coverage, uniqueness, valid values), not that the
    # predicted new IDs match where later tasks actually put the tests.
    rows, _ = check_manifest.read_disposition(FINGERPRINT_DISPOSITION)
    assert {row.source for row in rows} == {"oefp", "vallis-chem"}
    assert {row.destination for row in rows} == {"chem", "removed"}
    assert {row.stage for row in rows} <= set(range(2, 8))
    # Two old tests must never claim the same replacement.
    new_ids = [new_id for row in rows for new_id in row.new_test_ids]
    assert len(new_ids) == len(set(new_ids))

    result = run_check(
        [
            "--baseline",
            "docs/migration/baseline-oefp.tsv",
            "--baseline",
            "docs/migration/baseline-vallis-chem-0.1.tsv",
            "--disposition",
            "docs/migration/disposition-fingerprint.tsv",
            "--repo",
            "chem",
            "--through-stage",
            "7",
            "--results",
            str(synthesized_results(tmp_path, FINGERPRINT_DISPOSITION, FINGERPRINT_BASELINES)),
        ]
    )
    assert result.returncode == 0, result.stdout + result.stderr
    for prefix in ("undisposed", "duplicate", "invalid"):
        assert prefix not in result.stdout


def test_mmpa_disposition_covers_the_baselines(tmp_path: Path) -> None:
    # Through stage 0 no row is due, so an empty results directory checks only
    # the manifest's shape: every baseline test has exactly one valid row and
    # every row names a baseline test.
    results = tmp_path / "results"
    results.mkdir()
    result = run_check(
        [
            "--baseline",
            "docs/migration/baseline-oemmpa.tsv",
            "--baseline",
            "docs/migration/baseline-vallis-chem-mmpa-base.tsv",
            "--disposition",
            "docs/migration/disposition-mmpa.tsv",
            "--repo",
            "chem",
            "--through-stage",
            "0",
            "--results",
            str(results),
        ]
    )
    assert result.returncode == 0, result.stdout + result.stderr
    for prefix in ("undisposed:", "duplicate:", "unknown:", "invalid:"):
        assert prefix not in result.stdout


# Hand-written expectations, one or more per rename rule family, so a change
# to the generator that drifts from the API map shows up here rather than being
# confirmed by results synthesized from the disposition itself.
EXPECTED_RENAMES = {
    # OEFPBatch -> Batch, OEFPSparseBatch -> SparseBatch
    "OEFPBatchTest.AppendRejectsMismatchedSpecs": "BatchTest.AppendRejectsMismatchedSpecs",
    "OEFPSparseBatchTest.RowAccessRejectsOutOfRangeRows": (
        "SparseBatchTest.RowAccessRejectsOutOfRangeRows"
    ),
    "tests/python/test_batch_kernels.py::test_oefp_batch_from_molecules_forwards_options": (
        "tests/python/similarity/test_batch_kernels.py::test_batch_from_molecules_forwards_options"
    ),
    # OEFPCount64 -> CountFingerprint64; a bare oefp is dropped
    "tests/python/test_repr.py::test_oefp_count64_repr": (
        "tests/python/fingerprint/test_repr.py::test_count_fingerprint64_repr"
    ),
    "tests/python/test_repr.py::test_oefp_repr_reports_num_bits_popcount_and_source_type": (
        "tests/python/fingerprint/test_repr.py::test_repr_reports_num_bits_popcount_and_source_type"
    ),
    # DescriptorSet(s) -> Row(s)
    "TypedDescriptorSetTest.PreservesMissingValues": "TypedRowTest.PreservesMissingValues",
    "DescriptorBatchTest.BuildsCsrStorageFromDescriptorSets": (
        "DescriptorBatchTest.BuildsCsrStorageFromRows"
    ),
    "tests/python/test_descriptor_set.py::test_descriptor_set_preserves_missing_values": (
        "tests/python/descriptor/test_descriptor_set.py::test_row_preserves_missing_values"
    ),
    "tests/python/test_descriptor_api.py::test_morgan_descriptors_compare_as_descriptor_sets": (
        "tests/python/descriptor/test_descriptor_api.py::test_morgan_compare_as_rows"
    ),
    # <family>_descriptors functions -> the mapped short names
    "tests/python/test_descriptor_api.py::test_atom_pair_descriptors_expose_raw_keys_for_aromatic_heterocycle": (  # noqa: E501
        "tests/python/descriptor/test_descriptor_api.py::test_atom_pair_expose_raw_keys_for_aromatic_heterocycle"
    ),
    "tests/python/test_mordred_descriptors.py::test_mordred_descriptors_match_copied_reference_values": (  # noqa: E501
        "tests/python/descriptor/test_mordred_descriptors.py::test_mordred_match_copied_reference_values"
    ),
    "tests/python/test_rdkit_descriptors.py::test_rdkit_descriptors_free_function_returns_full_width_row": (  # noqa: E501
        "tests/python/descriptor/test_rdkit_descriptors.py::test_rdkit_free_function_returns_full_width_row"
    ),
    "tests/python/test_topological_torsions_conformance.py::test_topological_torsions_descriptors_match_rdkit_with_chirality[C[C@](F)(Cl)CC]": (  # noqa: E501
        "tests/python/fingerprint/test_topological_torsions_conformance.py::test_topological_torsion_match_rdkit_with_chirality[C[C@](F)(Cl)CC]"
    ),
    # Prose, not the function: the test drives DescriptorCalculator with RDKitDescriptorSource
    "tests/python/test_rdkit_descriptors.py::test_enabled_rdkit_descriptors_match_reference_at_tier": (  # noqa: E501
        "tests/python/descriptor/test_rdkit_descriptors.py::test_enabled_rdkit_descriptors_match_reference_at_tier"
    ),
    # DescriptorBatch -> Batch only in descriptor-only Python files
    "tests/python/test_descriptor_batch.py::test_descriptor_batch_columns_and_subset": (
        "tests/python/descriptor/test_descriptor_batch.py::test_batch_columns_and_subset"
    ),
    "tests/python/test_repr.py::test_descriptor_batch_reprs_and_len": (
        "tests/python/fingerprint/test_repr.py::test_descriptor_batch_reprs_and_len"
    ),
    # Descriptor<Type> -> <Type>; a suite that would collide keeps its name
    "tests/python/test_descriptor_schema.py::test_descriptor_schema_lookup_and_group_selection": (
        "tests/python/descriptor/test_descriptor_schema.py::test_schema_lookup_and_group_selection"
    ),
    "OpenEyePropertyDescriptorSourceTest.SchemaTagsMatchMordred": (
        "PropertySourceTest.SchemaTagsMatchMordred"
    ),
    "DescriptorSourceTest.OpenEyePrunesToRequestedColumns": (
        "DescriptorSourceTest.OpenEyePrunesToRequestedColumns"
    ),
    "tests/python/test_mordred_descriptors.py::test_mordred_schema_marks_3d_descriptor_prerequisites": (  # noqa: E501
        "tests/python/descriptor/test_mordred_descriptors.py::test_mordred_schema_marks_3d_prerequisites"
    ),
    # kallisto_atom_descriptors -> kallisto_atoms, ..._batch -> kallisto_atom_batch,
    # sterimol() -> kallisto_sterimol
    "KallistoDescriptors.MakeKallistoAtomDescriptors2D": "KallistoDescriptors.KallistoAtoms2D",
    "tests/python/test_kallisto_descriptors.py::test_kallisto_atom_descriptors_conformance": (
        "tests/python/descriptor/test_kallisto_descriptors.py::test_kallisto_atoms_conformance"
    ),
    "tests/python/test_kallisto_descriptors.py::test_kallisto_atom_descriptors_batch": (
        "tests/python/descriptor/test_kallisto_descriptors.py::test_kallisto_atom_batch"
    ),
    "tests/python/test_kallisto_descriptors.py::test_sterimol_function": (
        "tests/python/descriptor/test_kallisto_descriptors.py::test_kallisto_sterimol_function"
    ),
    # TopologicalTorsions -> TopologicalTorsion; <family>_fingerprint -> <family>;
    # the file path and the parametrize id keep their spelling
    "TopologicalTorsionsTest.RejectsInvalidOptions": "TopologicalTorsionTest.RejectsInvalidOptions",
    "tests/python/test_topological_torsions_conformance.py::test_topological_torsions_sparse_fingerprint_matches_rdkit[False-C1CC1]": (  # noqa: E501
        "tests/python/fingerprint/test_topological_torsions_conformance.py::test_topological_torsion_sparse_matches_rdkit[False-C1CC1]"
    ),
    "tests/python/test_morgan_generator.py::test_morgan_fingerprint_cache_distinguishes_options": (
        "tests/python/fingerprint/test_morgan_generator.py::test_morgan_cache_distinguishes_options"
    ),
    # Other API-map type renames
    "CompareTest.BatchKernelOptionsDefaultsAreStable": "CompareTest.KernelOptionsDefaultsAreStable",
    "AtomPairTest.GeneratedDescriptorsUseCountedStringKeyValue": (
        "AtomPairTest.GeneratedDescriptorsUseCountedStringKeys"
    ),
}


MAESTRO_BASELINES = (
    REPO_ROOT / "docs/migration/baseline-oemaestro.tsv",
    REPO_ROOT / "docs/migration/baseline-vallis-chem-maestro-base.tsv",
)
MAESTRO_DISPOSITION = REPO_ROOT / "docs/migration/disposition-maestro.tsv"


def test_maestro_disposition_covers_both_baselines(tmp_path: Path) -> None:
    oemaestro, chem = MAESTRO_BASELINES
    result = run_check(
        [
            "--baseline",
            str(oemaestro),
            "--baseline",
            str(chem),
            "--disposition",
            str(MAESTRO_DISPOSITION),
            "--repo",
            "chem",
            "--through-stage",
            "4",
            "--results",
            str(synthesized_results(tmp_path, MAESTRO_DISPOSITION, MAESTRO_BASELINES)),
        ]
    )
    assert result.returncode == 0, result.stdout + result.stderr
    for prefix in ("undisposed", "duplicate", "invalid"):
        assert prefix not in result.stdout


def test_fingerprint_disposition_renames_by_the_api_map() -> None:
    rows, _ = check_manifest.read_disposition(FINGERPRINT_DISPOSITION)
    new_ids = {row.old_test_id: row.new_test_ids for row in rows if row.source == "oefp"}
    assert {old: new_ids.get(old) for old in EXPECTED_RENAMES} == {
        old: (new,) for old, new in EXPECTED_RENAMES.items()
    }


def test_fingerprint_disposition_drops_removed_oefp_names() -> None:
    rows, _ = check_manifest.read_disposition(FINGERPRINT_DISPOSITION)
    leftovers = []
    for row in rows:
        if row.source != "oefp":
            continue
        for new_id in row.new_test_ids:
            # The file path keeps oefp's file names (Task 10), and parametrize
            # ids name molecules, so only the suite, test or function name counts.
            name = new_id.split("::", 1)[1].split("[", 1)[0] if "::" in new_id else new_id
            segments = re.findall(r"[A-Z]+(?![a-z])|[A-Z]?[a-z0-9]+", name)
            if "oefp" in (s.lower() for s in segments) or "descriptorset" in (
                name.replace("_", "").lower()
            ):
                leftovers.append(new_id)
    assert leftovers == []


def test_fingerprint_disposition_drops_the_descriptors_suffix_of_renamed_functions() -> None:
    # The API map renames morgan_descriptors, atom_pair_descriptors,
    # topological_torsions_descriptors, mordred_descriptors and rdkit_descriptors
    # to descriptor.morgan, .atom_pair, .topological_torsion, .mordred and .rdkit.
    # The one exception is prose in a test name, not a call of the function.
    prose = "test_enabled_rdkit_descriptors_match_reference_at_tier"
    rows, _ = check_manifest.read_disposition(FINGERPRINT_DISPOSITION)
    pattern = re.compile(
        r"(?<![a-z0-9])(morgan|atom_pair|topological_torsions?|mordred|rdkit)_descriptors(?![a-z0-9])"
    )
    leftovers = [
        new_id
        for row in rows
        if row.source == "oefp"
        for new_id in row.new_test_ids
        if "::" in new_id
        and prose not in new_id
        and pattern.search(new_id.split("::", 1)[1].split("[", 1)[0])
    ]
    assert leftovers == []


def test_cluster_disposition_covers_the_baseline(tmp_path: Path) -> None:
    result = run_check(
        [
            "--baseline",
            "docs/migration/baseline-oecluster.tsv",
            "--disposition",
            "docs/migration/disposition-cluster.tsv",
            "--repo",
            "chem",
            "--through-stage",
            "7",
            "--results",
            str(synthesized_results(tmp_path, CLUSTER_DISPOSITION, CLUSTER_BASELINES)),
        ]
    )
    assert result.returncode == 0, result.stdout + result.stderr
    for prefix in ("undisposed", "duplicate", "invalid", "unknown"):
        assert prefix not in result.stdout
