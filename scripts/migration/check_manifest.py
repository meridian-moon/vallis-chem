"""Reconcile migrated test results against the source repositories' baselines.

The baseline TSVs record every test the source repositories ran and its
outcome: oeio and oehealth for the first migration, oefp and vallis-chem 0.1
for the fingerprint integration. The disposition TSV assigns each baseline
test to a destination repository and names the tests that replace it. This
script checks that the disposition covers the baseline exactly once (or
exactly twice, as a split pair) and that every replacement due by a given
stage appears in a set of result files with its expected outcome.

A test whose chemistry assertions move to vallis-chem and whose protein
assertions move to vallis-bio is a split pair: two rows for the same old test,
one ``chem`` and one ``bio``, each with a reason starting ``split:``. Each row
is checked only under its own ``--repo`` and its own stage.

A row whose reason starts with ``fixed:`` expects its replacements to pass
although the old test failed or errored in the baseline: the cause was fixed
after the baseline was recorded, and the baseline stays as recorded.

Result files are GoogleTest XML reports (``*.xml``) and pytest-reportlog
JSON Lines files (``*.jsonl``). The test runner exits 0 whatever the tests do,
so this script is the verdict: it also rejects any failed or errored result it
was not told to expect, and result files that show an incomplete or aborted
run. ``--emit-baseline`` refuses such files too, so an interrupted run cannot
become a baseline. Standard library only, so it runs under any Python >= 3.11
without a project environment.

Problem lines (exit status 1):

``missing: <id>``
    A replacement test due by the stage has no result.
``unexpected-outcome: <id> expected <a>, got <b>``
    A replacement test has the wrong outcome.
``unexpected-failure: <id> (<outcome>)``
    A failed or errored result that no applicable row names: a new test with
    no row, a test of a later stage, or a test of the other repository.
``undisposed: <id>``
    A baseline test with no disposition row.
``duplicate: <id>``
    A repeated disposition row that is not a split pair.
``invalid: <id>: <reason>``
    A malformed disposition row.
``unknown: <source> <id> is not in the baseline``
    A disposition row naming a test the baseline lacks.
``invalid-results: <file>: <reason>``
    A result file from an incomplete or aborted run: unparsable XML, a
    GoogleTest error outside any test case, a JSON Lines line that is not a
    JSON object (such as a partial final line), a pytest collection error, a
    missing or abnormal ``SessionFinish``, a ``TestReport`` line without
    ``nodeid``, ``when`` or ``outcome``, or a test without its call or
    teardown report.

A disposition or baseline row with more cells than columns (usually a tab
inside a reason) raises ``ValueError`` rather than losing the extra cells.

Example::

    python scripts/migration/check_manifest.py \\
        --baseline docs/migration/baseline-oeio.tsv \\
        --baseline docs/migration/baseline-oehealth.tsv \\
        --disposition docs/migration/disposition.tsv \\
        --repo chem --through-stage 1 --results build/debug/results

    python scripts/migration/check_manifest.py \\
        --baseline docs/migration/baseline-oefp.tsv \\
        --baseline docs/migration/baseline-vallis-chem-0.1.tsv \\
        --disposition docs/migration/disposition-fingerprint.tsv \\
        --repo chem --through-stage 2 --results build/debug/results
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import xml.etree.ElementTree as ET
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path

OUTCOMES = ("passed", "failed", "skipped", "error")
DESTINATIONS = ("chem", "bio", "both", "removed")
REPOS = ("chem", "bio")
STAGES = range(1, 8)
SPLIT_PREFIX = "split:"
FIXED_PREFIX = "fixed:"

# When one test ID appears in several result files, the worst outcome wins,
# so a failure in any run cannot be hidden by a pass in another.
_SEVERITY = {"passed": 0, "skipped": 1, "failed": 2, "error": 3}


@dataclass(frozen=True)
class Disposition:
    """One row of the disposition manifest.

    :param source: Source repository (``oeio``, ``oehealth``, ``oefp`` or
        ``vallis-chem``).
    :param old_test_id: The baseline test ID.
    :param destination: ``chem``, ``bio``, ``both`` or ``removed``.
    :param new_test_ids: The IDs of the tests that replace the old one.
    :param stage: The stage by which the new tests must pass.
    :param reason: Why the test was removed or split.
    :param valid: False when the row is malformed; it still counts as
        disposing of its test, but its new tests are not checked.
    """

    source: str
    old_test_id: str
    destination: str
    new_test_ids: tuple[str, ...]
    stage: int
    reason: str
    valid: bool = True


def _worse(current: str | None, new: str) -> str:
    """Return the more severe of two outcomes.

    :param current: The outcome recorded so far, if any.
    :param new: The outcome just read.
    :returns: Whichever outcome is more severe.
    """
    if current is None or _SEVERITY[new] > _SEVERITY[current]:
        return new
    return current


def read_gtest_xml(path: Path) -> tuple[dict[str, str], list[str]]:
    """Read test outcomes from a GoogleTest XML report.

    The ID is ``<classname>.<name>``, which for parameterized tests gives
    ``<Prefix>/<Suite>.<Test>/<Index>``. Disabled tests (``status="notrun"``)
    count as skipped.

    :param path: The XML report.
    :returns: Test ID to outcome, and the reasons the file is invalid (empty
        when it is valid).
    """
    try:
        root = ET.parse(path).getroot()
    except ET.ParseError as error:
        return {}, [f"not valid XML ({error})"]
    outcomes: dict[str, str] = {}
    failures = 0
    for case in root.iter("testcase"):
        test_id = f"{case.get('classname', '')}.{case.get('name', '')}"
        if case.find("failure") is not None or case.find("error") is not None:
            outcome = "failed"
            failures += 1
        elif (
            case.get("result") == "skipped"
            or case.get("status") == "notrun"
            or case.find("skipped") is not None
        ):
            outcome = "skipped"
        else:
            outcome = "passed"
        outcomes[test_id] = _worse(outcomes.get(test_id), outcome)

    # A binary that dies or fails outside a test case counts an error that no
    # test case carries, so its results cannot be trusted as complete.
    errors = root.get("errors", "0")
    if root.tag == "testsuites" and errors.isdigit() and int(errors) > 0 and failures == 0:
        return outcomes, [f"{errors} errors reported outside any test case"]
    return outcomes, []


def read_report_log(path: Path) -> tuple[dict[str, str], list[str]]:
    """Read test outcomes from a pytest-reportlog JSON Lines file.

    Only ``TestReport`` lines give outcomes. A failed call phase gives
    ``failed``; otherwise a failed setup or teardown gives ``error``;
    otherwise any skipped phase gives ``skipped``; otherwise ``passed``.

    The file is invalid when a line is not a JSON object (an interrupted
    write leaves a partial final line) or a ``TestReport`` line lacks
    ``nodeid``, ``when`` or ``outcome``, or when it shows a run that did not
    finish normally: a failed ``CollectReport`` (the tests it hides have no ``TestReport``), no
    ``SessionFinish`` line, a ``SessionFinish`` exit status other than 0 (all
    passed) or 1 (tests failed), or a test whose setup passed but that has no
    call report, or that has no teardown report.

    :param path: The report log.
    :returns: pytest node ID to outcome, and the reasons the file is invalid
        (empty when it is valid).
    """
    phases: dict[str, dict[str, str]] = {}
    reasons: list[str] = []
    exitstatus = None
    with path.open(encoding="utf-8") as stream:
        for number, line in enumerate(stream, start=1):
            if not line.strip():
                continue
            # An interrupted run can leave a partial final line.
            try:
                record = json.loads(line)
            except json.JSONDecodeError as error:
                reasons.append(f"line {number} is not valid JSON ({error})")
                continue
            if not isinstance(record, dict):
                reasons.append(f"line {number} is not a JSON object")
                continue
            report_type = record.get("$report_type")
            if report_type == "CollectReport" and record.get("outcome") == "failed":
                reasons.append(f"collection error in {record.get('nodeid')}")
            elif report_type == "SessionFinish":
                exitstatus = record.get("exitstatus")
            elif report_type == "TestReport":
                missing = [key for key in ("nodeid", "when", "outcome") if key not in record]
                if missing:
                    reasons.append(f"line {number} TestReport lacks {', '.join(missing)}")
                    continue
                phases.setdefault(record["nodeid"], {})[record["when"]] = record["outcome"]

    if exitstatus is None:
        reasons.append("no SessionFinish record; the run did not finish")
    elif exitstatus not in (0, 1):
        reasons.append(f"pytest exit status {exitstatus}; the run was aborted")

    outcomes: dict[str, str] = {}
    for nodeid, by_phase in phases.items():
        if by_phase.get("setup") == "passed" and "call" not in by_phase:
            reasons.append(f"{nodeid} has no call report")
        if "teardown" not in by_phase:
            reasons.append(f"{nodeid} has no teardown report")
        if by_phase.get("call") == "failed":
            outcome = "failed"
        elif "failed" in (by_phase.get("setup"), by_phase.get("teardown")):
            outcome = "error"
        elif "skipped" in by_phase.values():
            outcome = "skipped"
        else:
            outcome = "passed"
        outcomes[nodeid] = outcome
    return outcomes, reasons


def read_results(directories: Iterable[Path]) -> tuple[dict[str, str], list[str]]:
    """Read every ``*.xml`` and ``*.jsonl`` result file in the directories.

    :param directories: Result directories (not searched recursively).
    :returns: Test ID to outcome, merged across all files, and one
        ``invalid-results:`` problem line per reason a file is invalid.
    """
    outcomes: dict[str, str] = {}
    problems: list[str] = []
    for directory in directories:
        files = sorted(directory.glob("*.xml")) + sorted(directory.glob("*.jsonl"))
        for path in files:
            reader = read_gtest_xml if path.suffix == ".xml" else read_report_log
            file_outcomes, reasons = reader(path)
            problems.extend(f"invalid-results: {path}: {reason}" for reason in reasons)
            for test_id, outcome in file_outcomes.items():
                outcomes[test_id] = _worse(outcomes.get(test_id), outcome)
    return outcomes, problems


def _read_tsv(path: Path, columns: Sequence[str]) -> list[dict[str, str]]:
    """Read a tab-separated file whose first row is the given header.

    :param path: The TSV file.
    :param columns: The expected header columns, in order.
    :returns: One dict per data row; missing trailing cells are empty strings.
    :raises ValueError: When the header does not match ``columns`` or a row
        has more cells than columns.
    """
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(reader, None)
        if header != list(columns):
            raise ValueError(f"{path}: expected header {list(columns)}, found {header}")
        rows = []
        for cells in reader:
            if not any(cells):
                continue
            if len(cells) > len(columns):
                raise ValueError(
                    f"{path}: line {reader.line_num} has {len(cells)} cells, "
                    f"expected {len(columns)}"
                )
            cells = cells + [""] * (len(columns) - len(cells))
            rows.append(dict(zip(columns, cells, strict=True)))
        return rows


def read_baseline(paths: Iterable[Path]) -> dict[tuple[str, str], str]:
    """Read baseline TSVs (``source  test_id  outcome``).

    :param paths: Baseline files.
    :returns: ``(source, test_id)`` to outcome.
    :raises ValueError: On a malformed header or an unknown outcome.
    """
    baseline: dict[tuple[str, str], str] = {}
    for path in paths:
        for row in _read_tsv(path, ("source", "test_id", "outcome")):
            if row["outcome"] not in OUTCOMES:
                raise ValueError(f"{path}: unknown outcome {row['outcome']!r}")
            baseline[(row["source"], row["test_id"])] = row["outcome"]
    return baseline


def split_test_ids(text: str) -> tuple[str, ...]:
    """Split a comma-separated list of test IDs.

    Commas inside square brackets belong to a pytest parameter ID (a SMARTS
    pattern such as ``[#7,#8]``, for example) and do not separate IDs.

    :param text: The ``new_test_ids`` cell.
    :returns: The test IDs, stripped, without empty items.
    """
    ids: list[str] = []
    depth = 0
    start = 0
    for index, char in enumerate(text):
        if char == "[":
            depth += 1
        elif char == "]":
            depth = max(depth - 1, 0)
        elif char == "," and depth == 0:
            ids.append(text[start:index])
            start = index + 1
    ids.append(text[start:])
    return tuple(item.strip() for item in ids if item.strip())


def read_disposition(path: Path) -> tuple[list[Disposition], list[str]]:
    """Read the disposition TSV and validate each row's fields.

    :param path: The disposition file.
    :returns: Every row, and one ``invalid:`` problem line per malformed row.
    """
    columns = ("source", "old_test_id", "destination", "new_test_ids", "stage", "reason")
    rows: list[Disposition] = []
    problems: list[str] = []
    for row in _read_tsv(path, columns):
        old = row["old_test_id"]
        new_ids = split_test_ids(row["new_test_ids"])
        destination = row["destination"]
        reason = row["reason"].strip()
        stage = int(row["stage"]) if row["stage"].strip().isdigit() else -1

        problem = None
        if destination not in DESTINATIONS:
            problem = f"unknown destination {destination!r}"
        elif stage not in STAGES:
            problem = f"stage must be 1-7, found {row['stage']!r}"
        elif destination == "removed" and not reason:
            problem = "removed without a reason"
        elif destination == "removed" and new_ids:
            problem = "removed but names new tests"
        elif destination != "removed" and not new_ids:
            problem = "no new test IDs"
        elif len(new_ids) > 1 and not reason:
            problem = "split without a reason"
        if problem is not None:
            problems.append(f"invalid: {old}: {problem}")
        rows.append(
            Disposition(row["source"], old, destination, new_ids, stage, reason, problem is None)
        )
    return rows, problems


def expected_outcome(baseline_outcome: str, split: bool, fixed: bool = False) -> str:
    """Return the outcome a replacement test is expected to have.

    A one-to-one move keeps the baseline outcome. The replacements of a split
    test are expected to pass, unless the old test failed or errored, which
    carries to every replacement. A fixed row's replacements are expected to
    pass whatever the baseline says.

    :param baseline_outcome: The old test's baseline outcome.
    :param split: Whether the old test is split (several new tests, or a
        split pair across repositories).
    :param fixed: Whether the row's reason starts with ``fixed:``.
    :returns: The expected outcome.
    """
    if fixed:
        return "passed"
    if not split or baseline_outcome in ("failed", "error"):
        return baseline_outcome
    return "passed"


def is_split_pair(rows: Sequence[Disposition]) -> bool:
    """Return whether the rows for one old test form a cross-repository split pair.

    :param rows: Every disposition row naming the same old test.
    :returns: True for exactly one ``chem`` and one ``bio`` row whose reasons
        both start with ``split:``.
    """
    return (
        len(rows) == 2
        and sorted(row.destination for row in rows) == ["bio", "chem"]
        and all(row.reason.startswith(SPLIT_PREFIX) for row in rows)
    )


def check(
    baseline: dict[tuple[str, str], str],
    rows: Sequence[Disposition],
    results: dict[str, str],
    repo: str,
    through_stage: int,
) -> list[str]:
    """Compare the disposition with the baseline and the results.

    :param baseline: ``(source, test_id)`` to baseline outcome.
    :param rows: Disposition rows; malformed ones only count as coverage.
    :param results: Test ID to outcome from the result files.
    :param repo: The repository whose tests are checked (``chem`` or ``bio``).
    :param through_stage: Check rows whose stage is at most this.
    :returns: One problem line per problem, empty when everything matches.
    """
    problems: list[str] = []
    checked: set[str] = set()
    groups: dict[tuple[str, str], list[Disposition]] = {}
    for row in rows:
        groups.setdefault((row.source, row.old_test_id), []).append(row)

    seen: set[tuple[str, str]] = set()
    for row in rows:
        key = (row.source, row.old_test_id)
        pair = is_split_pair(groups[key])
        if key in seen and not pair:
            problems.append(f"duplicate: {row.old_test_id}")
            continue
        first = key not in seen
        seen.add(key)
        if key not in baseline:
            if first:
                problems.append(f"unknown: {row.source} {row.old_test_id} is not in the baseline")
            continue
        if not row.valid or row.destination not in (repo, "both") or row.stage > through_stage:
            continue
        expected = expected_outcome(
            baseline[key],
            pair or len(row.new_test_ids) > 1,
            fixed=row.reason.startswith(FIXED_PREFIX),
        )
        for new_id in row.new_test_ids:
            checked.add(new_id)
            actual = results.get(new_id)
            if actual is None:
                problems.append(f"missing: {new_id}")
            elif actual != expected:
                problems.append(f"unexpected-outcome: {new_id} expected {expected}, got {actual}")

    # A failure is a failure whatever its stage or repository, and new tests
    # have no row at all. Tests an applicable row names are compared with
    # their expected outcome above, so only the rest are checked here.
    for test_id in sorted(results):
        if results[test_id] in ("failed", "error") and test_id not in checked:
            problems.append(f"unexpected-failure: {test_id} ({results[test_id]})")

    for source, test_id in sorted(baseline):
        if (source, test_id) not in seen:
            problems.append(f"undisposed: {test_id}")
    return problems


def emit_baseline(source: str, results: dict[str, str]) -> str:
    """Format results as baseline TSV rows, header included.

    :param source: The source repository name for the ``source`` column.
    :param results: Test ID to outcome.
    :returns: The TSV text.
    """
    lines = ["source\ttest_id\toutcome"]
    lines.extend(f"{source}\t{test_id}\t{results[test_id]}" for test_id in sorted(results))
    return "\n".join(lines) + "\n"


def _parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    """Parse the command line.

    :param argv: Arguments without the program name, or ``None`` for ``sys.argv``.
    :returns: The parsed arguments.
    """
    parser = argparse.ArgumentParser(
        description="Reconcile migrated test results against the baselines of the source "
        "repositories (oeio and oehealth, or oefp and vallis-chem).",
        epilog="Problem prefixes: missing, unexpected-outcome, unexpected-failure, "
        "undisposed, duplicate, invalid, unknown, invalid-results. "
        "See the module docstring for their meaning.",
    )
    parser.add_argument("--baseline", action="append", type=Path, default=[])
    parser.add_argument("--disposition", type=Path)
    parser.add_argument("--repo", choices=REPOS)
    parser.add_argument("--through-stage", type=int)
    parser.add_argument("--results", action="append", type=Path, default=[], required=True)
    parser.add_argument(
        "--emit-baseline",
        metavar="SOURCE",
        help="print the results as baseline TSV rows for SOURCE and exit",
    )
    args = parser.parse_args(argv)
    if args.emit_baseline is None:
        missing = [
            flag
            for flag, value in (
                ("--baseline", args.baseline),
                ("--disposition", args.disposition),
                ("--repo", args.repo),
                ("--through-stage", args.through_stage),
            )
            if value in (None, [])
        ]
        if missing:
            parser.error(f"the following arguments are required: {', '.join(missing)}")
    for directory in args.results:
        if not directory.is_dir():
            parser.error(f"--results {directory} is not a directory")
    return args


def main(argv: Sequence[str] | None = None) -> int:
    """Run the check, or emit a baseline, and return the exit status.

    :param argv: Arguments without the program name, or ``None`` for ``sys.argv``.
    :returns: 0 when there are no problems, 1 otherwise.
    """
    args = _parse_args(argv)
    results, invalid_results = read_results(args.results)
    if args.emit_baseline is not None:
        if invalid_results:
            for problem in invalid_results:
                print(problem, file=sys.stderr)
            return 1
        sys.stdout.write(emit_baseline(args.emit_baseline, results))
        return 0

    baseline = read_baseline(args.baseline)
    rows, problems = read_disposition(args.disposition)
    problems += invalid_results
    problems += check(baseline, rows, results, args.repo, args.through_stage)
    for problem in problems:
        print(problem)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
