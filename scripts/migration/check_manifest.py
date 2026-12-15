"""Reconcile migrated test results against the oeio/oehealth baseline.

The baseline TSVs record every test the source repositories ran and its
outcome. The disposition TSV assigns each baseline test to a destination
repository and names the tests that replace it. This script checks that the
disposition covers the baseline exactly once (or exactly twice, as a split
pair) and that every replacement due by a given stage appears in a set of
result files with its expected outcome.

A test whose chemistry assertions move to vallis-chem and whose protein
assertions move to vallis-bio is a split pair: two rows for the same old test,
one ``chem`` and one ``bio``, each with a reason starting ``split:``. Each row
is checked only under its own ``--repo`` and its own stage.

Result files are GoogleTest XML reports (``*.xml``) and pytest-reportlog
JSON Lines files (``*.jsonl``). Standard library only, so it runs under any
Python >= 3.11 without a project environment.

Example::

    python scripts/migration/check_manifest.py \\
        --baseline docs/migration/baseline-oeio.tsv \\
        --baseline docs/migration/baseline-oehealth.tsv \\
        --disposition docs/migration/disposition.tsv \\
        --repo chem --through-stage 1 --results build/debug/results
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
STAGES = range(1, 5)
SPLIT_PREFIX = "split:"

# When one test ID appears in several result files, the worst outcome wins,
# so a failure in any run cannot be hidden by a pass in another.
_SEVERITY = {"passed": 0, "skipped": 1, "failed": 2, "error": 3}


@dataclass(frozen=True)
class Disposition:
    """One row of the disposition manifest.

    :param source: Source repository (``oeio`` or ``oehealth``).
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


def read_gtest_xml(path: Path) -> dict[str, str]:
    """Read test outcomes from a GoogleTest XML report.

    The ID is ``<classname>.<name>``, which for parameterized tests gives
    ``<Prefix>/<Suite>.<Test>/<Index>``. Disabled tests (``status="notrun"``)
    count as skipped.

    :param path: The XML report.
    :returns: Test ID to outcome.
    """
    outcomes: dict[str, str] = {}
    for case in ET.parse(path).getroot().iter("testcase"):
        test_id = f"{case.get('classname', '')}.{case.get('name', '')}"
        if case.find("failure") is not None or case.find("error") is not None:
            outcome = "failed"
        elif (
            case.get("result") == "skipped"
            or case.get("status") == "notrun"
            or case.find("skipped") is not None
        ):
            outcome = "skipped"
        else:
            outcome = "passed"
        outcomes[test_id] = _worse(outcomes.get(test_id), outcome)
    return outcomes


def read_report_log(path: Path) -> dict[str, str]:
    """Read test outcomes from a pytest-reportlog JSON Lines file.

    Only ``TestReport`` lines are used. A failed call phase gives ``failed``;
    otherwise a failed setup or teardown gives ``error``; otherwise any
    skipped phase gives ``skipped``; otherwise ``passed``. Collection errors
    are reported on standard error, because the tests they hide have no
    ``TestReport`` line.

    :param path: The report log.
    :returns: pytest node ID to outcome.
    """
    phases: dict[str, dict[str, str]] = {}
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if not line.strip():
                continue
            record = json.loads(line)
            report_type = record.get("$report_type")
            if report_type == "CollectReport" and record.get("outcome") == "failed":
                print(
                    f"warning: collection error in {path}: {record.get('nodeid')}",
                    file=sys.stderr,
                )
            if report_type != "TestReport":
                continue
            phases.setdefault(record["nodeid"], {})[record["when"]] = record["outcome"]

    outcomes: dict[str, str] = {}
    for nodeid, by_phase in phases.items():
        if by_phase.get("call") == "failed":
            outcome = "failed"
        elif "failed" in (by_phase.get("setup"), by_phase.get("teardown")):
            outcome = "error"
        elif "skipped" in by_phase.values():
            outcome = "skipped"
        else:
            outcome = "passed"
        outcomes[nodeid] = outcome
    return outcomes


def read_results(directories: Iterable[Path]) -> dict[str, str]:
    """Read every ``*.xml`` and ``*.jsonl`` result file in the directories.

    :param directories: Result directories (not searched recursively).
    :returns: Test ID to outcome, merged across all files.
    """
    outcomes: dict[str, str] = {}
    for directory in directories:
        files = sorted(directory.glob("*.xml")) + sorted(directory.glob("*.jsonl"))
        for path in files:
            reader = read_gtest_xml if path.suffix == ".xml" else read_report_log
            for test_id, outcome in reader(path).items():
                outcomes[test_id] = _worse(outcomes.get(test_id), outcome)
    return outcomes


def _read_tsv(path: Path, columns: Sequence[str]) -> list[dict[str, str]]:
    """Read a tab-separated file whose first row is the given header.

    :param path: The TSV file.
    :param columns: The expected header columns, in order.
    :returns: One dict per data row; missing trailing cells are empty strings.
    :raises ValueError: When the header does not match ``columns``.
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
            cells = cells + [""] * (len(columns) - len(cells))
            rows.append(dict(zip(columns, cells, strict=False)))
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
            problem = f"stage must be 1-4, found {row['stage']!r}"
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


def expected_outcome(baseline_outcome: str, split: bool) -> str:
    """Return the outcome a replacement test is expected to have.

    A one-to-one move keeps the baseline outcome. The replacements of a split
    test are expected to pass, unless the old test failed or errored, which
    carries to every replacement.

    :param baseline_outcome: The old test's baseline outcome.
    :param split: Whether the old test is split (several new tests, or a
        split pair across repositories).
    :returns: The expected outcome.
    """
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
        expected = expected_outcome(baseline[key], pair or len(row.new_test_ids) > 1)
        for new_id in row.new_test_ids:
            actual = results.get(new_id)
            if actual is None:
                problems.append(f"missing: {new_id}")
            elif actual != expected:
                problems.append(f"unexpected-outcome: {new_id} expected {expected}, got {actual}")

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
        description="Reconcile migrated test results against the oeio/oehealth baseline."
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
    results = read_results(args.results)
    if args.emit_baseline is not None:
        sys.stdout.write(emit_baseline(args.emit_baseline, results))
        return 0

    baseline = read_baseline(args.baseline)
    rows, problems = read_disposition(args.disposition)
    problems += check(baseline, rows, results, args.repo, args.through_stage)
    for problem in problems:
        print(problem)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
