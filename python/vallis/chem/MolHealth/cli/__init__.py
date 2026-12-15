"""The ``oehealth`` command line: run assessments on structure files.

``oehealth check`` assesses every molecule of every input file and writes a
table, JSON, JSON Lines or CSV report; ``oehealth list`` names the suites and
assessments it can run. ``import oehealth`` never imports this package.
"""

from __future__ import annotations

import errno
import os
import sys
from collections.abc import Sequence
from typing import NoReturn, TextIO

import rich_click as click
from click.core import ParameterSource
from rich.table import Table
from rich.text import Text

import oehealth
from oehealth.cli.annotate import AnnotationWriter, is_annotation_path
from oehealth.cli.reading import read_molecules, same_file
from oehealth.cli.running import ASSESSMENTS, SUITES, build_root
from oehealth.cli.writers import (
    CsvWriter,
    JsonLinesWriter,
    JsonWriter,
    TableWriter,
    Writer,
    make_console,
    make_record,
)

__all__ = ["main"]

_COMPLETENESS = {"info": oehealth.Severity_INFO, "warning": oehealth.Severity_WARNING}
# The C runtime reports a write to a pipe whose reader has closed as EINVAL
# on Windows, where POSIX gives EPIPE.
_WINDOWS = sys.platform == "win32"
_FAILING = {"fail": {"FAIL", "ERROR"}, "warn": {"WARN", "FAIL", "ERROR"}}


def _report_problem(message: str) -> None:
    click.echo(f"oehealth: {message}", err=True)


def _open_report(path: str) -> tuple[TextIO, bool]:
    """Open the report stream: standard output for ``-``, otherwise the named file.

    :returns: The stream and whether this call created the file.
    """
    if path == "-":
        # A title or path outside the terminal's or code page's encoding must be
        # escaped rather than abort the report. A replacement stream that lacks
        # reconfigure keeps its own errors mode.
        reconfigure = getattr(sys.stdout, "reconfigure", None)
        if reconfigure is not None:
            reconfigure(errors="backslashreplace")
        return sys.stdout, False
    # Exclusive creation decides ownership in the open itself, so a file that
    # another process creates concurrently is never mistaken for ours and
    # removed. An existing file is opened for appending so that opening does
    # not empty it; the caller empties it once every output is known to open.
    try:
        return open(path, "x", encoding="utf-8", errors="backslashreplace"), True
    except FileExistsError:
        return open(path, "a", encoding="utf-8", errors="backslashreplace"), False


def _make_writer(output_format: str, stream: TextIO, findings: bool, min_severity: str) -> Writer:
    if output_format == "json":
        return JsonWriter(stream)
    if output_format == "jsonl":
        return JsonLinesWriter(stream)
    if output_format == "csv":
        return CsvWriter(stream, min_severity)
    return TableWriter(stream, findings, min_severity)


def _check_paths(files: Sequence[str], output: str, annotate: str | None) -> None:
    """Refuse outputs that name an input or each other, before anything is opened."""
    outputs = [("--output", output)] if output != "-" else []
    if annotate is not None:
        outputs.append(("--annotate", annotate))
    for option, path in outputs:
        for source in files:
            if same_file(path, source):
                raise click.UsageError(f"{option} {path} is the input file {source}")
    if len(outputs) == 2 and same_file(outputs[0][1], outputs[1][1]):
        raise click.UsageError("--output and --annotate name the same file")


@click.group()
@click.version_option(oehealth.__version__, prog_name="oehealth")
def main() -> None:
    """Assess the health of molecular structures with oehealth."""


@main.command(name="list")
@click.pass_context
def list_command(ctx: click.Context) -> None:
    """List the suites and single assessments that check can run."""
    console = make_console(sys.stdout)
    severity = oehealth.Severity_WARNING
    suites = Table("suite", "description", "children", title="Suites")
    for name in sorted(SUITES):
        suite = SUITES[name](severity)
        children = ", ".join(child.GetName() for child in suite.GetChildren())
        suites.add_row(Text(suite.GetName()), Text(suite.GetDescription()), Text(children))
    assessments = Table("assessment", "description", title="Assessments")
    for name in sorted(ASSESSMENTS):
        assessment = ASSESSMENTS[name](severity)
        assessments.add_row(Text(assessment.GetName()), Text(assessment.GetDescription()))
    try:
        console.print(suites)
        console.print(assessments)
    except OSError as error:
        _standard_output_failed(ctx, error)


@main.command()
@click.argument("files", nargs=-1, required=True, type=click.Path(exists=True, dir_okay=False))
@click.option(
    "--suite",
    "suites",
    multiple=True,
    type=click.Choice(sorted(SUITES)),
    help="Run this suite. Repeatable.",
)
@click.option(
    "--assessment",
    "assessments",
    multiple=True,
    type=click.Choice(sorted(ASSESSMENTS)),
    help="Run this single assessment. Repeatable.",
)
@click.option(
    "--completeness-severity",
    type=click.Choice(["info", "warning"]),
    default="warning",
    show_default=True,
    help="Severity of missing-atom and chain-break findings.",
)
@click.option("--altloc", is_flag=True, help="Keep every alternate location of PDB files.")
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "json", "jsonl", "csv"]),
    default="table",
    show_default=True,
    help="Report format.",
)
@click.option(
    "-o", "--output", default="-", show_default=True, help="Report path, or - for standard output."
)
@click.option("--findings", is_flag=True, help="Add a table of findings (table format only).")
@click.option(
    "--min-severity",
    type=click.Choice(["info", "warning", "error"]),
    default="info",
    show_default=True,
    help="Lowest finding severity in the findings table and the CSV.",
)
@click.option(
    "--annotate", help="Write annotated structures here (.pdb, .ent, .cif or .oeb, optionally .gz)."
)
@click.option(
    "--by-residue", is_flag=True, help="With --annotate, give atoms their residue's worst severity."
)
@click.option(
    "--fail-on",
    type=click.Choice(["fail", "warn"]),
    default="fail",
    show_default=True,
    help="Lowest root status that gives exit status 1.",
)
@click.pass_context
def check(
    ctx: click.Context,
    files: tuple[str, ...],
    suites: tuple[str, ...],
    assessments: tuple[str, ...],
    completeness_severity: str,
    altloc: bool,
    output_format: str,
    output: str,
    findings: bool,
    min_severity: str,
    annotate: str | None,
    by_residue: bool,
    fail_on: str,
) -> None:
    """Assess every molecule of every FILE and write a report.

    Exit status 0 means no molecule failed, 1 that a molecule's status is FAIL
    or ERROR (or WARN with --fail-on warn), and 2 a usage or input problem.
    """
    if findings and output_format != "table":
        raise click.UsageError("--findings applies only to --format table")
    if ctx.get_parameter_source("min_severity") != ParameterSource.DEFAULT and (
        output_format in ("json", "jsonl") or (output_format == "table" and not findings)
    ):
        raise click.UsageError("--min-severity applies only to --format csv and to --findings")
    if annotate is not None and not is_annotation_path(annotate):
        raise click.UsageError("--annotate must end in .pdb, .ent, .cif or .oeb, optionally .gz")
    if by_residue and annotate is None:
        raise click.UsageError("--by-residue applies only with --annotate")
    _check_paths(files, output, annotate)

    # Both outputs must open before either is emptied, so a run that cannot
    # open one leaves an existing file at the other path intact.
    try:
        stream, created = _open_report(output)
    except OSError as error:
        _report_problem(f"{output}: {error.strerror or error}")
        ctx.exit(2)
    try:
        annotator = AnnotationWriter(annotate, by_residue) if annotate is not None else None
    except OSError as error:
        if output != "-":
            _close_quietly(stream)
            if created:
                _remove_quietly(output)
        _report_problem(str(error))
        ctx.exit(2)
    if output != "-" and stream.seekable():
        try:
            stream.seek(0)
            stream.truncate()
        except OSError as error:
            if annotator is not None:
                annotator.close()
            _close_quietly(stream)
            _report_problem(f"{output}: {error.strerror or error}")
            ctx.exit(2)

    root = build_root(suites, assessments, _COMPLETENESS[completeness_severity])
    problems = 0
    failed = False

    def problem(path: str, reason: str) -> None:
        nonlocal problems
        problems += 1
        _report_problem(f"{path}: {reason}")

    try:
        writer = _make_writer(output_format, stream, findings, min_severity)
        for source, index, mol in read_molecules(files, altloc, problem):
            # Run raises for a molecule it cannot assess (no 3D coordinates);
            # that molecule is reported and the rest are still checked.
            try:
                result = root.Run(mol)
            except Exception as error:
                problem(source, f"molecule {index}: {error}")
                continue
            # to_json rejects text that is not valid UTF-8 (a chain id, say), so a
            # record that cannot be built is the same kind of problem.
            try:
                record = make_record(source, index, mol, result)
            except Exception as error:
                problem(source, f"molecule {index}: {error}")
                continue
            writer.write(record)
            if annotator is not None:
                annotator.write(mol, result)
            failed |= record["result"]["status"] in _FAILING[fail_on]
        # A failed write skips this, so a broken report is not given an ending.
        writer.close()
        if output != "-":
            stream.close()
    except OSError as error:
        if output == "-":
            _standard_output_failed(ctx, error)
        _report_problem(f"{output}: {error.strerror}" if error.strerror else str(error))
        _close_quietly(stream)
        ctx.exit(2)
    finally:
        if annotator is not None:
            annotator.close()
    ctx.exit(2 if problems else 1 if failed else 0)


def _standard_output_failed(ctx: click.Context, error: OSError) -> NoReturn:
    """Report a failed write to standard output and exit with status 2."""
    closed_pipe = isinstance(error, BrokenPipeError) or (_WINDOWS and error.errno == errno.EINVAL)
    # The failed write left bytes in sys.stdout's buffer; silencing it keeps the
    # exit flush from failing again with a traceback and status 120.
    _silence_stdout()
    if not closed_pipe:
        # A closed pipe is the reader's choice (as "| head" does), so it is not reported.
        _report_problem(f"standard output: {error.strerror}" if error.strerror else str(error))
    ctx.exit(2)


def _close_quietly(stream: TextIO) -> None:
    """Close a report file after a failed write, ignoring a second failure."""
    try:
        stream.close()
    except OSError:
        pass


def _remove_quietly(path: str) -> None:
    """Remove a file this run created, ignoring a failure to do so."""
    try:
        os.remove(path)
    except OSError:
        pass


def _silence_stdout() -> None:
    """Point standard output at the null device so the exit flush cannot fail."""
    try:
        devnull = os.open(os.devnull, os.O_WRONLY)
        os.dup2(devnull, sys.stdout.fileno())
    except (OSError, ValueError, AttributeError):
        pass
