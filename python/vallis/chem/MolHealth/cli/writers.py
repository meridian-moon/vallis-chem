"""Report writers for ``check``: table, JSON, JSON Lines and CSV.

Every writer reads the record built by :func:`make_record`, whose ``result``
is the parsed ``MolHealth.to_json`` object, so all formats agree.
"""

from __future__ import annotations

import csv
import errno
import json
import math
import re
import sys
from collections.abc import Iterator
from typing import Any, Protocol, TextIO

from openeye import oechem
from rich.console import Console
from rich.table import Table
from rich.text import Text

from vallis.chem import MolHealth

__all__ = [
    "CSV_COLUMNS",
    "SEVERITY_RANK",
    "CsvWriter",
    "JsonLinesWriter",
    "JsonWriter",
    "TableWriter",
    "Writer",
    "iter_findings",
    "iter_leaves",
    "make_console",
    "make_record",
]

Record = dict[str, Any]
Node = dict[str, Any]

SEVERITY_RANK = {"INFO": 0, "WARNING": 1, "ERROR": 2}

CSV_COLUMNS = (
    "source",
    "index",
    "title",
    "assessment",
    "code",
    "severity",
    "kind",
    "chain",
    "residue_name",
    "residue_number",
    "insert_code",
    "subject_atoms",
    "partner_atoms",
    "observed",
    "expected",
    "deviation",
    "message",
)

# Copied from vallis.chem.MolHealth.view.SEVERITY_COLORS, which cannot be imported
# without cnotebook.
_SEVERITY_STYLES = {"INFO": "#4C78A8", "WARNING": "#F58518", "ERROR": "#E45756"}
_STATUS_STYLES = {
    "PASS": "green",
    "WARN": "#F58518",
    "FAIL": "#E45756",
    "ERROR": "#E45756",
    "NOT_APPLICABLE": "dim",
}

# Width of a table written to a file or a pipe, where there is no terminal to
# measure; wide enough that assessment names and metrics are not wrapped.
_FILE_WIDTH = 200


class Writer(Protocol):
    """What ``check`` needs from a report writer."""

    def write(self, record: Record) -> None:
        """Write one molecule's record."""

    def close(self) -> None:
        """Finish the report; the stream itself is closed by the caller."""


_OTHER_SURROGATES = re.compile("[\ud800-\udc7f\udd00-\udfff]")


def _valid_text(text: str) -> str:
    """Return text with each lone surrogate replaced by U+FFFD.

    OEChem and the filesystem hand a byte that is not valid UTF-8 to Python as a
    lone surrogate, which no strict encoder (and no strict JSON parser) accepts.
    Those are U+DC80 to U+DCFF, which surrogateescape turns back into the bytes
    so that a run of them that is valid UTF-8 is recovered; any other lone
    surrogate has no byte to escape to and is replaced first.
    """
    text = _OTHER_SURROGATES.sub("\ufffd", text)
    return text.encode("utf-8", "surrogateescape").decode("utf-8", "replace")


def make_record(source: str, index: int, mol: oechem.OEMolBase, result: Any) -> Record:
    """Build the record every writer reads for one molecule.

    :param source: The input path as given on the command line.
    :param index: The 0-based position of the molecule in its file.
    :param mol: The molecule, for its title.
    :param result: The ``AssessmentResult`` of the root suite.
    :returns: ``{"source", "index", "title", "result"}``.
    """
    try:
        text = MolHealth.to_json(result)
    except RuntimeError as error:
        if "invalid UTF-8" not in str(error):
            raise
        raise ValueError(
            "the result holds text that is not valid UTF-8 "
            "(a chain id, residue or atom name read from the file)"
        ) from error
    return {
        "source": _valid_text(source),
        "index": index,
        "title": _valid_text(mol.GetTitle()),
        "result": json.loads(text),
    }


def _metric_text(value: float | None) -> str:
    """Return a metric for the table: whole below 1e15 in full, else six significant digits.

    ``to_json`` gives every metric as a float, so a count arrives as ``1445.0``;
    ``:g`` would show a count of a million or more in exponent form. A whole
    value of 1e15 or more is also left to ``:g`` so that one huge metric does not
    make a very long cell.

    ``None`` is how a non-finite metric arrives: ``to_json`` writes NaN as JSON
    ``null`` (``number()`` in ``src/MolHealth/json.cpp``), and calling ``to_json``
    on results holding ``inf`` and ``-inf`` showed that the JSON library dumps
    those as ``null`` too.

    :param value: The metric from the result tree, or ``None``.
    :returns: The text for the table cell, ``"n/a"`` for ``None``.
    """
    if value is None:
        return "n/a"
    if math.isfinite(value) and value.is_integer() and abs(value) < 1e15:
        return str(int(value))
    return f"{value:g}"


def iter_findings(node: Node) -> Iterator[tuple[str, dict[str, Any]]]:
    """Yield ``(assessment name, finding)`` for a result tree, depth first."""
    for finding in node["findings"]:
        yield node["assessment"], finding
    for child in node["children"]:
        yield from iter_findings(child)


def iter_leaves(node: Node) -> Iterator[Node]:
    """Yield the nodes of a result tree that have no children, depth first."""
    if not node["children"]:
        yield node
    for child in node["children"]:
        yield from iter_leaves(child)


def _residue_atom(finding: dict[str, Any]) -> dict[str, Any] | None:
    """Return the first SUBJECT atom of a finding, else its first atom, else None."""
    atoms = finding["atoms"]
    return next((atom for atom in atoms if atom["role"] == "subject"), atoms[0] if atoms else None)


def _residue_label(atom: dict[str, Any]) -> str:
    """Return ``chain residue_name residue_number+insert_code``, without blank parts."""
    number = f"{atom['residue_number']}{atom['insert_code']}"
    return " ".join(part for part in (atom["chain_id"], atom["residue_name"], number) if part)


def _atom_label(atom: dict[str, Any]) -> str:
    """Return an atom as ``A GLU 23 CD``."""
    return f"{_residue_label(atom)} {atom['atom_name']}"


def _atoms_with_role(finding: dict[str, Any], role: str) -> list[dict[str, Any]]:
    return [atom for atom in finding["atoms"] if atom["role"] == role]


_FORMULA_PREFIXES = ("=", "+", "-", "@", "\t", "\r")


def _cell(value: Any) -> Any:
    """Return a CSV cell: an empty string for null, otherwise the value."""
    return "" if value is None else value


def _text_cell(value: str) -> str:
    """Return a CSV text cell that spreadsheet software will not evaluate.

    A cell whose first character, after any leading spaces, is ``=``, ``+``,
    ``-``, ``@``, a tab or a carriage return is run as a formula when the file
    is opened (spreadsheets ignore the spaces), and CSV quoting does not stop
    that, so such a value (a title or file name from untrusted input) gets a
    leading apostrophe.
    """
    return "'" + value if value.lstrip(" ").startswith(_FORMULA_PREFIXES) else value


class JsonWriter:
    """Write one JSON document holding every record.

    The document is written as records arrive, so no record is kept; close()
    ends it, which keeps it valid when the run stops early.
    """

    def __init__(self, stream: TextIO) -> None:
        self._stream = stream
        self._count = 0
        envelope = {
            "health_version": MolHealth.__version__,
            "schema_version": MolHealth.JSON_SCHEMA_VERSION,
        }
        # The envelope minus its closing brace, so "molecules" can follow.
        self._stream.write(json.dumps(envelope)[:-1] + ', "molecules": [')

    def write(self, record: Record) -> None:
        self._stream.write(("," if self._count else "") + "\n" + json.dumps(record))
        self._count += 1

    def close(self) -> None:
        self._stream.write("\n]}\n")
        self._stream.flush()


class JsonLinesWriter:
    """Write one record per line, flushed as each molecule finishes."""

    def __init__(self, stream: TextIO) -> None:
        self._stream = stream

    def write(self, record: Record) -> None:
        self._stream.write(json.dumps(record) + "\n")
        self._stream.flush()

    def close(self) -> None:
        self._stream.flush()


class CsvWriter:
    """Write one row per finding at or above a severity."""

    def __init__(self, stream: TextIO, min_severity: str) -> None:
        self._stream = stream
        self._min_rank = SEVERITY_RANK[min_severity.upper()]
        # A fixed "\n" so that standard output and files end lines alike.
        self._writer = csv.writer(stream, lineterminator="\n")
        self._writer.writerow(CSV_COLUMNS)

    def write(self, record: Record) -> None:
        for assessment, finding in iter_findings(record["result"]):
            if SEVERITY_RANK[finding["severity"]] < self._min_rank:
                continue
            atom = _residue_atom(finding)
            self._writer.writerow(
                [
                    _text_cell(record["source"]),
                    record["index"],
                    _text_cell(record["title"]),
                    assessment,
                    finding["code"],
                    finding["severity"],
                    finding["kind"],
                    _text_cell(atom["chain_id"]) if atom else "",
                    _text_cell(atom["residue_name"]) if atom else "",
                    atom["residue_number"] if atom else "",
                    _text_cell(atom["insert_code"]) if atom else "",
                    _text_cell(
                        "; ".join(_atom_label(a) for a in _atoms_with_role(finding, "subject"))
                    ),
                    _text_cell(
                        "; ".join(_atom_label(a) for a in _atoms_with_role(finding, "partner"))
                    ),
                    _cell(finding["observed"]),
                    _cell(finding["expected"]),
                    _cell(finding["deviation"]),
                    _text_cell(finding["message"]),
                ]
            )

    def close(self) -> None:
        self._stream.flush()


class _PipeAwareConsole(Console):
    """A console that lets a closed pipe reach the caller.

    rich's default handler redirects standard output and exits with status 1,
    which would bypass the command's own handling of a failed write.
    """

    def on_broken_pipe(self) -> None:
        self.quiet = True
        raise BrokenPipeError(errno.EPIPE, "Broken pipe")


def make_console(stream: TextIO) -> Console:
    """Return a rich console on a stream: coloured on a terminal, plain text elsewhere."""
    # rich treats FORCE_COLOR as "is a terminal" for any stream, which would put
    # escape codes in a named file; only standard output may be coloured.
    if stream is sys.stdout:
        console = _PipeAwareConsole(file=stream, highlight=False)
    else:
        console = _PipeAwareConsole(file=stream, highlight=False, force_terminal=False)
    if not console.is_terminal:
        console.width = _FILE_WIDTH
    return console


class TableWriter:
    """Print the summary table and, optionally, the findings table.

    Rows are kept until close() because a table needs every row to size its
    columns.
    """

    def __init__(self, stream: TextIO, findings: bool, min_severity: str) -> None:
        self._console = make_console(stream)
        self._summary = Table(
            "source",
            "index",
            "title",
            "assessment",
            "status",
            "findings",
            "metrics",
            title="Summary",
        )
        self._findings = (
            Table(
                "source",
                "index",
                "title",
                "assessment",
                "severity",
                "residue",
                "atoms",
                "message",
                title="Findings",
            )
            if findings
            else None
        )
        self._min_rank = SEVERITY_RANK[min_severity.upper()]

    def write(self, record: Record) -> None:
        source, index, title = record["source"], str(record["index"]), record["title"]
        for leaf in iter_leaves(record["result"]):
            counts = [
                sum(1 for f in leaf["findings"] if f["severity"] == severity)
                for severity in SEVERITY_RANK
            ]
            # The metrics are the to_json values: whole numbers below 1e15 in full
            # ("1445"), others to six digits ("1.14466"), non-finite ones as "n/a".
            metrics = ", ".join(
                f"{name}={_metric_text(value)}" for name, value in leaf["metrics"].items()
            )
            self._summary.add_row(
                Text(source),
                Text(index),
                Text(title),
                Text(leaf["assessment"]),
                Text(leaf["status"], style=_STATUS_STYLES.get(leaf["status"], "")),
                Text("/".join(str(count) for count in counts)),
                Text(metrics),
            )
        if self._findings is None:
            return
        for assessment, finding in iter_findings(record["result"]):
            if SEVERITY_RANK[finding["severity"]] < self._min_rank:
                continue
            atom = _residue_atom(finding)
            self._findings.add_row(
                Text(source),
                Text(index),
                Text(title),
                Text(assessment),
                Text(finding["severity"], style=_SEVERITY_STYLES[finding["severity"]]),
                Text(_residue_label(atom) if atom else ""),
                Text(", ".join(a["atom_name"] for a in _atoms_with_role(finding, "subject"))),
                Text(finding["message"]),
            )

    def close(self) -> None:
        self._console.print(self._summary)
        if self._findings is not None:
            self._console.print(self._findings)
        self._console.file.flush()
