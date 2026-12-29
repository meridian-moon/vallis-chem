"""Argument wiring, report output and path guards shared by every ``mol_mmpa`` command."""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import sys
import tempfile
from collections.abc import Iterable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from pathlib import Path
from typing import Any, TextIO

from vallis.chem.mmpa import DuckDBStore

PROG = "mol_mmpa"

# Distinguishes "the option does not exist on this subcommand" from an explicit
# None ("no limit"): the fragment-size flags exist on `build` only, so the other
# subcommands' namespaces lack them and their fragmentation is left unchanged.
_UNSET: Any = object()

INTEGER_COLUMNS = frozenset(
    {
        "count",
        "evidence_count",
        "radius",
        "rule_environment_id",
        "series_id",
        "cut_count",
        "constant_num_heavies",
        "num_members",
        "rgroup_num_heavies",
        "wins",
        "support",
        "overlap",
        "position",
        "environment_fingerprint_id",
        "source_id",
        "target_id",
        "id",
        "size",
    }
)
BOOLEAN_COLUMNS = frozenset({"win"})

_GZIP_HELP = "Use .gz for gzip output."

# The spellings a platform gives standard output. /proc/self/fd/1 is Linux's,
# /dev/fd/1 is what both macOS and Linux resolve /dev/stdout to.
_STANDARD_OUTPUT_NAMES = frozenset({"/dev/stdout", "/dev/fd/1", "/proc/self/fd/1"})


def _nonnegative_int(value: str) -> int:
    try:
        parsed = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"expected non-negative integer: {value}") from exc
    if parsed < 0:
        raise argparse.ArgumentTypeError(f"expected non-negative integer: {value}")
    return parsed


def _nonnegative_float(value: str) -> float:
    try:
        parsed = float(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"expected non-negative number: {value}") from exc
    if parsed < 0.0:
        raise argparse.ArgumentTypeError(f"expected non-negative number: {value}")
    return parsed


def _positive_float(value: str) -> float:
    parsed = _nonnegative_float(value)
    if parsed <= 0.0:
        raise argparse.ArgumentTypeError(f"expected positive number: {value}")
    return parsed


def _variable_ratio(value: str) -> float:
    parsed = _nonnegative_float(value)
    if parsed > 1.0:
        raise argparse.ArgumentTypeError(f"expected ratio in 0..1: {value}")
    return parsed


def _positive_variable_ratio(value: str) -> float:
    parsed = _positive_float(value)
    if parsed > 1.0:
        raise argparse.ArgumentTypeError(f"expected ratio in 0..1: {value}")
    return parsed


def _optional_nonnegative_int(value: str) -> int | None:
    if str(value).lower() == "none":
        return None
    return _nonnegative_int(value)


def _add_output_argument(
    parser: argparse.ArgumentParser,
    what: str = "TSV output path",
    *,
    flag: str = "--output",
    standard_output: str = "standard output",
) -> None:
    """Add an optional report path option, ``-`` meaning standard output.

    :param parser: Subcommand parser.
    :param what: What the path names, as the help text's subject.
    :param flag: Option name.
    :param standard_output: What ``-`` stands for, as the help text says it.
    """
    parser.add_argument(
        flag,
        default=None,
        help=f"Optional {what}, or '-' for {standard_output}. {_GZIP_HELP}",
    )


def _format_value(value: Any, column: str) -> str:
    if value is None:
        return ""
    # bool is a subclass of int, so a flag column has to be caught before the
    # numeric branches, which would print it as 1 or 0.
    if column in BOOLEAN_COLUMNS and isinstance(value, bool):
        return str(value)
    if column in INTEGER_COLUMNS and isinstance(value, int):
        return str(value)
    if isinstance(value, (float, int)):
        return f"{float(value):.5g}"
    return str(value)


def _write_tsv(rows: Iterable[Mapping[str, Any]], columns: Sequence[str], stream: TextIO) -> None:
    writer = csv.DictWriter(
        stream,
        fieldnames=columns,
        delimiter="\t",
        lineterminator="\n",
        extrasaction="ignore",
    )
    writer.writeheader()
    for row in rows:
        writer.writerow({column: _format_value(row.get(column), column) for column in columns})


@contextmanager
def _open_text_output(path: str | os.PathLike[str] | None) -> Iterator[TextIO]:
    if path is None or str(path) == "-":
        yield sys.stdout
        return

    output_path = Path(path)
    # Create the parent directory so writing to a not-yet-existing report
    # location (e.g. --output reports/pairs.tsv) succeeds instead of failing
    # with a bare file-open error. A bare filename has parent ".", for which
    # this is a harmless no-op.
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if output_path.suffix == ".gz":
        with gzip.open(output_path, "wt", encoding="utf-8", newline="") as handle:
            yield handle
        return

    with output_path.open("w", encoding="utf-8", newline="") as handle:
        yield handle


def _open_text_input(path: str | os.PathLike[str], encoding: str = "utf-8") -> TextIO:
    input_path = Path(path)
    if input_path.suffix == ".gz":
        return gzip.open(input_path, "rt", encoding=encoding, newline="")
    return input_path.open(encoding=encoding, newline="")


def _write_tsv_output(
    rows: Iterable[Mapping[str, Any]],
    columns: Sequence[str],
    output_path: str | os.PathLike[str] | None,
    comment: str | None = None,
) -> None:
    """Write a TSV report, optionally preceded by one ``#`` comment line of metadata.

    :param rows: Report rows as mappings; columns they lack are written empty.
    :param columns: Column names in output order.
    :param output_path: Output path, ``"-"`` or ``None`` for standard output.
    :param comment: Metadata text written after the ``#`` marker, or ``None``.
    """
    with _open_text_output(output_path) as stream:
        if comment is not None:
            stream.write(f"# {comment}\n")
        _write_tsv(rows, columns, stream)


def _is_standard_output(path: str | os.PathLike[str]) -> bool:
    """Whether `path` names this process's standard output.

    ``-`` is the documented spelling, but `/dev/stdout` and `/dev/fd/1` reach
    the same stream, and a reader handed two tables down one pipe cannot tell
    where the first ends. Identity is settled by stat rather than by matching
    names, so any spelling the platform provides is caught; a path that cannot
    be stat'ed is simply not standard output.

    Descriptor 1 is the subject, not ``sys.stdout``: the descriptor is what
    these names resolve through, and it stays right when ``sys.stdout`` has
    been replaced by something without a descriptor of its own.

    :param path: Path to test, or ``"-"``.
    :returns: Whether writing to it would write to standard output.
    """
    text = str(path)
    if text == "-":
        return True

    # The platform's own names for the stream. These need matching by name
    # rather than by stat: macOS reports /dev/stdout through devfs, so it
    # carries a different st_dev from the file descriptor it forwards to and
    # compares unequal despite being the very same stream.
    if text in _STANDARD_OUTPUT_NAMES or os.path.realpath(text) in _STANDARD_OUTPUT_NAMES:
        return True

    # Catches the redirected spelling -- `mol_mmpa ... > report.tsv` with
    # `--evidence report.tsv` -- where both tables land in one file by two
    # different routes. Here stat identity is exactly the right question.
    try:
        target = os.stat(text)
        stream = os.fstat(1)
    except OSError:
        return False
    return (target.st_dev, target.st_ino) == (stream.st_dev, stream.st_ino)


def _directory_is_case_insensitive(directory: str | os.PathLike[str]) -> bool:
    """Whether `directory` stores one file under several spellings.

    Asked of the filesystem rather than of the platform: a macOS machine can
    carry a case-sensitive volume and a Linux one a case-insensitive mount, so
    guessing from ``sys.platform`` is wrong on exactly the systems where it
    matters. The probe writes a uniquely named empty file and looks for it
    under a different case.

    :param directory: Directory to probe. Need not exist.
    :returns: Whether the directory holds one file under two spellings, and
        False when it cannot be probed (missing, or not writable).
    """
    try:
        with tempfile.NamedTemporaryFile(prefix="mol_mmpa_Case", dir=directory) as probe:
            name = os.path.basename(probe.name)
            swapped = name.swapcase()
            if swapped == name:
                return False
            return os.path.exists(os.path.join(directory, swapped))
    except OSError:
        return False


def _same_file(left: str | os.PathLike[str], right: str | os.PathLike[str]) -> bool:
    """Whether two paths name one file: equal resolved, one inode, or one spelling apart.

    Resolution alone misses hard links (two names, one inode), so an existing
    pair is also compared with ``os.path.samefile``. It also misses the case
    where neither file exists yet and the filesystem is case-insensitive:
    ``resolve`` keeps whatever spelling the caller typed, so ``edges.tsv`` and
    ``EDGES.tsv`` compare unequal although writing both would leave one file.
    That pair is the dangerous one, because the guards run before anything is
    written and there is no inode to compare. The filesystem is asked directly
    instead of assumed, so a case-sensitive volume still treats them as the two
    distinct files they are there.

    :param left: First path.
    :param right: Second path.
    :returns: Whether both paths name the same file.
    """
    left_path = Path(left).expanduser()
    right_path = Path(right).expanduser()
    left_resolved = left_path.resolve(strict=False)
    right_resolved = right_path.resolve(strict=False)
    if left_resolved == right_resolved:
        return True
    if left_path.exists() and right_path.exists():
        return os.path.samefile(left_path, right_path)
    if str(left_resolved).casefold() != str(right_resolved).casefold():
        return False
    return _directory_is_case_insensitive(left_resolved.parent)


def _ensure_report_output_is_not_database(
    database_path: str | os.PathLike[str], output_path: str | os.PathLike[str] | None
) -> None:
    if output_path is None or str(output_path) == "-":
        return

    # The write-ahead log and the temporary directory belong to the database as
    # much as the file named on the command line does: a report written over an
    # uncheckpointed `.wal` destroys committed transactions, and the store has
    # no way to tell that from a corrupt log afterwards.
    database = Path(database_path).expanduser()
    for suffix in (".wal", ".tmp"):
        sidecar = database.with_name(database.name + suffix)
        if _same_file(sidecar, output_path):
            raise ValueError(f"output path must differ from database: {output_path}")

    if _same_file(database_path, output_path):
        raise ValueError(f"output path must differ from database: {output_path}")


def _ensure_report_outputs_are_distinct(*paths: str | os.PathLike[str] | None) -> None:
    seen: list[str | os.PathLike[str]] = []
    for path in paths:
        if path is None or str(path) == "-":
            continue
        if any(_same_file(path, earlier) for earlier in seen):
            raise ValueError(f"report output paths must be distinct: {path}")
        seen.append(path)


def _ensure_reports_spare_database(
    database_path: str | os.PathLike[str], *paths: str | os.PathLike[str] | None
) -> None:
    """Refuse report paths that name the database, its sidecars or each other.

    :param database_path: Store path.
    :param paths: Every report path the command would write; ``None`` and
        ``-`` are skipped.
    :raises ValueError: If a path names the database or one of its sidecars,
        or two paths name one file.
    """
    for path in paths:
        _ensure_report_output_is_not_database(database_path, path)
    _ensure_report_outputs_are_distinct(*paths)


def _ensure_evidence_stream_is_not_shared(
    output_path: str | os.PathLike[str] | None,
    evidence_path: str | os.PathLike[str] | None,
    flag: str = "--evidence",
) -> None:
    """Refuse a second table on standard output while the report is written there too.

    Two tables on one stream cannot be told apart by a reader, so the caller has
    to send one of them to a file.

    :param output_path: Report path, or ``None`` or ``"-"`` for standard output.
    :param evidence_path: Second table's path, or ``None`` when it is not written.
    :param flag: The second table's option, named in the message.
    :raises ValueError: If both tables would go to standard output.
    """
    if evidence_path is None or not _is_standard_output(evidence_path):
        return
    if output_path is None or _is_standard_output(output_path):
        raise ValueError(
            f"{flag} cannot share standard output with the report; give one of them a file path"
        )


def _open_store_read_only(path: str | os.PathLike[str]) -> Any:
    """Open a store for the read commands: DuckDB read-only mode, no schema DDL, no writer lock.

    :param path: DuckDB database path; it must already exist.
    :returns: :class:`vallis.chem.mmpa.DuckDBStore` opened read-only.
    :raises ValueError: If the database does not exist.
    """
    database_path = Path(path)
    if not database_path.exists():
        raise ValueError(f"missing database: {database_path}")
    return DuckDBStore(database_path, read_only=True)


def _format_row_error_summary(
    path: str | os.PathLike[str], errors: Sequence[str], *, max_detail: int = 10
) -> str:
    """Build a concise multi-row error message for a malformed input file.

    :param path: Source file path for context.
    :param errors: Ordered per-row error strings.
    :param max_detail: Maximum number of row errors to list inline.
    :returns: A single summary string listing up to ``max_detail`` rows.
    """
    count = len(errors)
    lines = [f"{count} invalid row(s) in {path}:"]
    lines.extend(f"  {error}" for error in errors[:max_detail])
    if count > max_detail:
        lines.append(f"  ... and {count - max_detail} more")
    return "\n".join(lines)
