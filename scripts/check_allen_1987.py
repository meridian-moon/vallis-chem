"""Check the curated Allen (1987) table against the paper's PDF.

Compares the six numbers (d, m, sigma, q_l, q_u, n) of every row that carries
values with the PDF's text layer, read with ``pdftotext -layout``. The text
layer splits some numbers with a single space ("0.01 1" for 0.011), so a space
between digits is removed before comparing. Rows are taken in the paper's
order (the ``row`` column) and each text row must be found on a later line
than the row before it, so one row's numbers cannot confirm another row.
A row the text layer cannot confirm must be marked ``check = image`` with an
``image_note`` of the form ``S<page>: d m sigma q_l q_u n``, copied from the
printed page. Its own garbled line must still be present in the text layer
(most of its values), which keeps the following rows in step.

Usage::

    python3 scripts/check_allen_1987.py src/MolHealth/data/allen_1987_organic_bonds.csv paper.pdf
"""

from __future__ import annotations

import argparse
import csv
import re
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path

VALUE_FIELDS = ("d", "m", "sigma", "q_l", "q_u", "n")
SPLIT_NUMBER = re.compile(r"(?<=[\d.]) (?=\d)")
# An image row's own line is garbled by OCR, so it cannot be matched exactly. Four of the six
# values is lenient enough for that (the real table needs five); anchoring too far ahead only
# makes a later text row fail loudly, never pass silently.
ANCHOR_MIN_VALUES = 4
IMAGE_NOTE = re.compile(r"^S(\d{1,2}): (\S+) (\S+) (\S+) (\S+) (\S+) (\S+)$")


@dataclass
class CheckReport:
    """The outcome of checking the table against the PDF."""

    matched: int = 0
    attested: int = 0
    failures: list[str] = field(default_factory=list)


def read_rows(path: Path) -> list[dict[str, str]]:
    """Read the curated table."""
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def tokenize_lines(text: str) -> list[list[str]]:
    """Split text-layer lines into tokens, rejoining numbers split by one space."""
    return [SPLIT_NUMBER.sub("", line).split() for line in text.splitlines()]


def text_layer_lines(pdf: Path) -> list[list[str]]:
    """Return the tokenized text layer of a PDF."""
    result = subprocess.run(
        ["pdftotext", "-layout", str(pdf), "-"], capture_output=True, text=True, check=True
    )
    return tokenize_lines(result.stdout)


def find_values(wanted: list[str], lines: list[list[str]], start: int) -> int | None:
    """Return the first line at or after ``start`` holding the values as consecutive tokens."""
    width = len(wanted)
    for index in range(start, len(lines)):
        tokens = lines[index]
        if any(tokens[i : i + width] == wanted for i in range(len(tokens) - width + 1)):
            return index
    return None


def find_anchor(wanted: list[str], lines: list[list[str]], start: int) -> int | None:
    """Return the first line at or after ``start`` holding enough of the values as tokens."""
    for index in range(start, len(lines)):
        if sum(value in lines[index] for value in wanted) >= ANCHOR_MIN_VALUES:
            return index
    return None


def check_rows(rows: list[dict[str, str]], lines: list[list[str]]) -> CheckReport:
    """Check every row that carries values against the tokenized text layer.

    Rows are checked in original order whatever the file order, because
    curation reorders rows within a bond type. Every valued row, image rows
    included, consumes its own source line: a text row must match exactly, an
    image row must find a line holding most of its values.
    """
    report = CheckReport()
    cursor = 0
    for row in sorted(rows, key=lambda r: int(r["row"])):
        if not row["d"]:
            continue
        label = f"row {row['row']} ({row['Bond']}: {row['Substructure']})"
        wanted = [row[name] for name in VALUE_FIELDS]
        if row["check"] == "text":
            found = find_values(wanted, lines, cursor)
            if found is None:
                report.failures.append(
                    f"{label}: marked text but not found in the text layer after the previous row"
                )
            else:
                report.matched += 1
                cursor = found + 1
        elif row["check"] == "image":
            note = IMAGE_NOTE.match(row["image_note"])
            if note is None:
                report.failures.append(f"{label}: marked image but image_note is malformed")
            elif list(note.groups()[1:]) != wanted:
                report.failures.append(f"{label}: image_note numbers differ from the row's values")
            else:
                anchor = find_anchor(wanted, lines, cursor)
                if anchor is None:
                    report.failures.append(
                        f"{label}: marked image but no line in the text layer after the previous"
                        " row carries most of its values"
                    )
                else:
                    report.attested += 1
                    cursor = anchor + 1
        else:
            report.failures.append(f"{label}: check is {row['check']!r}; expected text or image")
    return report


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point."""
    parser = argparse.ArgumentParser(
        description="Check the curated Allen (1987) table against the paper's PDF."
    )
    parser.add_argument("table", type=Path, help="path to allen_1987_organic_bonds.csv")
    parser.add_argument("pdf", type=Path, help="path to the paper's PDF")
    args = parser.parse_args(argv)
    if not args.pdf.is_file():
        print(f"check_allen_1987: no such PDF: {args.pdf}", file=sys.stderr)
        return 1
    try:
        lines = text_layer_lines(args.pdf)
    except (OSError, subprocess.CalledProcessError) as error:
        print(f"check_allen_1987: pdftotext failed: {error}", file=sys.stderr)
        return 1
    report = check_rows(read_rows(args.table), lines)
    for failure in report.failures:
        print(failure, file=sys.stderr)
    print(f"{report.matched} rows matched in the text layer; {report.attested} attested by image")
    return 1 if report.failures else 0


if __name__ == "__main__":
    sys.exit(main())
