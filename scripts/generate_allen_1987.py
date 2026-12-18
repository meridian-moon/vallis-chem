"""Generate the Allen et al. (1987) bond-length table from the curated CSV.

The input is ``src/health/data/allen_1987_organic_bonds.csv``: the paper's table as
extracted from the PDF, plus curation columns. The outputs are a C++ source
file holding the rows with ``use = yes`` in file order, which is the order the
matcher tries them, and a test header holding each of those rows' example
molecules.

Usage::

    python3 scripts/generate_allen_1987.py src/health/data/allen_1987_organic_bonds.csv \\
        src/health/data/allen_1987.cpp tests/cpp/allen_1987_examples.h

Both outputs are already clang-format clean; the tables are kept one row per
line inside ``clang-format off`` regions.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import sys
from dataclasses import dataclass
from pathlib import Path

EXTRACTED_FIELDS = ("Bond", "Substructure", "d", "m", "sigma", "q_l", "q_u", "n", "Note")
CURATION_FIELDS = (
    "row", "smarts", "example_smiles", "negative_smiles", "use", "reason", "check",
    "image_note", "reviewed",
)  # fmt: skip
FIELDS = EXTRACTED_FIELDS + CURATION_FIELDS

REFERENCE = [
    "// Reference: Allen, F.H., Kennard, O., Watson, D.G., Brammer, L., Orpen, A.G.",
    "// & Taylor, R. (1987). Tables of bond lengths determined by X-ray and neutron",
    "// diffraction. Part 1. Bond lengths in organic compounds. J. Chem. Soc.,",
    "// Perkin Trans. 2, S1-S19. doi:10.1039/P298700000S1",
]


class GeneratorError(Exception):
    """Raised when the CSV cannot be converted faithfully."""


@dataclass(frozen=True)
class UsableRow:
    """A row with ``use = yes``, holding the fields the generated files need."""

    row: int
    bond: str
    substructure: str
    smarts: str
    d: str
    sigma: str
    n: str
    example_smiles: str
    negative_smiles: str


def c_string(text: str) -> str:
    """Return a C++ string literal for UTF-8 text.

    Bytes outside printable ASCII become three-digit octal escapes. A hex escape
    would run on into a following hex digit ("\\xe2\\x89\\x83C" reads as 0x83C),
    while an octal escape always stops after three digits.
    """
    parts = ['"']
    for byte in text.encode("utf-8"):
        if byte in (0x22, 0x5C):
            parts.append("\\" + chr(byte))
        elif 0x20 <= byte < 0x7F:
            parts.append(chr(byte))
        else:
            parts.append(f"\\{byte:03o}")
    parts.append('"')
    return "".join(parts)


def check_positive(text: str, what: str, label: str) -> None:
    """Fail unless text is a positive number."""
    try:
        value = float(text)
    except ValueError:
        raise GeneratorError(f"{label}: {what} {text!r} is not a number") from None
    if not value > 0:
        raise GeneratorError(f"{label}: {what} must be positive, got {text!r}")


def read_rows(text: str) -> list[dict[str, str]]:
    """Parse the CSV text and check its header."""
    if text.startswith("\ufeff"):
        raise GeneratorError("the CSV starts with a byte-order mark; save it as UTF-8 without one")
    reader = csv.DictReader(io.StringIO(text, newline=""))
    if tuple(reader.fieldnames or ()) != FIELDS:
        raise GeneratorError(f"unexpected header {reader.fieldnames}; expected {list(FIELDS)}")
    return list(reader)


def usable_rows(rows: list[dict[str, str]]) -> list[UsableRow]:
    """Check every row and return the usable ones in file order."""
    seen: set[int] = set()
    usable: list[UsableRow] = []
    for line, row in enumerate(rows, start=2):
        label = f"line {line} (row {row['row']!r}, {row['Bond']})"
        try:
            number = int(row["row"])
        except ValueError:
            raise GeneratorError(f"{label}: row must be an integer") from None
        if number in seen:
            raise GeneratorError(f"{label}: row {number} appears twice")
        seen.add(number)
        if row["use"] == "no":
            if not row["reason"].strip():
                raise GeneratorError(f"{label}: use is no but reason is empty")
            continue
        if row["use"] != "yes":
            raise GeneratorError(f"{label}: use must be yes or no, got {row['use']!r}")
        for name in ("smarts", "example_smiles"):
            if not row[name].strip():
                raise GeneratorError(f"{label}: use is yes but {name} is empty")
        check_positive(row["d"], "d", label)
        check_positive(row["sigma"], "sigma", label)
        if not row["n"].isdigit() or int(row["n"]) < 1:
            raise GeneratorError(f"{label}: n must be a positive integer, got {row['n']!r}")
        usable.append(
            UsableRow(
                row=number,
                bond=row["Bond"],
                substructure=row["Substructure"],
                smarts=row["smarts"],
                d=row["d"],
                sigma=row["sigma"],
                n=row["n"],
                example_smiles=row["example_smiles"],
                negative_smiles=row["negative_smiles"],
            )
        )
    return usable


def emit_array(declaration: str, type_name: str, name: str, entries: list[str]) -> list[str]:
    """Emit one ``std::array`` definition, one row per line."""
    if not entries:
        return [f"{declaration} std::array<{type_name}, 0> {name}{{}};", ""]
    # clang-format would pack several rows onto each line, which makes the
    # table hard to compare with the CSV.
    opening = f"{declaration} std::array<{type_name}, {len(entries)}> {name}{{{{"
    lines = ["// clang-format off", opening]
    lines.extend(f"    {entry}," for entry in entries)
    lines += ["}};", "// clang-format on", ""]
    return lines


def render_table(rows: list[UsableRow], source_name: str, source_sha256: str) -> str:
    """Render src/health/data/allen_1987.cpp."""
    entries = [
        f"{{{r.row}, {c_string(r.bond)}, {c_string(r.substructure)}, {c_string(r.smarts)}, "
        f"{r.d}, {r.sigma}, {r.n}}}"
        for r in rows
    ]
    lines = [
        "// Allen et al. (1987) mean bond lengths in organic compounds: the usable rows",
        "// of the curated table, in matching order.",
        "//",
        "// Generated by scripts/generate_allen_1987.py. Do not edit by hand.",
        "//",
        f"// Source: {source_name}",
        f"// Source SHA-256: {source_sha256}",
        *REFERENCE,
        "// Command (one line, from the repository root):",
        "//   python3 scripts/generate_allen_1987.py"
        " src/health/data/allen_1987_organic_bonds.csv",
        "//   src/health/data/allen_1987.cpp tests/cpp/allen_1987_examples.h",
        "",
        '#include "data/allen_1987.h"',
        "",
        "#include <array>",
        "",
        "namespace vallis::chem::health::data {",
        "namespace {",
        "",
        "// Lengths such as 1.443 and 1.414 are measurements that only happen to lie",
        "// near log2(e) and sqrt(2).",
        "// NOLINTBEGIN(modernize-use-std-numbers)",
        *emit_array("constexpr", "AllenRow", "ALLEN_ROWS", entries),
        "// NOLINTEND(modernize-use-std-numbers)",
        "} // namespace",
        "",
        "RowSpan<AllenRow> allen_rows() { return {ALLEN_ROWS.data(), ALLEN_ROWS.size()}; }",
        "",
        "} // namespace vallis::chem::health::data",
        "",
    ]
    return "\n".join(lines)


def render_examples(rows: list[UsableRow], source_sha256: str) -> str:
    """Render tests/cpp/allen_1987_examples.h."""
    entries = [
        f"{{{r.row}, {c_string(r.example_smiles)}, {c_string(r.negative_smiles)}}}" for r in rows
    ]
    lines = [
        "// Example molecules for the usable Allen et al. (1987) rows, for tests only.",
        "//",
        "// Generated by scripts/generate_allen_1987.py. Do not edit by hand.",
        f"// Source SHA-256: {source_sha256}",
        "",
        "#ifndef VALLIS_HEALTH_TESTS_ALLEN_1987_EXAMPLES_H",
        "#define VALLIS_HEALTH_TESTS_ALLEN_1987_EXAMPLES_H",
        "",
        "#include <array>",
        "",
        "namespace vallis::chem::health::test {",
        "",
        "/// \\brief The example molecules of one usable row, in the table's order.",
        "///",
        "/// Atoms mapped 1 and 2 are the bond. The row must win for the example's",
        "/// bond and must not win for the negative example's bond. negative_smiles",
        "/// is empty when the row states no exclusion.",
        "struct AllenExample {",
        "    int row;",
        "    const char* example_smiles;",
        "    const char* negative_smiles;",
        "};",
        "",
        *emit_array("inline constexpr", "AllenExample", "ALLEN_EXAMPLES", entries),
        "} // namespace vallis::chem::health::test",
        "",
        "#endif // VALLIS_HEALTH_TESTS_ALLEN_1987_EXAMPLES_H",
        "",
    ]
    return "\n".join(lines)


def generate(source: Path) -> tuple[str, str]:
    """Read the curated CSV and return the generated table and examples header.

    The file is read once as bytes so that the recorded SHA-256 describes exactly
    the text that was parsed.
    """
    raw = source.read_bytes()
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as error:
        raise GeneratorError(f"{source.name} is not UTF-8: {error}") from None
    rows = usable_rows(read_rows(text))
    digest = hashlib.sha256(raw).hexdigest()
    return render_table(rows, source.name, digest), render_examples(rows, digest)


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point."""
    parser = argparse.ArgumentParser(
        description="Generate the Allen (1987) C++ table and test examples from the curated CSV."
    )
    parser.add_argument("source", type=Path, help="path to allen_1987_organic_bonds.csv")
    parser.add_argument("table", type=Path, help="path of the C++ table to write")
    parser.add_argument("examples", type=Path, help="path of the test header to write")
    args = parser.parse_args(argv)
    try:
        table, examples = generate(args.source)
    except GeneratorError as error:
        print(f"generate_allen_1987: {error}", file=sys.stderr)
        return 1
    # Fixed LF endings keep the outputs byte-identical on Windows.
    args.table.write_text(table, encoding="utf-8", newline="\n")
    args.examples.write_text(examples, encoding="utf-8", newline="\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
