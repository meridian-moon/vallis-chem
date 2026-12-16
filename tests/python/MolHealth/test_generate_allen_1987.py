"""Tests for scripts/generate_allen_1987.py, run on a committed excerpt."""

from __future__ import annotations

import csv
import hashlib
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SCRIPT = ROOT / "scripts" / "generate_allen_1987.py"
EXCERPT = ROOT / "tests" / "data" / "allen_1987_excerpt.csv"
TABLE_CSV = ROOT / "src" / "MolHealth" / "data" / "allen_1987_organic_bonds.csv"
COMMITTED_TABLE = ROOT / "src" / "MolHealth" / "data" / "allen_1987.cpp"
COMMITTED_EXAMPLES = ROOT / "tests" / "cpp" / "allen_1987_examples.h"


Run = tuple[subprocess.CompletedProcess[str], Path, Path]


def run_generator(source: Path, tmp_path: Path) -> Run:
    """Run the generator as a separate process, as a developer would."""
    table = tmp_path / "allen_1987.cpp"
    examples = tmp_path / "allen_1987_examples.h"
    result = subprocess.run(
        [sys.executable, str(SCRIPT), str(source), str(table), str(examples)],
        capture_output=True,
        text=True,
        check=False,
    )
    return result, table, examples


def generate_excerpt(tmp_path: Path) -> tuple[str, str]:
    """Generate both outputs from the excerpt and return their text."""
    result, table, examples = run_generator(EXCERPT, tmp_path)
    assert result.returncode == 0, result.stderr
    return table.read_text(encoding="utf-8"), examples.read_text(encoding="utf-8")


def edited_excerpt(tmp_path: Path, edit: Callable[[list[dict[str, str]]], None]) -> Path:
    """Write a copy of the excerpt after an edit to its rows."""
    with EXCERPT.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        fields = list(reader.fieldnames or [])
        rows = list(reader)
    edit(rows)
    source = tmp_path / "edited.csv"
    with source.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return source


def expect_error(tmp_path: Path, source: Path, message: str) -> None:
    """Run the generator and expect exit status 1, the message, and no output files."""
    result, table, examples = run_generator(source, tmp_path)
    assert result.returncode == 1
    assert message in result.stderr
    assert not table.exists()
    assert not examples.exists()


def test_emits_usable_rows_in_file_order(tmp_path: Path) -> None:
    table, _ = generate_excerpt(tmp_path)
    assert "constexpr std::array<AllenRow, 3> ALLEN_ROWS{{" in table
    assert table.index("{107, ") < table.index("{221, ") < table.index("{247, ")
    assert "{2, " not in table
    assert "{277, " not in table


def test_escapes_non_ascii_text_as_octal(tmp_path: Path) -> None:
    table, _ = generate_excerpt(tmp_path)
    expected = (
        r'{221, "Car\342\211\203Car", "in phenyl rings with C*,H subst. only: '
        r'C\342\211\203C (overall)", "[c:1]:[c:2]", 1.384, 0.013, 3264},'
    )
    assert expected in table


def test_writes_the_examples_header(tmp_path: Path) -> None:
    _, examples = generate_excerpt(tmp_path)
    assert "inline constexpr std::array<AllenExample, 3> ALLEN_EXAMPLES{{" in examples
    assert '{247, "C[CH2:1][Cl:2]", "Cl[CH2][CH2:1][Cl:2]"},' in examples
    assert '{221, "[cH:1]1[cH:2]cccc1", ""},' in examples


def test_records_source_checksum_and_reference(tmp_path: Path) -> None:
    table, examples = generate_excerpt(tmp_path)
    digest = hashlib.sha256(EXCERPT.read_bytes()).hexdigest()
    assert f"// Source SHA-256: {digest}\n" in table
    assert f"// Source SHA-256: {digest}\n" in examples
    assert "// Source: allen_1987_excerpt.csv\n" in table
    assert "doi:10.1039/P298700000S1" in table


def test_table_without_usable_rows_is_empty(tmp_path: Path) -> None:
    source = edited_excerpt(tmp_path, lambda rows: rows.__setitem__(slice(None), rows[:1]))
    result, table, examples = run_generator(source, tmp_path)
    assert result.returncode == 0, result.stderr
    assert "constexpr std::array<AllenRow, 0> ALLEN_ROWS{};" in table.read_text(encoding="utf-8")
    assert "inline constexpr std::array<AllenExample, 0> ALLEN_EXAMPLES{};" in examples.read_text(
        encoding="utf-8"
    )


def test_byte_order_mark_is_an_error(tmp_path: Path) -> None:
    source = tmp_path / "bom.csv"
    source.write_bytes(b"\xef\xbb\xbf" + EXCERPT.read_bytes())
    expect_error(tmp_path, source, "byte-order mark")


def test_unexpected_header_is_an_error(tmp_path: Path) -> None:
    source = tmp_path / "header.csv"
    source.write_text(
        EXCERPT.read_text(encoding="utf-8").replace(",reviewed\n", "\n", 1), encoding="utf-8"
    )
    expect_error(tmp_path, source, "unexpected header")


def test_unused_row_without_reason_is_an_error(tmp_path: Path) -> None:
    source = edited_excerpt(tmp_path, lambda rows: rows[0].update(reason=""))
    expect_error(tmp_path, source, "reason is empty")


def test_unknown_use_value_is_an_error(tmp_path: Path) -> None:
    source = edited_excerpt(tmp_path, lambda rows: rows[1].update(use="maybe"))
    expect_error(tmp_path, source, "use must be yes or no")


def test_usable_row_without_smarts_is_an_error(tmp_path: Path) -> None:
    source = edited_excerpt(tmp_path, lambda rows: rows[1].update(smarts=""))
    expect_error(tmp_path, source, "smarts is empty")


def test_repeated_row_number_is_an_error(tmp_path: Path) -> None:
    source = edited_excerpt(tmp_path, lambda rows: rows[2].update(row="107"))
    expect_error(tmp_path, source, "appears twice")


def test_non_positive_sigma_is_an_error(tmp_path: Path) -> None:
    source = edited_excerpt(tmp_path, lambda rows: rows[1].update(sigma="0"))
    expect_error(tmp_path, source, "sigma must be positive")


def test_committed_outputs_reproduce_from_the_committed_csv(tmp_path: Path) -> None:
    result, table, examples = run_generator(TABLE_CSV, tmp_path)
    assert result.returncode == 0, result.stderr
    assert table.read_bytes() == COMMITTED_TABLE.read_bytes()
    assert examples.read_bytes() == COMMITTED_EXAMPLES.read_bytes()
