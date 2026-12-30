"""Tests for scripts/generate_sequence_matrices.py. The download mode is never run."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "generate_sequence_matrices.py"
NCBI = ROOT / "tests" / "data" / "sequence" / "ncbi"
COMMITTED = ROOT / "src" / "detail" / "sequence" / "matrices.cpp"
NAMES = ("BLOSUM62", "BLOSUM80", "PAM30", "PAM70")


def run_generator(directory: Path, tmp_path: Path) -> tuple[subprocess.CompletedProcess[str], Path]:
    """Run the generate mode as a separate process, as a developer would."""
    output = tmp_path / "matrices.cpp"
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "generate", str(directory), str(output)],
        capture_output=True,
        text=True,
        check=False,
    )
    return result, output


def test_regeneration_is_byte_identical(tmp_path: Path) -> None:
    # The inputs are copied so that the output cannot depend on where they live.
    directory = tmp_path / "ncbi"
    directory.mkdir()
    for name in NAMES:
        (directory / name).write_bytes((NCBI / name).read_bytes())
    result, output = run_generator(directory, tmp_path)
    assert result.returncode == 0, result.stderr
    assert output.read_bytes() == COMMITTED.read_bytes()


def test_header_records_input_digests() -> None:
    header = COMMITTED.read_text(encoding="utf-8").split("#include", 1)[0]
    for name in NAMES:
        digest = hashlib.sha256((NCBI / name).read_bytes()).hexdigest()
        assert f"// Source: tests/data/sequence/ncbi/{name}\n// SHA-256: {digest}\n" in header


def replace_line(prefix: str, edit: Callable[[str], str]) -> Callable[[str], str]:
    """Return a text edit that applies `edit` to the first line starting with `prefix`."""

    def apply(text: str) -> str:
        lines = text.split("\n")
        index = next(i for i, line in enumerate(lines) if line.startswith(prefix))
        lines[index] = edit(lines[index])
        return "\n".join(lines)

    return apply


@pytest.mark.parametrize(
    ("edit", "message"),
    [
        (replace_line("   A  R", lambda line: line.replace("A  R", "R  A")), "column letters"),
        (replace_line("R ", lambda line: "K" + line[1:]), "row 2 is 'K', expected 'R'"),
        (replace_line("A ", lambda line: line.replace(" 4", " x", 1)), "'x' is not an integer"),
        (replace_line("A ", lambda line: line.rsplit(maxsplit=1)[0]), "23 cells, expected 24"),
        (replace_line("* ", lambda line: ""), "23 rows, expected 24"),
    ],
)
def test_unexpected_input_is_an_error(
    tmp_path: Path, edit: Callable[[str], str], message: str
) -> None:
    directory = tmp_path / "ncbi"
    directory.mkdir()
    for name in NAMES:
        text = (NCBI / name).read_text(encoding="ascii")
        if name == "BLOSUM62":
            text = edit(text)
        (directory / name).write_text(text, encoding="ascii")
    result, output = run_generator(directory, tmp_path)
    assert result.returncode == 1
    assert "BLOSUM62" in result.stderr
    assert message in result.stderr
    assert not output.exists()
