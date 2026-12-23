"""Tests for scripts/generate_desalt_patterns.py."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SCRIPT = ROOT / "scripts" / "generate_desalt_patterns.py"
SALTS = ROOT / "src" / "desalt" / "data" / "salts.smarts"
SOLVENTS = ROOT / "src" / "desalt" / "data" / "solvents.smarts"
COMMITTED = ROOT / "src" / "desalt" / "bundled_patterns.cpp"


Run = tuple[subprocess.CompletedProcess[str], Path]


def run_generator(salts: Path, solvents: Path, output: Path) -> Run:
    """Run the generator as a separate process, as a developer would."""
    result = subprocess.run(
        [sys.executable, str(SCRIPT), str(salts), str(solvents), str(output)],
        capture_output=True,
        text=True,
        check=False,
    )
    return result, output


def expect_rejection(tmp_path: Path, content: bytes, message: str) -> None:
    """Expect exit status 1, a message naming the source, and no output file."""
    source = tmp_path / "bad_salts.smarts"
    source.write_bytes(content)
    result, output = run_generator(source, SOLVENTS, tmp_path / "out.cpp")
    assert result.returncode == 1, result.stderr
    assert source.name in result.stderr
    assert message in result.stderr
    assert not output.exists()


def test_reproduces_the_committed_file(tmp_path: Path) -> None:
    result, output = run_generator(SALTS, SOLVENTS, tmp_path / "out.cpp")
    assert result.returncode == 0, result.stderr
    assert output.read_text(encoding="utf-8") == COMMITTED.read_text(encoding="utf-8")


def test_crlf_sources_give_the_same_output(tmp_path: Path) -> None:
    outputs = []
    for name, ending in (("lf", b"\n"), ("crlf", b"\r\n")):
        directory = tmp_path / name
        directory.mkdir()
        sources = []
        for source in (SALTS, SOLVENTS):
            # The committed file may itself be a CRLF checkout on Windows.
            text = source.read_bytes().replace(b"\r\n", b"\n")
            copy = directory / source.name
            copy.write_bytes(text.replace(b"\n", ending))
            sources.append(copy)
        result, output = run_generator(sources[0], sources[1], directory / "out.cpp")
        assert result.returncode == 0, result.stderr
        outputs.append(output.read_bytes())
    assert outputs[0] == outputs[1]


def test_rejects_the_raw_string_delimiter(tmp_path: Path) -> None:
    expect_rejection(tmp_path, b'[Cl] Halide )VALLIS_DESALT"\n', "delimiter")


def test_rejects_text_that_is_not_utf8(tmp_path: Path) -> None:
    expect_rejection(tmp_path, b"[Cl] Halide \xff\n", "not UTF-8")


def test_rejects_text_over_16380_bytes(tmp_path: Path) -> None:
    expect_rejection(tmp_path, b"//" + b"x" * 16380 + b"\n", "16380")
