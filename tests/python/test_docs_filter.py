"""Tests for docs/site/doxygen_filter.py, which needs neither Sphinx nor Doxygen."""

from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "docs" / "site" / "doxygen_filter.py"
SPEC = importlib.util.spec_from_file_location("doxygen_filter", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
doxygen_filter = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(doxygen_filter)


@pytest.mark.parametrize(
    ("line", "expected"),
    [
        ("/// :param mol: The molecule.\n", "/// \\param mol The molecule.\n"),
        ("    /// :returns: True: always.\n", "    /// \\returns True: always.\n"),
        (" * :param text: String to test.\n", " * \\param text String to test.\n"),
        (
            "/// :raises std::invalid_argument: If n is 0.\n",
            "/// \\throws std::invalid_argument If n is 0.\n",
        ),
        ("/// :throws BuildError: When it fails.\n", "/// \\throws BuildError When it fails.\n"),
        ("/// See :cpp:func:`detail::run` first.\n", "/// See detail::run() first.\n"),
        ("/// A :cpp:class:`Batch` of rows.\n", "/// A Batch of rows.\n"),
    ],
)
def test_fields_become_doxygen_commands(line: str, expected: str) -> None:
    assert doxygen_filter.rewrite_line(line) == expected


@pytest.mark.parametrize(
    "line",
    [
        "/// \\param mol The molecule.\n",
        "/// \\throws std::out_of_range: When i is past the end.\n",
        "// :param mol: Not a documentation comment.\n",
        'const char* text = ":param mol: x";\n',
        "int f(int a); // see :cpp:func:`g`\n",
        "    friend class Reader;\n",
    ],
)
def test_other_lines_are_unchanged(line: str) -> None:
    assert doxygen_filter.rewrite_line(line) == line


def test_friend_declarations_of_internal_types_are_blanked() -> None:
    assert doxygen_filter.rewrite_line("    friend class detail::Resolver;\n") == "\n"


def test_the_script_prints_the_whole_file(tmp_path: Path) -> None:
    header = tmp_path / "a.h"
    header.write_text("/// Bohr³.\n/// :param x: X.\nint f(int x);\n", encoding="utf-8")
    result = subprocess.run([sys.executable, SCRIPT, header], capture_output=True, check=True)
    lines = result.stdout.decode("utf-8").splitlines()
    assert lines == ["/// Bohr³.", "/// \\param x X.", "int f(int x);"]
