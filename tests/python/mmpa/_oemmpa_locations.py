"""Locate in this tree the oemmpa tests and files that the parity tables name.

``tests/parity/mmpa`` keeps oemmpa's tables byte for byte, so their columns
still name oemmpa's own layout: ``tests/python/test_cli.py``,
``tests/cpp/test_fragmenter.cpp``, ``tests/data/mmpdb/test_data.smi``. The port
moved, renamed and in places rewrote those tests in C++, and the disposition
manifest records where each one went. Reading the manifest through
``check_manifest``, rather than keeping a second map here, means the parity
tables and the migration manifest cannot drift apart.
"""

from __future__ import annotations

import functools
import importlib
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
DISPOSITION_PATH = REPO_ROOT / "docs" / "migration" / "disposition-mmpa.tsv"
CPP_TEST_ROOT = REPO_ROOT / "tests" / "cpp"

# The import moved oemmpa's test data and parity tables below an mmpa
# directory; everything else under them kept its relative path.
_RELOCATED_PREFIXES = (
    ("tests/data/", "tests/data/mmpa/"),
    ("tests/parity/", "tests/parity/mmpa/"),
)

# A GoogleTest ID is Suite.Name, with an instantiation prefix and a parameter
# index for parameterized tests: Prefix/Suite.Name/0.
_GTEST_ID = re.compile(r"^(?:[^/.]+/)?(?P<suite>\w+)\.(?P<name>\w+)(?:/\d+)?$")
_PARAMETERS = re.compile(r"\[.*\]$")


def _check_manifest():
    scripts = str(REPO_ROOT / "scripts" / "migration")
    if scripts not in sys.path:
        sys.path.insert(0, scripts)
    return importlib.import_module("check_manifest")


@functools.cache
def _oemmpa_dispositions():
    rows, problems = _check_manifest().read_disposition(DISPOSITION_PATH)
    assert problems == [], problems
    return tuple(row for row in rows if row.source == "oemmpa")


def _test_name(test_id: str) -> str:
    """Return the bare test name of a pytest or GoogleTest ID.

    :param test_id: ``path::[Class::]name[params]`` or ``[Prefix/]Suite.Name[/N]``.
    :returns: The function or GoogleTest name, without parameters.
    """
    if "::" in test_id:
        return _PARAMETERS.sub("", test_id.rsplit("::", 1)[1])
    match = _GTEST_ID.match(test_id)
    assert match is not None, f"not a pytest or GoogleTest ID: {test_id}"
    return match["name"]


def resolve_oemmpa_test(oemmpa_file: str, oemmpa_test: str) -> tuple:
    """Return the disposition rows of the oemmpa test a parity table names.

    A pytest file matches the IDs under that path whose function is
    ``oemmpa_test``, whatever their class or parameters. oemmpa's GoogleTest
    IDs carry no file, so a C++ file matches every ID whose test name is
    ``oemmpa_test``.

    :param oemmpa_file: The oemmpa test file, relative to oemmpa's root.
    :param oemmpa_test: The test function or GoogleTest name.
    :returns: The matching ``check_manifest.Disposition`` rows, possibly empty.
    """
    if oemmpa_file.endswith(".py"):
        candidates = (
            row for row in _oemmpa_dispositions() if row.old_test_id.startswith(f"{oemmpa_file}::")
        )
    else:
        candidates = (row for row in _oemmpa_dispositions() if "::" not in row.old_test_id)
    return tuple(row for row in candidates if _test_name(row.old_test_id) == oemmpa_test)


@functools.cache
def _cpp_test_sources() -> str:
    return "\n".join(
        path.read_text(encoding="utf-8") for path in sorted(CPP_TEST_ROOT.rglob("*.cpp"))
    )


def vallis_test_exists(test_id: str) -> bool:
    """Say whether a test the disposition names is defined in this tree.

    :param test_id: A pytest ID relative to the repository root, or a
        GoogleTest ID defined somewhere under ``tests/cpp``.
    :returns: True when the file defines the function, or a ``TEST``,
        ``TEST_F`` or ``TEST_P`` defines the GoogleTest.
    """
    if "::" in test_id:
        path = REPO_ROOT / test_id.split("::", 1)[0]
        return path.is_file() and f"def {_test_name(test_id)}(" in path.read_text(
            encoding="utf-8"
        )
    match = _GTEST_ID.match(test_id)
    if match is None:
        return False
    definition = rf"\bTEST(?:_F|_P)?\(\s*{match['suite']}\s*,\s*{match['name']}\s*\)"
    return re.search(definition, _cpp_test_sources()) is not None


def vallis_path(oemmpa_path: str) -> Path:
    """Return where a data or parity file oemmpa names lives in this tree.

    :param oemmpa_path: A path relative to oemmpa's root.
    :returns: The absolute path in this repository.
    """
    for old, new in _RELOCATED_PREFIXES:
        if oemmpa_path.startswith(old):
            return REPO_ROOT / (new + oemmpa_path.removeprefix(old))
    return REPO_ROOT / oemmpa_path
