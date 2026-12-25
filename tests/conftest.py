"""Collection rules shared by every test directory."""

import functools
from pathlib import Path

import pytest

# The mmpa port imports oemmpa's tests unchanged and rewrites them file by file
# in stages 4 and 5. Until then they import oemmpa or read oemmpa's file layout,
# so they would fail every full run, and check_manifest.py reports any failure
# as unexpected whatever its stage. mmpa_unported.txt names those modules; the
# task that rewrites a module deletes its line. Plan Task 30 removes the list
# and this guard.
_TESTS_DIR = Path(__file__).resolve().parent
_REPO_ROOT = _TESTS_DIR.parent


@functools.cache
def _unported_mmpa_modules() -> frozenset[Path]:
    """Read the unported module list once.

    :returns: The listed modules as absolute paths.
    """
    lines = (_TESTS_DIR / "mmpa_unported.txt").read_text(encoding="utf-8").splitlines()
    return frozenset(
        _REPO_ROOT / line.strip() for line in lines if line.strip() and not line.startswith("#")
    )


def pytest_ignore_collect(collection_path: Path, config: pytest.Config) -> bool | None:
    """Ignore a module listed in ``mmpa_unported.txt``.

    :param collection_path: The path pytest is about to collect.
    :param config: The pytest configuration (unused).
    :returns: True to ignore the module, None to leave the decision to pytest.
    """
    if collection_path.resolve() in _unported_mmpa_modules():
        return True
    return None
