"""Collection rules shared by every test directory."""

import re
from pathlib import Path

import pytest

# The mmpa port imports oemmpa's tests unchanged and rewrites them file by file
# in stages 4 and 5. Until a module is rewritten it still imports oemmpa, which
# is not installed, or oemmpa's benchmark modules at their old top-level
# ``benchmarks`` path (they now live in ``benchmarks/mmpa``). Collecting such a
# module is a collection error that fails every full run (check_manifest.py
# rejects those results). Skipping exactly these modules lets each file be
# collected as soon as its rewrite lands. Plan Task 30 removes this guard.
_IMPORTED_MMPA_DIRS = tuple(Path(__file__).parent / name for name in ("python/mmpa", "parity/mmpa"))
_IMPORTS_OEMMPA = re.compile(
    r"^\s*(?:import|from)\s+(?:oemmpa\b|benchmarks(?!\.mmpa\b)\b)", re.MULTILINE
)


def pytest_ignore_collect(collection_path: Path, config: pytest.Config) -> bool | None:
    """Ignore an imported mmpa test module whose source still imports oemmpa's code.

    :param collection_path: The path pytest is about to collect.
    :param config: The pytest configuration (unused).
    :returns: True to ignore the module, None to leave the decision to pytest.
    """
    if collection_path.suffix != ".py" or not any(
        collection_path.is_relative_to(directory) for directory in _IMPORTED_MMPA_DIRS
    ):
        return None
    if _IMPORTS_OEMMPA.search(collection_path.read_text(encoding="utf-8")):
        return True
    return None
