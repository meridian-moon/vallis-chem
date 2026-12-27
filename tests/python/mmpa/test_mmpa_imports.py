"""Import behavior and public names of ``vallis.chem.mmpa``."""

import csv
import re
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
API_MAP = REPO_ROOT / "docs" / "hyperpowers" / "specs" / "2026-12-24-mmpa-port-api-map.tsv"

# A top-level name of the package: vallis.chem.mmpa.<name>, with no further dot.
_TOP_LEVEL = re.compile(r"^vallis\.chem\.mmpa\.([A-Za-z_][A-Za-z0-9_]*)$")
# C++ rows name the Python exception class of each error type in their note.
_NOTE_DESTINATION = re.compile(r"^Python: (vallis\.chem\.mmpa\.[A-Za-z_][A-Za-z0-9_]*) ")


def map_top_level_destinations() -> list[str]:
    """Return the top-level Python names the API map gives ``vallis.chem.mmpa``.

    :returns: The names, sorted.
    """
    with API_MAP.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    names = set()
    for row in rows:
        destinations = [row["new"]]
        note = _NOTE_DESTINATION.match(row["note"])
        if note is not None:
            destinations.append(note.group(1))
        for destination in destinations:
            match = _TOP_LEVEL.match(destination)
            if match is not None:
                names.add(match.group(1))
    return sorted(names)


def test_all_is_the_map_destinations():
    from vallis.chem import mmpa

    assert mmpa.__all__ == map_top_level_destinations()


def test_import_loads_no_optional_dependency():
    # A fresh interpreter, because this one may have imported them already.
    code = (
        "import sys, vallis.chem.mmpa; "
        "names = ('openeye.oechem', 'pandas', 'polars', 'rdkit', 'scipy', 'duckdb'); "
        "print(sorted(n for n in names if n in sys.modules))"
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    assert result.stdout.strip() == "[]"


def test_duckdb_library_version_is_pinned():
    from vallis.chem import mmpa

    assert mmpa.duckdb_library_version() == "v1.5.4"
