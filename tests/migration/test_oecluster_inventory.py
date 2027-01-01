"""Tests for the inventory of oecluster's public names.

``docs/migration/oecluster-inventory.tsv`` comes from ``api_inventory.py``,
which asks Clang for the C++ declarations and reads Python's ``__all__``, and
``oecluster-signatures.json`` from its ``signatures`` command. Later tasks use
both to show that the port lost nothing.
"""

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = REPO_ROOT / "scripts" / "migration" / "api_inventory.py"
INVENTORY = REPO_ROOT / "docs" / "migration" / "oecluster-inventory.tsv"
SIGNATURES = REPO_ROOT / "docs" / "migration" / "oecluster-signatures.json"
API_MAP = REPO_ROOT / "docs" / "hyperpowers" / "specs" / "2026-12-27-cluster-port-api-map.tsv"


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Read a TSV file with a header row.

    :param path: File to read.
    :returns: One dict per row.
    """
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def inventory_names(methods: bool) -> list[tuple[str, str]]:
    """List the inventory's names in the form of the API map's ``old`` column.

    :param methods: Also include the public C++ methods, which the map leaves
        to their classes.
    :returns: ``(language, name)`` pairs.
    """
    names = []
    for row in read_tsv(INVENTORY):
        if row["kind"] == "method" and not methods:
            continue
        name = row["name"]
        if row["language"] == "Python":
            name = f"{row['header']}.{name}"
        names.append((row["language"], name))
    return names


def map_old_names() -> list[tuple[str, str]]:
    """List the names the API map accounts for.

    :returns: ``(language, old)`` pairs.
    """
    return [(row["language"], row["old"]) for row in read_tsv(API_MAP)]


def test_every_public_name_has_a_map_row():
    mapped = set(map_old_names())
    missing = [n for n in inventory_names(methods=False) if n not in mapped]
    assert missing == []


def test_every_map_row_names_something_public():
    assert sorted(set(map_old_names()) - set(inventory_names(methods=False))) == []


def test_inventory_counts():
    rows = read_tsv(INVENTORY)
    assert sum(r["language"] == "Python" for r in rows) == 102
    assert sum(r["language"] == "C++" and r["kind"] != "method" for r in rows) == 178


def test_every_destination_is_unique_and_every_exception_has_a_reason():
    rows = read_tsv(API_MAP)
    renamed = [(r["language"], r["new"]) for r in rows if r["disposition"] == "renamed"]
    assert len(renamed) == len(set(renamed))
    assert all(r["new"] for r in rows if r["disposition"] != "removed")
    assert all(r["note"] for r in rows if r["disposition"] == "removed")


def test_signatures_cover_every_python_function_and_class():
    signatures = json.loads(SIGNATURES.read_text())
    public = {name for language, name in inventory_names(methods=False) if language == "Python"}
    # The two version attributes are values, so they have no signature.
    assert set(signatures) == public - {"oecluster.__version__", "oecluster.__version_info__"}
    # A default's address would change on every run.
    assert " at 0x" not in SIGNATURES.read_text()


SAMPLE_MODULE = """\
_MISSING = object()


class Unreadable:
    __signature__ = "not a signature"


def run(items=_MISSING, *, k: int = 3, name=None, **kwargs):
    pass


VERSION = "1"
__all__ = ["run", "Unreadable", "VERSION"]
"""


def test_signatures_records_kinds_and_stable_defaults(tmp_path: Path):
    (tmp_path / "sample.py").write_text(SAMPLE_MODULE)
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "signatures", "--module", "sample"],
        capture_output=True,
        text=True,
        check=True,
        env={**os.environ, "PYTHONPATH": str(tmp_path)},
    )
    assert json.loads(proc.stdout) == {
        "sample.run": [
            ["items", "POSITIONAL_OR_KEYWORD", "<_MISSING>"],
            ["k", "KEYWORD_ONLY", "3"],
            ["name", "KEYWORD_ONLY", "None"],
            ["kwargs", "VAR_KEYWORD", None],
        ],
        "sample.Unreadable": None,
    }
