"""Tests for the inventory of oemmpa 6.0.0's public API and its API map.

``docs/migration/oemmpa-inventory.tsv`` lists every public C++ and Python name
of oemmpa 6.0.0, and every one needs a row in the mmpa port's API map, so a
name the map forgot fails here rather than going missing from the port. The
inventory comes from ``scripts/migration/oemmpa_inventory.py``; the last test
reruns it on the oemmpa export when that export is present.
"""

import csv
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = REPO_ROOT / "scripts" / "migration" / "oemmpa_inventory.py"
INVENTORY = REPO_ROOT / "docs" / "migration" / "oemmpa-inventory.tsv"
API_MAP = REPO_ROOT / "docs" / "hyperpowers" / "specs" / "2026-12-24-mmpa-port-api-map.tsv"
# oemmpa 6.0.0 (tag v6.0.0), exported unchanged with its release build tree,
# which supplies the OpenEye and oedesalt include directories.
OEMMPA_EXPORT = Path("/private/tmp/mmpa-port/oemmpa-6.0.0")


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Read a TSV file with a header row.

    :param path: File to read.
    :returns: One dict per row.
    """
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def test_every_oemmpa_public_name_has_a_map_row():
    mapped = {row["old"] for row in read_tsv(API_MAP)}
    assert [r["name"] for r in read_tsv(INVENTORY) if r["name"] not in mapped] == []


def test_map_has_no_row_without_an_inventory_entry():
    inventory = {r["name"] for r in read_tsv(INVENTORY)}
    assert [r["old"] for r in read_tsv(API_MAP) if r["old"] not in inventory] == []


def test_inventory_covers_fields_and_both_languages():
    rows = read_tsv(INVENTORY)
    kinds = {(r["language"], r["kind"]) for r in rows}
    for language in ("C++", "Python"):
        assert {(language, kind) for kind in ("field", "method", "class")} <= kinds
    assert {
        "oemmpa.KramerConfig.confidence",
        "oemmpa.Objective.property_name",
        "OEMMPA::DuckDBStore::kOemmpaSchemaVersion",
    } <= {r["name"] for r in rows}


@pytest.mark.slow
@pytest.mark.skipif(not OEMMPA_EXPORT.is_dir(), reason="the oemmpa 6.0.0 export is not present")
def test_generator_reproduces_the_committed_inventory():
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--oemmpa-root", str(OEMMPA_EXPORT)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout == INVENTORY.read_text()
