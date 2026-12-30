"""Tests for the independent inventory of oemaestro's public API.

The inventory (``docs/migration/oemaestro-inventory.tsv``) comes from
``api_inventory.py``, which asks Clang for the C++ declarations and reads
Python's ``__all__``, so these tests catch a symbol the Maestro API map missed.

There is no reverse check: the map's rows for CMake options, the console
script, the entry point and the handler classes of ``oeio_handler.cpp`` have no
header declaration.
"""

import csv
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = REPO_ROOT / "scripts" / "migration" / "api_inventory.py"
INVENTORY = REPO_ROOT / "docs" / "migration" / "oemaestro-inventory.tsv"
API_MAP = REPO_ROOT / "docs" / "hyperpowers" / "specs" / "2026-12-17-maestro-port-api-map.tsv"


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Read a TSV file with a header row.

    :param path: File to read.
    :returns: One dict per row.
    """
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def normalize(row: dict[str, str]) -> str:
    """Write an inventory name in the form of the API map's ``source`` column.

    C++ names are relative to the ``OEMaestro`` namespace; macros and Python
    names are prefixed with their kind.

    :param row: An inventory row.
    :returns: The ``source`` value the map should carry.
    """
    if row["language"] == "Python":
        return f"py:{row['name']}"
    if row["kind"] == "macro":
        return f"macro:{row['name']}"
    return f"cpp:OEMaestro::{row['name']}"


def test_every_oemaestro_public_symbol_has_a_map_row():
    mapped = {r["source"] for r in read_tsv(API_MAP)}
    assert [normalize(r) for r in read_tsv(INVENTORY) if normalize(r) not in mapped] == []


def test_inventory_has_both_languages_and_the_version_macros():
    rows = read_tsv(INVENTORY)
    assert {r["header"] for r in rows if r["language"] == "Python"} == {"oemaestro"}
    # The names in oemaestro's __all__ at 8410083.
    assert sum(r["language"] == "Python" for r in rows) == 32
    version = {"OEMAESTRO_VERSION_MAJOR", "OEMAESTRO_VERSION_MINOR", "OEMAESTRO_VERSION_PATCH"}
    assert version <= {r["name"] for r in rows}


def test_inventory_has_the_cpp_declarations():
    # Guards against an AST filter that matches nothing, which would leave only macro rows.
    cpp = {
        r["name"] for r in read_tsv(INVENTORY) if r["language"] == "C++" and r["kind"] != "macro"
    }
    assert {
        "OEMaestroReader",
        "OEMaestroWriter",
        "OEMaestroDesignUnitReader",
        "OEMaestroReaderConfig",
        "OEMaestroWriterConfig",
        "OEMaestroTagConverter",
        "OEReadMaestro",
        "OEWriteMaestro",
        "OEReadMaestroDesignUnit",
        "OEMaestroTag",
        "OEMaestroPerception",
        "OEMaestroWriteMode",
    } <= cpp


@pytest.mark.parametrize(
    ("options", "package"), [([], "oefp"), (["--package", "oemaestro"], "oemaestro")]
)
def test_python_package_label_defaults_to_oefp(tmp_path: Path, options: list[str], package: str):
    source = tmp_path / "__init__.py"
    source.write_text('__all__ = ["a"]\n')
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "python", "--source", str(source), *options],
        capture_output=True,
        text=True,
        check=True,
    )
    assert proc.stdout.splitlines()[1:] == [f"Python\tname\ta\t{package}"]
