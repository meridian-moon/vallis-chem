"""Compare ``molhealth check`` with the JSON oehealth 0.4.0 recorded for the same input.

The baseline in ``docs/migration/golden`` was recorded with the current
directory at the oehealth repository root and the input named
``tests/data/<file>``, so the CLI runs from vallis-chem's root with the same
relative path and the ``source`` fields match.

The baseline came from a Release build of oehealth. Floating-point metrics
differ in the last bits between optimized and unoptimized builds (oehealth's
own Debug build gives the same ligand_planarity ``max_distance`` as a Debug
vallis-chem, two units in the last place from the baseline), so floats are
compared to within a few units in the last place; everything else is exact.
"""

import csv
import json
import math
from pathlib import Path

import pytest
from click.testing import CliRunner

import vallis.chem
from vallis.chem.MolHealth.cli import main

REPO_ROOT = Path(__file__).resolve().parents[3]
GOLDEN_DIR = REPO_ROOT / "docs" / "migration" / "golden"
STI = "tests/data/STI_ideal.sdf"

# Largest difference, in units in the last place, accepted between a float in a
# report and the baseline's.
MAX_ULPS = 4


@pytest.fixture
def at_repo_root(monkeypatch):
    """Run the CLI from the repository root, as the baseline was recorded."""
    monkeypatch.chdir(REPO_ROOT)


def golden_exit_code(name):
    """Return the exit status recorded for a golden report in ``exit-codes.tsv``."""
    with open(GOLDEN_DIR / "exit-codes.tsv", newline="", encoding="utf-8") as stream:
        rows = {
            row["name"]: int(row["exit_code"]) for row in csv.DictReader(stream, delimiter="\t")
        }
    return rows[name]


def normalized_golden(name):
    """Return a golden report as molhealth would write it.

    oehealth named the root suite ``oehealth`` and wrote its own version; the
    root becomes ``molhealth`` and every ``oehealth_version`` value becomes
    vallis-chem's version (the key name is unchanged). Nothing else changes.
    """
    document = json.loads((GOLDEN_DIR / f"{name}.json").read_text(encoding="utf-8"))
    document["oehealth_version"] = vallis.chem.__version__
    for record in document["molecules"]:
        root = record["result"]
        assert root["assessment"] == "oehealth"
        root["assessment"] = "molhealth"
        if "description" in root:
            root["description"] = "Assessments chosen on the molhealth command line."
        root["oehealth_version"] = vallis.chem.__version__
    return document


def differences(actual, expected, path="$"):
    """Return where two parsed reports differ, floats to within :data:`MAX_ULPS`.

    Types are compared exactly, so an integer where the baseline has a float
    (or a bool where it has an integer) is a difference.
    """
    if isinstance(expected, float) and isinstance(actual, float):
        if abs(actual - expected) <= MAX_ULPS * math.ulp(expected):
            return []
        return [f"{path}: {actual!r} != {expected!r}"]
    if isinstance(expected, dict) and isinstance(actual, dict):
        if actual.keys() != expected.keys():
            return [f"{path}: keys {sorted(actual)} != {sorted(expected)}"]
        return [
            d for key in expected for d in differences(actual[key], expected[key], f"{path}.{key}")
        ]
    if isinstance(expected, list) and isinstance(actual, list):
        if len(actual) != len(expected):
            return [f"{path}: length {len(actual)} != {len(expected)}"]
        return [
            d
            for i, (a, e) in enumerate(zip(actual, expected, strict=True))
            for d in differences(a, e, f"{path}[{i}]")
        ]
    if type(actual) is type(expected) and actual == expected:
        return []
    return [f"{path}: {actual!r} != {expected!r}"]


def check_json(path, exit_code):
    """Run ``check --format json`` on ``path`` and return the parsed report.

    The exit status is checked first, so a failing run shows its own error
    output rather than a JSON parse error.

    :param path: Input file, relative to the repository root.
    :param exit_code: Exit status the run must end with.
    :returns: The parsed JSON report.
    """
    result = CliRunner().invoke(main, ["check", "--format", "json", path])
    assert result.exit_code == exit_code, (result.stderr, result.exception)
    return json.loads(result.stdout)


def test_ligand_suite_matches_baseline(at_repo_root):
    document = check_json(STI, golden_exit_code("ligand-STI"))
    found = differences(document, normalized_golden("ligand-STI"))
    assert not found, "\n".join(found[:50])


def test_default_on_small_molecule_runs_ligand_geometry(at_repo_root):
    document = check_json(STI, 0)
    root = document["molecules"][0]["result"]
    assert root["assessment"] == "molhealth"
    assert [child["assessment"] for child in root["children"]] == ["ligand_geometry"]


def test_list_names_only_chem_entries():
    result = CliRunner().invoke(main, ["list"])
    assert result.exit_code == 0, result.output
    assert "ligand_geometry" in result.stdout
    assert "clashes" in result.stdout
    assert "protein_health" not in result.stdout
