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


def matches(actual, expected):
    """Return whether two parsed reports are equal, floats to within :data:`MAX_ULPS`."""
    if isinstance(expected, float) and isinstance(actual, float):
        return abs(actual - expected) <= MAX_ULPS * math.ulp(expected)
    if isinstance(expected, dict):
        return (
            isinstance(actual, dict)
            and actual.keys() == expected.keys()
            and all(matches(actual[key], expected[key]) for key in expected)
        )
    if isinstance(expected, list):
        return (
            isinstance(actual, list)
            and len(actual) == len(expected)
            and all(matches(a, e) for a, e in zip(actual, expected, strict=True))
        )
    return type(actual) is type(expected) and actual == expected


def check_json(*args):
    result = CliRunner().invoke(main, ["check", "--format", "json", *args])
    return result, json.loads(result.stdout)


def test_ligand_suite_matches_baseline(at_repo_root):
    result, document = check_json(STI)
    golden = normalized_golden("ligand-STI")
    if not matches(document, golden):
        assert document == golden
    assert result.exit_code == golden_exit_code("ligand-STI"), result.output


def test_default_on_small_molecule_runs_ligand_geometry(at_repo_root):
    result, document = check_json(STI)
    assert result.exit_code == 0, result.output
    root = document["molecules"][0]["result"]
    assert root["assessment"] == "molhealth"
    assert [child["assessment"] for child in root["children"]] == ["ligand_geometry"]


def test_list_names_only_chem_entries():
    result = CliRunner().invoke(main, ["list"])
    assert result.exit_code == 0, result.output
    assert "ligand_geometry" in result.stdout
    assert "clashes" in result.stdout
    assert "protein_health" not in result.stdout
