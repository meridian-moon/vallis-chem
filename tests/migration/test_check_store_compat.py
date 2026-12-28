"""Tests for the comparison and verdict of the store compatibility script.

The end-to-end run needs oemmpa 6.0.0 in its own environment, so it is run
by hand; these tests check that a difference between the two snapshots gives
exit status 1 and names the differing JSON keys.
"""

import importlib
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "scripts" / "migration"))
check_store_compat = importlib.import_module("check_store_compat")


def _snapshot():
    return {
        "summary": {"compounds": 3, "pairs": 2, "series_source": "fragmentation"},
        "pairs": [
            {"source_id": "a", "target_id": "b", "environment_smirks": []},
            {"source_id": "a", "target_id": "c", "environment_smirks": ["x"]},
        ],
        "rule_environment_statistics": [
            {"rule_environment_id": 1, "avg": 0.5, "std": None, "skewness": float("nan")},
        ],
    }


def test_equal_snapshots_have_no_differences():
    # Two NaNs count as the same value; JSON carries them as NaN.
    assert check_store_compat.differences(_snapshot(), _snapshot()) == []


def test_differences_name_each_differing_key():
    changed = _snapshot()
    changed["summary"]["pairs"] = 3
    changed["pairs"][1]["environment_smirks"] = ["y"]
    changed["rule_environment_statistics"][0]["std"] = 0.0
    del changed["summary"]["series_source"]
    changed["summary"]["extra"] = 1

    assert check_store_compat.differences(_snapshot(), changed) == [
        "pairs[1].environment_smirks[0]",
        "rule_environment_statistics[0].std",
        "summary.extra",
        "summary.pairs",
        "summary.series_source",
    ]


def test_differences_compare_types_and_lengths():
    changed = _snapshot()
    changed["summary"]["compounds"] = 3.0
    changed["pairs"].pop()

    assert check_store_compat.differences(_snapshot(), changed) == [
        "pairs (length 2 != 1)",
        "summary.compounds",
    ]


def test_report_prints_keys_and_fails(capsys):
    changed = _snapshot()
    changed["rule_environment_statistics"][0]["avg"] = 0.25

    assert check_store_compat.report(_snapshot(), changed) == 1
    assert capsys.readouterr().out.splitlines() == [
        "differs: rule_environment_statistics[0].avg",
        "store compatibility: failed",
    ]


def test_report_ok_is_the_last_line(capsys):
    assert check_store_compat.report(_snapshot(), _snapshot()) == 0
    assert capsys.readouterr().out.splitlines() == ["store compatibility: ok"]


def test_check_needs_both_interpreters_and_a_workdir(capsys):
    with pytest.raises(SystemExit) as raised:
        check_store_compat.main(["--vallis-python", sys.executable])

    assert raised.value.code == 2
    assert "--oemmpa-python, --workdir" in capsys.readouterr().err
