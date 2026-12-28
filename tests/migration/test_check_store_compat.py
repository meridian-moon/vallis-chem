"""Tests for the comparison and verdict of the store compatibility script.

The end-to-end run needs oemmpa 6.0.0 in its own environment, so it is run
by hand. These tests drive ``check()`` with fake interpreters, shell scripts
that print canned snapshots, so they cover every exit status in milliseconds:
0 only when all three reads agree, 1 for a difference (named by its JSON key),
2 when a step fails or there is nothing to compare.
"""

import copy
import importlib
import json
import shutil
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


def _fake_python(tmp_path, outputs):
    """Write an interpreter that builds nothing and prints canned snapshots.

    :param tmp_path: Where the interpreter and its outputs are written.
    :param outputs: Maps (reading package, building package) to what the
        interpreter prints for ``--snapshot``: a snapshot, dumped as JSON, or
        a string, printed as is. A read with no entry fails.
    :returns: The interpreter, for both ``--oemmpa-python`` and
        ``--vallis-python``.
    """
    for (reader, writer), output in outputs.items():
        text = output if isinstance(output, str) else json.dumps(output)
        (tmp_path / f"{reader}-reads-{check_store_compat.STORE_NAMES[writer]}").write_text(text)
    # The script runs as "<python> <script> --build|--snapshot STORE --package PACKAGE".
    python = tmp_path / "python"
    python.write_text(
        "#!/bin/sh\n"
        'if [ "$2" = --build ]; then exit 0; fi\n'
        f'exec cat "{tmp_path}/$5-reads-$(basename "$3")"\n'
    )
    python.chmod(0o755)
    return python


def _check(tmp_path, outputs, oemmpa_python=None):
    python = _fake_python(tmp_path, outputs)
    return check_store_compat.check(oemmpa_python or python, python, tmp_path / "work")


def _all_reads(oemmpa_built, vallis_built):
    return {
        ("oemmpa", "oemmpa"): oemmpa_built,
        ("oemmpa", "vallis"): vallis_built,
        ("vallis", "vallis"): vallis_built,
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

    assert check_store_compat.report({"reader": (_snapshot(), changed)}) == 1
    assert capsys.readouterr().out.splitlines() == [
        "differs: reader.rule_environment_statistics[0].avg",
        "store compatibility: failed",
    ]


def test_report_ok_is_the_last_line(capsys):
    assert check_store_compat.report({"reader": (_snapshot(), _snapshot())}) == 0
    assert capsys.readouterr().out.splitlines() == ["store compatibility: ok"]


def test_check_ok_when_all_three_reads_agree(tmp_path, capsys):
    assert _check(tmp_path, _all_reads(_snapshot(), _snapshot())) == 0
    assert capsys.readouterr().out.splitlines()[-1] == "store compatibility: ok"


def test_check_refuses_identical_empty_snapshots(tmp_path, capsys):
    empty = _snapshot()
    empty["pairs"] = []
    empty["rule_environment_statistics"] = []

    assert _check(tmp_path, _all_reads(empty, empty)) == 2
    captured = capsys.readouterr()
    assert "store compatibility: ok" not in captured.out
    assert "no pairs" in captured.err


def test_check_fails_when_both_readers_agree_on_a_partial_store(tmp_path, capsys):
    # Both readers see the same reduced vallis-chem store; only the store
    # oemmpa built from the same input shows that pairs and statistics are lost.
    partial = copy.deepcopy(_snapshot())
    partial["pairs"].pop()
    partial["summary"]["pairs"] = 1

    assert _check(tmp_path, _all_reads(_snapshot(), partial)) == 1
    assert capsys.readouterr().out.splitlines()[-3:] == [
        "differs: writer.pairs (length 2 != 1)",
        "differs: writer.summary.pairs",
        "store compatibility: failed",
    ]


def test_check_fails_when_a_child_fails(tmp_path, capsys):
    false = shutil.which("false")
    assert false is not None

    assert _check(tmp_path, _all_reads(_snapshot(), _snapshot()), oemmpa_python=false) == 2
    captured = capsys.readouterr()
    assert "store compatibility: ok" not in captured.out
    assert "exited 1" in captured.err


def test_check_fails_on_output_that_is_not_json(tmp_path, capsys):
    reads = _all_reads(_snapshot(), _snapshot())
    reads["vallis", "vallis"] = "warning: something\n"

    assert _check(tmp_path, reads) == 2
    captured = capsys.readouterr()
    assert "store compatibility: ok" not in captured.out
    assert "warning: something" in captured.err


def test_check_needs_both_interpreters_and_a_workdir(capsys):
    with pytest.raises(SystemExit) as raised:
        check_store_compat.main(["--vallis-python", sys.executable])

    assert raised.value.code == 2
    assert "--oemmpa-python, --workdir" in capsys.readouterr().err


def test_internal_modes_need_a_package(capsys):
    with pytest.raises(SystemExit) as raised:
        check_store_compat.main(["--build", "store.duckdb"])

    assert raised.value.code == 2
    assert "--build needs --package" in capsys.readouterr().err
