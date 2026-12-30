"""Tests for the speed comparison with oemmpa 6.0.0 and the corpus it reads."""

from __future__ import annotations

import ast
import importlib
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))

#: The unchanged oemmpa 6.0.0 export the port reads; the token is read from it
#: so that this file never holds the value it searches for.
OEMMPA_EXPORT = Path(
    os.environ.get("VALLIS_MMPA_OEMMPA_EXPORT", "/private/tmp/mmpa-port/oemmpa-6.0.0")
)
#: The directories whose committed files must not carry the token.
CHECKED_DIRECTORIES = ("include", "src", "swig", "python", "scripts", "tests", "benchmarks")


def test_verdict_rule():
    from benchmarks.mmpa.compare_oemmpa import verdict

    assert verdict([1.0] * 5, [1.0] * 5)
    assert not verdict([1.04] * 5, [1.0] * 5)
    # The slowest oemmpa run widens the bound past 3 percent.
    assert verdict([1.04] * 5, [1.0, 1.0, 1.0, 1.0, 1.05])


def test_corpus_has_no_default_external_path(monkeypatch):
    from benchmarks.mmpa import corpus

    assert "/Users/" not in Path(corpus.__file__).read_text(encoding="utf-8")
    monkeypatch.delenv("VALLIS_MMPA_BENCHMARK_PARQUET", raising=False)
    try:
        assert importlib.reload(corpus).DEFAULT_PARQUET is None
    finally:
        # Later tests read the module as the environment configures it.
        monkeypatch.undo()
        importlib.reload(corpus)


def _proprietary_token():
    """Read ``PROPRIETARY_TOKEN`` from the export's ``benchmarks/corpus.py``.

    :returns: The token's string value.
    """
    tree = ast.parse((OEMMPA_EXPORT / "benchmarks" / "corpus.py").read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Assign)
            and any(
                isinstance(target, ast.Name) and target.id == "PROPRIETARY_TOKEN"
                for target in node.targets
            )
            and isinstance(node.value, ast.Constant)
            and isinstance(node.value.value, str)
        ):
            return node.value.value
    raise AssertionError("the export's benchmarks/corpus.py assigns no PROPRIETARY_TOKEN string")


@pytest.mark.skipif(
    not (OEMMPA_EXPORT / "benchmarks" / "corpus.py").is_file(),
    reason="the oemmpa 6.0.0 export is not present",
)
def test_tree_has_no_proprietary_token():
    token = _proprietary_token()
    assert token
    listed = subprocess.run(
        ["git", "ls-files", "-z", "--", *CHECKED_DIRECTORIES],
        cwd=REPO_ROOT,
        capture_output=True,
        check=True,
    ).stdout.decode("utf-8")
    paths = [path for path in listed.split("\0") if path]
    assert paths, "git lists no files under the checked directories"
    needle = token.encode("utf-8")
    offending = [
        path
        for path in paths
        if token in path
        or ((REPO_ROOT / path).is_file() and needle in (REPO_ROOT / path).read_bytes())
    ]
    assert offending == []


def test_refuses_an_extension_outside_the_expected_install(tmp_path):
    from benchmarks.mmpa.compare_oemmpa import check_loaded_paths

    vallis_root = tmp_path / "wheel-env"
    oemmpa_roots = [tmp_path / "oemmpa" / "build-release", tmp_path / "oemmpa" / "python"]
    installed = vallis_root / "lib" / "vallis" / "chem" / "_mmpa_ext.so"
    oemmpa_file = oemmpa_roots[1] / "_oemmpa.so"
    for path in (installed, oemmpa_file):
        path.parent.mkdir(parents=True)
        path.write_bytes(b"")
    check_loaded_paths(installed, oemmpa_file, vallis_root, oemmpa_roots)

    stray = tmp_path / "worktree" / "python" / "vallis" / "chem" / "_mmpa_ext.so"
    with pytest.raises(SystemExit, match=re.escape(str(stray))):
        check_loaded_paths(stray, oemmpa_file, vallis_root, oemmpa_roots)
    # The oemmpa side is held to its own roots, not to the vallis one.
    with pytest.raises(SystemExit, match=re.escape(str(installed))):
        check_loaded_paths(installed, installed, vallis_root, oemmpa_roots)
