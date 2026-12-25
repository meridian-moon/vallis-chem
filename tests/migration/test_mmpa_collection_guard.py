"""Tests for the temporary guard that skips imported mmpa tests still on oemmpa."""

import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]


def test_only_modules_without_an_oemmpa_import_are_collected(tmp_path: Path) -> None:
    # The guard is the repository's own tests/conftest.py, run against a copy
    # of the layout it protects, so the test exercises the committed file.
    tests = tmp_path / "tests"
    tests.mkdir()
    shutil.copy(REPO_ROOT / "tests" / "conftest.py", tests / "conftest.py")
    (tmp_path / "pytest.ini").write_text("[pytest]\n", encoding="utf-8")
    sources = {
        "python/mmpa/test_still_oemmpa.py": "import oemmpa\n\ndef test_a():\n    pass\n",
        "python/mmpa/test_from_oemmpa.py": (
            "import pytest\nfrom oemmpa._facade import Analyzer\n\ndef test_b():\n    pass\n"
        ),
        "parity/mmpa/test_parity_oemmpa.py": "import oemmpa\n\ndef test_c():\n    pass\n",
        "python/mmpa/test_rewritten.py": (
            "# Formerly used oemmpa; now on vallis.chem.mmpa.\n\ndef test_d():\n    pass\n"
        ),
        "parity/mmpa/test_rewritten_parity.py": "def test_e():\n    pass\n",
        # oemmpa's benchmark modules at their old top-level path.
        "python/mmpa/test_old_benchmarks.py": (
            "from benchmarks import corpus\n\ndef test_g():\n    pass\n"
        ),
        "python/mmpa/test_old_benchmark_module.py": (
            "from benchmarks.report import render\n\ndef test_h():\n    pass\n"
        ),
        # A rewritten benchmark test imports from benchmarks/mmpa; with no such
        # package here it is collected and errors, which shows it is not ignored.
        "python/mmpa/test_new_benchmarks.py": (
            "from benchmarks.mmpa import corpus\n\ndef test_i():\n    pass\n"
        ),
        # Outside the two imported directories the guard does not apply, so
        # this module is collected and fails to import.
        "python/other/test_elsewhere.py": "import oemmpa\n\ndef test_f():\n    pass\n",
    }
    for relative, text in sources.items():
        path = tests / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")

    result = subprocess.run(
        [sys.executable, "-m", "pytest", "--co", "-q", "-p", "no:cacheprovider", "tests"],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=False,
    )
    collected = sorted(line for line in result.stdout.splitlines() if "::" in line)
    assert collected == [
        "tests/parity/mmpa/test_rewritten_parity.py::test_e",
        "tests/python/mmpa/test_rewritten.py::test_d",
    ], result.stdout + result.stderr
    # An unguarded module that imports oemmpa is not collected either, but as a
    # collection error; only the module outside the guard may raise one.
    errors = sorted(
        line.split()[1] for line in result.stdout.splitlines() if line.startswith("ERROR ")
    )
    assert errors == [
        "tests/python/mmpa/test_new_benchmarks.py",
        "tests/python/other/test_elsewhere.py",
    ], result.stdout
