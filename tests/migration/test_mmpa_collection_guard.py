"""Tests for the temporary guard that skips the unported mmpa test modules."""

import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
UNPORTED_LIST = REPO_ROOT / "tests" / "mmpa_unported.txt"
IMPORTED_DIRS = (REPO_ROOT / "tests" / "python" / "mmpa", REPO_ROOT / "tests" / "parity" / "mmpa")


def listed_paths() -> list[str]:
    """Return the paths in the unported list, without comments or blank lines.

    :returns: Repository-relative paths, in file order.
    """
    lines = UNPORTED_LIST.read_text(encoding="utf-8").splitlines()
    return [line.strip() for line in lines if line.strip() and not line.startswith("#")]


def test_only_unlisted_modules_are_collected(tmp_path: Path) -> None:
    # The guard is the repository's own tests/conftest.py, run against a tmp
    # tree with its own list, so the test exercises the committed hook.
    tests = tmp_path / "tests"
    tests.mkdir()
    shutil.copy(REPO_ROOT / "tests" / "conftest.py", tests / "conftest.py")
    (tmp_path / "pytest.ini").write_text("[pytest]\n", encoding="utf-8")
    (tests / "mmpa_unported.txt").write_text(
        "# comment\ntests/python/mmpa/test_listed.py\n", encoding="utf-8"
    )
    for relative in ("python/mmpa/test_listed.py", "python/mmpa/test_unlisted.py"):
        path = tests / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        # Both fail on import, so a collected module shows as an error, not
        # silently as nothing.
        path.write_text("import oemmpa\n\ndef test_a():\n    pass\n", encoding="utf-8")

    result = subprocess.run(
        [sys.executable, "-m", "pytest", "--co", "-q", "-p", "no:cacheprovider", "tests"],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=False,
    )
    errors = sorted(
        line.split()[1] for line in result.stdout.splitlines() if line.startswith("ERROR ")
    )
    assert errors == ["tests/python/mmpa/test_unlisted.py"], result.stdout + result.stderr


def test_every_listed_path_exists() -> None:
    paths = listed_paths()
    assert paths == sorted(paths)
    assert [path for path in paths if not (REPO_ROOT / path).is_file()] == []


def test_every_module_that_imports_oemmpa_is_listed() -> None:
    imports_oemmpa = re.compile(r"^\s*(?:import|from)\s+oemmpa\b", re.MULTILINE)
    unlisted = sorted(
        path.relative_to(REPO_ROOT).as_posix()
        for directory in IMPORTED_DIRS
        for path in directory.rglob("test_*.py")
        if imports_oemmpa.search(path.read_text(encoding="utf-8"))
    )
    assert sorted(set(unlisted) - set(listed_paths())) == []
