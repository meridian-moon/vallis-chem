"""Tests for scripts/check_openeye_version.py, the wheel workflow's OpenEye version checks."""

from __future__ import annotations

import importlib.metadata
import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "check_openeye_version.py"
SPEC = importlib.util.spec_from_file_location("check_openeye_version", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
check = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(check)

UNPARSABLE = [
    "", "2026.1.x", "2026.1.", "2026.1.3rc1", "2026.1.3+", "v2026.1", "2026.1\n",
    "\u0662\u0660\u0662\u0666.\u0661",  # 2026.1 in Arabic-Indic digits
]  # fmt: skip


def run(*args: str) -> subprocess.CompletedProcess[str]:
    """Run the script with ``args`` and capture its output."""
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args], capture_output=True, text=True, check=False
    )


@pytest.fixture
def installed(monkeypatch: pytest.MonkeyPatch):
    """Return a function that sets the version ``openeye-toolkits`` reports as installed."""

    def set_version(version: str) -> None:
        def lookup(name: str) -> str:
            assert name == "openeye-toolkits"
            return version

        monkeypatch.setattr(check.importlib.metadata, "version", lookup)

    return set_version


@pytest.mark.parametrize(
    "version",
    ["2026.1", "2026.1.0", "2026.1.00", "2026.1.0.0", "2026.1.3", "2026.1.10", "2026.1.3+local"],
)
def test_pin_accepts_2026_1_releases(version: str) -> None:
    result = run("pin", version)
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize(
    "version", ["2026.2", "2026.10", "2026", "2025.1", "2026.1.3.2", *UNPARSABLE]
)
def test_pin_rejects_anything_else(version: str) -> None:
    result = run("pin", version)
    assert result.returncode == 1
    assert "is not a 2026.1 release" in result.stderr


@pytest.mark.parametrize(
    ("left", "right"),
    [
        ("2026.1.0", "2026.1"),
        ("2026.1.00", "2026.1.0.0"),
        ("2026.1.3+abc", "2026.1.3"),
        ("2026.1.3+abc", "2026.1.3+def"),
    ],
)
def test_same_release(left: str, right: str) -> None:
    assert check.same_release(left, right)
    assert check.same_release(right, left)


@pytest.mark.parametrize(
    ("left", "right"),
    [("2026.1.3", "2026.1.4"), ("2026.1.3", "2026.1"), ("2026.1.1", "2026.1.10")],
)
def test_different_release(left: str, right: str) -> None:
    assert not check.same_release(left, right)
    assert not check.same_release(right, left)


@pytest.mark.parametrize("version", UNPARSABLE)
def test_unparsable_versions_are_not_compared(version: str) -> None:
    with pytest.raises(ValueError, match="is not a release version"):
        check.same_release(version, version)


def test_installed_matches_the_pin(installed, capsys: pytest.CaptureFixture[str]) -> None:
    installed("2026.1.0")
    assert check.main(["installed", "2026.1"]) == 0
    assert capsys.readouterr().err == ""


def test_installed_differs_from_the_pin(installed, capsys: pytest.CaptureFixture[str]) -> None:
    installed("2026.1.4")
    assert check.main(["installed", "2026.1.3"]) == 1
    assert "openeye-toolkits 2026.1.4 is installed, expected 2026.1.3" in capsys.readouterr().err


@pytest.mark.parametrize(("version", "pin"), [("unknown", "unknown"), ("2026.1", "")])
def test_installed_fails_on_an_unparsable_version(
    installed, capsys: pytest.CaptureFixture[str], version: str, pin: str
) -> None:
    installed(version)
    assert check.main(["installed", pin]) == 1
    assert "is not a release version" in capsys.readouterr().err


def test_installed_fails_without_openeye_toolkits(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def lookup(name: str) -> str:
        raise importlib.metadata.PackageNotFoundError(name)

    monkeypatch.setattr(check.importlib.metadata, "version", lookup)
    assert check.main(["installed", "2026.1"]) == 1
    assert "openeye-toolkits is not installed" in capsys.readouterr().err


@pytest.mark.parametrize("args", [[], ["pin"], ["installed"], ["other", "2026.1"]])
def test_usage(args: list[str]) -> None:
    result = run(*args)
    assert result.returncode == 2
    assert "usage" in result.stderr
