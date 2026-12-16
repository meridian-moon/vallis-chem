"""Tests for scripts/check_tag.sh, the publish job's tag-versus-wheel check."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "check_tag.sh"
WIN = "vallis_chem-0.1.0-cp311-abi3-win_amd64.whl"
MAC = "vallis_chem-0.1.0-cp311-abi3-macosx_14_0_arm64.whl"

pytestmark = pytest.mark.skipif(sys.platform == "win32", reason="check_tag.sh runs only in the Linux publish job")


def run(*args: str) -> subprocess.CompletedProcess[str]:
    """Run the script with ``args`` and capture its output."""
    return subprocess.run(["bash", str(SCRIPT), *args], capture_output=True, text=True, check=False)


def test_matching_tag(tmp_path: Path) -> None:
    result = run("v0.1.0", str(tmp_path / WIN), str(tmp_path / MAC))
    assert result.returncode == 0, result.stdout


def test_mismatched_tag(tmp_path: Path) -> None:
    result = run("v0.1", str(tmp_path / WIN))
    assert result.returncode == 1
    assert "does not match" in result.stdout


def test_each_mismatch_is_reported(tmp_path: Path) -> None:
    result = run("v0.2.0", str(tmp_path / WIN), str(tmp_path / MAC))
    assert result.returncode == 1
    assert result.stdout.count("::error::") == 2


def test_no_wheels() -> None:
    assert run("v0.1.0").returncode == 2
