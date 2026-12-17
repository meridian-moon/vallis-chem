"""Tests for the migration test runner's choice of Python interpreter."""

import os
import subprocess
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "migration" / "run_tests.sh"


def run_script(repo: Path, build: Path, env: dict[str, str]) -> subprocess.CompletedProcess[str]:
    """Run ``run_tests.sh`` over empty repository and build directories.

    :param repo: The repository root argument.
    :param build: The build directory argument.
    :param env: The complete environment for the script.
    :returns: The completed process, with text output captured.
    """
    return subprocess.run(
        ["bash", str(SCRIPT), str(repo), str(build)],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def make_dirs(tmp_path: Path) -> tuple[Path, Path]:
    """Create empty repository and build directories.

    :param tmp_path: Scratch directory.
    :returns: The repository root and the build directory.
    """
    repo = tmp_path / "repo"
    build = tmp_path / "build"
    repo.mkdir()
    build.mkdir()
    return repo, build


def test_missing_interpreter_is_a_usage_error(tmp_path: Path) -> None:
    repo, build = make_dirs(tmp_path)
    env = {**os.environ, "PYTHON": "/nonexistent/python"}
    result = run_script(repo, build, env)
    assert result.returncode == 2
    assert "/nonexistent/python" in result.stderr


def test_repo_venv_is_used_when_python_is_unset(tmp_path: Path) -> None:
    repo, build = make_dirs(tmp_path)
    interpreter = repo / ".venv" / "bin" / "python"
    interpreter.parent.mkdir(parents=True)
    interpreter.write_text(f'#!/bin/sh\necho "$0" > "{repo / "used.txt"}"\nexit 0\n')
    interpreter.chmod(0o755)
    env = {key: value for key, value in os.environ.items() if key != "PYTHON"}
    result = run_script(repo, build, env)
    assert result.returncode == 0
    assert (repo / "used.txt").read_text().strip() == str(interpreter)
