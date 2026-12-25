"""Tests for the migration test runner's choice of Python interpreter."""

import os
import subprocess
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "migration" / "run_tests.sh"


def run_script(
    repo: Path, build: Path, env: dict[str, str], cwd: Path | None = None
) -> subprocess.CompletedProcess[str]:
    """Run ``run_tests.sh`` over empty repository and build directories.

    :param repo: The repository root argument.
    :param build: The build directory argument.
    :param env: The complete environment for the script.
    :param cwd: The directory to run the script from, or None for the current one.
    :returns: The completed process, with text output captured.
    """
    return subprocess.run(
        ["bash", str(SCRIPT), str(repo), str(build)],
        env=env,
        cwd=cwd,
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
    result = run_script(repo, build, env_without_python())
    assert result.returncode == 0
    assert (repo / "used.txt").read_text().strip() == str(interpreter)


def make_fake(path: Path, record: Path) -> Path:
    """Write an executable ``/bin/sh`` stand-in that records ``$0`` and its arguments.

    :param path: Where to create the interpreter.
    :param record: File the stand-in writes to.
    :returns: ``path``.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f'#!/bin/sh\necho "$0" > "{record}"\necho "$@" >> "{record}"\nexit 0\n')
    path.chmod(0o755)
    return path


def env_without_python() -> dict[str, str]:
    """:returns: The current environment without ``PYTHON``."""
    return {key: value for key, value in os.environ.items() if key != "PYTHON"}


def test_relative_python_resolves_from_the_callers_directory(tmp_path: Path) -> None:
    repo, build = make_dirs(tmp_path)
    caller = tmp_path / "caller"
    interpreter = make_fake(caller / "bin" / "python", tmp_path / "used.txt")
    env = {**os.environ, "PYTHON": "bin/python"}
    result = run_script(repo, build, env, cwd=caller)
    assert result.returncode == 0, result.stderr
    lines = (tmp_path / "used.txt").read_text().splitlines()
    assert Path(lines[0]).resolve() == interpreter.resolve()
    assert lines[1].startswith(
        f"-m pytest tests --report-log={build.resolve()}/results/repo-py.jsonl"
    )


def test_windows_drive_path_is_not_anchored_to_the_callers_directory(tmp_path: Path) -> None:
    # A directory named "C:" is legal on POSIX. A drive path resolves the same from
    # any directory on Windows, so the script must leave it alone: after its cd the
    # repository's fake runs. If it wrongly prefixes the caller's directory, the
    # caller's fake (the one the pre-cd lookup finds) runs instead.
    repo, build = make_dirs(tmp_path)
    caller = tmp_path / "caller"
    make_fake(caller / "C:" / "python", tmp_path / "caller_used.txt")
    make_fake(repo / "C:" / "python", tmp_path / "repo_used.txt")
    env = {**os.environ, "PYTHON": "C:/python"}
    result = run_script(repo, build, env, cwd=caller)
    assert result.returncode == 0, result.stderr
    assert not (tmp_path / "caller_used.txt").exists()
    lines = (tmp_path / "repo_used.txt").read_text().splitlines()
    assert lines[1].startswith(
        f"-m pytest tests --report-log={build.resolve()}/results/repo-py.jsonl"
    )


def test_drive_relative_python_is_not_anchored_to_the_callers_directory(tmp_path: Path) -> None:
    # "C:foo/bar" names a path relative to a drive's current directory on Windows, so
    # it must be left as given rather than prefixed with the caller's directory.
    repo, build = make_dirs(tmp_path)
    caller = tmp_path / "caller"
    make_fake(caller / "C:foo" / "bar", tmp_path / "caller_used.txt")
    make_fake(repo / "C:foo" / "bar", tmp_path / "repo_used.txt")
    env = {**os.environ, "PYTHON": "C:foo/bar"}
    result = run_script(repo, build, env, cwd=caller)
    assert result.returncode == 0, result.stderr
    assert not (tmp_path / "caller_used.txt").exists()
    lines = (tmp_path / "repo_used.txt").read_text().splitlines()
    assert lines[1].startswith(
        f"-m pytest tests --report-log={build.resolve()}/results/repo-py.jsonl"
    )


def test_scripts_python_exe_is_used_when_bin_python_is_missing(tmp_path: Path) -> None:
    repo, build = make_dirs(tmp_path)
    interpreter = make_fake(repo / ".venv" / "Scripts" / "python.exe", tmp_path / "used.txt")
    result = run_script(repo, build, env_without_python())
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "used.txt").read_text().splitlines()[0] == str(interpreter)


def test_python3_on_path_is_the_fallback(tmp_path: Path) -> None:
    repo, build = make_dirs(tmp_path)
    interpreter = make_fake(tmp_path / "fakebin" / "python3", tmp_path / "used.txt")
    env = env_without_python()
    env["PATH"] = f"{interpreter.parent}{os.pathsep}{env['PATH']}"
    result = run_script(repo, build, env)
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "used.txt").read_text().splitlines()[0] == str(interpreter)


def test_empty_python_falls_back_like_unset(tmp_path: Path) -> None:
    repo, build = make_dirs(tmp_path)
    interpreter = make_fake(repo / ".venv" / "bin" / "python", tmp_path / "used.txt")
    env = {**os.environ, "PYTHON": ""}
    result = run_script(repo, build, env)
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "used.txt").read_text().splitlines()[0] == str(interpreter)
