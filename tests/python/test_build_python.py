"""Tests for the wheel post-processing steps of ``scripts/build_python.py``."""

import importlib.util
import json
import re
import subprocess
import sys
import tomllib
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "build_python.py"


def _load_script():
    spec = importlib.util.spec_from_file_location("build_python_under_test", SCRIPT)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


bp = _load_script()


@pytest.fixture
def wheel(tmp_path):
    path = tmp_path / "vallis_chem-0.1.0-cp311-abi3-macosx_11_0_arm64.whl"
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("vallis/chem/a.abi3.so", b"so")
        zf.writestr("vallis/chem/libb.dylib", b"dylib")
        zf.writestr("vallis/chem/c.py", "x = 1\n")
    return path


@pytest.fixture
def calls(monkeypatch):
    """Record each subprocess command; a codesign of ``libb.dylib`` fails."""
    recorded: list[list[str]] = []

    def fake_run(cmd, *args, **kwargs):
        recorded.append(list(cmd))
        failed = str(cmd[-1]).endswith("libb.dylib")
        return subprocess.CompletedProcess(
            cmd, 1 if failed else 0, stdout="", stderr=""
        )

    monkeypatch.setattr(bp.subprocess, "run", fake_run)
    return recorded


def test_reports_only_failing_binaries(wheel, calls):
    assert bp.verify_macos_signatures(wheel) == ["vallis/chem/libb.dylib"]
    assert all(cmd[:3] == ["codesign", "--verify", "--strict"] for cmd in calls)
    assert len(calls) == 2  # c.py is not checked


def test_none_strategy_leaves_the_wheel_alone(wheel):
    before = wheel.read_bytes()
    config = {"package-name": "vallis_chem", "rpath-strategy": "none"}
    assert bp.fix_rpath_and_sign(wheel, {"PLATFORM": "x"}, config) == wheel
    assert wheel.read_bytes() == before


def test_delocate_excludes_configured_libraries(tmp_path, wheel, monkeypatch):
    (tmp_path / "dist").mkdir()
    recorded: list[list[str]] = []

    def fake_run(cmd, *args, **kwargs):
        recorded.append(list(cmd))
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(bp.subprocess, "run", fake_run)
    bp.run_delocate(
        tmp_path,
        "python",
        wheel,
        {"PLATFORM": "x"},
        {"package-name": "vallis_bio", "delocate-exclude": ["libvallis_chem"]},
    )
    cmd = next(c for c in recorded if "delocate.cmd.delocate_wheel" in c)
    assert cmd[cmd.index("--exclude") + 1] == "libvallis_chem"
    # The bare @loader_path rpath is not "sanitary" to delocate and would be
    # deleted from the extensions without this flag.
    assert "--no-sanitize-rpaths" in cmd


def test_expected_missing_libs_cover_every_expected_openeye_library():
    swig_lists = (ROOT / "swig" / "CMakeLists.txt").read_text()
    match = re.search(r"set\(VALLIS_CHEM_EXPECTED_LIB_VARS\s+([^)]*)\)", swig_lists)
    assert match is not None
    names = [name.removesuffix("_LIBRARY") for name in match.group(1).split()]
    # The names are what delocate prints, the library files' own: OpenEye ships
    # Zstandard under its upstream name.
    libraries = {
        "libzstd" if name == "OEZSTD" else f"lib{name.lower()}" for name in names
    }
    assert "liboechem" in libraries
    config = tomllib.loads((ROOT / "pyproject.toml").read_text())
    expected_missing = config["tool"]["oe-build"]["expected-missing-libs"]
    assert libraries - set(expected_missing) == set()


def test_vallis_chem_requirement_resolves_to_its_namespace_package(
    tmp_path, monkeypatch
):
    (tmp_path / "pyproject.toml").write_text(
        "[build-system]\n"
        'requires = ["scikit-build-core", "vallis-chem==0.1.0"]\n'
        'build-backend = "scikit_build_core.build"\n'
    )
    scripts: list[str] = []

    def fake_run(cmd, *args, **kwargs):
        scripts.append(cmd[-1])
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(bp.subprocess, "run", fake_run)
    assert bp.check_build_backend_available(tmp_path, "python")
    # There is no top-level ``vallis_chem`` module: the package is the PEP 420
    # namespace ``vallis.chem``.
    # The marker filter runs first; the import check is the last script run.
    assert "'vallis.chem'" in scripts[-1]
    assert "'vallis_chem'" not in scripts[-1]


def _write_requires(tmp_path, requires):
    quoted = ", ".join(json.dumps(r) for r in requires)
    (tmp_path / "pyproject.toml").write_text(
        f"[build-system]\nrequires = [{quoted}]\n"
    )


def test_version_check_rejects_an_installed_mismatch(tmp_path, capsys):
    _write_requires(tmp_path, ["pytest==0.0.1"])
    assert bp.check_build_requirement_versions(tmp_path, sys.executable) is False
    text = capsys.readouterr().out
    assert "pytest" in text
    assert pytest.__version__ in text
    assert "==0.0.1" in text


def test_version_check_accepts_satisfied_requirements(tmp_path):
    _write_requires(tmp_path, ["pytest>=1"])
    assert bp.check_build_requirement_versions(tmp_path, sys.executable) is True


def test_version_check_reports_missing_distribution(tmp_path, capsys):
    _write_requires(tmp_path, ["vallis-no-such-dist==1.0"])
    assert bp.check_build_requirement_versions(tmp_path, sys.executable) is False
    assert "not installed" in capsys.readouterr().out


def test_version_check_skips_false_markers(tmp_path):
    _write_requires(tmp_path, ['pytest==0.0.1; python_version < "3"'])
    assert bp.check_build_requirement_versions(tmp_path, sys.executable) is True


def _write_presets(tmp_path, value):
    presets = {
        "version": 6,
        "configurePresets": [
            {"name": "base", "hidden": True, "cacheVariables": {"OPENEYE_ROOT": value}},
            {"name": "local", "inherits": ["base"]},
        ],
    }
    (tmp_path / "CMakeUserPresets.json").write_text(json.dumps(presets))


def test_preset_typed_value_resolves(tmp_path):
    _write_presets(tmp_path, {"type": "PATH", "value": "/x/oe"})
    assert bp.get_openeye_root_from_cmake_presets(tmp_path) == "/x/oe"


def test_preset_string_value_still_resolves(tmp_path):
    _write_presets(tmp_path, "/x/oe")
    assert bp.get_openeye_root_from_cmake_presets(tmp_path) == "/x/oe"


def test_preset_accepts_str_project_dir(tmp_path):
    _write_presets(tmp_path, "/x/oe")
    assert bp.get_openeye_root_from_cmake_presets(str(tmp_path)) == "/x/oe"


def test_preset_typed_empty_value_is_unset(tmp_path):
    _write_presets(tmp_path, {"type": "PATH", "value": ""})
    assert bp.get_openeye_root_from_cmake_presets(tmp_path) is None


@pytest.mark.parametrize("macro", ["$env{OPENEYE_ROOT}", "$penv{OPENEYE_ROOT}"])
@pytest.mark.parametrize("typed", [False, True])
def test_preset_macro_value_is_unset(tmp_path, macro, typed):
    _write_presets(tmp_path, {"type": "PATH", "value": macro} if typed else macro)
    assert bp.get_openeye_root_from_cmake_presets(tmp_path) is None


def test_preset_empty_override_does_not_fall_back_to_hidden_parent(tmp_path):
    presets = {
        "version": 6,
        "configurePresets": [
            {
                "name": "base",
                "hidden": True,
                "cacheVariables": {"OPENEYE_ROOT": "/old/sdk"},
            },
            {
                "name": "local",
                "inherits": ["base"],
                "cacheVariables": {"OPENEYE_ROOT": ""},
            },
        ],
    }
    (tmp_path / "CMakeUserPresets.json").write_text(json.dumps(presets))
    assert bp.get_openeye_root_from_cmake_presets(tmp_path) is None


@pytest.mark.skipif(sys.platform == "win32", reason="needs a /bin/sh wrapper")
def test_version_check_reports_unimportable_packaging(tmp_path, capsys):
    _write_requires(tmp_path, ["pytest>=1"])
    shadow = tmp_path / "shadow"
    (shadow / "packaging").mkdir(parents=True)
    (shadow / "packaging" / "__init__.py").write_text(
        "raise ImportError('no packaging here')\n"
    )
    wrapper = tmp_path / "python-wrapper"
    wrapper.write_text(
        f'#!/bin/sh\nPYTHONPATH="{shadow}" exec "{sys.executable}" "$@"\n'
    )
    wrapper.chmod(0o755)
    assert bp.check_build_requirement_versions(tmp_path, str(wrapper)) is False
    text = capsys.readouterr().out
    assert (
        f"packaging is not importable in {wrapper} (no packaging here), so "
        "build requirement versions cannot be checked"
    ) in text
    assert "Fix:" in text
    assert "  pip install pytest>=1" in text
    assert "Could not check" not in text


def _write_backend_pyproject(tmp_path, requires):
    quoted = ", ".join(json.dumps(r) for r in requires)
    (tmp_path / "pyproject.toml").write_text(
        f'[build-system]\nrequires = [{quoted}]\nbuild-backend = "pytest"\n'
    )


def test_backend_check_skips_requirements_with_false_markers(tmp_path):
    _write_backend_pyproject(
        tmp_path, ["pytest", 'vallis-no-such-dist; python_version < "3"']
    )
    assert bp.check_build_backend_available(tmp_path, sys.executable) is True


def test_backend_check_still_imports_requirements_without_markers(tmp_path):
    _write_backend_pyproject(tmp_path, ["pytest", "vallis-no-such-dist"])
    assert bp.check_build_backend_available(tmp_path, sys.executable) is False


def test_version_check_reports_an_interpreter_that_cannot_run(tmp_path, capsys):
    _write_requires(tmp_path, ["pytest>=1"])
    missing = str(tmp_path / "no-such-python")
    assert bp.check_build_requirement_versions(tmp_path, missing) is False
    assert missing in capsys.readouterr().err


def test_backend_check_reports_an_interpreter_that_cannot_run(tmp_path, capsys):
    _write_backend_pyproject(tmp_path, ["pytest"])
    missing = str(tmp_path / "no-such-python")
    assert bp.check_build_backend_available(tmp_path, missing) is False
    assert missing in capsys.readouterr().err


@pytest.mark.skipif(sys.platform == "win32", reason="needs a /bin/sh wrapper")
def test_version_check_reports_an_unparseable_reply(tmp_path, capsys):
    _write_requires(tmp_path, ["pytest>=1"])
    wrapper = tmp_path / "python-wrapper"
    wrapper.write_text("#!/bin/sh\necho 'not json'\n")
    wrapper.chmod(0o755)
    assert bp.check_build_requirement_versions(tmp_path, str(wrapper)) is False
    assert "Could not check build requirement versions in" in capsys.readouterr().err
