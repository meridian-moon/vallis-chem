"""Tests for the build SDK staged in the package and its path helpers."""

import subprocess
from pathlib import Path

import pytest
import vallis.chem
from vallis.chem import get_cmake_dir, get_include, get_library_dir, get_swig_dir

REPO_INCLUDE = Path(__file__).resolve().parents[2] / "include"


def _relative_files(root: Path) -> set[Path]:
    return {p.relative_to(root) for p in root.rglob("*") if p.is_file()}


def test_cmake_dir_has_config():
    assert Path(get_cmake_dir(), "VallisChemConfig.cmake").is_file()
    assert Path(get_cmake_dir(), "VallisChemConfigVersion.cmake").is_file()


def test_paths_exist():
    for path in (get_include(), get_swig_dir(), get_library_dir()):
        assert Path(path).is_absolute()
        assert Path(path).is_dir()
    assert Path(get_include(), "vallis/chem/MolHealth/detail/measure.h").is_file()
    assert Path(get_swig_dir(), "MolHealth.i").is_file()


def test_sdk_headers_mirror_include():
    assert _relative_files(Path(get_include())) == _relative_files(REPO_INCLUDE)


def test_missing_sdk_raises(tmp_path, monkeypatch):
    monkeypatch.setattr(vallis.chem, "_SDK_ROOT", tmp_path / "missing")
    with pytest.raises(FileNotFoundError, match="build vallis-chem"):
        get_cmake_dir()


@pytest.mark.slow
def test_config_is_consumable(tmp_path):
    cmake_dir = Path(get_cmake_dir()).as_posix()
    (tmp_path / "CMakeLists.txt").write_text(
        "cmake_minimum_required(VERSION 3.26)\n"
        "project(consumer LANGUAGES NONE)\n"
        f'find_package(VallisChem 0.1.0 EXACT CONFIG REQUIRED PATHS "{cmake_dir}" NO_DEFAULT_PATH)\n'
        'file(GENERATE OUTPUT "${CMAKE_BINARY_DIR}/location.txt"\n'
        '     CONTENT "$<TARGET_PROPERTY:VallisChem::vallis_chem,IMPORTED_LOCATION>")\n'
    )
    build = tmp_path / "b"
    result = subprocess.run(
        ["cmake", "-S", str(tmp_path), "-B", str(build)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr

    location = Path((build / "location.txt").read_text().strip())
    assert location.name.startswith("libvallis_chem")
    assert location.is_file()
