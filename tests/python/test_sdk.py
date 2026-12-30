"""Tests for the build SDK staged in the package and its path helpers."""

import importlib.util
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

import vallis.chem
from vallis.chem import get_cmake_dir, get_include, get_library_dir, get_swig_dir

REPO_ROOT = Path(__file__).resolve().parents[2]
REPO_INCLUDE = REPO_ROOT / "include"
BUILD_DIR = REPO_ROOT / "build" / "debug"

SPEC = importlib.util.spec_from_file_location(
    "check_wheel_for_sdk", REPO_ROOT / "scripts" / "check_wheel.py"
)
assert SPEC is not None and SPEC.loader is not None
check_wheel = importlib.util.module_from_spec(SPEC)
# @dataclass resolves string annotations through sys.modules, so the module
# must be registered before it executes.
sys.modules[SPEC.name] = check_wheel
SPEC.loader.exec_module(check_wheel)

# Nothing vallis-chem ships includes these; vallis-bio's sources and tests do.
KEPT_FOR_VALLIS_BIO = (
    {f"vallis/chem/health/detail/{name}.h" for name in ("common", "measure", "row_span")}
    | {
        f"vallis/chem/detail/sequence/{name}.h"
        for name in ("align", "differences", "fasta", "identity", "matrices", "residue_codes")
    }
    | {"vallis/chem/geometry/detail/svd3.h"}
)
_INCLUDE = re.compile(r'^\s*[#%]\s*(?:include|import)\b[^"<\n]*["<]([^">]+)[">]', re.MULTILINE)


def _relative_files(root: Path) -> set[Path]:
    return {p.relative_to(root) for p in root.rglob("*") if p.is_file()}


def _included_headers(file: Path) -> set[str]:
    """Return the headers under ``include/`` that a header or ``.i`` file includes."""
    included = set()
    for name in _INCLUDE.findall(file.read_text()):
        for candidate in (file.parent / name, REPO_INCLUDE / name):
            resolved = candidate.resolve()
            if resolved.is_file() and resolved.is_relative_to(REPO_INCLUDE):
                included.add(resolved.relative_to(REPO_INCLUDE).as_posix())
    return included


def _shipped_interfaces() -> list[Path]:
    prefix = "vallis/chem/_sdk/swig/"
    return [
        REPO_ROOT / "swig" / path.removeprefix(prefix)
        for path in check_wheel.required_paths("macosx_11_0_arm64")
        if path.startswith(prefix)
    ]


def _installed_from_checkout() -> bool:
    """Tell whether the imported package is the one in this checkout.

    Restaging writes into ``python/vallis/chem/_sdk``, so the tests that do it
    compare the wrong directories when ``vallis.chem`` is an installed wheel.
    """
    return Path(get_cmake_dir()).resolve().is_relative_to(REPO_ROOT / "python")


def _skip_outside_checkout() -> None:
    if not _installed_from_checkout():
        pytest.skip("vallis.chem is installed outside this checkout")


def _stage_sdk() -> None:
    """Run the SDK staging target in ``build/debug`` without its dependencies.

    The ``/fast`` target of the Makefile generator skips rebuilding the
    extensions, which this test process has already loaded.
    """
    _skip_outside_checkout()
    cache = BUILD_DIR / "CMakeCache.txt"
    if not cache.is_file():
        pytest.skip(f"no build at {BUILD_DIR}")
    if "CMAKE_GENERATOR:INTERNAL=Unix Makefiles" not in cache.read_text():
        pytest.skip("staging the SDK alone needs the Unix Makefiles generator")
    result = subprocess.run(
        ["cmake", "--build", str(BUILD_DIR), "--target", "vallis_chem_sdk/fast"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr


def _staged_mtimes() -> dict[Path, int]:
    sdk = Path(get_cmake_dir()).parent
    return {p: p.stat().st_mtime_ns for p in sdk.rglob("*") if p.is_file()}


def test_cmake_dir_has_config():
    assert Path(get_cmake_dir(), "VallisChemConfig.cmake").is_file()
    assert Path(get_cmake_dir(), "VallisChemConfigVersion.cmake").is_file()


def test_paths_exist():
    for path in (get_include(), get_swig_dir(), get_library_dir()):
        assert Path(path).is_absolute()
        assert Path(path).is_dir()
    assert Path(get_include(), "vallis/chem/health/detail/measure.h").is_file()
    assert Path(get_swig_dir(), "health.i").is_file()
    assert Path(get_include(), "vallis/chem/select.h").is_file()
    assert Path(get_include(), "vallis/chem/select/detail/context.h").is_file()
    assert Path(get_swig_dir(), "select.i").is_file()
    assert Path(get_include(), "vallis/chem/annotation.h").is_file()
    assert Path(get_swig_dir(), "annotation.i").is_file()
    assert Path(get_include(), "vallis/chem/fingerprint.h").is_file()
    assert Path(get_swig_dir(), "similarity.i").is_file()
    assert Path(get_include(), "vallis/chem/desalt.h").is_file()
    assert Path(get_swig_dir(), "desalt.i").is_file()
    assert Path(get_include(), "vallis/chem/mmpa.h").is_file()
    assert Path(get_include(), "vallis/chem/mmpa/duckdb_store.h").is_file()
    assert Path(get_swig_dir(), "mmpa.i").is_file()


def test_sdk_has_the_renamed_modules():
    assert (Path(get_include()) / "vallis/chem/io.h").is_file()
    assert (Path(get_include()) / "vallis/chem/health.h").is_file()
    assert (Path(get_swig_dir()) / "io.i").is_file()
    assert not (Path(get_include()) / "vallis/chem/MolIO").exists()


def test_sdk_has_maestro_and_no_third_party_headers():
    inc = Path(get_include())
    assert (inc / "vallis/chem/io/maestro_reader.h").is_file()
    assert (Path(get_swig_dir()) / "io_maestro.i").is_file()
    assert not list(inc.rglob("maeparser*"))
    assert not (inc / "boost").exists()
    assert not list(inc.rglob("*.hpp"))


def test_sdk_headers_mirror_include():
    _skip_outside_checkout()
    withheld = {Path(header) for header in check_wheel.withheld_headers()}
    assert _relative_files(Path(get_include())) == _relative_files(REPO_INCLUDE) - withheld


def test_sdk_withholds_unreachable_detail_headers():
    include = Path(get_include())
    withheld = check_wheel.withheld_headers()
    assert "vallis/chem/select/detail/glob_match.h" in withheld
    assert [header for header in withheld if (include / header).exists()] == []
    # A directory that holds only withheld headers is not staged empty.
    assert not (include / "vallis/chem/select/detail/predicates").exists()
    assert (include / "vallis/chem/health/detail/measure.h").is_file()
    assert (include / "vallis/chem/select/detail/context.h").is_file()


def test_every_detail_header_is_reachable_or_withheld():
    # A new detail header that nothing shipped includes fails here until it is
    # added to cmake/sdk_withheld_headers.txt or something shipped includes it.
    headers = {path.as_posix() for path in _relative_files(REPO_INCLUDE)}
    detail = {header for header in headers if "/detail/" in header}
    assert detail >= KEPT_FOR_VALLIS_BIO
    interfaces = _shipped_interfaces()
    assert interfaces
    reachable = (headers - detail) | KEPT_FOR_VALLIS_BIO
    reachable |= {header for file in interfaces for header in _included_headers(file)}
    pending = list(reachable)
    while pending:
        found = _included_headers(REPO_INCLUDE / pending.pop()) - reachable
        reachable |= found
        pending += found
    assert set(check_wheel.withheld_headers()) == detail - reachable


def test_nothing_shipped_includes_a_withheld_header():
    withheld = set(check_wheel.withheld_headers())
    shipped = [
        REPO_INCLUDE / path
        for path in _relative_files(REPO_INCLUDE)
        if path.as_posix() not in withheld
    ]
    offenders = {
        file.relative_to(REPO_ROOT).as_posix(): sorted(included)
        for file in [*shipped, *_shipped_interfaces()]
        if (included := _included_headers(file) & withheld)
    }
    assert offenders == {}


def test_sdk_headers_declare_no_arrow_types():
    # The SDK ships no Arrow headers, so no public header may need them; the
    # batches export through the C data interface (io::ArrowStream) instead.
    for header in Path(get_include()).rglob("*.h"):
        text = header.read_text()
        assert "arrow::" not in text, header
        assert "#include <arrow/" not in text, header


def test_sdk_swig_has_the_storage_buffer_and_no_export_tokens():
    swig = Path(get_swig_dir())
    assert (swig / "storage_buffer.i").is_file()
    assert (swig / "common_in.i").is_file()
    assert not (swig / "view_exports.i").exists()


def test_missing_sdk_raises(tmp_path, monkeypatch):
    monkeypatch.setattr(vallis.chem, "_SDK_ROOT", tmp_path / "missing")
    with pytest.raises(FileNotFoundError, match="build vallis-chem"):
        get_cmake_dir()


def test_installed_from_checkout_is_false_outside_the_checkout(monkeypatch, tmp_path):
    monkeypatch.setattr(vallis.chem, "_SDK_ROOT", tmp_path)
    (tmp_path / "cmake").mkdir()
    assert not _installed_from_checkout()


def test_installed_from_checkout_is_true_for_the_checkout_sdk(monkeypatch):
    checkout_sdk = REPO_ROOT / "python" / "vallis" / "chem" / "_sdk"
    if not (checkout_sdk / "cmake").is_dir():
        pytest.skip("the checkout has no staged SDK; build first")
    monkeypatch.setattr(vallis.chem, "_SDK_ROOT", checkout_sdk)
    assert _installed_from_checkout()


@pytest.mark.slow
def test_config_is_consumable(tmp_path):
    if shutil.which("cmake") is None:
        pytest.skip("cmake not on PATH")
    cmake_dir = Path(get_cmake_dir()).as_posix()
    (tmp_path / "CMakeLists.txt").write_text(
        "cmake_minimum_required(VERSION 3.26)\n"
        "project(consumer LANGUAGES NONE)\n"
        f"find_package(VallisChem {vallis.chem.__version__} EXACT CONFIG REQUIRED"
        f' PATHS "{cmake_dir}"'
        " NO_DEFAULT_PATH)\n"
        'file(GENERATE OUTPUT "${CMAKE_BINARY_DIR}/location.txt"\n'
        '     CONTENT "$<TARGET_PROPERTY:VallisChem::vallis_chem,IMPORTED_LOCATION>")\n'
        'file(GENERATE OUTPUT "${CMAKE_BINARY_DIR}/store_location.txt"\n'
        '     CONTENT "$<TARGET_PROPERTY:VallisChem::vallis_chem_mmpa_store,IMPORTED_LOCATION>")\n'
        'file(GENERATE OUTPUT "${CMAKE_BINARY_DIR}/store_links.txt"\n'
        '     CONTENT "$<TARGET_PROPERTY:VallisChem::vallis_chem_mmpa_store,'
        'INTERFACE_LINK_LIBRARIES>")\n'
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
    assert location.name.startswith("vallis_chem" if sys.platform == "win32" else "libvallis_chem")
    assert location.is_file()

    # The store library sits beside libvallis_chem and brings it along.
    store = Path((build / "store_location.txt").read_text().strip())
    prefix = "" if sys.platform == "win32" else "lib"
    assert store.name == f"{prefix}vallis_chem_mmpa_store{location.suffix}"
    assert store.parent == location.parent
    assert store.is_file()
    assert (build / "store_links.txt").read_text().strip() == "VallisChem::vallis_chem"


@pytest.mark.slow
def test_restaging_keeps_unchanged_files():
    # vallis-bio rebuilds whenever a staged file gets newer, so a vallis-chem
    # build that changes no header or interface must not touch them.
    _stage_sdk()
    before = _staged_mtimes()
    _stage_sdk()
    assert _staged_mtimes() == before


@pytest.mark.slow
def test_restaging_removes_stale_headers():
    _skip_outside_checkout()
    stale = Path(get_include(), "vallis", "chem", "stale_test_header.h")
    stale.write_text("// not in include/\n")
    try:
        _stage_sdk()
        assert not stale.exists()
    finally:
        stale.unlink(missing_ok=True)


@pytest.mark.slow
def test_restaging_removes_withheld_headers():
    # An SDK staged before a header was withheld still holds it. Staging once
    # first skips the test, where it cannot stage, before it writes anything.
    _stage_sdk()
    staged = [Path(get_include(), header) for header in check_wheel.withheld_headers()]
    assert staged
    try:
        for header in staged:
            header.parent.mkdir(parents=True, exist_ok=True)
            header.write_text("// staged by an older build\n")
        _stage_sdk()
        assert [header for header in staged if header.exists()] == []
        assert not Path(get_include(), "vallis/chem/select/detail/predicates").exists()
    finally:
        for header in staged:
            header.unlink(missing_ok=True)
