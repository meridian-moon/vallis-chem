"""Tests for scripts/check_wheel.py, run on synthetic wheels."""

from __future__ import annotations

import configparser
import importlib.util
import os
import sys
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location("check_wheel", ROOT / "scripts" / "check_wheel.py")
assert SPEC is not None and SPEC.loader is not None
check = importlib.util.module_from_spec(SPEC)
# @dataclass resolves string annotations through sys.modules, so the module
# must be registered before it executes.
sys.modules[SPEC.name] = check
SPEC.loader.exec_module(check)

MODULES = [
    "io", "health", "select", "annotation", "fingerprint", "descriptor", "similarity", "grid",
    "desalt", "geometry", "hierarchy", "distance", "cluster", "mmpa",
]  # fmt: skip
COMPLETE = [
    "vallis/chem/__init__.py", "vallis/chem/_openeye_runtime.py", "vallis/chem/py.typed",
    "vallis/chem/_build.py", "vallis/chem/_build_info.py",
    "vallis/chem/_fingerprint_options.py", "vallis/chem/_presentation.py",
    "vallis/chem/distance/_comparisons.py", "vallis/chem/distance/_facts.py",
    "vallis/chem/distance/_matrix.py",
    "vallis/chem/cluster/_algorithms.py", "vallis/chem/cluster/_input.py",
    "vallis/chem/cluster/_report.py", "vallis/chem/cluster/_sar.py",
    "vallis/chem/cluster/_diversity.py", "vallis/chem/cluster/_parameter_selection.py",
    "vallis/chem/cluster/_stability.py", "vallis/chem/cluster/_consensus.py",
    *(f"vallis/chem/{module}/__init__.py" for module in MODULES),
    "vallis/chem/health/cli/__init__.py", "vallis/chem/health/cli/__main__.py",
    "vallis/chem/mmpa/cli/__init__.py", "vallis/chem/mmpa/cli/__main__.py",
    *(f"vallis/chem/_{module}.py" for module in MODULES),
    *(f"vallis/chem/_{module}_ext.abi3.so" for module in MODULES),
    "vallis/chem/libvallis_chem.dylib", "vallis/chem/libvallis_chem_mmpa_store.dylib",
    "vallis/chem/_sdk/cmake/VallisChemConfig.cmake",
    "vallis/chem/_sdk/cmake/VallisChemConfigVersion.cmake",
    "vallis/chem/_sdk/swig/openeye_typemaps.i",
    *(f"vallis/chem/_sdk/swig/{module}.i" for module in MODULES),
    "vallis/chem/_sdk/swig/sequence_in.i", "vallis/chem/_sdk/swig/storage_buffer.i",
    "vallis/chem/_sdk/swig/arrow_in.i", "vallis/chem/_sdk/swig/build_in.i",
    "vallis/chem/_sdk/swig/common_in.i", "vallis/chem/_sdk/swig/std_optional.i",
    "vallis/chem/_sdk/swig/distance_in.i",
    "vallis/chem/io/maestro.py", "vallis/chem/_sdk/swig/io_maestro.i",
    *(f"vallis/chem/{header}" for header in check.sdk_headers()),
]  # fmt: skip
MAC = "vallis_chem-0.1.0-cp311-abi3-macosx_11_0_arm64.whl"
WIN = "vallis_chem-0.1.0-cp311-abi3-win_amd64.whl"
SCRIPTS = [
    "mol_doctor = vallis.chem.health.cli:main",
    "mol_distance = vallis.chem.distance.cli:main",
    "mol_cluster = vallis.chem.cluster.cli:main",
    "mol_mmpa = vallis.chem.mmpa.cli:main",
]
ENTRY_POINTS = "\n".join(["[console_scripts]", *SCRIPTS]) + "\n"


def make(tmp_path: Path, name: str, files: list[str], entry_points: str = ENTRY_POINTS) -> Path:
    """Write a synthetic wheel holding ``files`` and return its path."""
    wheel = tmp_path / name
    with zipfile.ZipFile(wheel, "w") as archive:
        for file in files:
            archive.writestr(file, "")
        archive.writestr("vallis_chem-0.1.0.dist-info/entry_points.txt", entry_points)
    return wheel


def test_complete_wheel_passes(tmp_path):
    assert check.check_manifest(make(tmp_path, MAC, COMPLETE)) == []


@pytest.mark.parametrize(
    "missing",
    [
        "_sdk/include/vallis/chem/io/read.h", "_sdk/swig/openeye_typemaps.i",
        "health/cli/__main__.py", "_select.py", "_sdk/swig/select.i",
        "_fingerprint_options.py", "_presentation.py",
    ],
)  # fmt: skip
def test_missing_sdk_file_is_reported(tmp_path, missing):
    files = [f for f in COMPLETE if f != f"vallis/chem/{missing}"]
    assert len(files) == len(COMPLETE) - 1
    assert check.check_manifest(make(tmp_path, MAC, files)) == [f"missing: vallis/chem/{missing}"]


def test_manifest_requires_the_select_extension_binary(tmp_path):
    files = [f for f in COMPLETE if f != "vallis/chem/_select_ext.abi3.so"]
    assert len(files) == len(COMPLETE) - 1
    assert check.check_manifest(make(tmp_path, MAC, files)) == [
        "missing: vallis/chem/_select_ext.*"
    ]


@pytest.mark.parametrize(
    ("missing", "pattern"),
    [
        ("grid/__init__.py", "grid/__init__.py"), ("_grid.py", "_grid.py"),
        ("_grid_ext.abi3.so", "_grid_ext.*"), ("_sdk/swig/grid.i", "_sdk/swig/grid.i"),
        ("_sdk/include/vallis/chem/grid/map_io.h", "_sdk/include/vallis/chem/grid/map_io.h"),
    ],
)  # fmt: skip
def test_manifest_requires_grid_files(tmp_path, missing, pattern):
    files = [f for f in COMPLETE if f != f"vallis/chem/{missing}"]
    assert len(files) == len(COMPLETE) - 1
    assert check.check_manifest(make(tmp_path, MAC, files)) == [f"missing: vallis/chem/{pattern}"]


@pytest.mark.parametrize(
    ("missing", "pattern"),
    [
        ("desalt/__init__.py", "desalt/__init__.py"), ("_desalt.py", "_desalt.py"),
        ("_desalt_ext.abi3.so", "_desalt_ext.*"),
        ("_sdk/swig/desalt.i", "_sdk/swig/desalt.i"),
        (
            "_sdk/include/vallis/chem/desalt/desalter.h",
            "_sdk/include/vallis/chem/desalt/desalter.h",
        ),
    ],
)  # fmt: skip
def test_manifest_requires_desalt_files(tmp_path, missing, pattern):
    files = [f for f in COMPLETE if f != f"vallis/chem/{missing}"]
    assert len(files) == len(COMPLETE) - 1
    assert check.check_manifest(make(tmp_path, MAC, files)) == [f"missing: vallis/chem/{pattern}"]


@pytest.mark.parametrize(
    ("missing", "pattern"),
    [
        ("distance/__init__.py", "distance/__init__.py"), ("_distance.py", "_distance.py"),
        ("_distance_ext.abi3.so", "_distance_ext.*"),
        ("distance/_comparisons.py", "distance/_comparisons.py"),
        ("distance/_facts.py", "distance/_facts.py"),
        ("distance/_matrix.py", "distance/_matrix.py"),
        ("_sdk/swig/distance.i", "_sdk/swig/distance.i"),
        ("_sdk/swig/distance_in.i", "_sdk/swig/distance_in.i"),
        (
            "_sdk/include/vallis/chem/distance/detail/pool_mode.h",
            "_sdk/include/vallis/chem/distance/detail/pool_mode.h",
        ),
    ],
)  # fmt: skip
def test_manifest_requires_distance_files(tmp_path, missing, pattern):
    files = [f for f in COMPLETE if f != f"vallis/chem/{missing}"]
    assert len(files) == len(COMPLETE) - 1
    assert check.check_manifest(make(tmp_path, MAC, files)) == [f"missing: vallis/chem/{pattern}"]


@pytest.mark.parametrize(
    ("missing", "pattern"),
    [
        ("mmpa/__init__.py", "mmpa/__init__.py"), ("_mmpa.py", "_mmpa.py"),
        ("mmpa/cli/__init__.py", "mmpa/cli/__init__.py"),
        ("mmpa/cli/__main__.py", "mmpa/cli/__main__.py"),
        ("_mmpa_ext.abi3.so", "_mmpa_ext.*"),
        ("libvallis_chem_mmpa_store.dylib", "libvallis_chem_mmpa_store.dylib"),
        ("_sdk/swig/mmpa.i", "_sdk/swig/mmpa.i"),
        ("_sdk/include/vallis/chem/mmpa.h", "_sdk/include/vallis/chem/mmpa.h"),
        (
            "_sdk/include/vallis/chem/mmpa/duckdb_store.h",
            "_sdk/include/vallis/chem/mmpa/duckdb_store.h",
        ),
    ],
)  # fmt: skip
def test_manifest_requires_mmpa_files(tmp_path, missing, pattern):
    files = [f for f in COMPLETE if f != f"vallis/chem/{missing}"]
    assert len(files) == len(COMPLETE) - 1
    assert check.check_manifest(make(tmp_path, MAC, files)) == [f"missing: vallis/chem/{pattern}"]


@pytest.mark.parametrize(
    "missing", ["cluster/_algorithms.py", "cluster/_input.py", "cluster/_report.py",
                "cluster/_sar.py", "cluster/_diversity.py", "cluster/_parameter_selection.py",
                "cluster/_stability.py", "cluster/_consensus.py"])
def test_manifest_requires_cluster_files(tmp_path, missing):
    files = [f for f in COMPLETE if f != f"vallis/chem/{missing}"]
    assert len(files) == len(COMPLETE) - 1
    assert check.check_manifest(make(tmp_path, MAC, files)) == [f"missing: vallis/chem/{missing}"]


def test_sdk_headers_cover_the_include_tree():
    headers = check.sdk_headers()
    withheld = check.withheld_headers()
    tree = {
        path.relative_to(ROOT / "include").as_posix()
        for path in (ROOT / "include").rglob("*")
        if path.is_file()
    }
    assert withheld and set(withheld) < tree
    assert headers == sorted(f"_sdk/include/{header}" for header in tree - set(withheld))
    assert "_sdk/include/vallis/chem/io/read.h" in headers


@pytest.mark.parametrize("header", check.withheld_headers())
def test_withheld_header_in_the_wheel_is_reported(tmp_path, header):
    extra = f"vallis/chem/_sdk/include/{header}"
    assert check.check_manifest(make(tmp_path, MAC, [*COMPLETE, extra])) == [f"unexpected: {extra}"]


def test_withheld_headers_skips_comments_and_blank_lines(tmp_path):
    (tmp_path / "cmake").mkdir()
    (tmp_path / "cmake" / "sdk_withheld_headers.txt").write_text("# why\n\na/detail/b.h\n")
    assert check.withheld_headers(tmp_path) == ["a/detail/b.h"]


def test_missing_withheld_list_is_a_problem(tmp_path):
    (tmp_path / "include").mkdir()
    problems = check.check_manifest(make(tmp_path, MAC, COMPLETE), source_root=tmp_path)
    assert len(problems) == 1 and problems[0].startswith("source: withheld header list")


def test_missing_source_include_is_a_problem(tmp_path):
    problems = check.check_manifest(make(tmp_path, MAC, COMPLETE), source_root=tmp_path / "none")
    assert len(problems) == 1 and problems[0].startswith("source: source include directory")


@pytest.mark.parametrize("library", ["libvallis_chem.dylib", "libvallis_chem_mmpa_store.dylib"])
def test_missing_library_is_reported(tmp_path, library):
    files = [f for f in COMPLETE if f != f"vallis/chem/{library}"]
    assert len(files) == len(COMPLETE) - 1
    assert check.check_manifest(make(tmp_path, MAC, files)) == [f"missing: vallis/chem/{library}"]


@pytest.mark.parametrize(
    ("platform_tag", "names"),
    [
        ("macosx_11_0_arm64", ["libvallis_chem.dylib", "libvallis_chem_mmpa_store.dylib"]),
        ("manylinux_2_28_x86_64", ["libvallis_chem.so", "libvallis_chem_mmpa_store.so"]),
        ("win_amd64", ["vallis_chem.dll", "vallis_chem_mmpa_store.dll"]),
    ],
)  # fmt: skip
def test_library_names_follow_the_platform(platform_tag, names):
    assert [check.library_name(platform_tag, stem) for stem in check.LIBRARY_STEMS] == names


def _windows_files() -> list[str]:
    return [
        f.replace(".abi3.so", ".pyd")
        .replace("libvallis_chem.dylib", "vallis_chem.dll")
        .replace("libvallis_chem_mmpa_store.dylib", "vallis_chem_mmpa_store.dll")
        for f in COMPLETE
    ]


def test_windows_needs_import_libraries(tmp_path):
    # Both libraries are SDK targets, so both import libraries are required.
    assert check.check_manifest(make(tmp_path, WIN, _windows_files())) == [
        "missing: vallis/chem/_sdk/lib/vallis_chem.lib",
        "missing: vallis/chem/_sdk/lib/vallis_chem_mmpa_store.lib",
    ]


def test_complete_windows_wheel_passes(tmp_path):
    files = [
        *_windows_files(),
        "vallis/chem/_sdk/lib/vallis_chem.lib",
        "vallis/chem/_sdk/lib/vallis_chem_mmpa_store.lib",
    ]
    assert check.check_manifest(make(tmp_path, WIN, files)) == []


@pytest.mark.parametrize(
    "extra",
    [
        "vallis/__init__.py", "vallis/chem/liboechem-4.3.0.so", "vallis/chem/oechem-4.3.0.dll",
        "vallis/chem/liboechem.so", "vallis/chem/oechem.dll", "vallis/chem/liboesystem.dylib",
        "openeye/libs/x/liboesystem.dylib", "vallis/chem/openeye/libs/libgeneric.dylib",
        "openeye/libs/x/runtime.dll", "vallis_chem.libs/libz-123.so.1",
        "vallis/chem/.dylibs/libfoo.dylib",
    ],
)  # fmt: skip
def test_forbidden_files_are_reported(tmp_path, extra):
    assert check.check_manifest(make(tmp_path, MAC, [*COMPLETE, extra])) == [f"forbidden: {extra}"]


def test_openeye_rule_matches_whole_directory_components_only(tmp_path):
    extra = "vallis/chem/openeye_notes.py"
    assert check.check_manifest(make(tmp_path, MAC, [*COMPLETE, extra])) == []


def test_openeye_rule_is_case_insensitive(tmp_path):
    extra = "vallis/chem/OpenEye/x.so"
    assert check.check_manifest(make(tmp_path, MAC, [*COMPLETE, extra])) == [f"forbidden: {extra}"]


def test_platform_tag():
    assert check._platform_tag(Path("dist") / MAC) == "macosx_11_0_arm64"
    assert check._platform_tag(Path(WIN)) == "win_amd64"


def test_missing_entry_point_is_reported(tmp_path):
    assert check.check_manifest(make(tmp_path, MAC, COMPLETE, entry_points="")) == [
        f"entry-point: {script} not declared" for script in SCRIPTS
    ]


@pytest.mark.parametrize("missing", SCRIPTS)
def test_each_entry_point_is_required(tmp_path, missing):
    text = ENTRY_POINTS.replace(f"{missing}\n", "")
    assert check.check_manifest(make(tmp_path, MAC, COMPLETE, entry_points=text)) == [
        f"entry-point: {missing} not declared"
    ]


def test_missing_wheel_is_a_problem(tmp_path, capsys):
    wheel = tmp_path / MAC
    assert check.main(["manifest", str(wheel)]) == 1
    assert capsys.readouterr().out.splitlines() == [
        f"wheel: {wheel}: not found",
        "failed: 1 problems",
    ]


def test_corrupt_wheel_is_a_problem(tmp_path, capsys):
    wheel = tmp_path / MAC
    wheel.write_bytes(b"not a zip archive")
    assert check.main(["manifest", str(wheel)]) == 1
    assert capsys.readouterr().out.splitlines() == [
        f"wheel: {wheel}: not a zip file",
        "failed: 1 problems",
    ]


def test_malformed_entry_points_is_a_problem(tmp_path, capsys):
    text = "[console_scripts]\n[console_scripts]\n"
    with pytest.raises(configparser.Error) as error:
        configparser.ConfigParser().read_string(text)
    wheel = make(tmp_path, MAC, COMPLETE, entry_points=text)
    assert check.main(["manifest", str(wheel)]) == 1
    assert capsys.readouterr().out.splitlines() == [
        f"entry-point: entry_points.txt is malformed: {' '.join(str(error.value).split())}",
        "failed: 1 problems",
    ]


def test_malformed_entry_points_prints_one_line(tmp_path, capsys):
    # A ParsingError message spans several lines ("...parsing errors: '<string>'"
    # then a tab-indented "[line N]: ..." entry), which would split one problem
    # over several output lines.
    wheel = make(tmp_path, MAC, COMPLETE, entry_points="[console_scripts]\ngarbage line\n")
    assert check.main(["manifest", str(wheel)]) == 1
    lines = capsys.readouterr().out.splitlines()
    assert len(lines) == 2
    assert lines[0].startswith("entry-point: entry_points.txt is malformed: ")
    assert lines[1] == "failed: 1 problems"


def test_manifest_reports_unreadable_wheel(tmp_path, monkeypatch, capsys):
    wheel = make(tmp_path, MAC, COMPLETE)

    def deny(*args, **kwargs):
        raise PermissionError(13, "Permission denied")

    monkeypatch.setattr(check.zipfile, "ZipFile", deny)
    assert check.main(["manifest", str(wheel)]) == 1
    assert capsys.readouterr().out.splitlines() == [
        f"wheel: {wheel}: Permission denied",
        "failed: 1 problems",
    ]


def test_manifest_reports_non_utf8_entry_points(tmp_path, capsys):
    wheel = tmp_path / MAC
    with zipfile.ZipFile(wheel, "w") as archive:
        for file in [*COMPLETE, "vallis/chem/openeye/stale.py"]:
            archive.writestr(file, "")
        archive.writestr("vallis_chem-0.1.0.dist-info/entry_points.txt", b"\xff\xfe")
    assert check.main(["manifest", str(wheel)]) == 1
    out = capsys.readouterr().out
    lines = out.splitlines()
    assert "forbidden: vallis/chem/openeye/stale.py" in lines
    assert (
        sum(line.startswith("entry-point: entry_points.txt is not UTF-8: ") for line in lines) == 1
    )
    assert "not declared" not in out
    assert lines[-1] == "failed: 2 problems"


def test_extra_sdk_file_is_a_problem(tmp_path):
    stale = "vallis/chem/_sdk/include/vallis/chem/stale.h"
    wheel = make(tmp_path, MAC, [*COMPLETE, stale])
    assert check.check_manifest(wheel) == [f"unexpected: {stale}"]


def test_sdk_directory_entries_are_not_problems(tmp_path):
    directories = ["vallis/chem/_sdk/", "vallis/chem/_sdk/include/"]
    assert check.check_manifest(make(tmp_path, MAC, [*COMPLETE, *directories])) == []


def test_rpath_problems():
    entries = ["$ORIGIN", "$ORIGIN/../../openeye/libs/x", "/home/runner/oe"]
    assert check.rpath_problems(entries, "$ORIGIN") == ["/home/runner/oe"]
    assert check.rpath_problems(["$ORIGIN/../lib"], "$ORIGIN") == ["no bare $ORIGIN entry"]
    assert check.rpath_problems(["$ORIGIN", "/abs"], "$ORIGIN") == ["/abs"]
    assert check.rpath_problems(["/abs"], "@loader_path") == ["/abs", "no bare @loader_path entry"]


def test_main_exit_codes(tmp_path, capsys):
    assert check.main(["manifest", str(make(tmp_path, MAC, COMPLETE))]) == 0
    assert check.main(["manifest", str(make(tmp_path, MAC, COMPLETE[1:]))]) == 1
    assert check.main([]) == 2


def test_linking_on_the_installed_package():
    # Runs against whatever vallis.chem this interpreter imports (editable or wheel).
    report = check.check_linking("vallis.chem")
    assert report.problems == []
    assert report.checks > 1
    if os.environ.get("VALLIS_CHEM_CHECK_INSTALLED") == "1":
        assert report.notes == []  # an installed wheel must not take the editable branch


def _installed_package_is_editable() -> bool:
    spec = importlib.util.find_spec("vallis.chem")
    locations = spec.submodule_search_locations if spec else None
    if not locations:
        return False
    return check._is_editable(Path(next(iter(locations))))


# CI runs this module against an installed wheel, where no note is due.
@pytest.mark.skipif(
    not _installed_package_is_editable(),
    reason="vallis.chem is not an editable install",
)
@pytest.mark.skipif(sys.platform == "win32", reason="Windows has no search-path checks to skip")
def test_editable_install_prints_a_note(capsys):
    assert check.main(["linking", "vallis.chem"]) == 0
    lines = capsys.readouterr().out.splitlines()
    assert lines[0] == "note: editable install: search-path checks skipped"
    assert lines[-1].startswith("ok: ")


def _readelf(entries: list[str]) -> str:
    return (
        " 0x0000000000000001 (NEEDED)  Shared library: [libc.so.6]\n"
        f" 0x000000000000001d (RUNPATH)  Library runpath: [{':'.join(entries)}]\n"
    )


def _ldd(*lines: str) -> str:
    return "".join(f"\t{line}\n" for line in ("libc.so.6 => /lib/libc.so.6 (0x7f00)", *lines))


def _otool_l(entries: list[str]) -> str:
    return "".join(
        f"Load command {index}\n          cmd LC_RPATH\n      cmdsize 32\n"
        f"         path {entry} (offset 12)\n"
        for index, entry in enumerate(entries)
    )


def _otool_big_l(*paths: str) -> str:
    paths = ("@rpath/libvallis_chem.dylib", "/usr/lib/libc++.1.dylib", *paths)
    return "binary:\n" + "".join(f"\t{path} (compatibility version 1.0.0)\n" for path in paths)


# Canned tool output keyed by the command minus its binary argument.
GOOD = {
    "readelf -d": _readelf(["$ORIGIN", "$ORIGIN/../../openeye/libs/x"]),
    "ldd": _ldd(),
    "otool -l": _otool_l(["@loader_path", "@loader_path/../../openeye/libs/x"]),
    "otool -L": _otool_big_l(),
}
# The fake package's binaries: an extension, then a shared library.
PLATFORMS = {
    "linux": ["_Mod_ext.abi3.so", "libfake.so"],
    "darwin": ["_Mod_ext.abi3.so", "libfake.dylib"],
}


@pytest.fixture
def fake_package(tmp_path, monkeypatch):
    """Put an importable package with one extension stub on ``sys.path``."""
    name = "check_wheel_fake_pkg"
    package = tmp_path / "site" / name
    package.mkdir(parents=True)
    (package / "__init__.py").write_text("")
    (package / "_Mod.py").write_text("")
    monkeypatch.syspath_prepend(str(tmp_path / "site"))
    yield name, package
    for module in [m for m in sys.modules if m == name or m.startswith(f"{name}.")]:
        del sys.modules[module]


def _mock_linking(monkeypatch, package, platform, *, editable=False, override=None):
    """Mock the platform, the tools and the editable test for ``package``."""
    for binary in PLATFORMS[platform]:
        (package / binary).write_bytes(b"")
    key, binary, output = override or (None, None, None)

    def run(command: list[str]) -> str:
        tool = " ".join(command[:-1])
        return output if (tool, Path(command[-1]).name) == (key, binary) else GOOD[tool]

    monkeypatch.setattr(sys, "platform", platform)
    monkeypatch.setattr(check, "_run", run)
    monkeypatch.setattr(check, "_is_editable", lambda package_dir: editable)


@pytest.mark.parametrize(
    ("platform", "override", "expected"),
    [
        ("linux", None, []),
        ("linux", ("readelf -d", "libfake.so", _readelf(["$ORIGIN", "/home/runner/oe"])),
         ["bad-rpath: libfake.so: /home/runner/oe"]),
        ("linux", ("readelf -d", "libfake.so", _readelf(["$ORIGIN/../lib"])),
         ["bad-rpath: libfake.so: no bare $ORIGIN entry"]),
        ("linux", ("ldd", "_Mod_ext.abi3.so", _ldd("liboechem-4.3.0.so => not found")),
         ["not-found: _Mod_ext.abi3.so: liboechem-4.3.0.so"]),
        ("darwin", None, []),
        ("darwin", ("otool -l", "libfake.dylib", _otool_l(["@loader_path", "/Users/runner/oe"])),
         ["bad-rpath: libfake.dylib: /Users/runner/oe"]),
        ("darwin", ("otool -l", "libfake.dylib", _otool_l(["@loader_path/../lib"])),
         ["bad-rpath: libfake.dylib: no bare @loader_path entry"]),
        ("darwin", ("otool -L", "libfake.dylib", _otool_big_l("/opt/oe/liboechem.dylib")),
         ["absolute: libfake.dylib: /opt/oe/liboechem.dylib"]),
    ],
)  # fmt: skip
def test_linking_on_a_wheel_install(fake_package, monkeypatch, platform, override, expected):
    name, package = fake_package
    _mock_linking(monkeypatch, package, platform, override=override)
    report = check.check_linking(name)
    assert report.problems == expected
    assert report.notes == []
    # Two imports (the package and its extension), then a search-path check
    # and a dependency check for each of the two binaries.
    assert report.checks == 2 + 2 * 2


@pytest.mark.parametrize(
    ("platform", "override", "checks"),
    [
        ("linux", ("readelf -d", "libfake.so", _readelf(["/home/runner/oe"])), 2 + 2),
        ("darwin", ("otool -l", "libfake.dylib", _otool_l(["/Users/runner/oe"])), 2),
    ],
)
def test_linking_on_an_editable_install(fake_package, monkeypatch, platform, override, checks):
    # The bad search path goes unreported. Linux still resolves dependencies;
    # macOS has nothing left to check past the imports.
    name, package = fake_package
    _mock_linking(monkeypatch, package, platform, editable=True, override=override)
    report = check.check_linking(name)
    assert report.problems == []
    assert report.notes == ["editable install: search-path checks skipped"]
    assert report.checks == checks


def test_failed_package_import_counts_one_check():
    report = check.check_linking("check_wheel_no_such_package")
    assert report.checks == 1
    assert report.problems[0].startswith("import: check_wheel_no_such_package: ")


def test_linking_reports_a_tool_failure_and_counts_it(fake_package, monkeypatch):
    name, package = fake_package
    _mock_linking(monkeypatch, package, "linux")

    def run(command: list[str]) -> str:
        tool = " ".join(command[:-1])
        if tool == "readelf -d" and Path(command[-1]).name == "libfake.so":
            raise RuntimeError("readelf unavailable: x")
        return GOOD[tool]

    monkeypatch.setattr(check, "_run", run)
    report = check.check_linking(name)
    assert report.problems == ["tool: libfake.so: readelf unavailable: x"]
    # Two imports, both checks of the extension, the one invoked check of libfake.so.
    assert report.checks == 2 + 2 + 1
