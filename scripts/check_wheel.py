#!/usr/bin/env python3
"""Check a vallis-chem wheel's contents and an installed vallis.chem's linking.

Two subcommands, both stdlib only:

``manifest <wheel>``
    Inspect the archive: required files present, nothing forbidden (OpenEye
    libraries, vendored ``.libs`` directories, the namespace ``__init__``), no
    file under ``vallis/chem/_sdk/`` beyond the required ones, and the
    commands' console scripts declared. A missing or unreadable wheel, or a
    non-UTF-8 ``entry_points.txt``, is reported as a problem, not a traceback.

``linking <package>``
    Inspect the installed package: its extensions import, every binary's search
    path holds the bare loader directory and nothing outside the package, and
    no dependency is unresolved.
"""

from __future__ import annotations

import configparser
import fnmatch
import importlib
import re
import subprocess
import sys
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

PACKAGE = "vallis.chem"
DIST_NAME = "vallis_chem"
ENTRY_POINTS = [
    "mol_doctor = vallis.chem.health.cli:main",
    "mol_distance = vallis.chem.distance.cli:main",
    "mol_cluster = vallis.chem.cluster.cli:main",
    "mol_mmpa = vallis.chem.mmpa.cli:main",
]

_PKG_DIR = "vallis/chem"
_MODULES = [
    "io", "health", "select", "annotation", "fingerprint", "descriptor", "similarity", "grid",
    "desalt", "geometry", "hierarchy", "distance", "cluster", "mmpa",
]  # fmt: skip
# The core library, and the mmpa store library that _mmpa_ext also links.
LIBRARY_STEMS = ["vallis_chem", "vallis_chem_mmpa_store"]
_NON_BINARY = [
    "__init__.py", "_openeye_runtime.py", "py.typed", "_build.py", "_build_info.py",
    "_fingerprint_options.py", "_presentation.py",
    "distance/_comparisons.py", "distance/_facts.py", "distance/_matrix.py",
    "cluster/_algorithms.py", "cluster/_input.py", "cluster/_report.py",
    "cluster/_sar.py", "cluster/_diversity.py", "cluster/_parameter_selection.py",
    "cluster/_stability.py", "cluster/_consensus.py",
    *(f"{module}/__init__.py" for module in _MODULES),
    "health/cli/__init__.py", "health/cli/__main__.py",
    "mmpa/cli/__init__.py", "mmpa/cli/__main__.py",
    *(f"_{module}.py" for module in _MODULES),
    "_sdk/cmake/VallisChemConfig.cmake",
    "_sdk/cmake/VallisChemConfigVersion.cmake",
    "_sdk/swig/openeye_typemaps.i",
    *(f"_sdk/swig/{module}.i" for module in _MODULES),
    "_sdk/swig/sequence_in.i", "_sdk/swig/storage_buffer.i",
    "_sdk/swig/arrow_in.i", "_sdk/swig/build_in.i", "_sdk/swig/common_in.i",
    "_sdk/swig/distance_in.i",
    "_sdk/swig/std_optional.i",
    "io/maestro.py", "_sdk/swig/io_maestro.i",
]  # fmt: skip
# The checker runs from a repository checkout, whose include/ tree, less the
# headers in cmake/sdk_withheld_headers.txt, is what the vallis_chem_sdk CMake
# target stages, so deriving the header list from both keeps the manifest from
# going stale when a header is added.
_SOURCE_ROOT = Path(__file__).resolve().parent.parent
_OPENEYE_NAME = re.compile(r"^(lib)?oe[a-z0-9]*([-.][0-9][0-9.]*)?\.(so|dylib|dll)(\.[0-9.]+)?$")
_EXTENSION_NAME = re.compile(r"^_(\w+)_ext\.")


def _platform_tag(wheel: Path) -> str:
    """Return the platform tag, the last field of a wheel's file name."""
    return wheel.name.removesuffix(".whl").split("-")[-1]


def library_name(platform_tag: str, stem: str = "vallis_chem") -> str:
    """Return the shared library file name the platform tag implies.

    :param platform_tag: Wheel platform tag, for example ``macosx_11_0_arm64``.
    :param stem: Library name without prefix or suffix, one of :data:`LIBRARY_STEMS`.
    :returns: For the default stem, ``vallis_chem.dll``, ``libvallis_chem.dylib``
        or ``libvallis_chem.so``.
    """
    if platform_tag.startswith("win"):
        return f"{stem}.dll"
    if platform_tag.startswith("macosx"):
        return f"lib{stem}.dylib"
    return f"lib{stem}.so"


def withheld_headers(source_root: Path | None = None) -> list[str]:
    """Return the headers the SDK leaves out, relative to ``include/``.

    :param source_root: Repository root; defaults to the one containing this script.
    :returns: The paths in ``cmake/sdk_withheld_headers.txt``, in file order.
    :raises FileNotFoundError: When the root has no such list.
    """
    path = (source_root or _SOURCE_ROOT) / "cmake" / "sdk_withheld_headers.txt"
    if not path.is_file():
        raise FileNotFoundError(f"withheld header list not found: {path}")
    lines = path.read_text(encoding="utf-8").splitlines()
    return [line for line in lines if line and not line.startswith("#")]


def sdk_headers(source_root: Path | None = None) -> list[str]:
    """Return the staged SDK header paths, relative to the package directory.

    :param source_root: Repository root; defaults to the one containing this script.
    :returns: Sorted ``_sdk/include/...`` paths, one per file under ``include/``
        that the SDK does not withhold.
    :raises FileNotFoundError: When the root has no ``include/`` directory or no
        list of withheld headers.
    """
    include = (source_root or _SOURCE_ROOT) / "include"
    if not include.is_dir():
        raise FileNotFoundError(f"source include directory not found: {include}")
    headers = {
        path.relative_to(include).as_posix() for path in include.rglob("*") if path.is_file()
    }
    return sorted(
        f"_sdk/include/{header}" for header in headers - set(withheld_headers(source_root))
    )


def required_paths(platform_tag: str, *, source_root: Path | None = None) -> list[str]:
    """Return the archive paths and ``fnmatch`` patterns a wheel must contain.

    :param platform_tag: Wheel platform tag.
    :param source_root: Repository root whose ``include/`` tree defines the SDK headers.
    :returns: Exact paths and glob patterns, one per required file.
    :raises FileNotFoundError: When the source ``include/`` directory or the list
        of withheld headers is missing.
    """
    paths = [f"{_PKG_DIR}/{name}" for name in [*_NON_BINARY, *sdk_headers(source_root)]]
    paths += [f"{_PKG_DIR}/_{module}_ext.*" for module in _MODULES]
    paths += [f"{_PKG_DIR}/{library_name(platform_tag, stem)}" for stem in LIBRARY_STEMS]
    # Each library is a target of the SDK's CMake package, which links against
    # its import library on Windows.
    if platform_tag.startswith("win"):
        paths += [f"{_PKG_DIR}/_sdk/lib/{stem}.lib" for stem in LIBRARY_STEMS]
    return paths


def forbidden_paths(names: list[str]) -> list[str]:
    """Return the archive names that break a packaging rule.

    :param names: Archive member names.
    :returns: One ``forbidden: <name>`` entry per offending name.
    """
    problems = []
    for name in names:
        parts = name.split("/")
        directories = parts[:-1]
        forbidden = (
            name == "vallis/__init__.py"
            or any(d.lower() == "openeye" for d in directories)
            or any(d.endswith(".libs") or d == ".dylibs" for d in directories)
            or _OPENEYE_NAME.match(parts[-1]) is not None
        )
        if forbidden:
            problems.append(f"forbidden: {name}")
    return problems


def _undeclared_entry_points(text: str) -> list[str]:
    """Return the :data:`ENTRY_POINTS` an ``entry_points.txt`` text does not declare."""
    parser = configparser.ConfigParser(delimiters=("=",))
    parser.optionxform = str  # type: ignore[assignment,method-assign]  # keep case
    parser.read_string(text)
    undeclared = []
    for entry_point in ENTRY_POINTS:
        key, value = (part.strip() for part in entry_point.split("=", 1))
        if parser.get("console_scripts", key, fallback=None) != value:
            undeclared.append(entry_point)
    return undeclared


def check_manifest(wheel: Path, *, source_root: Path | None = None) -> list[str]:
    """Check a wheel archive against the packaging rules.

    :param wheel: Path to the ``.whl`` file; its name carries the platform tag.
    :param source_root: Repository root whose ``include/`` tree defines the SDK headers.
    :returns: Problems found, empty when the wheel passes. A wheel that is
        missing, not a zip archive or cannot be opened or read yields that
        single problem.
    """
    if not wheel.is_file():
        return [f"wheel: {wheel}: not found"]
    try:
        with zipfile.ZipFile(wheel) as archive:
            names = archive.namelist()
            entry_points = ""
            decode_error = None
            for name in names:
                if name.endswith(".dist-info/entry_points.txt"):
                    try:
                        entry_points = archive.read(name).decode("utf-8")
                    except UnicodeDecodeError as error:
                        # Reported with the other problems, not raised, so one
                        # bad file does not hide a missing or forbidden path.
                        decode_error = error
    except zipfile.BadZipFile:
        return [f"wheel: {wheel}: not a zip file"]
    except OSError as error:
        return [f"wheel: {wheel}: {error.strerror or error}"]
    tag = _platform_tag(wheel)
    problems = []
    try:
        required = required_paths(tag, source_root=source_root)
    except FileNotFoundError as error:
        problems.append(f"source: {error}")
        required = None
    if required is not None:
        problems += [
            f"missing: {pattern}"
            for pattern in required
            if not any(fnmatch.fnmatchcase(name, pattern) for name in names)
        ]
        # Directory entries end in a slash and carry no content to compare.
        problems += [
            f"unexpected: {name}"
            for name in names
            if name.startswith(f"{_PKG_DIR}/_sdk/")
            and not name.endswith("/")
            and not any(fnmatch.fnmatchcase(name, pattern) for pattern in required)
        ]
    problems += forbidden_paths(names)
    if decode_error is not None:
        problems.append(f"entry-point: entry_points.txt is not UTF-8: {decode_error}")
        return problems
    try:
        undeclared = _undeclared_entry_points(entry_points)
    except configparser.Error as error:
        message = " ".join(str(error).split())
        problems.append(f"entry-point: entry_points.txt is malformed: {message}")
    else:
        problems += [f"entry-point: {entry_point} not declared" for entry_point in undeclared]
    return problems


def rpath_problems(entries: list[str], origin: str) -> list[str]:
    """Return the search-path problems of one binary.

    Every entry must start with ``origin``, and ``origin`` itself must be an
    entry: the package's binaries load each other from their own directory.

    :param entries: RPATH or RUNPATH entries.
    :param origin: ``$ORIGIN`` on Linux, ``@loader_path`` on macOS.
    :returns: The offending entries, then ``no bare <origin> entry`` when
        ``origin`` is not one of them.
    """
    problems = [entry for entry in entries if not entry.startswith(origin)]
    if origin not in entries:
        problems.append(f"no bare {origin} entry")
    return problems


def _run(command: list[str]) -> str:
    """Run a tool and return its stdout, raising ``RuntimeError`` when it cannot run."""
    try:
        result = subprocess.run(command, capture_output=True, text=True, check=False)
    except OSError as error:
        raise RuntimeError(f"{command[0]} unavailable: {error}") from error
    if result.returncode != 0:
        raise RuntimeError(f"{' '.join(command)} failed: {result.stderr.strip()}")
    return result.stdout


def _linux_rpaths(binary: Path) -> list[str]:
    entries = []
    for line in _run(["readelf", "-d", str(binary)]).splitlines():
        if "(RPATH)" in line or "(RUNPATH)" in line:
            match = re.search(r"\[(.*)\]", line)
            if match:
                entries += [e for e in match.group(1).split(":") if e]
    return entries


def _linux_not_found(binary: Path) -> list[str]:
    return [
        line.split("=>")[0].strip()
        for line in _run(["ldd", str(binary)]).splitlines()
        if "not found" in line
    ]


def _macos_rpaths(binary: Path) -> list[str]:
    entries = []
    lines = _run(["otool", "-l", str(binary)]).splitlines()
    for index, line in enumerate(lines):
        if line.strip() == "cmd LC_RPATH":
            for follow in lines[index + 1 : index + 4]:
                match = re.match(r"\s*path (.*) \(offset \d+\)", follow)
                if match:
                    entries.append(match.group(1))
                    break
    return entries


def _macos_absolute(binary: Path) -> list[str]:
    paths = []
    for line in _run(["otool", "-L", str(binary)]).splitlines()[1:]:
        path = line.strip().split(" (")[0]
        if path.startswith("/") and not path.startswith(("/usr/lib/", "/System/")):
            paths.append(path)
    return paths


@dataclass
class LinkingReport:
    """The outcome of :func:`check_linking`.

    :param problems: Problems found, empty when the package passes.
    :param checks: Checks attempted: one per module import, one per binary
        search-path check and one per binary dependency check.
    :param notes: Remarks that are not problems, such as skipped checks.
    """

    problems: list[str] = field(default_factory=list)
    checks: int = 0
    notes: list[str] = field(default_factory=list)


def _is_editable(package_dir: Path) -> bool:
    """Return whether the package is a source checkout's editable install."""
    return (package_dir.parents[1] / "pyproject.toml").is_file()


def check_linking(package: str) -> LinkingReport:
    """Check an installed package's extensions and shared libraries.

    The search-path checks are skipped for an editable install (a source
    checkout, recognised by ``pyproject.toml`` two levels above the package),
    whose binaries legitimately carry absolute build paths; the report says so
    in a note.

    :param package: Dotted package name, for example ``vallis.chem``.
    :returns: The problems found, the number of checks attempted and any notes.
    """
    report = LinkingReport()
    problems = report.problems
    report.checks += 1
    try:
        module = importlib.import_module(package)
    except Exception as error:  # noqa: BLE001 - any import failure is a finding
        problems.append(f"import: {package}: {error}")
        return report
    package_dir = Path(next(iter(module.__path__)))

    extensions = sorted({
        match.group(1)
        for path in package_dir.glob("_*_ext.*")
        if (match := _EXTENSION_NAME.match(path.name))
    })  # fmt: skip
    for name in extensions:
        module_name = f"{package}._{name}"
        report.checks += 1
        try:
            importlib.import_module(module_name)
        except Exception as error:  # noqa: BLE001
            problems.append(f"import: {module_name}: {error}")

    if sys.platform.startswith("win"):
        return report
    linux = sys.platform.startswith("linux")
    macos = sys.platform == "darwin"
    editable = _is_editable(package_dir)
    if editable and (linux or macos):
        report.notes.append("editable install: search-path checks skipped")
    binaries = sorted([*package_dir.glob("*.so"), *package_dir.glob("*.dylib")])
    # A check counts once its tool is invoked, so a tool failure still counts.
    for binary in binaries:
        try:
            if linux:
                if not editable:
                    report.checks += 1
                    problems += [
                        f"bad-rpath: {binary.name}: {entry}"
                        for entry in rpath_problems(_linux_rpaths(binary), "$ORIGIN")
                    ]
                report.checks += 1
                problems += [f"not-found: {binary.name}: {lib}" for lib in _linux_not_found(binary)]
            elif macos and not editable:
                report.checks += 1
                problems += [
                    f"bad-rpath: {binary.name}: {entry}"
                    for entry in rpath_problems(_macos_rpaths(binary), "@loader_path")
                ]
                report.checks += 1
                problems += [f"absolute: {binary.name}: {path}" for path in _macos_absolute(binary)]
        except RuntimeError as error:
            problems.append(f"tool: {binary.name}: {error}")
    return report


def main(argv: list[str] | None = None) -> int:
    """Run the checker from the command line.

    :param argv: Arguments after the program name; defaults to ``sys.argv[1:]``.
    :returns: 0 when every check passes, 1 on problems, 2 on a usage error.
    """
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 2 or args[0] not in ("manifest", "linking"):
        print("usage: check_wheel.py manifest <wheel> | linking <package>", file=sys.stderr)
        return 2
    command, target = args
    notes: list[str] = []
    if command == "manifest":
        problems = check_manifest(Path(target))
        total = 0
        if not problems:
            total = len(required_paths(_platform_tag(Path(target)))) + 1 + len(ENTRY_POINTS)
    else:
        report = check_linking(target)
        problems, total, notes = report.problems, report.checks, report.notes
    for note in notes:
        print(f"note: {note}")
    for problem in problems:
        print(problem)
    if problems:
        print(f"failed: {len(problems)} problems")
        return 1
    print(f"ok: {total} checks")
    return 0


if __name__ == "__main__":
    sys.exit(main())
