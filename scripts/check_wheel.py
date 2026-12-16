#!/usr/bin/env python3
"""Check a vallis-chem wheel's contents and an installed vallis.chem's linking.

Two subcommands, both stdlib only:

``manifest <wheel>``
    Inspect the archive: required files present, nothing forbidden (OpenEye
    libraries, vendored ``.libs`` directories, the namespace ``__init__``) and
    the ``mol_doctor`` console script declared.

``linking <package>``
    Inspect the installed package: its extensions import, no binary carries a
    search path outside the package, and no dependency is unresolved.
"""

from __future__ import annotations

import configparser
import fnmatch
import importlib
import re
import subprocess
import sys
import zipfile
from pathlib import Path

PACKAGE = "vallis.chem"
DIST_NAME = "vallis_chem"
ENTRY_POINT = "mol_doctor = vallis.chem.MolHealth.cli:main"

_PKG_DIR = "vallis/chem"
_NON_BINARY = [
    "__init__.py", "_openeye_runtime.py", "py.typed",
    "MolIO/__init__.py", "MolHealth/__init__.py", "MolHealth/cli/__init__.py",
    "_MolIO.py", "_MolHealth.py", "_build_info.py",
    "_sdk/cmake/VallisChemConfig.cmake",
    "_sdk/cmake/VallisChemConfigVersion.cmake",
    "_sdk/swig/openeye_typemaps.i", "_sdk/swig/MolIO.i", "_sdk/swig/MolHealth.i",
]  # fmt: skip
# The checker runs from a repository checkout, whose include/ tree is what the
# vallis_chem_sdk CMake target stages, so deriving the header list from it
# keeps the manifest from going stale when a header is added.
_SOURCE_ROOT = Path(__file__).resolve().parent.parent
_OPENEYE_NAME = re.compile(r"^(lib)?oe[a-z0-9]*([-.][0-9][0-9.]*)?\.(so|dylib|dll)(\.[0-9.]+)?$")
_EXTENSION_NAME = re.compile(r"^_(\w+)_ext\.")


def library_name(platform_tag: str) -> str:
    """Return the shared library file name the platform tag implies.

    :param platform_tag: Wheel platform tag, for example ``macosx_11_0_arm64``.
    :returns: ``vallis_chem.dll``, ``libvallis_chem.dylib`` or ``libvallis_chem.so``.
    """
    if platform_tag.startswith("win"):
        return "vallis_chem.dll"
    if platform_tag.startswith("macosx"):
        return "libvallis_chem.dylib"
    return "libvallis_chem.so"


def sdk_headers(source_root: Path | None = None) -> list[str]:
    """Return the staged SDK header paths, relative to the package directory.

    :param source_root: Repository root; defaults to the one containing this script.
    :returns: Sorted ``_sdk/include/...`` paths, one per file under ``include/``.
    :raises FileNotFoundError: When the root has no ``include/`` directory.
    """
    include = (source_root or _SOURCE_ROOT) / "include"
    if not include.is_dir():
        raise FileNotFoundError(f"source include directory not found: {include}")
    return sorted(
        f"_sdk/include/{path.relative_to(include).as_posix()}"
        for path in include.rglob("*")
        if path.is_file()
    )


def required_paths(platform_tag: str, *, source_root: Path | None = None) -> list[str]:
    """Return the archive paths and ``fnmatch`` patterns a wheel must contain.

    :param platform_tag: Wheel platform tag.
    :param source_root: Repository root whose ``include/`` tree defines the SDK headers.
    :returns: Exact paths and glob patterns, one per required file.
    :raises FileNotFoundError: When the source ``include/`` directory is missing.
    """
    paths = [f"{_PKG_DIR}/{name}" for name in [*_NON_BINARY, *sdk_headers(source_root)]]
    paths += [f"{_PKG_DIR}/_MolIO_ext.*", f"{_PKG_DIR}/_MolHealth_ext.*"]
    paths.append(f"{_PKG_DIR}/{library_name(platform_tag)}")
    if platform_tag.startswith("win"):
        paths.append(f"{_PKG_DIR}/_sdk/lib/vallis_chem.lib")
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
            or "openeye" in directories
            or any(d.endswith(".libs") or d == ".dylibs" for d in directories)
            or _OPENEYE_NAME.match(parts[-1]) is not None
        )
        if forbidden:
            problems.append(f"forbidden: {name}")
    return problems


def _declares_entry_point(text: str) -> bool:
    """Return whether an ``entry_points.txt`` text declares :data:`ENTRY_POINT`."""
    parser = configparser.ConfigParser(delimiters=("=",))
    parser.optionxform = str  # type: ignore[assignment,method-assign]  # keep case
    parser.read_string(text)
    key, value = (part.strip() for part in ENTRY_POINT.split("=", 1))
    return parser.get("console_scripts", key, fallback=None) == value


def check_manifest(wheel: Path, *, source_root: Path | None = None) -> list[str]:
    """Check a wheel archive against the packaging rules.

    :param wheel: Path to the ``.whl`` file; its name carries the platform tag.
    :param source_root: Repository root whose ``include/`` tree defines the SDK headers.
    :returns: Problems found, empty when the wheel passes.
    """
    tag = wheel.name.removesuffix(".whl").split("-")[-1]
    with zipfile.ZipFile(wheel) as archive:
        names = archive.namelist()
        entry_points = ""
        for name in names:
            if name.endswith(".dist-info/entry_points.txt"):
                entry_points = archive.read(name).decode("utf-8")
    problems = []
    try:
        required = required_paths(tag, source_root=source_root)
    except FileNotFoundError as error:
        problems.append(f"source: {error}")
        required = []
    problems += [
        f"missing: {pattern}"
        for pattern in required
        if not any(fnmatch.fnmatchcase(name, pattern) for name in names)
    ]
    problems += forbidden_paths(names)
    if not _declares_entry_point(entry_points):
        problems.append(f"entry-point: {ENTRY_POINT} not declared")
    return problems


def rpath_problems(entries: list[str], origin: str) -> list[str]:
    """Return the search-path entries that do not start with ``origin``.

    :param entries: RPATH or RUNPATH entries.
    :param origin: ``$ORIGIN`` on Linux, ``@loader_path`` on macOS.
    :returns: The offending entries.
    """
    return [entry for entry in entries if not entry.startswith(origin)]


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


def check_linking(package: str) -> list[str]:
    """Check an installed package's extensions and shared libraries.

    The search-path checks are skipped for an editable install (a source
    checkout, recognised by ``pyproject.toml`` two levels above the package),
    whose binaries legitimately carry absolute build paths.

    :param package: Dotted package name, for example ``vallis.chem``.
    :returns: Problems found, empty when the package passes.
    """
    problems: list[str] = []
    try:
        module = importlib.import_module(package)
    except Exception as error:  # noqa: BLE001 - any import failure is a finding
        return [f"import: {package}: {error}"]
    package_dir = Path(next(iter(module.__path__)))

    extensions = sorted({
        match.group(1)
        for path in package_dir.glob("_*_ext.*")
        if (match := _EXTENSION_NAME.match(path.name))
    })  # fmt: skip
    for name in extensions:
        module_name = f"{package}._{name}"
        try:
            importlib.import_module(module_name)
        except Exception as error:  # noqa: BLE001
            problems.append(f"import: {module_name}: {error}")

    if sys.platform.startswith("win"):
        return problems
    linux = sys.platform.startswith("linux")
    macos = sys.platform == "darwin"
    editable = (package_dir.parents[1] / "pyproject.toml").is_file()
    binaries = sorted([*package_dir.glob("*.so"), *package_dir.glob("*.dylib")])
    for binary in binaries:
        try:
            if linux:
                if not editable:
                    problems += [
                        f"bad-rpath: {binary.name}: {entry}"
                        for entry in rpath_problems(_linux_rpaths(binary), "$ORIGIN")
                    ]
                problems += [f"not-found: {binary.name}: {lib}" for lib in _linux_not_found(binary)]
            elif macos and not editable:
                problems += [
                    f"bad-rpath: {binary.name}: {entry}"
                    for entry in rpath_problems(_macos_rpaths(binary), "@loader_path")
                ]
                problems += [f"absolute: {binary.name}: {path}" for path in _macos_absolute(binary)]
        except RuntimeError as error:
            problems.append(f"tool: {binary.name}: {error}")
    return problems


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
    if command == "manifest":
        problems = check_manifest(Path(target))
        total = 0
        if not problems:
            tag = Path(target).name.removesuffix(".whl").split("-")[-1]
            total = len(required_paths(tag)) + 2
    else:
        problems = check_linking(target)
        total = 1
    for problem in problems:
        print(problem)
    if problems:
        print(f"failed: {len(problems)} problems")
        return 1
    print(f"ok: {total} checks")
    return 0


if __name__ == "__main__":
    sys.exit(main())
