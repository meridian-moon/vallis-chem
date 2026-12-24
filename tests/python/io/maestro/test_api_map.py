"""Acceptance test: the built and installed package matches the Maestro API map.

The map (``docs/hyperpowers/specs/2026-12-17-maestro-port-api-map.tsv``) records
where each oemaestro name went. These tests check its destinations against the
imported Python modules and against a Clang inventory of the C++ headers, and
check that no legacy name is left in the files the package ships.
"""

import csv
import importlib
import os
import re
import shutil
import subprocess
import sys
from functools import cache
from pathlib import Path

import pytest

from vallis.chem import get_cmake_dir, get_include, get_swig_dir, io
from vallis.chem.io import maestro

REPO_ROOT = Path(__file__).resolve().parents[4]
API_MAP = REPO_ROOT / "docs" / "hyperpowers" / "specs" / "2026-12-17-maestro-port-api-map.tsv"
INVENTORY_SCRIPT = REPO_ROOT / "scripts" / "migration" / "api_inventory.py"
INTERNAL_ROOT = REPO_ROOT / "src" / "io" / "maestro"

# The dispositions whose destination is something a caller can use.
PUBLIC = ("renamed", "replaced", "reused")


def map_rows(language: str, *dispositions: str) -> list[dict[str, str]]:
    """Read the API map rows of one language.

    :param language: The prefix of the ``source`` column, ``"cpp"`` or ``"py"``.
    :param dispositions: Dispositions to keep.
    :returns: One dict per row, with the language prefixes removed.
    """
    prefix = f"{language}:"
    with API_MAP.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    selected = [
        {
            **row,
            "source": row["source"].removeprefix(prefix),
            "destination": (row["destination"] or "").removeprefix(prefix),
        }
        for row in rows
        if row["source"].startswith(prefix) and row["disposition"] in dispositions
    ]
    assert selected, (language, dispositions)
    return selected


def short_name(qualified: str) -> str:
    """Return the last component of a ``::`` qualified C++ name.

    :param qualified: For example ``OEMaestro::OEReadMaestro``.
    :returns: ``OEReadMaestro``.
    """
    return qualified.rpartition("::")[2]


def _openeye_include_dir() -> Path | None:
    """Find OpenEye's C++ headers from ``OPENEYE_ROOT`` or the debug build cache."""
    candidates = []
    if os.environ.get("OPENEYE_ROOT"):
        candidates.append(Path(os.environ["OPENEYE_ROOT"]))
    cache_file = REPO_ROOT / "build" / "debug" / "CMakeCache.txt"
    if cache_file.is_file():
        match = re.search(r"^OPENEYE_ROOT:PATH=(.+)$", cache_file.read_text(), re.MULTILINE)
        if match:
            candidates.append(Path(match.group(1)))
    for root in candidates:
        if (root / "include").is_dir():
            return root / "include"
    return None


def clang_include_dirs() -> list[Path]:
    """Return the ``-I`` directories Clang needs, or skip the calling test.

    :returns: The installed SDK's headers and OpenEye's.
    """
    openeye = _openeye_include_dir()
    if openeye is None:
        pytest.skip("no OpenEye include directory (set OPENEYE_ROOT or configure build/debug)")
    if shutil.which("clang++") is None:
        pytest.skip("clang++ is not installed")
    if sys.platform == "win32":
        # The MSVC STL rejects an older clang; POSIX runs cover the headers.
        pytest.skip("the clang++ header inventory does not run against the MSVC STL")
    return [Path(get_include()), openeye]


@cache
def inventory(include_root: Path) -> frozenset[str]:
    """Run ``api_inventory.py cpp --methods`` and return the declared names.

    Names are fully qualified, as the map writes them: ``--ast-filter vallis``
    dumps from the outermost namespace, and an empty ``--namespace`` keeps it.

    :param include_root: Header directory to inventory.
    :returns: The ``name`` column of the inventory.
    """
    command = [
        sys.executable,
        str(INVENTORY_SCRIPT),
        "cpp",
        "--include-root",
        str(include_root),
        "--namespace",
        "",
        "--methods",
        "--ast-filter",
        "vallis",
    ]
    for directory in clang_include_dirs():
        command += ["-I", str(directory)]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stderr
    reader = csv.DictReader(result.stdout.splitlines(), delimiter="\t", quoting=csv.QUOTE_NONE)
    return frozenset(row["name"] for row in reader)


def resolve(dotted: str) -> object:
    """Import the longest module prefix of a name and walk the remaining attributes.

    :param dotted: For example ``vallis.chem.io.maestro.ReaderConfig.set_tags``.
    :returns: The object the name refers to.
    :raises AttributeError: When an attribute is missing.
    """
    parts = dotted.split(".")
    for split in range(len(parts), 0, -1):
        try:
            obj: object = importlib.import_module(".".join(parts[:split]))
        except ModuleNotFoundError:
            continue
        for name in parts[split:]:
            obj = getattr(obj, name)
        return obj
    raise AttributeError(dotted)


def test_python_destinations_exist():
    for row in map_rows("py", *PUBLIC):
        try:
            resolve(row["destination"])
        except AttributeError as err:
            pytest.fail(f"{row['source']} -> {row['destination']}: {err}")


def test_cpp_destinations_are_declared():
    headers = []
    names = set()
    for row in map_rows("cpp", *PUBLIC):
        # A "cpp:header <path>" row names a header rather than a declaration.
        if row["destination"].startswith("header "):
            headers.append(row["destination"].removeprefix("header "))
        else:
            names.add(row["destination"])
    for header in headers:
        assert Path(get_include(), header).is_file(), header

    missing = names - inventory(Path(get_include()) / "vallis" / "chem" / "io")
    # The inventory lists an enum but not its enumerators, so Clang looks each
    # remaining constant up by name.
    constants = sorted(name for name in missing if short_name(name).isupper())
    assert sorted(missing) == constants

    source = "".join(f'#include "{header}"\n' for header in headers)
    source += "".join(f"using {name};\n" for name in constants)
    command = ["clang++", "-std=c++17", "-fsyntax-only", "-x", "c++"]
    command += [f"-I{directory}" for directory in clang_include_dirs()]
    result = subprocess.run(
        [*command, "-"], input=source, capture_output=True, text=True, check=False
    )
    assert result.returncode == 0, result.stderr


def test_cpp_internal_destinations_exist():
    names = {row["destination"] for row in map_rows("cpp", "internal")}
    missing = names - inventory(INTERNAL_ROOT)
    # default_num_threads is internal but sits in a shipped header, because
    # ReaderConfig's inline constructor calls it.
    missing -= inventory(Path(get_include()) / "vallis" / "chem" / "io")
    # What no header declares has to be a function defined in a source file.
    sources = "\n".join(path.read_text() for path in sorted(INTERNAL_ROOT.glob("*.cpp")))
    for name in missing:
        definition = rf"^[\w:<>]+[\s*&]+{re.escape(short_name(name))}\([^;{{]*\)\s*\{{"
        assert re.search(definition, sources, re.MULTILINE), name


def test_removed_and_internal_python_names_are_absent():
    # The map has no internal Python rows today; a future one is checked too.
    for row in map_rows("py", "removed", "internal"):
        for module in (io, maestro):
            assert not hasattr(module, row["source"]), (module.__name__, row["source"])


def test_reused_names_point_at_the_renamed_classes():
    renamed = {row["destination"] for row in map_rows("py", "renamed")}
    for row in map_rows("py", "reused"):
        assert row["destination"] in renamed, row["source"]
    assert io.MaestroReader.__name__ == "MaestroReader"
    # get_config and close belong to the former OEMaestro classes; write_ct was
    # the old CT-level writer's.
    assert hasattr(io.MaestroReader, "get_config")
    assert hasattr(io.MaestroWriter, "close")
    assert not hasattr(io.MaestroWriter, "write_ct")


def _shipped_files() -> list[Path]:
    """List the SDK files and the io package's Python modules."""
    roots = (get_include(), get_swig_dir(), get_cmake_dir())
    files = [p for root in roots for p in Path(root).rglob("*") if p.is_file()]
    return files + list(Path(io.__file__).parent.glob("*.py"))


def test_no_legacy_name_in_shipped_surface():
    legacy = re.compile(r"OEMaestro|oemaestro/|OEMAESTRO_")
    for path in _shipped_files():
        match = legacy.search(path.read_text(errors="replace"))
        assert match is None, (path, match and match[0])

    # A source name that is also a destination (MaestroReader, ReadResult, ...)
    # is still in use, under its new meaning.
    rows = map_rows("cpp", *PUBLIC, "internal", "removed")
    kept = {short_name(row["destination"]) for row in rows}
    gone = {
        short_name(row["source"])
        for row in rows
        if row["disposition"] != "reused" and not row["source"].startswith("header ")
    } - kept
    assert gone
    names = "|".join(map(re.escape, sorted(gone)))
    identifier = re.compile(rf"(?<!\w)(?:{names})(?!\w)")
    for header in Path(get_include()).rglob("*.h"):
        match = identifier.search(header.read_text(errors="replace"))
        assert match is None, (header, match and match[0])
