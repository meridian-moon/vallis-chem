"""Check that libraries holding the private static DuckDB export none of its symbols.

``cmake/VallisDuckDB.cmake`` links DuckDB into a shared library through
``vallis_link_duckdb_private``, which hides every symbol of the DuckDB archives.
An exported DuckDB symbol could bind to the pip ``duckdb`` package's copy in the
same process, or that copy to ours. These tests read a library's exports with
``nm`` and compare them with the global symbols the installed DuckDB archives
define. Several bundled libraries define globals with no ``duckdb`` in their
names (mbedtls, ``libfsst::``, the ADBC driver's ``CreateAPIv1``, pg_query's
``log_timezone``), so name markers alone would miss them.

The libraries come from the CMake build in ``build/debug`` under the repository
root, or the directory named by ``VALLIS_CHEM_BUILD_DIR`` (absolute, or relative
to the repository root). Without a configured build, as in the wheel test jobs,
the tests skip; with one, a missing library fails with the command that builds
it.
"""

from __future__ import annotations

import ctypes
import functools
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]

pytestmark = pytest.mark.skipif(
    sys.platform == "win32", reason="reads exports with nm, which Windows does not provide"
)

# Itanium-mangled names in namespace std, including their vtables, typeinfo,
# thunks and guard variables. The archives hold weak copies of the standard
# library templates DuckDB instantiates; any C++ library may export identical
# copies of its own, so they are not DuckDB's.
_STD_MANGLED = re.compile(r"^_Z(?:T[VTISC]|GV|T[HW]|Thn?\d+_|Tvn?\d+_n?\d+_)?N?[rVKRO]*S[tabsiod]")
# Helpers the compiler emits into every object that needs them.
_COMPILER_RUNTIME = {"__clang_call_terminate"}
# DuckDB code instantiated from its headers in the library's own sources is
# defined there, not in the archives, so it is found by namespace instead.
_DUCKDB_NAMESPACE = re.compile(r"\bduckdb(?:_\w+)?::")
_PROBE_EXPORTS = {"vallis_probe_library_version", "vallis_probe_median"}
# Symbols the ELF linker or C runtime defines in every shared object.
_LINKER_SYMBOLS = {"_init", "_fini", "__bss_start", "_edata", "_end"}


def _build_dir() -> Path:
    build_dir = Path(os.environ.get("VALLIS_CHEM_BUILD_DIR", "build/debug"))
    if not build_dir.is_absolute():
        build_dir = REPO_ROOT / build_dir
    if not (build_dir / "CMakeCache.txt").is_file():
        pytest.skip(f"no CMake build at {build_dir}")
    return build_dir


def _built_library(relative_dir: str, target: str) -> Path:
    """Return a shared library built by ``target``, failing when it is missing."""
    build_dir = _build_dir()
    suffix = ".dylib" if sys.platform == "darwin" else ".so"
    path = build_dir / relative_dir / f"lib{target}{suffix}"
    if not path.is_file():
        pytest.fail(
            f"{path} not found. Build it with: cmake --build {build_dir} --target {target}",
            pytrace=False,
        )
    return path


def _defined_globals(path: Path, *, dynamic: bool) -> list[tuple[str, str]]:
    """Return ``(mangled, demangled)`` for each defined global symbol in ``path``.

    ``nm`` runs twice, with and without ``-C``, unsorted, so the two listings
    pair up line by line. Mach-O's leading underscore is removed from the
    mangled name, so it reads as the Itanium name (``_ZN6duckdb...``).

    :param path: A shared library or a static archive.
    :param dynamic: Read an ELF shared object's dynamic symbol table, which
        holds its exports. Ignored on macOS, where ``-g`` selects them.
    :returns: One pair per symbol, in symbol-table order.
    """
    if sys.platform == "darwin":
        command = ["nm", "-p", "-g", "-U"]
    else:
        command = ["nm", "-p", "--defined-only"] + (["-D"] if dynamic else ["-g"])
    listings = []
    for extra in ([], ["-C"]):
        result = subprocess.run(
            [*command, *extra, str(path)], capture_output=True, text=True, check=True
        )
        # Lines read "<address> <type> <name>"; demangled names contain spaces.
        # Archive member headers and blank lines have fewer fields.
        rows = [line.split(maxsplit=2) for line in result.stdout.splitlines()]
        listings.append([row for row in rows if len(row) == 3])
    mangled, demangled = listings
    assert [row[:2] for row in mangled] == [row[:2] for row in demangled], path
    pairs = []
    for raw, readable in zip(mangled, demangled, strict=True):
        name = raw[2]
        if sys.platform == "darwin":
            name = name.removeprefix("_")
        pairs.append((name, readable[2]))
    return pairs


def exported_symbols(library: Path) -> list[str]:
    """Return the demangled names of the defined symbols ``library`` exports.

    :param library: Path to a shared library.
    :returns: One demangled name per exported, defined symbol.
    """
    return [demangled for _, demangled in _defined_globals(library, dynamic=True)]


@functools.cache
def _duckdb_archive_globals(prefix: Path) -> frozenset[str]:
    """Return the mangled global symbols DuckDB's archives define, less std's."""
    archives = sorted((prefix / "lib").glob("*.a"))
    if not archives:
        pytest.fail(f"no DuckDB archives in {prefix / 'lib'}", pytrace=False)
    return frozenset(
        mangled
        for archive in archives
        for mangled, _ in _defined_globals(archive, dynamic=False)
        if not _STD_MANGLED.match(mangled) and mangled not in _COMPILER_RUNTIME
    )


def _duckdb_prefix() -> Path:
    """Return the DuckDB install prefix the CMake build configured."""
    cache = (_build_dir() / "CMakeCache.txt").read_text()
    match = re.search(r"^VALLIS_DUCKDB_PREFIX:PATH=(.*)$", cache, re.MULTILINE)
    if match is None:
        pytest.fail("VALLIS_DUCKDB_PREFIX is not in the CMake cache", pytrace=False)
    return Path(match.group(1))


def duckdb_exports(library: Path) -> list[str]:
    """Return the symbols of DuckDB or its bundled libraries that ``library`` exports.

    A symbol counts when DuckDB's installed archives define it as a global
    (standard library template copies aside) or when it names a DuckDB
    namespace (``duckdb::``, ``duckdb_re2::`` and the like).

    :param library: Path to a shared library.
    :returns: The offending demangled names, empty when there are none.
    """
    archive_globals = _duckdb_archive_globals(_duckdb_prefix())
    return [
        demangled
        for mangled, demangled in _defined_globals(library, dynamic=True)
        if mangled in archive_globals or _DUCKDB_NAMESPACE.search(demangled)
    ]


@pytest.fixture(scope="module")
def probe_path() -> Path:
    """Return the DuckDB export probe built from ``tests/cpp/mmpa_store``."""
    return _built_library("tests/cpp/mmpa_store", "vallis_chem_duckdb_export_probe")


def test_duckdb_probe_exports_no_duckdb_symbols(probe_path: Path) -> None:
    assert duckdb_exports(probe_path) == []


def test_duckdb_probe_exports_only_its_functions(probe_path: Path) -> None:
    # Mach-O prefixes C names with an underscore.
    names = set(exported_symbols(probe_path)) - _LINKER_SYMBOLS
    if sys.platform == "darwin":
        names = {name.removeprefix("_") for name in names}
    assert names == _PROBE_EXPORTS


def test_duckdb_probe_runs_a_query(probe_path: Path) -> None:
    probe = ctypes.CDLL(str(probe_path))
    probe.vallis_probe_library_version.restype = ctypes.c_char_p
    probe.vallis_probe_median.restype = ctypes.c_double
    assert probe.vallis_probe_library_version() == b"v1.5.4"
    assert probe.vallis_probe_median() == 2.0
