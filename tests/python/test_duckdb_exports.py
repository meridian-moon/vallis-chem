"""Check that libraries holding the private static DuckDB export none of its symbols.

``cmake/VallisDuckDB.cmake`` links DuckDB into a shared library through
``vallis_link_duckdb_private``, which hides every symbol of the DuckDB archives.
An exported DuckDB symbol could bind to the pip ``duckdb`` package's copy in the
same process, or that copy to ours. These tests read a library's exports with
``nm`` and look for DuckDB's namespaces and C prefix (``duckdb::``,
``duckdb_re2::``, ``duckdb_``) and mbedtls, which DuckDB bundles without a
prefix.

The libraries come from the CMake build in ``build/debug`` under the repository
root, or the directory named by ``VALLIS_CHEM_BUILD_DIR`` (absolute, or relative
to the repository root). Without a configured build, as in the wheel test jobs,
the tests skip; with one, a missing library fails with the command that builds
it.
"""

from __future__ import annotations

import ctypes
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]

pytestmark = pytest.mark.skipif(
    sys.platform == "win32", reason="reads exports with nm, which Windows does not provide"
)

_OFFENDER_MARKERS = ("duckdb", "mbedtls")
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


def exported_symbols(library: Path) -> list[str]:
    """Return the demangled names of the defined symbols ``library`` exports.

    Mach-O has a single symbol table, where ``-g`` selects external symbols;
    ELF shared objects export through the dynamic symbol table.

    :param library: Path to a shared library.
    :returns: One demangled name per exported, defined symbol.
    """
    if sys.platform == "darwin":
        command = ["nm", "-g", "-U", "-C", str(library)]
    else:
        command = ["nm", "-D", "--defined-only", "-C", str(library)]
    result = subprocess.run(command, capture_output=True, text=True, check=True)
    symbols = []
    for line in result.stdout.splitlines():
        # Lines read "<address> <type> <name>"; demangled names contain spaces.
        parts = line.split(maxsplit=2)
        if len(parts) == 3:
            symbols.append(parts[2])
    return symbols


def duckdb_exports(library: Path) -> list[str]:
    """Return the symbols of DuckDB or its bundled libraries that ``library`` exports.

    :param library: Path to a shared library.
    :returns: The offending demangled names, empty when there are none.
    """
    return [
        symbol
        for symbol in exported_symbols(library)
        if any(marker in symbol.lower() for marker in _OFFENDER_MARKERS)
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
