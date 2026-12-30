#!/usr/bin/env python3
"""Fail when a shared library exports symbols of a privately linked dependency.

Usage: ``check_exported_symbols.py <library-or-directory>``

Arrow is linked into libvallis_chem, and DuckDB into libvallis_chem_mmpa_store,
as private static libraries. If any of their symbols were exported, another
copy in the same process (pyarrow's, or the pip duckdb package's) could bind to
ours or ours to it. This script lists the library's exported, defined symbols
with ``nm`` and reports every one that demangles into the ``arrow::``,
``parquet::`` or DuckDB namespaces (``duckdb::`` and DuckDB's bundled
``duckdb_re2::``, ``duckdb_fmt::`` and the like), carries DuckDB's C API prefix
``duckdb_``, or names one of Arrow's bundled dependencies (thrift, zstd, lz4,
snappy, mimalloc). ``DuckDBStore``, the store library's own class, is not
DuckDB's and is not reported.

maeparser and the Boost it is built against are private for the same reason:
symbols in the ``schrodinger::`` or ``boost::`` namespaces are reported too.

Given a directory, such as a virtual environment with the wheel installed, the
script checks every ``libvallis_chem`` and ``libvallis_chem_mmpa_store`` below
it.

Exit status: 0 when nothing is exported that should not be, 1 when offenders are
found (they are listed on standard output), 2 when ``nm`` cannot read a file or
a directory holds neither library. Standard library only.
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

_NAMESPACE = re.compile(r"\b(?:arrow|parquet|schrodinger|boost|duckdb(?:_\w+)?)::")
_DEPENDENCY = re.compile(r"thrift|zstd|lz4|snappy|mimalloc", re.IGNORECASE)
# mimalloc's C API uses an ``mi_`` prefix rather than its name. Mach-O prefixes
# C names with an underscore.
_MIMALLOC_API = re.compile(r"^_?mi_")
_DUCKDB_C_API = re.compile(r"^_?duckdb_")
_VALLIS_LIBRARY = re.compile(r"^libvallis_chem(?:_mmpa_store)?\.(?:so|dylib)$")


def _nm_command(library: Path) -> list[str]:
    """Return the ``nm`` command that lists the exported, defined symbols.

    ELF shared objects export through the dynamic symbol table, so Linux reads
    that; Mach-O has a single table, where ``-g`` selects external symbols.
    """
    if sys.platform == "darwin":
        return ["nm", "-g", "-U", "-C", str(library)]
    return ["nm", "-D", "--defined-only", "-C", str(library)]


def exported_symbols(library: Path) -> list[str]:
    """Return the demangled names of the symbols ``library`` exports.

    :param library: Path to a shared library.
    :returns: One demangled symbol name per exported, defined symbol.
    :raises RuntimeError: When ``nm`` fails.
    """
    result = subprocess.run(_nm_command(library), capture_output=True, text=True, check=False)
    if result.returncode != 0:
        raise RuntimeError(result.stderr.strip() or f"nm exited with {result.returncode}")
    symbols = []
    for line in result.stdout.splitlines():
        # Lines read "<address> <type> <name>"; names may contain spaces.
        parts = line.split(maxsplit=2)
        if len(parts) == 3:
            symbols.append(parts[2])
    return symbols


def is_offender(symbol: str) -> bool:
    """Return whether an exported symbol belongs to a privately linked dependency.

    :param symbol: A demangled symbol name.
    :returns: True when the symbol must not be exported.
    """
    return bool(
        _NAMESPACE.search(symbol)
        or _DEPENDENCY.search(symbol)
        or _MIMALLOC_API.match(symbol)
        or _DUCKDB_C_API.match(symbol)
    )


def vallis_libraries(directory: Path) -> list[Path]:
    """Return the vallis-chem shared libraries below a directory.

    :param directory: A directory to search recursively, such as a virtual environment.
    :returns: Every ``libvallis_chem`` and ``libvallis_chem_mmpa_store``, sorted.
    """
    return sorted(
        path for path in directory.rglob("*") if _VALLIS_LIBRARY.match(path.name) and path.is_file()
    )


def _check_library(library: Path) -> int:
    """Check one library, print the outcome and return its exit status."""
    try:
        symbols = exported_symbols(library)
    except (OSError, RuntimeError) as error:
        print(f"cannot list symbols of {library}: {error}", file=sys.stderr)
        return 2
    offenders = [symbol for symbol in symbols if is_offender(symbol)]
    if offenders:
        print(f"{library} exports {len(offenders)} private-dependency symbol(s):")
        for symbol in offenders:
            print(f"  {symbol}")
        return 1
    print(f"{library}: {len(symbols)} exported symbol(s), none from a private dependency")
    return 0


def main(argv: list[str]) -> int:
    """Check one library, or each vallis-chem library in a directory, and report offenders.

    :param argv: Command-line arguments without the program name.
    :returns: The process exit status, the worst of the libraries checked.
    """
    if len(argv) != 1:
        print("usage: check_exported_symbols.py <library-or-directory>", file=sys.stderr)
        return 2
    target = Path(argv[0])
    if not target.is_dir():
        return _check_library(target)
    libraries = vallis_libraries(target)
    # An empty search must not pass, or a wheel that lost a library would.
    if not libraries:
        print(f"no libvallis_chem shared library below {target}", file=sys.stderr)
        return 2
    return max(_check_library(library) for library in libraries)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
