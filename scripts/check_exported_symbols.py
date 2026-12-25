#!/usr/bin/env python3
"""Fail when a shared library exports Arrow, Parquet, DuckDB or bundled-dependency symbols.

Usage: ``check_exported_symbols.py <library>``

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

Exit status: 0 when nothing is exported that should not be, 1 when offenders are
found (they are listed on standard output), 2 when ``nm`` cannot read the file.
Standard library only.
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

_NAMESPACE = re.compile(r"\b(?:arrow|parquet|duckdb(?:_\w+)?)::")
_DEPENDENCY = re.compile(r"thrift|zstd|lz4|snappy|mimalloc", re.IGNORECASE)
# mimalloc's C API uses an ``mi_`` prefix rather than its name. Mach-O prefixes
# C names with an underscore.
_MIMALLOC_API = re.compile(r"^_?mi_")
_DUCKDB_C_API = re.compile(r"^_?duckdb_")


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
    """Return whether an exported symbol belongs to Arrow, DuckDB or a bundled dependency.

    :param symbol: A demangled symbol name.
    :returns: True when the symbol must not be exported.
    """
    return bool(
        _NAMESPACE.search(symbol)
        or _DEPENDENCY.search(symbol)
        or _MIMALLOC_API.match(symbol)
        or _DUCKDB_C_API.match(symbol)
    )


def main(argv: list[str]) -> int:
    """Check one library and report offenders.

    :param argv: Command-line arguments without the program name.
    :returns: The process exit status.
    """
    if len(argv) != 1:
        print("usage: check_exported_symbols.py <library>", file=sys.stderr)
        return 2
    library = Path(argv[0])
    try:
        symbols = exported_symbols(library)
    except (OSError, RuntimeError) as error:
        print(f"cannot list symbols of {library}: {error}", file=sys.stderr)
        return 2
    offenders = [symbol for symbol in symbols if is_offender(symbol)]
    if offenders:
        print(f"{library} exports {len(offenders)} Arrow, DuckDB or bundled-dependency symbol(s):")
        for symbol in offenders:
            print(f"  {symbol}")
        return 1
    print(
        f"{library}: {len(symbols)} exported symbol(s), "
        "none from Arrow, DuckDB or their dependencies"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
