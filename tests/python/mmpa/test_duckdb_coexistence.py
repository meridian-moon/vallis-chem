"""vallis.chem.mmpa and the pip ``duckdb`` package work in one process.

The store library links its own DuckDB statically with hidden symbols, so the
pip package's copy, whatever its version, cannot replace any of them. Each
test imports both in a fresh interpreter, in one order or the other, uses pip
``duckdb`` for a query, then writes a store from two molecules and reads it
back. The import order matters on macOS, where the first copy loaded used to
own the symbols the two shared (oemmpa's ``_duckdb_runtime.py`` guarded that).
"""

import importlib.util
import subprocess
import sys

import pytest

pytestmark = pytest.mark.skipif(
    importlib.util.find_spec("duckdb") is None, reason="pip duckdb not installed"
)

_WRITE_AND_READ = """
import sys

{imports}

assert duckdb.connect().execute("select 41 + 1").fetchall() == [(42,)]
analyzer = mmpa.Analyzer()
analyzer.add_molecule("Cc1ccccc1", "toluene")
analyzer.add_molecule("Oc1ccccc1", "phenol")
analyzer.analyze()
writer = analyzer.save(sys.argv[1])
del writer
print(len(mmpa.open_store(sys.argv[1], read_only=True).get_pairs()))
"""

_DUCKDB = "import duckdb"
_MMPA = "from vallis.chem import mmpa"


def _write_and_read(imports, tmp_path):
    script = _WRITE_AND_READ.format(imports="\n".join(imports))
    return subprocess.run(
        [sys.executable, "-c", script, str(tmp_path / "store.duckdb")],
        capture_output=True,
        text=True,
        check=False,
    )


def test_pip_duckdb_imported_first(tmp_path):
    result = _write_and_read([_DUCKDB, _MMPA], tmp_path)

    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "1"


def test_pip_duckdb_imported_after(tmp_path):
    result = _write_and_read([_MMPA, _DUCKDB], tmp_path)

    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "1"
