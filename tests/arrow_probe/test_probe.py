"""Prove that a private static Arrow can share a process with pyarrow and polars.

The probe library (``tests/arrow_probe``) links Arrow C++ statically with hidden
visibility and hands data to Python only through the Arrow C Data Interface.
pyarrow is imported before the probe is loaded, so both Arrow copies are live
in the process for every test.

The library is looked up in ``build/arrow-probe`` under the repository root, or
in the directory named by ``VALLIS_ARROW_PROBE_BUILD_DIR`` (absolute, or
relative to the repository root). A missing library fails the tests with the
command that builds it, so a full ``pytest tests`` run cannot skip the probe
silently.

The tests of ``scripts/check_exported_symbols.py`` also check
``libvallis_chem_mmpa_store``, which holds a private static DuckDB, from the
CMake build in ``build/debug`` or the directory named by
``VALLIS_CHEM_BUILD_DIR``.
"""

from __future__ import annotations

import ctypes
import importlib.util
import os
import subprocess
import sys
from pathlib import Path

# These imports load pyarrow's libarrow at collection time, before any fixture
# loads the probe library.
import polars as pl
import pyarrow as pa  # type: ignore[import-untyped]
import pyarrow.parquet as pq  # type: ignore[import-untyped]
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
BUILD_COMMAND = (
    "cmake -S tests/arrow_probe -B build/arrow-probe -G Ninja -DCMAKE_BUILD_TYPE=Release"
    " && cmake --build build/arrow-probe"
)
CHECK_SCRIPT = REPO_ROOT / "scripts" / "check_exported_symbols.py"
STORE_BUILD_COMMAND = "cmake --preset local && cmake --build --preset local"


class ArrowArrayStream(ctypes.Structure):
    """Storage for ``struct ArrowArrayStream`` from the C Stream Interface."""

    _fields_ = [
        ("get_schema", ctypes.c_void_p),
        ("get_next", ctypes.c_void_p),
        ("get_last_error", ctypes.c_void_p),
        ("release", ctypes.c_void_p),
        ("private_data", ctypes.c_void_p),
    ]


# pyarrow moves the stream out of the struct during import, so the struct only
# has to outlive that call. Keeping every struct here guarantees that, because
# the tests pass a bare address that holds no reference.
_streams: list[ArrowArrayStream] = []


def _probe_library_path() -> Path:
    build_dir = Path(os.environ.get("VALLIS_ARROW_PROBE_BUILD_DIR", "build/arrow-probe"))
    if not build_dir.is_absolute():
        build_dir = REPO_ROOT / build_dir
    suffix = ".dylib" if sys.platform == "darwin" else ".so"
    return build_dir / f"libvallis_arrow_probe{suffix}"


@pytest.fixture(scope="session")
def probe_lib_path() -> str:
    """Return the probe library's path, failing when it has not been built."""
    path = _probe_library_path()
    if not path.is_file():
        pytest.fail(
            f"Arrow probe library not found at {path}. Build it from the repository "
            f"root with: {BUILD_COMMAND}",
            pytrace=False,
        )
    return str(path)


@pytest.fixture(scope="session")
def store_lib_path() -> str:
    """Return libvallis_chem_mmpa_store's path, failing when it has not been built."""
    build_dir = Path(os.environ.get("VALLIS_CHEM_BUILD_DIR", "build/debug"))
    if not build_dir.is_absolute():
        build_dir = REPO_ROOT / build_dir
    suffix = ".dylib" if sys.platform == "darwin" else ".so"
    path = build_dir / f"libvallis_chem_mmpa_store{suffix}"
    if not path.is_file():
        pytest.fail(
            f"Store library not found at {path}. Build it from the repository root "
            f"with: {STORE_BUILD_COMMAND}",
            pytrace=False,
        )
    return str(path)


@pytest.fixture(scope="session")
def probe_lib(probe_lib_path: str) -> ctypes.CDLL:
    """Load the probe library after pyarrow and declare its two functions."""
    assert pa.__version__  # pyarrow's libarrow is already loaded
    lib = ctypes.CDLL(probe_lib_path)
    lib.vallis_probe_make_stream.argtypes = [ctypes.POINTER(ArrowArrayStream)]
    lib.vallis_probe_make_stream.restype = ctypes.c_int
    lib.vallis_probe_roundtrip.argtypes = [ctypes.c_char_p]
    lib.vallis_probe_roundtrip.restype = ctypes.c_int
    return lib


def make_stream_address(lib: ctypes.CDLL) -> int:
    """Have the probe fill a new ``ArrowArrayStream`` and return its address."""
    stream = ArrowArrayStream()
    _streams.append(stream)
    assert lib.vallis_probe_make_stream(ctypes.byref(stream)) == 0
    assert stream.release is not None
    return ctypes.addressof(stream)


def assert_contract_types(schema: pa.Schema) -> None:
    """Check the column types the global Arrow table contract requires."""
    assert schema.field("record_index").type == pa.uint64()
    assert schema.field("title").type == pa.large_string()
    assert schema.field("value").type == pa.float64()


def test_pyarrow_reads_the_probe_stream(probe_lib: ctypes.CDLL) -> None:
    reader = pa.RecordBatchReader._import_from_c(make_stream_address(probe_lib))
    table = reader.read_all()
    assert_contract_types(table.schema)
    assert table.column("record_index").to_pylist() == [0, 1, 2]
    assert table.column("title").to_pylist() == ["a", "b", ""]
    assert table.column("value").to_pylist() == [1.5, None, 3.5]


def test_polars_reads_the_probe_stream(probe_lib: ctypes.CDLL) -> None:
    frame = pl.from_arrow(pa.RecordBatchReader._import_from_c(make_stream_address(probe_lib)))
    assert frame.shape == (3, 3)
    assert frame.schema["record_index"] == pl.UInt64
    assert frame.schema["title"] == pl.String


def test_parquet_and_ipc_round_trip_in_cpp(probe_lib: ctypes.CDLL, tmp_path: Path) -> None:
    assert probe_lib.vallis_probe_roundtrip(str(tmp_path / "t").encode()) == 0
    # pyarrow reads what static Arrow wrote, with the contract's column types.
    from_parquet = pq.read_table(tmp_path / "t.parquet")
    assert from_parquet.num_rows == 3
    assert_contract_types(from_parquet.schema)
    with pa.ipc.open_file(tmp_path / "t.arrow") as ipc_reader:
        assert_contract_types(ipc_reader.schema)


def test_probe_exports_no_arrow_symbols(probe_lib_path: str) -> None:
    assert subprocess.run([sys.executable, str(CHECK_SCRIPT), probe_lib_path]).returncode == 0


def test_store_library_exports_no_duckdb_symbols(store_lib_path: str) -> None:
    assert subprocess.run([sys.executable, str(CHECK_SCRIPT), store_lib_path]).returncode == 0


def _load_check_script():  # type: ignore[no-untyped-def]
    spec = importlib.util.spec_from_file_location("check_exported_symbols", CHECK_SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize(
    ("symbol", "offends"),
    [
        ("duckdb::Connection::Query(std::string const&)", True),
        ("duckdb_re2::RE2::~RE2()", True),
        ("duckdb_open", True),
        ("_duckdb_open", True),
        ("vallis::chem::mmpa::DuckDBStore::GetSummary(bool) const", False),
        ("vallis::chem::mmpa::DuckDBStore::GetLibraryVersion()", False),
    ],
)
def test_check_script_flags_duckdb_symbols(symbol: str, offends: bool) -> None:
    # The store library's own class names DuckDB in mixed case; only the
    # duckdb namespaces and the C API's duckdb_ prefix are DuckDB's.
    assert _load_check_script().is_offender(symbol) is offends


def test_check_script_checks_each_vallis_chem_library_in_a_directory(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # A virtual environment holding the wheel: only the two vallis-chem
    # libraries are checked, wherever they sit below the directory.
    module = _load_check_script()
    package = tmp_path / "lib" / "python3.12" / "site-packages" / "vallis" / "chem"
    package.mkdir(parents=True)
    for name in ("libvallis_chem.so", "libvallis_chem_mmpa_store.dylib", "_mmpa_ext.abi3.so"):
        (package / name).touch()
    (tmp_path / "libother.so").touch()
    checked: list[str] = []

    def exported(library: Path) -> list[str]:
        checked.append(library.name)
        return ["duckdb_open"] if "store" in library.name else ["vallis::chem::io::Read()"]

    monkeypatch.setattr(module, "exported_symbols", exported)
    assert module.main([str(tmp_path)]) == 1
    assert sorted(checked) == ["libvallis_chem.so", "libvallis_chem_mmpa_store.dylib"]


def test_check_script_rejects_a_directory_without_a_library(tmp_path: Path) -> None:
    (tmp_path / "libother.so").touch()
    assert _load_check_script().main([str(tmp_path)]) == 2
