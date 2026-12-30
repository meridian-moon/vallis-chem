"""Tests for Arrow and Parquet table I/O: io.write_table, io.read_table, io.ArrowStream."""

import ctypes
import gc
import os
import re
import stat
import subprocess
import sys

import pytest

pa = pytest.importorskip("pyarrow")
pl = pytest.importorskip("polars")
pq = pytest.importorskip("pyarrow.parquet")

from vallis.chem import io  # noqa: E402


def _fixture_table():
    """A table with nulls, the identity column types, and schema metadata."""
    schema = pa.schema(
        [
            pa.field("record_index", pa.uint64()),
            pa.field("title", pa.large_string()),
            pa.field("value", pa.float64()),
        ],
        metadata={"vallis.format_version": "1"},
    )
    return pa.table(
        {
            "record_index": pa.array([0, 2, 5], pa.uint64()),
            "title": pa.array(["a", None, "c"], pa.large_string()),
            "value": pa.array([1.5, 2.5, None], pa.float64()),
        },
        schema=schema,
    )


def test_write_table_accepts_pyarrow_and_polars(tmp_path):
    io.write_table(tmp_path / "a.parquet", pa.table({"x": [1, 2]}))
    io.write_table(tmp_path / "b.arrow", pl.DataFrame({"x": [1, 2]}))
    assert pa.table(io.read_table(tmp_path / "a.parquet")).column("x").to_pylist() == [1, 2]
    assert pl.from_arrow(pa.table(io.read_table(tmp_path / "b.arrow"))).shape == (2, 1)


def test_read_table_stream_can_be_consumed_once(tmp_path):
    path = tmp_path / "a.parquet"
    io.write_table(path, pa.table({"x": [1, 2]}))
    stream = io.read_table(path)
    assert isinstance(stream, io.ArrowStream)
    assert stream.valid()
    assert pa.table(stream).num_rows == 2
    assert not stream.valid()
    with pytest.raises(ValueError, match="consumed"):
        stream.__arrow_c_stream__()
    with pytest.raises(ValueError, match="consumed"):
        pa.table(stream)


@pytest.mark.parametrize("name", ["t.parquet", "t.arrow"])
def test_polars_consumes_the_read_table_stream_directly(tmp_path, name):
    io.write_table(tmp_path / name, _fixture_table())
    stream = io.read_table(tmp_path / name)
    frame = pl.DataFrame(stream)
    assert not stream.valid()
    assert frame.columns == ["record_index", "title", "value"]
    assert frame.dtypes == [pl.UInt64, pl.String, pl.Float64]
    assert frame["record_index"].to_list() == [0, 2, 5]
    assert frame["title"].to_list() == ["a", None, "c"]
    assert frame["value"].to_list() == [1.5, 2.5, None]


def test_write_table_rejects_objects_without_the_protocol(tmp_path):
    with pytest.raises(TypeError, match="__arrow_c_stream__"):
        io.write_table(tmp_path / "a.parquet", [1, 2, 3])
    with pytest.raises(TypeError, match="__arrow_c_stream__"):
        io.write_table(tmp_path / "a.parquet", {"x": [1, 2]})
    assert not (tmp_path / "a.parquet").exists()


@pytest.mark.parametrize("name", ["t.parquet", "t.arrow", "t.feather", "T.PARQUET", "T.Feather"])
def test_round_trip_keeps_values_nulls_types_and_metadata(tmp_path, name):
    table = _fixture_table()
    io.write_table(tmp_path / name, table)
    back = pa.table(io.read_table(tmp_path / name))
    assert back.equals(table, check_metadata=True)


def test_write_table_accepts_string_paths_and_streams_from_read_table(tmp_path):
    source = str(tmp_path / "a.parquet")
    io.write_table(source, _fixture_table())
    # An io.ArrowStream is itself an __arrow_c_stream__ producer.
    io.write_table(tmp_path / "b.feather", io.read_table(source))
    assert pa.table(io.read_table(tmp_path / "b.feather")).equals(_fixture_table())


@pytest.mark.parametrize(
    "compression", ["none", "zstd", "lz4", "snappy", "ZSTD", io.Compression.LZ4]
)
def test_parquet_compression(tmp_path, compression):
    path = tmp_path / "a.parquet"
    io.write_table(path, _fixture_table(), compression=compression)
    expected = str(compression.name if isinstance(compression, io.Compression) else compression)
    codec = pq.ParquetFile(path).metadata.row_group(0).column(0).compression
    # pyarrow names Parquet's LZ4_RAW "LZ4", as it does for its own lz4 writes.
    assert codec.lower() == {"none": "uncompressed"}.get(expected.lower(), expected.lower())
    assert pa.table(io.read_table(path)).equals(_fixture_table())


@pytest.mark.parametrize("compression", ["none", "zstd", "lz4"])
def test_ipc_compression(tmp_path, compression):
    path = tmp_path / "a.arrow"
    io.write_table(path, _fixture_table(), compression=compression)
    assert pa.table(io.read_table(path)).equals(_fixture_table())


def test_snappy_ipc_is_value_error(tmp_path):
    with pytest.raises(ValueError, match=r"(?i)snappy"):
        io.write_table(tmp_path / "a.arrow", _fixture_table(), compression="snappy")


def test_unknown_compression_is_value_error(tmp_path):
    with pytest.raises(ValueError, match="brotli"):
        io.write_table(tmp_path / "a.parquet", _fixture_table(), compression="brotli")


@pytest.mark.parametrize("row_group_size", [0, -1])
def test_non_positive_row_group_size_is_value_error(tmp_path, row_group_size):
    with pytest.raises(ValueError, match="row_group_size"):
        io.write_table(tmp_path / "a.parquet", _fixture_table(), row_group_size=row_group_size)


def test_row_group_size_sets_parquet_row_groups(tmp_path):
    path = tmp_path / "a.parquet"
    io.write_table(path, pa.table({"x": list(range(10))}), row_group_size=4)
    assert pq.ParquetFile(path).metadata.num_row_groups == 3


def test_unknown_extension_is_format_error(tmp_path):
    with pytest.raises(io.FormatError, match=r"\.parquet"):
        io.write_table(tmp_path / "a.csv", _fixture_table())
    with pytest.raises(io.FormatError, match=r"\.feather"):
        io.read_table(tmp_path / "a.csv")


def test_wrong_extension_leaves_the_producer_unconsumed(tmp_path):
    class Producer:
        calls = 0

        def __arrow_c_stream__(self, requested_schema=None):
            type(self).calls += 1
            return _fixture_table().__arrow_c_stream__(requested_schema)

    producer = Producer()
    with pytest.raises(io.FormatError):
        io.write_table(tmp_path / "x.csv", producer)
    assert Producer.calls == 0
    io.write_table(tmp_path / "x.parquet", producer)
    assert Producer.calls == 1


def test_read_of_missing_file_is_file_error(tmp_path):
    with pytest.raises(io.FileError):
        io.read_table(tmp_path / "missing.parquet")


def test_molecule_read_and_write_of_a_table_path_point_to_the_table_functions(tmp_path):
    with pytest.raises(io.FormatError, match="read_table"):
        io.read(tmp_path / "a.parquet")
    with pytest.raises(io.FormatError, match="write_table"):
        io.write(tmp_path / "a.feather")


def test_producer_error_mid_stream_is_file_error_with_its_message(tmp_path):
    schema = pa.schema([pa.field("x", pa.int64())])

    def batches():
        yield pa.record_batch([pa.array([1, 2], type=pa.int64())], schema=schema)
        raise RuntimeError("producer broke")

    reader = pa.RecordBatchReader.from_batches(schema, batches())
    with pytest.raises(io.FileError, match="producer broke"):
        io.write_table(tmp_path / "a.parquet", reader)


def _leftover_temporary_files(directory):
    return sorted(entry.name for entry in directory.iterdir() if entry.name.endswith(".tmp"))


@pytest.mark.parametrize("name", ["a.arrow", "a.parquet"])
def test_rewriting_a_file_from_its_own_stream_keeps_the_data(tmp_path, name):
    # read_table reads lazily, so its file is still open while write_table
    # writes the same path; recompressing in place must not lose the file.
    path = tmp_path / name
    table = pa.table({"x": list(range(10000)), "s": [str(i) for i in range(10000)]})
    io.write_table(path, table, row_group_size=1000)
    io.write_table(path, io.read_table(path), compression="lz4")
    assert pa.table(io.read_table(path)).equals(table)
    assert sorted(entry.name for entry in tmp_path.iterdir()) == [name]


@pytest.mark.parametrize("name", ["a.arrow", "a.parquet"])
def test_failed_write_over_an_existing_file_leaves_it_unchanged(tmp_path, name):
    path = tmp_path / name
    io.write_table(path, _fixture_table())
    before = path.read_bytes()
    schema = pa.schema([pa.field("x", pa.int64())])

    def batches():
        yield pa.record_batch([pa.array([1, 2], type=pa.int64())], schema=schema)
        raise RuntimeError("producer broke")

    reader = pa.RecordBatchReader.from_batches(schema, batches())
    with pytest.raises(io.FileError, match="producer broke"):
        io.write_table(path, reader)
    assert path.read_bytes() == before
    assert pa.table(io.read_table(path)).equals(_fixture_table())
    assert _leftover_temporary_files(tmp_path) == []


def test_writes_leave_no_temporary_files(tmp_path):
    io.write_table(tmp_path / "a.parquet", _fixture_table())
    io.write_table(tmp_path / "b.arrow", _fixture_table())
    with pytest.raises(io.FileError):
        io.write_table(tmp_path / "missing" / "c.parquet", _fixture_table())
    assert _leftover_temporary_files(tmp_path) == []
    assert sorted(entry.name for entry in tmp_path.iterdir()) == ["a.parquet", "b.arrow"]


posix_modes = pytest.mark.skipif(sys.platform == "win32", reason="POSIX permission bits")


@pytest.fixture
def umask_022():
    """Run the test under a 022 umask, so a newly created file would be 0644."""
    previous = os.umask(0o022)
    yield
    os.umask(previous)


def _mode(path):
    return stat.S_IMODE(os.stat(path).st_mode)


@posix_modes
@pytest.mark.parametrize("name", ["a.arrow", "a.parquet"])
@pytest.mark.parametrize("mode", [0o600, 0o640], ids=["0600", "0640"])
def test_overwrite_keeps_the_targets_permission_bits(tmp_path, umask_022, name, mode):
    path = tmp_path / name
    io.write_table(path, _fixture_table())
    path.chmod(mode)
    io.write_table(path, _fixture_table(), compression="lz4")
    assert _mode(path) == mode
    assert pa.table(io.read_table(path)).equals(_fixture_table())


@posix_modes
@pytest.mark.parametrize("name", ["a.arrow", "a.parquet"])
def test_failed_overwrite_leaves_the_targets_permission_bits(tmp_path, umask_022, name):
    path = tmp_path / name
    io.write_table(path, _fixture_table())
    path.chmod(0o600)
    before = path.read_bytes()
    schema = pa.schema([pa.field("x", pa.int64())])

    def batches():
        yield pa.record_batch([pa.array([1, 2], type=pa.int64())], schema=schema)
        raise RuntimeError("producer broke")

    with pytest.raises(io.FileError, match="producer broke"):
        io.write_table(path, pa.RecordBatchReader.from_batches(schema, batches()))
    assert _mode(path) == 0o600
    assert path.read_bytes() == before
    assert _leftover_temporary_files(tmp_path) == []


@posix_modes
@pytest.mark.parametrize("name", ["a.arrow", "a.parquet"])
def test_new_file_gets_the_umask_default_permissions(tmp_path, name):
    previous = os.umask(0o027)
    try:
        io.write_table(tmp_path / name, _fixture_table())
    finally:
        os.umask(previous)
    assert _mode(tmp_path / name) == 0o640


@posix_modes
@pytest.mark.parametrize("name", ["a.arrow", "a.parquet"])
def test_temporary_file_is_owner_only_while_the_table_is_written(tmp_path, umask_022, name):
    # write_table pulls batches from the producer while its temporary file is
    # open, so the generator sees that file mid-write.
    seen = []

    def batches():
        for value in range(3):
            for leftover in _leftover_temporary_files(tmp_path):
                seen.append(_mode(tmp_path / leftover))
            yield pa.record_batch([pa.array([value], type=pa.int64())], names=["x"])

    schema = pa.schema([pa.field("x", pa.int64())])
    io.write_table(tmp_path / name, pa.RecordBatchReader.from_batches(schema, batches()))
    assert seen
    assert set(seen) == {0o600}


@pytest.mark.parametrize("extension", [".parquet", ".arrow", ".feather"])
@pytest.mark.parametrize("case", [str.lower, str.upper, str.title])
def test_plugins_cannot_take_table_paths(tmp_path, monkeypatch, extension, case):
    # Table formats are refused before the plugin registry is consulted, so a
    # plugin registered for one never sees the path.
    monkeypatch.setattr(io, "_plugin_registry", io._PluginRegistry())
    io.register_handler(
        "Squatter",
        [extension],
        reader_factory=lambda path: "plugin reader",
        writer_factory=lambda path: "plugin writer",
    )
    path = str(tmp_path / ("a" + case(extension)))
    message = re.escape(f"io: '{path}' is a table format; use read_table/write_table")
    with pytest.raises(io.FormatError, match=message):
        io.read(path)
    with pytest.raises(io.FormatError, match=message):
        io.write(path)


def test_plugins_still_handle_their_own_extensions(tmp_path, monkeypatch):
    monkeypatch.setattr(io, "_plugin_registry", io._PluginRegistry())
    io.register_handler(
        "Plugin",
        [".plug"],
        reader_factory=lambda path: "plugin reader",
        writer_factory=lambda path: "plugin writer",
    )
    assert io.read(tmp_path / "a.plug") == "plugin reader"
    assert io.write(tmp_path / "a.plug") == "plugin writer"


def test_requested_schema_matching_or_differing_only_in_type_is_accepted(tmp_path):
    path = tmp_path / "a.parquet"
    io.write_table(path, _fixture_table())
    same = io.read_table(path)
    reader = pa.RecordBatchReader._import_from_c_capsule(
        same.__arrow_c_stream__(_fixture_table().schema.__arrow_c_schema__())
    )
    assert reader.read_all().equals(_fixture_table())

    # The producer cannot cast, so a request that differs only in types
    # returns the stream in its own schema, as the protocol allows.
    other_types = pa.schema([(f.name, pa.string()) for f in _fixture_table().schema])
    capsule = io.read_table(path).__arrow_c_stream__(other_types.__arrow_c_schema__())
    assert pa.RecordBatchReader._import_from_c_capsule(capsule).schema == _fixture_table().schema


def test_requested_schema_with_other_fields_is_value_error(tmp_path):
    path = tmp_path / "a.parquet"
    io.write_table(path, _fixture_table())
    stream = io.read_table(path)
    with pytest.raises(ValueError, match="fields"):
        stream.__arrow_c_stream__(pa.schema([("x", pa.int64())]).__arrow_c_schema__())
    renamed = pa.schema([("a", pa.uint64()), ("b", pa.large_string()), ("c", pa.float64())])
    with pytest.raises(ValueError, match="fields"):
        stream.__arrow_c_stream__(renamed.__arrow_c_schema__())
    # A rejected request leaves the stream unconsumed.
    assert stream.valid()
    with pytest.raises(TypeError):
        stream.__arrow_c_stream__("not a capsule")
    assert pa.table(stream).equals(_fixture_table())


def _open_fd_count():
    return len(os.listdir("/dev/fd"))


@pytest.mark.skipif(sys.platform == "win32", reason="needs /dev/fd")
def test_unconsumed_capsule_is_released(tmp_path):
    path = tmp_path / "a.parquet"
    io.write_table(path, _fixture_table())
    baseline = _open_fd_count()
    stream = io.read_table(path)
    capsule = stream.__arrow_c_stream__()
    assert not stream.valid()
    # The open file belongs to the stream now held by the capsule.
    assert _open_fd_count() > baseline
    del capsule  # the capsule destructor releases the stream, once
    gc.collect()
    assert _open_fd_count() == baseline
    del stream
    gc.collect()
    assert _open_fd_count() == baseline


# Run in a child process so a regression shows as a timeout, not a hung suite.
# The writer reads its batches natively from a pipe that a Python thread
# fills; that thread can only run if write_table released the GIL. The producer
# tells the feeder when write_table has started, and the feeder withholds the
# data until a third thread has run, so the test never waits on a clock.
_GIL_SCRIPT = r"""
import os, sys, threading, time
import pyarrow as pa
from vallis.chem import io

table = pa.table({"x": [1, 2, 3]})
sink = pa.BufferOutputStream()
with pa.ipc.new_stream(sink, table.schema) as writer:
    writer.write_table(table)
payload = sink.getvalue().to_pybytes()
schema_sink = pa.BufferOutputStream()
pa.ipc.new_stream(schema_sink, table.schema).close()
schema_len = len(schema_sink.getvalue().to_pybytes()) - 8  # minus end-of-stream

read_fd, write_fd = os.pipe()
os.write(write_fd, payload[:schema_len])
reader = pa.ipc.open_stream(pa.OSFile(f"/dev/fd/{read_fd}"))

started = threading.Event()
stop = threading.Event()
ticks = 0
advanced = threading.Event()

def tick():
    global ticks
    while not stop.is_set():
        ticks += 1
        time.sleep(0)

class Producer:
    def __arrow_c_stream__(self, requested_schema=None):
        started.set()
        return reader.__arrow_c_stream__(requested_schema)

def feed():
    started.wait()
    seen = ticks
    while ticks == seen:
        time.sleep(0)
    advanced.set()
    os.write(write_fd, payload[schema_len:])
    os.close(write_fd)

threads = [threading.Thread(target=tick), threading.Thread(target=feed)]
for thread in threads:
    thread.start()
io.write_table(sys.argv[1], Producer())
stop.set()
for thread in threads:
    thread.join()
assert advanced.is_set()
assert pa.table(io.read_table(sys.argv[1])).num_rows == 3
print("ok")
"""


@pytest.mark.skipif(sys.platform == "win32", reason="needs /dev/fd")
def test_write_table_releases_the_gil(tmp_path):
    result = subprocess.run(
        [sys.executable, "-c", _GIL_SCRIPT, str(tmp_path / "a.parquet")],
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "ok"


class _ArrowArrayStream(ctypes.Structure):
    """``struct ArrowArrayStream`` from the Arrow C stream interface."""

    _fields_ = [
        ("get_schema", ctypes.c_void_p),
        ("get_next", ctypes.c_void_p),
        ("get_last_error", ctypes.c_void_p),
        ("release", ctypes.c_void_p),
        ("private_data", ctypes.c_void_p),
    ]


_RELEASE = ctypes.CFUNCTYPE(None, ctypes.POINTER(_ArrowArrayStream))


class _CallbacklessProducer:
    """A producer whose stream has a release callback and nothing else, as a broken
    Arrow implementation could hand over."""

    def __init__(self):
        self.releases = 0
        self._release = _RELEASE(self._on_release)
        self._stream = _ArrowArrayStream()
        self._stream.release = ctypes.cast(self._release, ctypes.c_void_p).value

    def _on_release(self, stream):
        self.releases += 1
        stream.contents.release = None

    def __arrow_c_stream__(self, requested_schema=None):
        new_capsule = ctypes.pythonapi.PyCapsule_New
        new_capsule.restype = ctypes.py_object
        new_capsule.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_void_p]
        return new_capsule(ctypes.addressof(self._stream), b"arrow_array_stream", None)


@pytest.mark.parametrize("name", ["broken.parquet", "broken.arrow"])
def test_write_table_rejects_a_stream_without_callbacks(tmp_path, name):
    producer = _CallbacklessProducer()
    with pytest.raises(ValueError, match="get_schema"):
        io.write_table(tmp_path / name, producer)
    assert producer.releases == 1
    assert list(tmp_path.iterdir()) == []
