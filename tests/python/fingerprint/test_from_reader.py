"""Batch builds from io readers and Python iterables (``from_reader``).

The C++ pipeline reads, computes and collects on threads of its own. These tests
check what Python sees of it: the same batch from a reader and from an iterable,
the ``on_error`` policies and :class:`vallis.chem.BuildError`, the GIL being
released, KeyboardInterrupt stopping a build, and the reader handed to a build
being refused to Python until the build is done.
"""

import inspect
import os
import pickle
import signal
import subprocess
import sys
import threading
import time

import numpy as np
import pytest

oechem = pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")

import vallis.chem  # noqa: E402
from vallis.chem import fingerprint, io  # noqa: E402

SMALL_SMILES = ("CCO", "c1ccccc1", "CC(=O)O", "CCN", "c1ccncc1", "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O")
LARGE_SMILES = (
    "CC(=O)OC1=CC=CC=C1C(=O)O",
    "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O",
    "c1ccc2c(c1)ccc1ccccc12",
)
LARGE_COUNT = 40_000

# One mmCIF block of three atoms, from tests/cpp/io/support/fixtures.cpp.
CIF_ATOMS = """loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM   1 N N  . GLY A 1 1 ? 0.000 0.000 0.000 1.00 10.00 ? 5 GLY A N  1
ATOM   2 C CA . GLY A 1 1 ? 1.458 0.000 0.000 1.00 10.00 ? 5 GLY A CA 1
HETATM 3 O O  . HOH B 2 . ? 5.000 0.000 0.000 0.50 20.00 ? 101 HOH A O 1
"""
# A block whose _atom_site rows lack coordinates: io's mmCIF reader reports it as a
# failed record and carries on at the next block.
CIF_BAD_BLOCK = "data_bad\nloop_\n_atom_site.id\n_atom_site.label_atom_id\n1 N\n"


def _mol(smiles, title=""):
    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, smiles)
    mol.SetTitle(title)
    return mol


def _sdf_text(smiles, titles):
    ofs = oechem.oemolostream()
    ofs.SetFormat(oechem.OEFormat_SDF)
    ofs.openstring()
    for smi, title in zip(smiles, titles, strict=True):
        oechem.OEWriteMolecule(ofs, _mol(smi, title))
    return ofs.GetString().decode()


@pytest.fixture
def sdf_path(tmp_path):
    """A six-molecule SDF file with titles mol0..mol5."""
    path = tmp_path / "small.sdf"
    path.write_text(_sdf_text(SMALL_SMILES, [f"mol{i}" for i in range(len(SMALL_SMILES))]))
    return str(path)


@pytest.fixture(scope="module")
def large_sdf(tmp_path_factory):
    """An SDF file of LARGE_COUNT drug-sized molecules, written by repeating a block."""
    block = _sdf_text(LARGE_SMILES, [f"large{i}" for i in range(len(LARGE_SMILES))])
    path = tmp_path_factory.mktemp("large") / "large.sdf"
    path.write_text(block * (LARGE_COUNT // len(LARGE_SMILES)))
    return str(path)


@pytest.fixture
def bad_block_cif(tmp_path):
    """An mmCIF file of three blocks whose middle one fails to read (record 1)."""
    path = tmp_path / "three.cif"
    path.write_text("data_first\n" + CIF_ATOMS + CIF_BAD_BLOCK + "data_last\n" + CIF_ATOMS)
    return str(path)


class _WarningCapture(oechem.OEErrorHandlerImplBase):  # type: ignore[name-defined]
    """A Python OEThrow handler that keeps every warning."""

    def __init__(self):
        super().__init__()
        self.warnings = []

    def Msg(self, level, message):
        if level == oechem.OEErrorLevel_Warning:
            self.warnings.append(message)

    def CreateCopy(self):
        return _WarningCapture().__disown__()


@pytest.fixture
def warnings_captured():
    """Route OEThrow to a Python handler for one test, then restore the previous one."""
    previous = oechem.OEThrow.GetHandlerImpl().CreateCopy()
    handler = _WarningCapture()
    oechem.OEThrow.SetHandlerImpl(handler, False)
    try:
        yield handler.warnings
    finally:
        # OEThrow takes ownership of the copy it is given back.
        previous.thisown = False
        oechem.OEThrow.SetHandlerImpl(previous, True)


def _same_dense(a, b):
    """Whether two dense batches hold the same spec, rows and identity."""
    return (
        a.spec == b.spec
        and np.array_equal(a.words, b.words)
        and a.titles() == b.titles()
        and list(a.record_indices()) == list(b.record_indices())
    )


def _same_sparse(a, b):
    """Whether two sparse or count batches hold the same spec, rows and identity."""
    same_counts = not hasattr(a, "counts") or np.array_equal(a.counts, b.counts)
    return (
        a.spec == b.spec
        and np.array_equal(a.indices, b.indices)
        and np.array_equal(a.row_offsets, b.row_offsets)
        and same_counts
        and a.titles() == b.titles()
        and list(a.record_indices()) == list(b.record_indices())
    )


# ============================================================================
# Readers and iterables
# ============================================================================


def test_reader_and_iterable_give_the_same_batch(sdf_path):
    gen = fingerprint.MorganGenerator()
    a = fingerprint.Batch.from_reader(io.read(sdf_path), gen)
    b = fingerprint.Batch.from_reader(list(io.read(sdf_path)), gen)
    assert a is not b
    assert _same_dense(a, b)
    assert a.titles() == [f"mol{i}" for i in range(len(SMALL_SMILES))]
    assert list(a.record_indices()) == list(range(len(SMALL_SMILES)))
    manual = fingerprint.Batch.from_fingerprints([gen.fingerprint(m) for m in io.read(sdf_path)])
    np.testing.assert_array_equal(a.words, manual.words)


@pytest.mark.parametrize("batch_name", ["SparseBatch", "CountBatch"])
def test_sparse_and_count_batches_build_from_readers_and_iterables(sdf_path, batch_name):
    batch_class = getattr(fingerprint, batch_name)
    gen = fingerprint.AtomPairGenerator()
    a = batch_class.from_reader(io.read(sdf_path), gen)
    b = batch_class.from_reader(iter(list(io.read(sdf_path))), gen)
    assert a.size == len(SMALL_SMILES)
    assert _same_sparse(a, b)


class _RecordedUse:
    """An iterable of molecules that counts every ``iter`` and ``next`` call on it."""

    def __init__(self, mols):
        self._mols = iter(mols)
        self.calls = 0

    def __iter__(self):
        self.calls += 1
        return self

    def __next__(self):
        self.calls += 1
        return next(self._mols)


@pytest.mark.parametrize("method", ["from_reader", "from_molecules"])
def test_unfolded_count_batch_matches_morgan_sparse_count(sdf_path, method):
    mols = list(io.read(sdf_path))
    rows = [fingerprint.morgan_sparse_count(mol, radius=3) for mol in mols]
    expected = fingerprint.CountBatch.from_fingerprints(rows)
    build = getattr(fingerprint.CountBatch, method)
    gen = fingerprint.MorganGenerator(radius=3)
    batch = build(mols, gen, unfolded=True)
    assert batch.spec == rows[0].spec
    np.testing.assert_array_equal(batch.indices, expected.indices)
    np.testing.assert_array_equal(batch.counts, expected.counts)
    np.testing.assert_array_equal(batch.row_offsets, expected.row_offsets)
    assert batch.titles() == [f"mol{i}" for i in range(len(SMALL_SMILES))]
    # Folding stays the default.
    assert _same_sparse(build(mols, gen), build(mols, gen, unfolded=False))
    assert build(mols, gen).spec == fingerprint.morgan_count(mols[0], radius=3).spec


def test_unfolded_count_batch_matches_atom_pair_sparse_count(sdf_path):
    # Atom pair's unfolded counts ignore count simulation, which is on by default.
    rows = [fingerprint.atom_pair_sparse_count(mol) for mol in io.read(sdf_path)]
    expected = fingerprint.CountBatch.from_fingerprints(rows)
    batch = fingerprint.CountBatch.from_reader(
        io.read(sdf_path), fingerprint.AtomPairGenerator(), unfolded=True
    )
    assert batch.spec == rows[0].spec
    np.testing.assert_array_equal(batch.indices, expected.indices)
    np.testing.assert_array_equal(batch.counts, expected.counts)
    np.testing.assert_array_equal(batch.row_offsets, expected.row_offsets)


@pytest.mark.parametrize(
    ("generator", "error", "message"),
    [
        (
            fingerprint.TopologicalTorsionGenerator(),
            TypeError,
            "TopologicalTorsions has no 32-bit unfolded count form",
        ),
        (
            fingerprint.MorganGenerator(count_simulation=True),
            ValueError,
            "Morgan count simulation is only supported for binary fingerprints",
        ),
    ],
    ids=["torsions", "morgan-count-simulation"],
)
@pytest.mark.parametrize("method", ["from_reader", "from_molecules"])
def test_unfolded_without_the_form_raises_type_error(sdf_path, method, generator, error, message):
    # Only a generator with no unfolded form is a TypeError; options that rule the form
    # out are a ValueError, as for the folded form.
    build = getattr(fingerprint.CountBatch, method)
    mols = _RecordedUse([_mol("CCO")])
    with pytest.raises(error, match=message):
        build(mols, generator, unfolded=True)
    assert mols.calls == 0

    reader = io.read(sdf_path)
    with pytest.raises(error, match=message):
        build(reader, generator, unfolded=True)
    assert reader.records_reported == 0
    assert len(list(reader)) == len(SMALL_SMILES)


def test_other_logic_errors_of_an_unfolded_build_are_not_type_errors(benzene):
    # No vector holds 2**62 threads, so the build itself throws a std::length_error, a
    # std::logic_error like the one for a missing unfolded form.
    with pytest.raises(RuntimeError):
        fingerprint.CountBatch.from_molecules(
            [benzene], fingerprint.MorganGenerator(), unfolded=True, threads=2**62
        )


@pytest.mark.parametrize(
    "batch_class", [fingerprint.Batch, fingerprint.SparseBatch, fingerprint.CountBatch64]
)
@pytest.mark.parametrize("method", ["from_reader", "from_molecules"])
def test_only_count_batches_take_unfolded(batch_class, method):
    with pytest.raises(TypeError, match="unexpected keyword argument 'unfolded'"):
        getattr(batch_class, method)([], fingerprint.MorganGenerator(), unfolded=False)


def test_thread_count_and_chunk_size_do_not_change_the_batch(sdf_path):
    gen = fingerprint.TopologicalTorsionGenerator()
    one = fingerprint.Batch.from_reader(io.read(sdf_path), gen, threads=1, chunk_size=1)
    many = fingerprint.Batch.from_reader(io.read(sdf_path), gen, threads=8, chunk_size=2)
    assert _same_dense(one, many)


@pytest.mark.parametrize("chunk_size", [2**40, sys.maxsize, 2**64 - 1])
def test_a_huge_chunk_size_reads_the_input_as_one_chunk(chunk_size):
    mols = []
    for smiles in SMALL_SMILES[:3]:
        mol = oechem.OEGraphMol()
        assert oechem.OESmilesToMol(mol, smiles)
        mols.append(mol)
    gen = fingerprint.MorganGenerator()
    batch = fingerprint.Batch.from_reader(mols, gen, chunk_size=chunk_size)
    assert batch.size == 3
    assert _same_dense(batch, fingerprint.Batch.from_reader(mols, gen, chunk_size=1))


def test_empty_input_gives_an_empty_batch_with_the_generator_spec():
    batch = fingerprint.Batch.from_reader([], fingerprint.MorganGenerator(num_bits=512))
    assert batch.size == 0
    assert batch.num_bits == 512


def test_from_molecules_is_from_reader(sdf_path):
    mols = list(io.read(sdf_path))
    gen = fingerprint.MorganGenerator(radius=1)
    assert _same_dense(
        fingerprint.Batch.from_molecules(mols, gen, threads=2),
        fingerprint.Batch.from_reader(mols, gen),
    )


def test_from_molecules_no_longer_takes_a_function():
    with pytest.raises(TypeError, match="MorganGenerator"):
        fingerprint.Batch.from_molecules([_mol("CCO")], fingerprint.morgan)


def test_partly_consumed_reader_continues_its_indices(sdf_path):
    reader = io.read(sdf_path)
    next(reader)
    next(reader)
    batch = fingerprint.Batch.from_reader(reader, fingerprint.MorganGenerator())
    assert list(batch.record_indices()) == list(range(2, len(SMALL_SMILES)))
    assert batch.titles()[0] == "mol2"
    # The build read the rest of the input through the reader's own count.
    assert reader.records_reported == len(SMALL_SMILES)
    assert reader.record_index == len(SMALL_SMILES) - 1
    with pytest.raises(StopIteration):
        next(reader)


def test_closed_reader_is_value_error(sdf_path):
    reader = io.read(sdf_path)
    reader.close()
    with pytest.raises(ValueError, match="closed reader"):
        fingerprint.Batch.from_reader(reader, fingerprint.MorganGenerator())


# ============================================================================
# Errors
# ============================================================================


def test_raise_names_the_record_index(bad_block_cif):
    reader = io.read(bad_block_cif)
    with pytest.raises(vallis.chem.BuildError) as caught:
        fingerprint.Batch.from_reader(reader, fingerprint.MorganGenerator(), on_error="raise")
    err = caught.value
    assert isinstance(err, RuntimeError)
    assert err.record_index == 1
    assert "record 1" in str(err)
    copy = pickle.loads(pickle.dumps(err))
    assert (type(copy), str(copy), copy.record_index) == (type(err), str(err), 1)
    # The failed build released the reader even though the traceback is still held.
    assert reader.records_reported == 3


def test_skip_leaves_a_gap_and_warns_through_a_python_handler(bad_block_cif, warnings_captured):
    # The summary is written by the C++ pipeline while the wrapper has released the GIL;
    # OpenEye's Python handler bridge takes the GIL itself before calling Msg.
    batch = fingerprint.Batch.from_reader(
        io.read(bad_block_cif), fingerprint.MorganGenerator(), threads=2, on_error="skip"
    )
    assert list(batch.record_indices()) == [0, 2]
    summaries = [w for w in warnings_captured if w.startswith("fingerprint:")]
    assert len(summaries) == 1, warnings_captured
    assert summaries[0].startswith("fingerprint: 1 of 3 records were skipped (first: ")
    assert summaries[0].endswith(" at record 1)")


def test_reader_thread_warnings_reach_a_python_handler(tmp_path, warnings_captured):
    # io's mmCIF source warns about a block without atoms when it reaches the end of
    # the input, which here happens on the build's reader thread, a thread Python has
    # never seen; the handler bridge must take the GIL there too.
    path = tmp_path / "meta.cif"
    path.write_text("data_meta\n_entry.id META\n" + "data_atoms\n" + CIF_ATOMS)
    batch = fingerprint.Batch.from_reader(io.read(str(path)), fingerprint.MorganGenerator())
    assert batch.size == 1
    skipped = [w for w in warnings_captured if w.startswith("io: skipped in mmCIF")]
    assert len(skipped) == 1, warnings_captured


@pytest.mark.parametrize("on_error", ["ignore", "SKIP", None, 0])
def test_bad_on_error_value_is_value_error(on_error):
    with pytest.raises(ValueError, match="on_error"):
        fingerprint.Batch.from_reader(
            [_mol("CCO")], fingerprint.MorganGenerator(), on_error=on_error
        )


@pytest.mark.parametrize(
    ("options", "error"),
    [
        ({"chunk_size": 0}, ValueError),
        ({"threads": -1}, ValueError),
        ({"chunk_size": -5}, ValueError),
        ({"threads": "2"}, TypeError),
        ({"chunk_size": 2.5}, TypeError),
        ({"threads": 2**70}, ValueError),
        ({"chunk_size": 2**70}, ValueError),
    ],
)
def test_bad_threads_or_chunk_size(options, error):
    (name,) = options
    with pytest.raises(error, match=name):
        fingerprint.Batch.from_reader([_mol("CCO")], fingerprint.MorganGenerator(), **options)


def test_non_molecule_item_is_type_error_even_under_skip(benzene):
    with pytest.raises(TypeError, match="item 1 is str"):
        fingerprint.Batch.from_reader(
            [benzene, "CCO"], fingerprint.MorganGenerator(), on_error="skip"
        )


def test_a_str_source_is_type_error():
    with pytest.raises(TypeError, match="iterable"):
        fingerprint.Batch.from_reader("CCO", fingerprint.MorganGenerator())


def test_exception_from_the_iterable_propagates_unchanged(benzene):
    def molecules():
        yield benzene
        yield benzene
        raise LookupError("no more molecules")

    with pytest.raises(LookupError, match="no more molecules"):
        fingerprint.Batch.from_reader(molecules(), fingerprint.MorganGenerator(), on_error="skip")


def test_iterable_molecules_are_copied_when_taken(benzene):
    # Each item is copied while the GIL is held, so changing the Python object after
    # the producer took it cannot reach the build.
    mol = _mol("CCO", "first")

    def molecules():
        yield mol
        mol.Clear()
        oechem.OESmilesToMol(mol, "c1ccccc1")
        mol.SetTitle("second")
        yield mol

    batch = fingerprint.Batch.from_reader(molecules(), fingerprint.MorganGenerator(), chunk_size=1)
    assert batch.titles() == ["first", "second"]
    expected = fingerprint.Batch.from_fingerprints(
        [fingerprint.morgan(_mol("CCO")), fingerprint.morgan(_mol("c1ccccc1"))]
    )
    np.testing.assert_array_equal(batch.words, expected.words)


def test_generator_must_be_a_generator_object():
    with pytest.raises(TypeError, match="MorganGenerator, AtomPairGenerator or TopologicalTorsion"):
        fingerprint.SparseBatch.from_reader([_mol("CCO")], object())


# ============================================================================
# Threads, the GIL and signals
# ============================================================================


def test_gil_is_released_during_reader_builds(large_sdf):
    # The ticker needs the GIL only for a moment each millisecond, so it advances
    # during the build exactly when the build has released the GIL.
    count = 0
    stop = threading.Event()

    def tick():
        nonlocal count
        while not stop.is_set():
            count += 1
            time.sleep(0.001)

    ticker = threading.Thread(target=tick)
    ticker.start()
    try:
        before = count
        batch = fingerprint.Batch.from_reader(
            io.read(large_sdf), fingerprint.MorganGenerator(), threads=1
        )
        during = count - before
    finally:
        stop.set()
        ticker.join()
    assert batch.size == LARGE_COUNT
    assert during > 10


def test_reader_is_refused_while_a_build_reads_it(large_sdf):
    reader = io.read(large_sdf)
    result = {}

    def build():
        result["batch"] = fingerprint.Batch.from_reader(
            reader, fingerprint.MorganGenerator(), threads=1
        )

    builder = threading.Thread(target=build)
    builder.start()
    refused = None
    try:
        deadline = time.monotonic() + 30
        while builder.is_alive() and time.monotonic() < deadline:
            try:
                _ = reader.records_reported
            except RuntimeError as exc:
                refused = exc
                break
            time.sleep(0.001)
        if refused is not None:
            with pytest.raises(RuntimeError, match="in use by a batch build"):
                next(reader)
            # Closing drops this Python reader's handle; the build keeps its own.
            reader.close()
    finally:
        builder.join()
    assert refused is not None, "the build finished before the reader was seen in use"
    assert "in use by a batch build" in str(refused)
    assert result["batch"].size == LARGE_COUNT


def test_reader_is_usable_again_after_a_build(sdf_path):
    reader = io.read(sdf_path)
    fingerprint.Batch.from_reader(reader, fingerprint.MorganGenerator(), chunk_size=2)
    assert reader.records_reported == len(SMALL_SMILES)
    assert list(reader) == []


needs_itimer = pytest.mark.skipif(not hasattr(signal, "setitimer"), reason="needs setitimer")


def _interrupt(signum, frame):
    raise KeyboardInterrupt


@needs_itimer
def test_keyboard_interrupt_stops_a_long_build(large_sdf):
    reader = io.read(large_sdf)
    previous = signal.signal(signal.SIGALRM, _interrupt)
    start = time.monotonic()
    try:
        signal.setitimer(signal.ITIMER_REAL, 0.2)
        with pytest.raises(KeyboardInterrupt) as caught:
            fingerprint.Batch.from_reader(
                reader, fingerprint.MorganGenerator(), threads=1, chunk_size=LARGE_COUNT
            )
        elapsed = time.monotonic() - start
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)
    assert elapsed < 5
    assert caught.tb is not None
    # With chunk_size=LARGE_COUNT the build reads all 40,000 records before it computes
    # anything, which takes well over the 0.2 s alarm, so the interrupt lands mid-file.
    # The build joined its threads and gave the reader back, though the traceback
    # still holds the build's frames.
    assert reader.records_reported < LARGE_COUNT
    assert next(reader) is not None


@needs_itimer
def test_keyboard_interrupt_is_seen_while_a_chunk_is_still_being_read(benzene):
    # One chunk of 5000 molecules that arrive 2 ms apart takes over 10 s to read, so
    # no chunk is ever collected before the interrupt. Only the pipeline's timed
    # checkpoint, run at least every 100 ms while the caller waits, can see it in time.
    def slow_molecules():
        for _ in range(5000):
            time.sleep(0.002)
            yield benzene

    previous = signal.signal(signal.SIGALRM, _interrupt)
    start = time.monotonic()
    try:
        signal.setitimer(signal.ITIMER_REAL, 0.2)
        with pytest.raises(KeyboardInterrupt):
            fingerprint.Batch.from_reader(
                slow_molecules(), fingerprint.MorganGenerator(), threads=1, chunk_size=5000
            )
        elapsed = time.monotonic() - start
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)
    assert elapsed < 3


def test_build_error_is_one_class_for_every_extension():
    from vallis.chem import _build

    assert vallis.chem.BuildError is _build.BuildError
    assert issubclass(vallis.chem.BuildError, RuntimeError)
    err = vallis.chem.BuildError("fingerprint: record 7 failed: x", 7)
    assert err.record_index == 7
    assert str(err) == "fingerprint: record 7 failed: x"


def test_from_reader_accepts_keywords(tmp_path):
    path = tmp_path / "three.smi"
    path.write_text("CCO a\nc1ccccc1 b\nCCN c\n")
    batch = fingerprint.Batch.from_reader(
        source=io.read(str(path)), generator=fingerprint.MorganGenerator()
    )
    assert batch.size == 3


@pytest.mark.parametrize(
    "owner",
    [fingerprint.Batch, fingerprint.SparseBatch, fingerprint.CountBatch, fingerprint.CountBatch64],
)
@pytest.mark.parametrize("method", ["from_reader", "from_molecules"])
def test_wrong_call_names_the_public_method(owner, method):
    with pytest.raises(TypeError) as info:
        getattr(owner, method)()
    message = str(info.value)
    assert f"{owner.__name__}.{method}()" in message
    assert "_batch_builder" not in message
    assert "<locals>" not in message


@pytest.mark.parametrize(
    ("owner", "extra"),
    [
        (fingerprint.Batch, []),
        (fingerprint.SparseBatch, []),
        (fingerprint.CountBatch, ["unfolded"]),
        (fingerprint.CountBatch64, []),
    ],
)
def test_builder_signatures(owner, extra):
    keywords = [*extra, "threads", "chunk_size", "on_error"]
    reader = inspect.signature(owner.from_reader).parameters
    molecules = inspect.signature(owner.from_molecules).parameters
    assert list(reader) == ["source", "generator", *keywords]
    assert list(molecules) == ["molecules", "generator", *keywords]
    for name in keywords:
        assert reader[name].kind is inspect.Parameter.KEYWORD_ONLY
        assert reader[name].default == molecules[name].default


def test_build_docs_mention_the_active_conformer():
    assert "active conformer" in fingerprint.Batch.from_reader.__doc__


_DEADLOCK_SCRIPT = """
import sys, time
from openeye import oechem
from vallis.chem import fingerprint, io


class Handler(oechem.OEErrorHandlerImplBase):
    seen = 0

    def Msg(self, level, message):
        if level == oechem.OEErrorLevel_Warning:
            Handler.seen += 1
            time.sleep(0.01)
            oechem.OEThrow.Info("saw a warning")

    def CreateCopy(self):
        return Handler().__disown__()


handler = Handler()
oechem.OEThrow.SetHandlerImpl(handler, False)
batch = fingerprint.Batch.from_reader(
    io.read(sys.argv[1]), fingerprint.MorganGenerator(), threads=4, chunk_size=2
)
assert batch.size == 40, batch.size
assert Handler.seen >= 40, Handler.seen
"""


def test_python_handler_warning_during_a_threaded_build_does_not_deadlock(tmp_path):
    # Every second record is an unparsable SMILES, so the reader warns once per bad record.
    source = tmp_path / "warns.smi"
    source.write_text("".join(f"CCO ok{i}\nC1CC bad{i}\n" for i in range(40)))
    result = subprocess.run(
        [sys.executable, "-c", _DEADLOCK_SCRIPT, str(source)],
        env=os.environ.copy(),
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0, result.stderr
