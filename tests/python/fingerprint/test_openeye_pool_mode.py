"""Batch builds and OpenEye fingerprints under a memory pool that is not thread-safe.

OpenEye's memory pool may be used from several threads only when its mode has the
``Mutexed`` or ``ThreadLocal`` bit. Without either, every batch build, of
fingerprints or descriptors, runs on the calling thread, and it and a single OpenEye
fingerprint keep the GIL.

``OESetMemPoolMode`` may be called once in a process, so each case runs in a
child interpreter that sets the mode first. That the cases differ between the
modes also shows that the extension sees the mode Python set.
"""

from __future__ import annotations

import json
import subprocess
import sys

import pytest
from openeye import oechem

SAFE = oechem.OEMemPoolMode_Default
UNSAFE = oechem.OEMemPoolMode_UnboundedCache

_CHILD = r"""
import ctypes
import json
import os
import struct
import sys
import threading
import time

from openeye import oechem

oechem.OESetMemPoolMode(int(sys.argv[1]))

from vallis.chem import descriptor, fingerprint, io

SMILES = ("CC(=O)Nc1ccc(O)cc1", "C1CCC(CC1)c1ccncc1", "O=C(Nc1ccccc1)c1ccco1")
# Large enough that a build's workers are all started long before its last molecule.
BUILD = {"threads": 4, "chunk_size": 8}


BUILDS = {
    "openeye": lambda source, **options: fingerprint.Batch.from_reader(
        source, fingerprint.OpenEyeGenerator(), **options
    ),
    "openeye_sparse": lambda source, **options: fingerprint.SparseBatch.from_reader(
        source, fingerprint.OpenEyeGenerator("tree"), **options
    ),
    "morgan": lambda source, **options: fingerprint.Batch.from_molecules(
        source, fingerprint.MorganGenerator(), **options
    ),
    "torsion_counts": lambda source, **options: fingerprint.CountBatch64.from_molecules(
        source, fingerprint.TopologicalTorsionGenerator(), **options
    ),
    "descriptor": lambda source, **options: descriptor.Calculator(
        [descriptor.PropertySource()]
    ).calculate_batch(source, **options),
    "kallisto": descriptor.kallisto_atom_batch,
}


def molecule(smiles, title=""):
    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, smiles)
    # Kallisto describes only 3D molecules. Any coordinates that keep the atoms apart do.
    for i, atom in enumerate(mol.GetAtoms()):
        mol.SetCoords(atom, (1.5 * i, 0.5 * (i % 2), 0.0))
    mol.SetDimension(3)
    mol.SetTitle(title)
    return mol


def molecules(count):
    return [molecule(SMILES[i % 3], f"mol {i}") for i in range(count)]


def content(batch):
    # Every value of a batch and the identity of its rows.
    if isinstance(batch, fingerprint.Batch):
        columns = [batch.words]
    elif isinstance(batch, fingerprint.SparseBatch):
        columns = [batch.row_offsets, batch.indices]
    elif isinstance(batch, fingerprint.CountBatch64):
        columns = [batch.row_offsets, batch.indices, batch.counts]
    else:
        import pyarrow

        # repr, because a missing descriptor is NaN, which equals nothing.
        table = pyarrow.table(batch)
        return [repr(table.column(name).to_pylist()) for name in table.column_names]
    return [
        *(column.tolist() for column in columns), batch.titles(), batch.record_indices()
    ]


def thread_count():
    # The number of threads of this process, those Python did not start included.
    if sys.platform.startswith("linux"):
        return len(os.listdir("/proc/self/task"))
    # proc_pidinfo(PROC_PIDTASKINFO); pti_threadnum follows 6 uint64 and 9 int32 fields.
    info = ctypes.create_string_buffer(96)
    libc = ctypes.CDLL(None)
    assert libc.proc_pidinfo(os.getpid(), 4, ctypes.c_uint64(0), info, 96) == 96
    return struct.unpack_from("i", info, 84)[0]


def ticks_during(call):
    # How often a second Python thread ran during call. The switch interval is longer
    # than the test, so this thread gives up the GIL only where it is released, and the
    # count is zero exactly when it is kept.
    ticks = 0
    running = True

    def tick():
        nonlocal ticks
        while running:
            ticks += 1
            time.sleep(0.0001)

    interval = sys.getswitchinterval()
    ticker = threading.Thread(target=tick)
    ticker.start()
    sys.setswitchinterval(1000)
    try:
        # The ticker may still wait with the old interval; let it start a new wait.
        time.sleep(0.05)
        before = ticks
        call()
        return ticks - before
    finally:
        sys.setswitchinterval(interval)
        running = False
        ticker.join()


def single_gil():
    generator = fingerprint.OpenEyeGenerator()
    mol = molecule("C1CCCCC1C(=O)N" * 60 + "C")
    generator.fingerprint(mol)
    return ticks_during(lambda: [generator.fingerprint(mol) for _ in range(100)])


def build_gil(name):
    mols = molecules(2000)
    return ticks_during(lambda: BUILDS[name](mols, **BUILD))


def build_threads(name):
    # The most threads a build adds, seen from the iterable it reads, and whether it
    # reads that on the calling thread.
    made = molecules(2000)
    counts = []
    readers = set()

    def source():
        for mol in made:
            counts.append(thread_count())
            readers.add(threading.get_ident())
            yield mol

    before = thread_count()
    batch = BUILDS[name](source(), **BUILD)
    assert len(batch) == len(made)
    return {
        "added": max(counts) - before,
        "on_caller": readers == {threading.get_ident()},
    }


def build_rows(name, path):
    mols = molecules(3000)
    with oechem.oemolostream(path) as out:
        for mol in mols:
            oechem.OEWriteMolecule(out, mol)
    build = BUILDS[name]
    return {
        "molecules": content(build(mols, **BUILD)),
        "one_thread": content(build(mols, threads=1)),
        "reader": content(build(io.read(path), **BUILD)),
    }


def openeye_failures():
    # OEGraphSim makes no fingerprint of an empty molecule.
    mols = molecules(50)
    mols[20] = oechem.OEGraphMol()
    found = {}
    for fp_type in ("circular", "tree", "path", "maccs"):
        generator = fingerprint.OpenEyeGenerator(fp_type)
        warnings = oechem.oeosstream()
        oechem.OEThrow.SetOutputStream(warnings)
        batch = fingerprint.Batch.from_molecules(mols, generator, **BUILD)
        oechem.OEThrow.SetOutputStream(oechem.oeerr)
        try:
            fingerprint.Batch.from_molecules(mols, generator, on_error="raise", **BUILD)
        except RuntimeError as error:
            failed = [str(error), error.record_index]
        found[fp_type] = {
            "single": generator.fingerprint(mols[0]).words.tolist(),
            "batch": content(batch),
            "warnings": warnings.str().decode(),
            "failed": failed,
        }
    return found


print(json.dumps(globals()[sys.argv[2]](*sys.argv[3:])))
"""


def _run(mode, case, *args):
    result = subprocess.run(
        [sys.executable, "-X", "faulthandler", "-c", _CHILD, str(mode), case, *map(str, args)],
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert result.returncode == 0, result.stderr[-3000:]
    return json.loads(result.stdout.splitlines()[-1])


_BUILDS = ["openeye", "openeye_sparse", "morgan", "torsion_counts", "descriptor", "kallisto"]


def test_an_unsafe_pool_keeps_the_gil_for_an_openeye_fingerprint():
    assert _run(SAFE, "single_gil") > 0
    assert _run(UNSAFE, "single_gil") == 0


@pytest.mark.parametrize("build", _BUILDS)
def test_an_unsafe_pool_keeps_the_gil_for_a_build(build):
    assert _run(SAFE, "build_gil", build) > 0
    assert _run(UNSAFE, "build_gil", build) == 0


@pytest.mark.skipif(sys.platform == "win32", reason="counts threads on Linux and macOS only")
@pytest.mark.parametrize("build", _BUILDS)
def test_an_unsafe_pool_builds_on_the_calling_thread(build):
    found = _run(SAFE, "build_threads", build)
    # The reader thread and at least two of the workers.
    assert found["added"] >= 3
    assert not found["on_caller"]
    assert _run(UNSAFE, "build_threads", build) == {"added": 0, "on_caller": True}


@pytest.mark.parametrize("build", _BUILDS)
def test_an_unsafe_pool_gives_the_same_rows(build, tmp_path):
    pytest.importorskip("pyarrow")
    expected = _run(SAFE, "build_rows", build, tmp_path / "mols.sdf")
    assert expected["molecules"] == expected["one_thread"]
    assert _run(UNSAFE, "build_rows", build, tmp_path / "mols.sdf") == expected


def test_an_unsafe_pool_reports_the_same_failures():
    expected = _run(SAFE, "openeye_failures")
    assert expected["circular"]["batch"][-1] == [i for i in range(50) if i != 20]
    assert "1 of 50 records were skipped" in expected["circular"]["warnings"]
    assert expected["circular"]["failed"][1] == 20
    assert _run(UNSAFE, "openeye_failures") == expected
