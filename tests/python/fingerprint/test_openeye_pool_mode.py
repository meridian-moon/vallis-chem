"""OpenEye fingerprints under a memory-pool mode that is not thread-safe.

OpenEye's memory pool may be used from several threads only when its mode has the
``Mutexed`` or ``ThreadLocal`` bit. Without either, a batch build runs on the
calling thread, and it and a single fingerprint keep the GIL.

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

from vallis.chem import fingerprint, io

SMILES = ("CC(=O)Nc1ccc(O)cc1", "C1CCC(CC1)c1ccncc1", "O=C(Nc1ccccc1)c1ccco1")
# Large enough that a build's workers are all started long before its last molecule.
BUILD = {"threads": 4, "chunk_size": 8}


def molecule(smiles):
    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, smiles)
    return mol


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


def build_gil():
    generator = fingerprint.OpenEyeGenerator()
    mols = [molecule(SMILES[i % 3]) for i in range(2000)]
    return ticks_during(lambda: fingerprint.Batch.from_molecules(mols, generator, **BUILD))


def build_threads():
    # The most threads a build adds, seen from the iterable it reads, and whether it
    # reads that on the calling thread.
    made = [molecule(SMILES[i % 3]) for i in range(2000)]
    caller = threading.get_ident()
    result = {}
    for batch_type in (fingerprint.Batch, fingerprint.SparseBatch):
        counts = []
        readers = set()

        def source():
            for mol in made:
                counts.append(thread_count())
                readers.add(threading.get_ident())
                yield mol

        before = thread_count()
        batch = batch_type.from_molecules(source(), fingerprint.OpenEyeGenerator(), **BUILD)
        assert len(batch) == len(made)
        result[batch_type.__name__] = {
            "added": max(counts) - before,
            "on_caller": readers == {caller},
        }
    return result


def results():
    mols = [molecule(SMILES[i % 3]) for i in range(50)]
    mols[20] = oechem.OEGraphMol()
    for index, mol in enumerate(mols):
        mol.SetTitle(f"mol {index}")
    with open(sys.argv[3], "w") as out:
        out.writelines(f"{smiles} {i}\n" for i, smiles in enumerate(SMILES * 20))

    found = {}
    for fp_type in ("circular", "tree", "path", "maccs"):
        generator = fingerprint.OpenEyeGenerator(fp_type)
        dense = fingerprint.Batch.from_molecules(mols, generator, **BUILD)
        sparse = fingerprint.SparseBatch.from_molecules(mols, generator, **BUILD)
        read = fingerprint.Batch.from_reader(io.read(sys.argv[3]), generator, **BUILD)
        try:
            fingerprint.Batch.from_molecules(mols, generator, on_error="raise", **BUILD)
        except RuntimeError as error:
            failed = [str(error), error.record_index]
        found[fp_type] = {
            "single": generator.fingerprint(mols[0]).words.tolist(),
            "dense": [dense.words.tolist(), dense.titles(), dense.record_indices()],
            "sparse": [sparse.indices.tolist(), sparse.titles(), sparse.record_indices()],
            "read": [read.words.tolist(), read.titles(), read.record_indices()],
            "failed": failed,
        }
    return found


print(json.dumps(globals()[sys.argv[2]]()))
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


@pytest.mark.parametrize("case", ["single_gil", "build_gil"])
def test_an_unsafe_pool_keeps_the_gil(case):
    assert _run(SAFE, case) > 0
    assert _run(UNSAFE, case) == 0


@pytest.mark.skipif(sys.platform == "win32", reason="counts threads on Linux and macOS only")
def test_an_unsafe_pool_builds_on_the_calling_thread():
    for found in _run(SAFE, "build_threads").values():
        # The reader thread and at least two of the workers.
        assert found["added"] >= 3
        assert not found["on_caller"]
    for found in _run(UNSAFE, "build_threads").values():
        assert found == {"added": 0, "on_caller": True}


def test_an_unsafe_pool_gives_the_same_results(tmp_path):
    expected = _run(SAFE, "results", tmp_path / "mols.smi")
    assert expected["circular"]["dense"][2] == [i for i in range(50) if i != 20]
    assert expected["circular"]["failed"][1] == 20
    assert _run(UNSAFE, "results", tmp_path / "mols.smi") == expected
