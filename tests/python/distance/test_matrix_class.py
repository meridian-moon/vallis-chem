"""The Matrix class, the distance exceptions, the import cost and progress callbacks."""

import gc
import json
import subprocess
import sys
import textwrap
import threading

import pytest

from vallis.chem import _distance, distance

# OEMemPoolMode Default (Mutexed | UnboundedCache) is thread-safe;
# UnboundedCache alone has neither the Mutexed nor the ThreadLocal bit.
SAFE = 10
UNSAFE = 8

# A child interpreter, because OESetMemPoolMode is fatal on a second call: it
# sets the mode, then runs a progress-reporting pdist of RMSD poses and prints
# what the callback saw.
_CALLBACK_CHILD = textwrap.dedent(r'''
    import json
    import math
    import sys
    import threading

    mode = int(sys.argv[1])

    from openeye import oechem

    oechem.OESetMemPoolMode(mode)

    from vallis.chem import _distance, distance

    mols = []
    for index in range(160):
        mol = oechem.OEMol()
        oechem.OESmilesToMol(mol, "c1ccc2ccccc2c1CCN")
        coords = []
        for atom_index, _ in enumerate(mol.GetAtoms()):
            angle = 0.9 * atom_index + 0.01 * index
            coords.extend([1.5 * math.cos(angle), 1.5 * math.sin(angle),
                           0.4 * atom_index + 0.001 * index])
        mol.SetCoords(oechem.OEFloatArray(coords))
        mol.SetDimension(3)
        mols.append(mol)

    threads = set()
    counts = []

    def progress(done, total):
        threads.add(threading.get_ident())
        counts.append(done)

    options = _distance.PDistOptions()
    options.num_threads = 4
    options.chunk_size = 16
    options.progress = progress
    storage = distance.DenseStorage(len(mols))
    _distance._pdist(distance.RMSDComparison(mols), storage, options)
    print(json.dumps({
        "threads": len(threads),
        "caller_only": threads == {threading.get_ident()},
        "rising": counts == sorted(counts) and len(set(counts)) == len(counts),
        "last": counts[-1],
        "pairs": storage.num_pairs(),
    }))
''')


def _run_callback_child(mode):
    pytest.importorskip("openeye.oechem")
    completed = subprocess.run(
        [sys.executable, "-c", _CALLBACK_CHILD, str(mode)],
        capture_output=True, text=True, timeout=300, check=False)
    assert completed.returncode == 0, completed.stderr
    return json.loads(completed.stdout.strip().splitlines()[-1])


def test_condensed_view_outlives_the_matrix():
    view = distance.Matrix.from_condensed([0.1, 0.9, 0.8]).condensed
    gc.collect()
    assert view.tolist() == [0.1, 0.9, 0.8]


def test_exceptions_derive_from_runtime_error():
    assert issubclass(distance.ComparisonError, distance.DistanceError)
    assert issubclass(distance.StorageError, distance.DistanceError)
    assert issubclass(distance.DistanceError, RuntimeError)


def test_import_is_light():
    code = ("import sys; import vallis.chem.distance; "
            "print('openeye.oechem' in sys.modules, 'scipy' in sys.modules)")
    completed = subprocess.run([sys.executable, "-c", code], capture_output=True,
                               text=True, timeout=120, check=False)
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.split() == ["False", "False"]


def test_callback_thread_with_a_safe_pool():
    seen = _run_callback_child(SAFE)
    assert seen["threads"] > 1
    assert seen["rising"]
    assert seen["last"] == seen["pairs"]


def test_callback_thread_with_an_unsafe_pool():
    seen = _run_callback_child(UNSAFE)
    assert seen["caller_only"]
    assert seen["rising"]
    assert seen["last"] == seen["pairs"]


@pytest.mark.parametrize("error", [ValueError, KeyboardInterrupt])
def test_callback_error_reaches_the_caller(error):
    pytest.importorskip("openeye.oechem")
    from openeye import oechem

    mols = []
    for shift in range(40):
        mol = oechem.OEMol()
        oechem.OESmilesToMol(mol, "c1ccccc1")
        oechem.OEGenerate2DCoordinates(mol)
        for atom in mol.GetAtoms():
            x, y, z = mol.GetCoords(atom)
            mol.SetCoords(atom, (x + 0.01 * shift, y, z))
        mols.append(mol)
    before = threading.active_count()

    def progress(done, total):
        raise error("stop")

    options = _distance.PDistOptions()
    options.num_threads = 4
    options.chunk_size = 8
    options.progress = progress
    with pytest.raises(error, match="stop"):
        _distance._pdist(distance.RMSDComparison(mols), distance.DenseStorage(len(mols)),
                         options)
    assert threading.active_count() == before
