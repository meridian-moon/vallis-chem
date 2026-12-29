"""The Matrix class, the distance exceptions, the import cost and progress callbacks."""

import gc
import json
import subprocess
import sys
import textwrap
import threading
import weakref

import numpy as np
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


def _dense_matrix(tmp_path):
    return distance.Matrix.from_condensed([0.1, 0.9, 0.8])


def _mmap_matrix(tmp_path):
    storage = distance.MMapStorage(str(tmp_path / "matrix.bin"), 3)
    for i, j, value in [(0, 1, 0.1), (0, 2, 0.9), (1, 2, 0.8)]:
        storage.set(i, j, value)
    return distance.Matrix(storage, "test")


def _sparse_matrix(tmp_path):
    storage = distance.SparseStorage(3, 1.0)
    for i, j, value in [(0, 1, 0.1), (0, 2, 0.9), (1, 2, 0.8)]:
        storage.set(i, j, value)
    storage.finalize()
    return distance.Matrix(storage, "test")


_MATRICES = pytest.mark.parametrize(
    "make", [_dense_matrix, _mmap_matrix, _sparse_matrix], ids=["dense", "mmap", "sparse"])


def _cross_matrix():
    return distance.CrossMatrix(np.arange(12, dtype=np.float64).reshape(3, 4), "test")


def _numpy_2():
    return np.lib.NumpyVersion(np.__version__) >= "2.0.0"


# numpy arrays are not tracked by the cyclic collector, so a cached view
# whose base refers back to its matrix would keep the matrix alive forever.
@_MATRICES
def test_reading_the_condensed_view_lets_the_matrix_be_collected(tmp_path, make):
    matrix = make(tmp_path)
    view = matrix.condensed
    np.asarray(matrix)
    alive = weakref.ref(matrix)
    del matrix
    gc.collect()
    assert alive() is None
    assert view.tolist() == [0.1, 0.9, 0.8]


def test_reading_the_cross_matrix_view_lets_the_matrix_be_collected():
    matrix = _cross_matrix()
    view = matrix.matrix
    np.asarray(matrix)
    alive = weakref.ref(matrix)
    del matrix
    gc.collect()
    assert alive() is None
    assert view.tolist() == np.arange(12.0).reshape(3, 4).tolist()


def test_the_cross_matrix_view_is_the_same_array_on_each_read():
    matrix = _cross_matrix()
    matrix.matrix[1, 2] = -1.0
    assert matrix.matrix is matrix.matrix
    assert matrix._get(1, 2) == -1.0


@_MATRICES
def test_np_array_copies_the_matrix(tmp_path, make):
    matrix = make(tmp_path)
    array = np.array(matrix)
    assert not np.shares_memory(array, matrix.condensed)
    array[0] = 5.0
    assert matrix.condensed[0] == 0.1


def test_np_array_copies_the_cross_matrix():
    matrix = _cross_matrix()
    array = np.array(matrix)
    assert not np.shares_memory(array, matrix.matrix)
    array[0, 0] = 5.0
    assert matrix.matrix[0, 0] == 0.0


@_MATRICES
def test_np_asarray_views_the_matrix_unless_a_copy_is_needed(tmp_path, make):
    matrix = make(tmp_path)
    assert np.shares_memory(np.asarray(matrix), matrix.condensed)
    converted = np.asarray(matrix, dtype=np.float32)
    assert converted.dtype == np.float32
    assert converted.tolist() == pytest.approx([0.1, 0.9, 0.8])
    if _numpy_2():
        assert np.shares_memory(np.asarray(matrix, copy=False), matrix.condensed)
        assert not np.shares_memory(np.asarray(matrix, copy=True), matrix.condensed)
        with pytest.raises(ValueError, match="copy"):
            np.asarray(matrix, dtype=np.float32, copy=False)


def test_np_asarray_views_the_cross_matrix_unless_a_copy_is_needed():
    matrix = _cross_matrix()
    assert np.shares_memory(np.asarray(matrix), matrix.matrix)
    assert np.asarray(matrix, dtype=np.float32).dtype == np.float32
    if _numpy_2():
        assert np.shares_memory(np.asarray(matrix, copy=False), matrix.matrix)
        assert not np.shares_memory(np.asarray(matrix, copy=True), matrix.matrix)
        with pytest.raises(ValueError, match="copy"):
            np.asarray(matrix, dtype=np.float32, copy=False)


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
