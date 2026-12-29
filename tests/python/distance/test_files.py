"""Matrices saved by oecluster 5.30.0 load in vallis-chem, and saves keep its layout.

The files in ``tests/data/cluster`` were written by oecluster's own writers
(``scripts/generate_cluster_golden.py``), and ``golden.json`` records what
each must read back as.
"""

import json
import shutil
from pathlib import Path

import numpy as np
import pytest

from vallis.chem import distance

DATA = Path(__file__).resolve().parents[2] / "data" / "cluster"


def _golden(name):
    return json.loads((DATA / "golden.json").read_text(encoding="utf-8"))[
        "matrices"][name]


def _titles(count):
    """The titles of the first ``count`` molecules of molecules.smi, in order."""
    lines = (DATA / "molecules.smi").read_text(encoding="utf-8").splitlines()
    return [line.split(maxsplit=1)[1] for line in lines[:count]]


def test_loads_a_matrix_saved_by_oecluster():
    golden = _golden("matrix_5_30_0.npz")
    matrix = distance.load(str(DATA / "matrix_5_30_0.npz"))
    assert type(matrix) is distance.Matrix
    assert matrix.comparison_name == golden["comparison_name"]
    assert matrix.num_samples == golden["num_samples"]
    np.testing.assert_array_equal(matrix.condensed, golden["values"])
    assert matrix.labels == golden["labels"]
    assert matrix.params == golden["params"]
    assert matrix.facts == golden["facts"]


def test_the_saved_labels_are_the_molecule_titles():
    """The matrix covers the first 20 molecules of molecules.smi."""
    matrix = distance.load(str(DATA / "matrix_5_30_0.npz"))
    assert matrix.labels == _titles(20)


def test_pdist_reproduces_the_saved_matrix():
    """The same 20 molecules give the same distances and labels in vallis-chem."""
    from openeye import oechem

    mols = []
    for line in (DATA / "molecules.smi").read_text(encoding="utf-8").splitlines()[:20]:
        smiles, title = line.split(maxsplit=1)
        mol = oechem.OEGraphMol()
        assert oechem.OESmilesToMol(mol, smiles)
        mol.SetTitle(title)
        mols.append(mol)
    matrix = distance.pdist(mols, "fingerprint")
    saved = distance.load(str(DATA / "matrix_5_30_0.npz"))
    np.testing.assert_allclose(matrix.condensed, saved.condensed, rtol=0, atol=1e-12)
    assert matrix.labels == saved.labels
    assert matrix.params == saved.params
    assert matrix.facts == saved.facts


def test_loads_a_cross_matrix_saved_by_oecluster():
    golden = _golden("matrix_5_30_0_cross.npz")
    cross = distance.load(str(DATA / "matrix_5_30_0_cross.npz"))
    assert type(cross) is distance.CrossMatrix
    assert cross.comparison_name == golden["comparison_name"]
    np.testing.assert_array_equal(cross.matrix, golden["matrix"])
    assert cross.labels_a == golden["labels_a"]
    assert cross.labels_b == golden["labels_b"]
    assert cross.params == golden["params"]
    assert cross.facts == golden["facts"]


def test_opens_an_mmap_file_written_by_oecluster(tmp_path):
    """A copy, since MMapStorage maps the file read-write."""
    golden = _golden("matrix_5_30_0.mmap")
    path = tmp_path / "matrix.mmap"
    shutil.copyfile(DATA / "matrix_5_30_0.mmap", path)
    storage = distance.MMapStorage(str(path), golden["num_samples"])
    matrix = distance.Matrix(storage, "fingerprint")
    expected = distance.load(str(DATA / "matrix_5_30_0.npz")).condensed
    np.testing.assert_array_equal(matrix.condensed, expected)
    np.testing.assert_array_equal(matrix.condensed, golden["values"])
    assert (DATA / "matrix_5_30_0.mmap").read_bytes() == path.read_bytes()


@pytest.mark.parametrize("name", ["matrix_5_30_0.npz", "matrix_5_30_0_cross.npz"])
def test_same_keys_as_oecluster(tmp_path, name):
    saved = tmp_path / name
    distance.load(str(DATA / name)).to_file(str(saved))
    with np.load(str(saved)) as ours, np.load(str(DATA / name)) as theirs:
        assert ours.files == theirs.files
        for key in theirs.files:
            assert ours[key].dtype == theirs[key].dtype, key
            np.testing.assert_array_equal(ours[key], theirs[key], err_msg=key)


def test_to_file_writes_labels_and_params_as_last_set(tmp_path):
    """The cached labels list and params dict are what a save writes, so a
    change made to them in place is saved, not lost."""
    matrix = distance.load(str(DATA / "matrix_5_30_0.npz"))
    matrix.labels[0] = "renamed"
    matrix.params["note"] = ("kept", 1)
    path = tmp_path / "edited.npz"
    matrix.to_file(str(path))
    loaded = distance.load(str(path))
    assert loaded.labels[0] == "renamed"
    assert loaded.labels[1:] == _titles(20)[1:]
    assert loaded.params["note"] == ["kept", 1]


def test_to_file_refuses_a_param_json_cannot_hold(tmp_path):
    matrix = distance.load(str(DATA / "matrix_5_30_0.npz"))
    matrix.params["when"] = object()
    path = tmp_path / "bad.npz"
    with pytest.raises(TypeError, match="'when'"):
        matrix.to_file(str(path))
    assert not path.exists()


def test_cross_to_file_writes_labels_and_params_as_last_set(tmp_path):
    cross = distance.load(str(DATA / "matrix_5_30_0_cross.npz"))
    cross.labels_b[-1] = "renamed"
    cross.params["note"] = "kept"
    path = tmp_path / "edited.npz"
    cross.to_file(str(path))
    loaded = distance.load(str(path))
    assert loaded.labels_b[-1] == "renamed"
    assert loaded.params["note"] == "kept"
