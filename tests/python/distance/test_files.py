"""Matrices saved by oecluster 5.30.0 load in vallis-chem, and saves keep its layout.

The files in ``tests/data/cluster`` were written by oecluster's own writers
(``scripts/generate_cluster_golden.py``), and ``golden.json`` records what
each must read back as.
"""

import errno
import json
import os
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


# ---- params JSON cannot hold, at to_file and from an oecluster file ----

def _cyclic_list():
    value = [1.0]
    value.append(value)
    return value


def _cyclic_dict():
    value = {"a": 1}
    value["self"] = value
    return value


_UNWRITABLE_PARAMS = [
    pytest.param(float("nan"), r"params\['when'\] is nan", id="nan"),
    pytest.param(float("inf"), r"params\['when'\] is inf", id="inf"),
    pytest.param(float("-inf"), r"params\['when'\] is -inf", id="-inf"),
    pytest.param(np.float64("nan"), r"params\['when'\] is nan", id="numpy-nan"),
    pytest.param(np.float32("inf"), r"params\['when'\] is inf", id="numpy-inf"),
    pytest.param(np.float64("-inf"), r"params\['when'\] is -inf",
                 id="numpy--inf"),
    pytest.param(np.longdouble("1.5"),
                 r"params\['when'\] is a numpy longdouble", id="longdouble"),
    pytest.param(np.longdouble("nan"),
                 r"params\['when'\] is a numpy longdouble",
                 id="longdouble-nan"),
    pytest.param(np.clongdouble(1.5 + 2j),
                 r"params\['when'\] is a numpy clongdouble", id="clongdouble"),
    pytest.param(_cyclic_list(),
                 r"params\['when'\]\[1\] is a list that holds itself",
                 id="cyclic-list"),
    pytest.param(_cyclic_dict(),
                 r"params\['when'\]\['self'\] is a dict that holds itself",
                 id="cyclic-dict"),
]


@pytest.mark.parametrize("name", ["matrix_5_30_0.npz", "matrix_5_30_0_cross.npz"])
@pytest.mark.parametrize(("value", "pattern"), _UNWRITABLE_PARAMS)
def test_to_file_refuses_params_json_cannot_hold_by_key(tmp_path, name, value,
                                                        pattern):
    matrix = distance.load(str(DATA / name))
    matrix.params["when"] = value
    path = tmp_path / "bad.npz"
    with pytest.raises(TypeError, match=pattern):
        matrix.to_file(str(path))
    assert list(tmp_path.iterdir()) == []


_STORED_NONFINITE = {"when": float("nan"), "range": [float("-inf"), float("inf")]}


def _with_nonfinite_params(tmp_path, name):
    """A copy of an oecluster file whose params hold NaN and infinities, as
    oecluster's ``json.dumps(self._params)`` writes them."""
    with np.load(str(DATA / name)) as data:
        members = {key: data[key] for key in data.files}
    members["params_json"] = np.array(json.dumps(_STORED_NONFINITE))
    assert "NaN" in str(members["params_json"])
    path = tmp_path / name
    np.savez_compressed(str(path), **members)
    return path


def _assert_nonfinite_params(params):
    assert np.isnan(params["when"])
    assert params["range"] == [float("-inf"), float("inf")]


@pytest.mark.parametrize("name", ["matrix_5_30_0.npz", "matrix_5_30_0_cross.npz"])
def test_params_with_nan_from_an_oecluster_file_load_and_are_refused_on_save(
        tmp_path, name):
    """The file still loads, keeping the values; saving it would write JSON
    that is not JSON, so to_file refuses and leaves the file it read."""
    path = _with_nonfinite_params(tmp_path, name)
    before = path.read_bytes()
    matrix = distance.load(str(path))
    _assert_nonfinite_params(matrix.params)
    for loader in (type(matrix).from_file, distance.load):
        _assert_nonfinite_params(loader(str(path)).params)
    with pytest.raises(TypeError, match=r"params\['when'\] is nan"):
        matrix.to_file(str(path))
    assert path.read_bytes() == before
    assert sorted(tmp_path.iterdir()) == [path]


def test_take_carries_params_with_nan_from_an_oecluster_file(tmp_path):
    matrix = distance.load(str(_with_nonfinite_params(tmp_path,
                                                      "matrix_5_30_0.npz")))
    subset = matrix.take([2, 0, 1])
    _assert_nonfinite_params(subset.params)
    with pytest.raises(TypeError, match=r"params\['when'\] is nan"):
        subset.to_file(str(tmp_path / "subset.npz"))


def test_take_refuses_a_value_placed_in_params_that_json_cannot_hold():
    matrix = distance.load(str(DATA / "matrix_5_30_0.npz"))
    matrix.params["when"] = object()
    with pytest.raises(TypeError, match="'when'"):
        matrix.take([0, 1])


# ---- a save replaces the file whole or not at all ----

def _failing_writer(error):
    """Stand in for np.savez_compressed: write part of an archive, then fail.

    Given a path, it truncates the file first, as numpy does, so a save that
    writes in place shows the damage."""
    partial = b"PK\x03\x04 partial archive"

    def write(file, **arrays):
        if hasattr(file, "write"):
            file.write(partial)
        else:
            with open(file, "wb") as handle:
                handle.write(partial)
        raise error
    return write


@pytest.mark.parametrize("name", ["matrix_5_30_0.npz", "matrix_5_30_0_cross.npz"])
@pytest.mark.parametrize("error", [OSError(28, "No space left on device"),
                                   KeyboardInterrupt()],
                         ids=["disk-full", "interrupted"])
def test_a_failed_save_leaves_the_existing_file(tmp_path, monkeypatch, name,
                                                error):
    path = tmp_path / name
    shutil.copyfile(DATA / name, path)
    before = path.read_bytes()
    matrix = distance.load(str(path))
    monkeypatch.setattr(np, "savez_compressed", _failing_writer(error))
    with pytest.raises(type(error)):
        matrix.to_file(str(path))
    assert path.read_bytes() == before
    assert sorted(tmp_path.iterdir()) == [path]


def test_a_failed_save_creates_no_file(tmp_path, monkeypatch):
    matrix = distance.load(str(DATA / "matrix_5_30_0.npz"))
    monkeypatch.setattr(np, "savez_compressed",
                        _failing_writer(OSError(5, "I/O error")))
    with pytest.raises(OSError, match="I/O error"):
        matrix.to_file(str(tmp_path / "new.npz"))
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("name", ["matrix_5_30_0.npz", "matrix_5_30_0_cross.npz"])
def test_a_save_replaces_the_file_and_keeps_its_name_and_mode(tmp_path, name):
    """np.savez_compressed appends .npz to a path without it; the replace
    lands on the same name, and keeps the permission bits it had."""
    source = distance.load(str(DATA / name))
    stale = tmp_path / "saved.npz"
    stale.write_bytes(b"not an archive")
    stale.chmod(0o640)
    source.to_file(str(tmp_path / "saved"))
    assert sorted(tmp_path.iterdir()) == [stale]
    # Windows keeps only the read-only bit.
    assert stale.stat().st_mode & 0o777 == (0o640 if os.name == "posix" else 0o666)
    with np.load(str(stale)) as ours, np.load(str(DATA / name)) as theirs:
        assert ours.files == theirs.files


@pytest.mark.skipif(getattr(os, "geteuid", lambda: -1)() == 0,
                    reason="root may write a read-only file, so numpy would too")
@pytest.mark.parametrize("name", ["matrix_5_30_0.npz", "matrix_5_30_0_cross.npz"])
@pytest.mark.parametrize("through_link", [False, True], ids=["file", "symlink"])
def test_a_save_refuses_a_read_only_file(tmp_path, name, through_link):
    """np.savez_compressed cannot open a read-only file to write it, so a
    save does not replace one either, though the directory would allow it."""
    protected = tmp_path / "ro.npz"
    protected.write_bytes(b"protected")
    protected.chmod(0o444)
    path = protected
    if through_link:
        path = tmp_path / "link.npz"
        path.symlink_to(protected)
    matrix = distance.load(str(DATA / name))
    try:
        with pytest.raises(PermissionError) as raised:
            matrix.to_file(str(path))
        assert raised.value.errno == errno.EACCES
        assert raised.value.filename == str(protected.resolve())
        assert protected.read_bytes() == b"protected"
        assert protected.stat().st_mode & 0o777 == 0o444
        assert sorted(tmp_path.iterdir()) == sorted({protected, path})
    finally:
        protected.chmod(0o644)


def test_a_save_through_a_symlink_replaces_its_target(tmp_path):
    """As np.savez_compressed writes through the link, the link stays."""
    target = tmp_path / "target.npz"
    target.write_bytes(b"not an archive")
    link = tmp_path / "link.npz"
    link.symlink_to(target)
    distance.load(str(DATA / "matrix_5_30_0.npz")).to_file(str(link))
    assert link.is_symlink()
    assert distance.load(str(target)).labels == _titles(20)


@pytest.mark.parametrize("name", ["matrix_5_30_0.npz", "matrix_5_30_0_cross.npz"])
@pytest.mark.parametrize("value", [0, 1, "no", None, []])
def test_a_capability_fact_that_is_not_a_boolean_loads_as_unknown(
        tmp_path, name, value):
    """It is no evidence either way, so 0 is not read as a similarity."""
    with np.load(DATA / name, allow_pickle=False) as archive:
        members = dict(archive)
    facts = json.loads(str(members["facts_json"]))
    keys = ("is_distance", "zero_self", "triangle")
    members["facts_json"] = np.array(
        json.dumps({**facts, **dict.fromkeys(keys, value)}))
    path = tmp_path / "edited.npz"
    np.savez_compressed(path, **members)
    loaded = distance.load(str(path)).facts
    assert loaded == {**facts, **dict.fromkeys(keys, "unknown")}
