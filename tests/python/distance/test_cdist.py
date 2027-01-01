import re

import numpy as np
import pytest


def test_cross_distance_matrix_basics():
    """CrossMatrix wraps a rectangular array with metadata."""
    from vallis.chem.distance import CrossMatrix, Matrix

    mat = np.array([[0.1, 0.2, 0.3], [0.4, 0.5, 0.6]], dtype=np.float64)
    cdm = CrossMatrix(mat, "fingerprint", ["a0", "a1"], ["b0", "b1", "b2"], {})

    assert isinstance(cdm, (Matrix, CrossMatrix))
    assert cdm.shape == (2, 3)
    assert cdm.labels_a == ["a0", "a1"]
    assert cdm.labels_b == ["b0", "b1", "b2"]
    assert cdm.comparison_name == "fingerprint"
    assert len(cdm) == 2
    np.testing.assert_array_equal(np.asarray(cdm), mat)
    assert repr(cdm) == "CrossMatrix(comparison='fingerprint', shape=(2, 3))"


def test_cross_distance_matrix_roundtrip(tmp_path):
    """CrossMatrix serializes and reloads via .npz."""
    from vallis.chem.distance import CrossMatrix

    mat = np.array([[0.1, 0.2], [0.3, 0.4], [0.5, 0.6]], dtype=np.float64)
    cdm = CrossMatrix(mat, "rocs", ["a", "b", "c"], ["x", "y"], {"k": 1})
    path = tmp_path / "cross.npz"
    cdm.to_file(str(path))

    loaded = CrossMatrix.from_file(str(path))
    np.testing.assert_array_equal(loaded.matrix, mat)
    assert loaded.shape == (3, 2)
    assert loaded.labels_a == ["a", "b", "c"]
    assert loaded.labels_b == ["x", "y"]
    assert loaded.comparison_name == "rocs"
    assert loaded.params == {"k": 1}


def test_cross_from_file_rejects_symmetric(tmp_path):
    """CrossMatrix.from_file rejects a symmetric (no matrix_kind) file."""
    from vallis.chem.distance import CrossMatrix, DenseStorage, Matrix

    storage = DenseStorage(3)
    storage.set(0, 1, 0.5)
    storage.set(0, 2, 0.25)
    storage.set(1, 2, 0.75)
    sdm = Matrix(storage, "test", ["a", "b", "c"], {})
    path = tmp_path / "sym.npz"
    sdm.to_file(str(path))

    with pytest.raises(ValueError, match="symmetric"):
        CrossMatrix.from_file(str(path))


def test_cross_from_file_rejects_malformed(tmp_path):
    """A cross file with a wrong-shape matrix raises a descriptive ValueError."""
    from vallis.chem.distance import CrossMatrix

    path = tmp_path / "bad.npz"
    # matrix_kind says cross, but matrix shape disagrees with n_a/n_b.
    np.savez_compressed(
        path,
        matrix_kind=np.array("cross"),
        matrix=np.zeros((2, 2), dtype=np.float64),
        n_a=np.array(2),
        n_b=np.array(3),
        labels_a=np.array(["a", "b"]),
        labels_b=np.array(["x", "y", "z"]),
        comparison_name=np.array("fingerprint"),
        params_json=np.array("{}"),
    )
    with pytest.raises(ValueError, match="Malformed cross matrix"):
        CrossMatrix.from_file(str(path))


def test_cdist_fingerprint_matches_scipy():
    """cdist cross-distances match a scipy reference for fingerprints."""
    from openeye import oechem

    from vallis.chem import distance
    from vallis.chem.distance import CrossMatrix

    smiles_a = ["c1ccccc1", "CCCCCCCC"]
    smiles_b = ["c1ccc(O)cc1", "c1ccncc1", "CCO"]

    def build(smis):
        mols = []
        for smi in smis:
            mol = oechem.OEGraphMol()
            oechem.OESmilesToMol(mol, smi)
            mols.append(mol)
        return mols

    mols_a = build(smiles_a)
    mols_b = build(smiles_b)

    result = distance.cdist(mols_a, mols_b, "fingerprint")
    assert isinstance(result, CrossMatrix)
    assert result.shape == (2, 3)
    assert result.labels_a == ["mol_0", "mol_1"]
    assert result.labels_b == ["mol_0", "mol_1", "mol_2"]

    # Reference: full symmetric pdist over the concatenated set, then slice the
    # rectangular A-vs-B block out of the squareform.
    all_mols = mols_a + mols_b
    full = distance.pdist(all_mols, "fingerprint").squareform()
    expected = full[:2, 2:]
    np.testing.assert_allclose(result.matrix, expected, atol=1e-9)


def test_cdist_orientation_is_a_rows_b_cols():
    """Entry [i, j] pairs items_a[i] with items_b[j]."""
    from openeye import oechem

    from vallis.chem import distance

    def build(smis):
        mols = []
        for smi in smis:
            mol = oechem.OEGraphMol()
            oechem.OESmilesToMol(mol, smi)
            mols.append(mol)
        return mols

    a = build(["c1ccccc1", "CCCCCCCC", "CCO"])
    b = build(["c1ccccc1"])  # identical to a[0]
    result = distance.cdist(a, b, "fingerprint")
    assert result.shape == (3, 1)
    # a[0] vs b[0] are the same molecule -> distance ~0; others larger.
    assert result.matrix[0, 0] == pytest.approx(0.0, abs=1e-9)
    assert result.matrix[1, 0] > result.matrix[0, 0]


def test_cdist_empty_input_raises():
    """Empty set A or B raises ValueError before any C++ call."""
    from vallis.chem import distance
    with pytest.raises(ValueError, match="empty"):
        distance.cdist([], [1], "fingerprint")
    with pytest.raises(ValueError, match="empty"):
        distance.cdist([1], [], "fingerprint")


def test_cdist_similarity_with_cutoff_raises():
    """cutoff > 0 with similarity=True is rejected."""
    from vallis.chem import distance
    with pytest.raises(ValueError, match="cutoff"):
        distance.cdist([1], [1], "fingerprint", similarity=True, cutoff=0.5)


def test_cdist_rejects_prebuilt_comparison_object():
    """A non-string comparison is rejected by cdist."""
    from openeye import oechem

    from vallis.chem import distance
    from vallis.chem.distance import FingerprintComparison

    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "c1ccccc1")
    comp = FingerprintComparison([mol])
    with pytest.raises(TypeError, match="comparison"):
        distance.cdist([mol], [mol], comp)


def test_load_distance_matrix_dispatches(tmp_path):
    """load returns the correct subclass by file kind."""
    from vallis.chem import distance
    from vallis.chem.distance import CrossMatrix, DenseStorage, Matrix

    storage = DenseStorage(3)
    storage.set(0, 1, 0.5)
    storage.set(0, 2, 0.25)
    storage.set(1, 2, 0.75)
    sym = Matrix(storage, "test", ["a", "b", "c"], {})
    sym_path = tmp_path / "sym.npz"
    sym.to_file(str(sym_path))

    mat = np.array([[0.1, 0.2], [0.3, 0.4]], dtype=np.float64)
    cross = CrossMatrix(mat, "rocs", ["a", "b"], ["x", "y"], {})
    cross_path = tmp_path / "cross.npz"
    cross.to_file(str(cross_path))

    loaded_sym = distance.load(str(sym_path))
    loaded_cross = distance.load(str(cross_path))

    assert isinstance(loaded_sym, Matrix)
    assert isinstance(loaded_cross, CrossMatrix)
    assert loaded_sym.num_samples == 3
    assert loaded_cross.shape == (2, 2)


def test_cdist_rocs_end_to_end():
    """The rectangular rocs route through the same molecule typemap."""
    pytest.importorskip("openeye.oeomega")
    from openeye import oechem, oeomega

    from vallis.chem import distance

    omega = oeomega.OEOmega()
    omega.SetMaxConfs(1)
    omega.SetStrictStereo(False)

    def conformer(smiles, title):
        mol = oechem.OEMol()
        oechem.OESmilesToMol(mol, smiles)
        assert omega(mol)
        mol.SetTitle(title)
        return mol

    a = [conformer("c1ccccc1", "benzene")]
    b = [conformer("c1ccc(O)cc1", "phenol"), conformer("CCCCCCCC", "octane")]

    cross = distance.cdist(a, b, "rocs", score_type="shape")
    assert cross.comparison_name == "rocs"
    assert cross.shape == (1, 2)
    assert cross.labels_a == ["benzene"]
    assert cross.labels_b == ["phenol", "octane"]

    values = np.asarray(cross)
    assert np.all(np.isfinite(values))
    # Same ordering as the pdist test, reached through the rectangular path.
    assert values[0][0] < 0.1
    assert values[0][1] > 0.4


def _flexible_multiconformer():
    """A molecule whose conformers differ enough to be told apart by shape.

    The same construction as the fixture of the same name in
    ``test_native_bindings.py``, and it self-checks for the same reason: the
    test below tells a preserved ensemble from a collapsed one by the score
    alone, so an ensemble that Omega happened to generate tightly would make it
    agree for the wrong reason rather than fail.

    The check is on the one conformer the test actually reaches, the one
    ``_non_active_reference`` picks, measured against the active conformer that
    survives the collapse. Checking the widest gap in the ensemble instead
    would let a conformer the test never touches satisfy the guard.
    """
    pytest.importorskip("openeye.oeomega")
    from openeye import oechem, oeomega

    from vallis.chem import distance

    omega = oeomega.OEOmega()
    omega.SetMaxConfs(3)
    omega.SetStrictStereo(False)
    multi = oechem.OEMol()
    oechem.OESmilesToMol(multi, "c1ccccc1CCCCc1ccccc1")
    assert omega(multi)
    assert multi.NumConfs() > 1

    active = oechem.OEMol(multi.GetConf(oechem.OEHasConfIdx(multi.GetActive().GetIdx())))
    gap = distance.cdist([_non_active_reference(multi)], [active], "rocs",
                          score_type="shape").matrix[0][0]
    assert gap > 0.1, (
        "the conformer the test using this fixture reaches is too similar to "
        "the active one to distinguish a dropped ensemble from a kept one: "
        f"gap={gap}")
    return multi


def _non_active_reference(multi):
    """An ``OEMol`` of a conformer that is *not* the active one.

    The active conformer is the only pose an ``OEMolBase`` view keeps, so a
    reference drawn from any other one is reachable through the ensemble and
    unreachable through the collapsed copy. That asymmetry is what makes the
    conformer loss visible as a number.
    """
    from openeye import oechem

    active_idx = multi.GetActive().GetIdx()
    others = [conf.GetIdx() for conf in multi.GetConfs() if conf.GetIdx() != active_idx]
    assert others, "fixture produced no conformer other than the active one"
    return oechem.OEMol(multi.GetConf(oechem.OEHasConfIdx(others[-1])))


def test_cdist_rocs_reads_set_b_by_its_own_type_whatever_set_a_holds():
    """cdist builds one comparison over ``items_a + items_b``, and that list's
    first element used to decide how set B was read.

    An ``OEGraphMol`` in set A put the concatenation on a constructor that
    scored set B's ``OEMol`` on its active conformer, and an ``OEMol`` in set A
    put it on one that refused set B's ``OEGraphMol``. The conversion now copies
    each element by its own type, so set B keeps its ensemble whatever set A
    holds, and the reverse arrangement is accepted.

    Asserted as a property rather than as literals. Pinning the numbers would
    let the property break while the figures were updated to match, which is
    the whole failure mode: every call returns a plausible score.
    """
    pytest.importorskip("openeye.oeomega")
    from openeye import oechem

    from vallis.chem import distance

    multi = _flexible_multiconformer()
    reference = _non_active_reference(multi)
    graph_reference = oechem.OEGraphMol(reference)

    def shape(items_a, items_b):
        return distance.cdist(items_a, items_b, "rocs",
                               score_type="shape").matrix[0][0]

    through_graph = shape([graph_reference], [multi])
    through_oemol = shape([reference], [multi])
    assert through_graph == pytest.approx(through_oemol, abs=1e-6)

    # The ensemble is what makes them agree: collapsing set B to its active
    # conformer deliberately gives a different, worse number.
    collapsed = shape([reference], [oechem.OEMol(oechem.OEGraphMol(multi))])
    assert through_oemol < collapsed - 0.1

    # The reverse arrangement used to be refused. ``multi`` is now the
    # reference, and both forms of the fit agree.
    assert shape([multi], [graph_reference]) == pytest.approx(
        shape([multi], [reference]), abs=1e-6)


def test_cdist_mcs_accepts_mixed_sets_in_either_order():
    """The same cross-set case on ``mcs``, which needs no license.

    MCS never reads coordinates, so the order never changed a score; what
    it changed was whether the call was accepted at all. Kept here so the
    cross-set acceptance stays covered on a machine with no Omega license.
    """
    from openeye import oechem

    from vallis.chem import distance

    benzene = oechem.OEGraphMol()
    oechem.OESmilesToMol(benzene, "c1ccccc1")
    toluene = oechem.OEMol()
    oechem.OESmilesToMol(toluene, "Cc1ccccc1")

    # Benzene's six bonds all match toluene's seven, so the distance is
    # 1 - 6/7 whichever set holds which.
    forward = distance.cdist([benzene], [toluene], "mcs").matrix[0][0]
    reverse = distance.cdist([toluene], [benzene], "mcs").matrix[0][0]
    assert forward == pytest.approx(1.0 / 7.0, abs=1e-6)
    assert reverse == pytest.approx(1.0 / 7.0, abs=1e-6)


def _two_mols():
    from openeye import oechem

    mols = []
    for smi in ("c1ccccc1", "Cc1ccccc1"):
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, smi)
        mols.append(mol)
    return mols


def test_cdist_refuses_a_negative_num_threads():
    """A negative count is a ValueError, as in butina, not the binding's
    OverflowError from a size_t field."""
    from vallis.chem import distance
    mols = _two_mols()
    with pytest.raises(ValueError, match="num_threads must be non-negative"):
        distance.cdist(mols, mols, "fingerprint", num_threads=-1)


@pytest.mark.parametrize("value", [2.5, "8", None], ids=["float", "str", "none"])
def test_cdist_refuses_a_non_integer_num_threads(value):
    """A float, a string or None is refused rather than truncated."""
    from vallis.chem import distance
    mols = _two_mols()
    with pytest.raises(TypeError):
        distance.cdist(mols, mols, "fingerprint", num_threads=value)


def test_cdist_accepts_a_numpy_integer_num_threads():
    from vallis.chem import distance
    mols = _two_mols()
    expected = distance.cdist(mols, mols, "fingerprint", num_threads=2)
    got = distance.cdist(mols, mols, "fingerprint", num_threads=np.int64(2))  # pyright: ignore[reportArgumentType]
    np.testing.assert_array_equal(got.matrix, expected.matrix)


def test_cdist_names_the_set_of_an_empty_molecule_for_openeye_fingerprints():
    """The comparison is built over ``a + b``, so its own message counts
    across both sets; the caller needs the set and the position in it."""
    from openeye import oechem

    from vallis.chem import distance

    def mol(smiles):
        out = oechem.OEGraphMol()
        oechem.OESmilesToMol(out, smiles)
        return out

    a = [mol("CCO"), mol("CCN"), mol("CCC")]
    with pytest.raises(RuntimeError, match=r"molecule 0 of the second set") as second:
        distance.cdist(a, [oechem.OEGraphMol()], "fingerprint", fp_type="circular")
    assert "molecule 3" not in str(second.value)

    with pytest.raises(RuntimeError, match=r"molecule 1 of the first set") as first:
        distance.cdist([a[0], oechem.OEGraphMol()], [a[1]], "fingerprint",
                        fp_type="path")
    assert "OpenEye 'path' fingerprint" in str(first.value)


# ---- vallis-chem additions ----

def _mols():
    from openeye import oechem
    mols = []
    for index, smi in enumerate(["CCO", "CCCN", "c1ccccc1O",
                                 "CC(=O)Oc1ccccc1C(=O)O", "C[C@H](N)C(=O)O"]):
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, smi)
        mol.SetTitle(f"m{index}")
        mols.append(mol)
    return mols


def test_cdist_takes_a_class():
    from vallis.chem import distance
    mols = _mols()
    by_name = distance.cdist(mols[:2], mols[2:], "fingerprint", radius=3)
    by_class = distance.cdist(mols[:2], mols[2:], distance.FingerprintComparison,
                              radius=3)
    assert np.array_equal(by_name.matrix, by_class.matrix)
    assert by_name.labels_b == by_class.labels_b
    assert by_class.comparison_name == "fingerprint"
    assert by_class.params == {"comparison_type": "fingerprint",
                               "similarity": False}


def test_cdist_calls_a_class_with_every_item_and_the_options():
    from vallis.chem import distance
    seen = {}

    class Recording(distance.FingerprintComparison):
        def __init__(self, items, **kwargs):
            seen["count"] = len(items)
            seen["kwargs"] = kwargs
            super().__init__(items, **kwargs)

    mols = _mols()
    distance.cdist(mols[:2], mols[2:], Recording, similarity=True, radius=3)
    assert seen == {"count": 5, "kwargs": {"similarity": True, "radius": 3}}


def test_cdist_refuses_an_object():
    from vallis.chem import distance
    mols = _mols()
    built = distance.FingerprintComparison(mols)
    with pytest.raises(TypeError, match=r"Comparison class \(e\.g\. "
                                        r"distance\.FingerprintComparison\)"):
        distance.cdist(mols[:2], mols[2:], built)
    with pytest.raises(TypeError, match="Comparison class"):
        distance.cdist(mols[:2], mols[2:], dict)


@pytest.mark.parametrize(("name", "advice"), [
    ("superpose",
     "pass SuperposeComparison(items, ...) to pdist as the comparison, the class "
     "to cdist, or SuperposeComparison(items, ...) to a function of "
     "vallis.chem.cluster in place of the items"),
    ("sitehopper",
     "pass SuperposeComparison(items, method='sitehopper') to pdist as the "
     "comparison, the class and method='sitehopper' to cdist, or "
     "SuperposeComparison(items, method='sitehopper') to a function of "
     "vallis.chem.cluster in place of the items"),
])
def test_cdist_sends_a_protein_comparison_to_vallis_bio(name, advice):
    from vallis.chem import distance
    mols = _mols()
    message = re.escape(f"comparison '{name}' is in vallis-bio, as "
                        f"vallis.bio.compare.SuperposeComparison: {advice}")
    with pytest.raises(ValueError, match=message):
        distance.cdist(mols[:2], mols[2:], name)
    with pytest.raises(ValueError, match=message):
        distance.pdist(mols, name)


def test_cross_view_outlives_the_matrix():
    import gc

    from vallis.chem import distance
    mols = _mols()
    expected = distance.cdist(mols[:2], mols[2:], "fingerprint").matrix.copy()
    view = distance.cdist(mols[:2], mols[2:], "fingerprint").matrix
    gc.collect()
    for _ in range(3):
        ballast = [np.random.rand(4096) for _ in range(200)]
        del ballast
        gc.collect()
    np.testing.assert_array_equal(view, expected)


def test_cdist_refuses_a_null_output_address():
    """The native entry point writes through a raw address; zero is refused
    before any pair is scored rather than written through."""
    from vallis.chem import _distance as native
    from vallis.chem import distance
    mols = _mols()
    comparison = distance.FingerprintComparison(mols)
    with pytest.raises(ValueError, match="null"):
        native._cdist_into_address(comparison, 2, 0, native.CDistOptions())
