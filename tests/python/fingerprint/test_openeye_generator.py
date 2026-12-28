"""Tests for the OpenEye fingerprint generator and ``Batch.take``."""

from __future__ import annotations

import gc
import sys
import threading
import time

import numpy as np
import pytest
from openeye import oechem, oegraphsim

from vallis.chem import fingerprint

SMILES = ("CC(=O)OC1=CC=CC=C1C(=O)O", "CCO", "c1ccccc1")
TITLES = ("aspirin", "ethanol", "benzene")
MAKERS = {
    "circular": oegraphsim.OEMakeCircularFP,
    "tree": oegraphsim.OEMakeTreeFP,
    "path": oegraphsim.OEMakePathFP,
    "maccs": oegraphsim.OEMakeMACCS166FP,
}


@pytest.fixture
def mols():
    """Return the molecules of SMILES, titled with TITLES."""
    molecules = []
    for smiles, title in zip(SMILES, TITLES, strict=True):
        mol = oechem.OEGraphMol()
        assert oechem.OESmilesToMol(mol, smiles)
        mol.SetTitle(title)
        molecules.append(mol)
    return molecules


@pytest.fixture
def batch(mols):
    """Return the default circular fingerprints of ``mols``."""
    return fingerprint.Batch.from_molecules(mols, fingerprint.OpenEyeGenerator())


def _openeye(mol, fp_type):
    made = oegraphsim.OEFingerPrint()
    assert MAKERS[fp_type](made, mol)
    return fingerprint.from_openeye(made)


# ============================================================================
# The generator
# ============================================================================


@pytest.mark.parametrize("fp_type", MAKERS)
def test_batch_matches_oegraphsim(mols, fp_type):
    generator = fingerprint.OpenEyeGenerator(fp_type)
    expected = fingerprint.Batch.from_fingerprints([_openeye(mol, fp_type) for mol in mols])

    batch = fingerprint.Batch.from_molecules(mols, generator)

    assert batch.spec == expected.spec
    np.testing.assert_array_equal(batch.words, expected.words)
    np.testing.assert_array_equal(batch.popcounts, expected.popcounts)
    assert batch.titles() == list(TITLES)
    single = generator.fingerprint(mols[0])
    assert single.spec == expected.spec
    np.testing.assert_array_equal(single.words, expected.words[0])


def test_sparse_batch_holds_the_same_bits(mols):
    generator = fingerprint.OpenEyeGenerator("tree")
    dense = fingerprint.Batch.from_molecules(mols, generator)
    sparse = fingerprint.SparseBatch.from_molecules(mols, generator)

    bits = np.unpackbits(
        np.ascontiguousarray(dense.words).view(np.uint8), axis=1, bitorder="little"
    )
    np.testing.assert_array_equal(sparse.indices, np.nonzero(bits)[1])
    np.testing.assert_array_equal(np.diff(sparse.row_offsets), dense.popcounts)


@pytest.mark.parametrize("spelling", ["circular", "Circular", "CIRCULAR"])
def test_type_is_case_insensitive_and_defaults_are_resolved(spelling):
    options = fingerprint.OpenEyeGenerator(spelling).options()
    defaults = oegraphsim.OEFPTypeParams(oegraphsim.OEGetFPType(oegraphsim.OEFPType_Circular))

    assert options.type == fingerprint.OpenEyeType_CIRCULAR
    assert options.num_bits == defaults.GetNumBits()
    assert options.min_distance == defaults.GetMinDistance()
    assert options.max_distance == defaults.GetMaxDistance()
    assert options.atom_type == oegraphsim.OEGetFPAtomType(defaults.GetAtomTypes())
    assert options.bond_type == oegraphsim.OEGetFPBondType(defaults.GetBondTypes())


def test_keyword_options_reach_the_generator():
    options = fingerprint.OpenEyeGenerator(
        "path",
        num_bits=np.int64(1024),
        min_distance=1,
        max_distance=3,
        atom_type="DefaultTreeAtom",
        bond_type="Order",
    ).options()

    assert options.type == fingerprint.OpenEyeType_PATH
    assert (options.num_bits, options.min_distance, options.max_distance) == (1024, 1, 3)
    assert options.atom_type == "AtmNum|Arom|Chiral|FCharge|HvyDeg|Hyb"
    assert options.bond_type == "Order"


@pytest.mark.parametrize(
    ("args", "options", "error", "message"),
    [
        (("lingo",), {}, ValueError, "Unknown OpenEye fingerprint type 'lingo'"),
        ((3,), {}, TypeError, "OpenEye type must be a string"),
        ((), {"num_bits": 0}, ValueError, "num_bits must be greater than zero"),
        ((), {"num_bits": -1}, ValueError, "num_bits must be greater than zero"),
        ((), {"num_bits": 2**31}, ValueError, "num_bits must be no greater than 2147483647"),
        ((), {"num_bits": 1024.0}, TypeError, "num_bits must be an integer"),
        ((), {"min_distance": -1}, ValueError, "min_distance must be non-negative"),
        ((), {"max_distance": -1}, ValueError, "max_distance must be non-negative"),
        ((), {"min_distance": 6}, ValueError, r"min_distance \(6\) is greater than max_distance"),
        ((), {"num_bits": 8}, ValueError, "num_bits=4096 instead of the requested 8"),
        ((), {"atom_type": "Bogus"}, ValueError, "atom_type 'Bogus' is not an OpenEye atom type"),
        ((), {"bond_type": "Bogus"}, ValueError, "bond_type 'Bogus' is not an OpenEye bond type"),
        ((), {"atom_type": 7}, TypeError, "atom_type must be a string"),
        (("maccs",), {"num_bits": 166}, ValueError, "num_bits does not apply to type='maccs'"),
        (("maccs",), {"min_distance": 0}, ValueError, "min_distance does not apply"),
        (("maccs",), {"max_distance": 2}, ValueError, "max_distance does not apply"),
        (("maccs",), {"atom_type": "AtmNum"}, ValueError, "atom_type does not apply"),
        (("maccs",), {"bond_type": "Order"}, ValueError, "bond_type does not apply"),
        (("maccs",), {"atom_type": ""}, ValueError, "atom_type does not apply to type='maccs'"),
        (("MACCS",), {"bond_type": ""}, ValueError, "bond_type does not apply to type='maccs'"),
    ],
)
def test_invalid_options_are_refused(args, options, error, message):
    with pytest.raises(error, match=message):
        fingerprint.OpenEyeGenerator(*args, **options)


def test_an_empty_molecule_is_refused(mols):
    generator = fingerprint.OpenEyeGenerator()
    empty = oechem.OEGraphMol()
    with pytest.raises(ValueError, match="which it does for an empty molecule"):
        generator.fingerprint(empty)
    # A batch build leaves the record out, as it does any other that fails.
    batch = fingerprint.Batch.from_molecules([mols[0], empty, mols[1]], generator)
    assert batch.record_indices() == [0, 2]


@pytest.mark.parametrize("unfolded", [False, True])
def test_a_count_batch_is_refused_before_a_molecule_is_read(mols, unfolded):
    generator = fingerprint.OpenEyeGenerator("maccs")
    source = iter(mols)
    with pytest.raises(TypeError, match=r"^MACCS166,ver=[\d.]+ has no .*count form$"):
        fingerprint.CountBatch.from_molecules(source, generator, unfolded=unfolded)
    with pytest.raises(TypeError, match="has no 64-bit unfolded count form"):
        fingerprint.CountBatch64.from_molecules(source, generator)
    assert len(list(source)) == len(mols)


def test_repr():
    assert repr(fingerprint.OpenEyeGenerator("Path", num_bits=1024)) == (
        "OpenEyeGenerator(type='path', num_bits=1024, min_distance=0, max_distance=5)"
    )
    assert repr(fingerprint.OpenEyeGenerator("maccs")) == "OpenEyeGenerator(type='maccs')"


def test_options_outlive_the_generator():
    options = fingerprint.OpenEyeGenerator("tree").options()
    gc.collect()
    assert options.type == fingerprint.OpenEyeType_TREE
    assert options.bond_type == "Order"


# ============================================================================
# Batch.take
# ============================================================================


def test_take_keeps_rows_with_their_identity(batch):
    taken = batch.take([2, 0, 2])

    assert taken.titles() == ["benzene", "aspirin", "benzene"]
    assert taken.record_indices() == [2, 0, 2]
    assert taken.spec == batch.spec
    np.testing.assert_array_equal(taken.words, batch.words[[2, 0, 2]])
    np.testing.assert_array_equal(taken.popcounts, batch.popcounts[[2, 0, 2]])
    assert batch.titles() == list(TITLES)


@pytest.mark.parametrize(
    "indices",
    [
        (1, 0),
        iter([1, 0]),
        range(1, -1, -1),
        np.array([1, 0]),
        np.array([1, 0], dtype=np.uint8),
        np.array([1, 0], dtype=np.uint64),
        [np.int32(1), 0],
        [True, False],
    ],
    ids=["tuple", "iterator", "range", "int64", "uint8", "uint64", "mixed", "bool"],
)
def test_take_accepts_any_iterable_of_integers(batch, indices):
    assert batch.take(indices).titles() == ["ethanol", "aspirin"]


@pytest.mark.parametrize("indices", [[], (), np.array([], dtype=np.int64)])
def test_take_of_no_rows_keeps_the_spec(batch, indices):
    empty = batch.take(indices)
    assert empty == fingerprint.Batch(batch.spec)
    assert empty.take(indices) == empty


@pytest.mark.parametrize(
    ("indices", "value"),
    [
        ([99], "99"),
        ([0, 3], "3"),
        ([0, -1], "-1"),
        (np.array([-1]), "-1"),
        ([2**64 - 1], str(2**64 - 1)),
        ([2**64], str(2**64)),
        ([-(2**70)], str(-(2**70))),
    ],
)
def test_take_refuses_an_index_out_of_range(batch, indices, value):
    with pytest.raises(IndexError, match=f"^Batch index {value} is out of range"):
        batch.take(indices)


def test_take_refuses_an_index_too_long_to_print(batch):
    with pytest.raises(IndexError, match="out of range"):
        batch.take([10**5000])


def test_take_from_an_empty_batch_refuses_every_index(batch):
    with pytest.raises(IndexError, match="Batch index 0 is out of range for 0 rows"):
        fingerprint.Batch(batch.spec).take([0])


@pytest.mark.parametrize(
    "indices",
    [["a"], [0.0], [None], "01", b"01", 1, None, np.array([1.0]), np.array([True, False, True])],
    ids=["str-item", "float", "none-item", "str", "bytes", "int", "none", "floats", "mask"],
)
def test_take_refuses_what_is_not_an_iterable_of_integers(batch, indices):
    with pytest.raises(TypeError):
        batch.take(indices)


def test_take_passes_on_an_exception_of_the_iterable(batch):
    def indices():
        yield 0
        raise KeyError("stop")

    with pytest.raises(KeyError, match="stop"):
        batch.take(indices())


def test_take_releases_the_gil(batch):
    indices = list(range(len(batch))) * 40_000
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
    # Longer than the test, so this thread gives up the GIL only where it is released.
    sys.setswitchinterval(1000)
    try:
        # The ticker may still wait with the old interval; let it start a new wait.
        time.sleep(0.05)
        before = ticks
        taken = batch.take(indices)
        during = ticks - before
    finally:
        sys.setswitchinterval(interval)
        running = False
        ticker.join()

    assert during > 0
    assert len(taken) == len(indices)
