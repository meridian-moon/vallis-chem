"""Symmetry mates: the chains of the crystal around a molecule."""

import math
from pathlib import Path

import numpy as np
import pytest

oechem = pytest.importorskip("openeye.oechem")

from vallis.chem import io  # noqa: E402

DATA = Path(__file__).parents[2] / "data"
DISTANCE = 5.0
# A copy whose every atom lies this close to its source is left out.
ON_ITSELF = 0.2


def _read(path):
    """The first molecule of a file."""
    return next(iter(io.read(str(path))))


def _crystal_files():
    """Every committed structure whose cell gemmi reads as a crystal."""
    gemmi = pytest.importorskip("gemmi")
    paths = sorted(
        p
        for p in DATA.rglob("*")
        if p.is_file() and p.name.endswith((".pdb", ".pdb.gz", ".cif", ".cif.gz"))
    )
    out = []
    for path in paths:
        structure = gemmi.read_structure(str(path))
        cell = structure.cell
        if cell.a == 1.0 and cell.b == 1.0 and cell.c == 1.0:
            continue
        if not structure.spacegroup_hm or structure.find_spacegroup() is None:
            continue
        out.append(path)
    return out


CRYSTALS = _crystal_files()


def _chains(mol):
    """Chain -> coordinates of its atoms, in the order of the molecule."""
    out = {}
    for atom in mol.GetAtoms():
        residue = oechem.OEAtomGetResidue(atom)
        chain = residue.GetExtChainID().strip() or residue.GetChainID().strip()
        out.setdefault(chain, []).append(mol.GetCoords(atom))
    return {chain: np.array(xyz, dtype=float) for chain, xyz in out.items()}


def _gemmi_mates(path, mol):
    """(source chain, coordinates of the copy's first atom) of every symmetry mate, by brute
    force over gemmi's operations of the cell and the translations -2..2 around each image.
    """
    gemmi = pytest.importorskip("gemmi")
    structure = gemmi.read_structure(str(path))
    cell = structure.cell
    group = gemmi.find_spacegroup_by_name(structure.spacegroup_hm, cell.alpha, cell.gamma)
    frac = np.array(cell.frac.mat.tolist())
    frac_vec = np.array(cell.frac.vec.tolist())
    orth = np.linalg.inv(frac)
    chains = _chains(mol)
    everything = np.concatenate(list(chains.values()))
    low = everything.min(axis=0) - DISTANCE
    high = everything.max(axis=0) + DISTANCE
    fractional = {chain: xyz @ frac.T + frac_vec for chain, xyz in chains.items()}
    centre = (everything @ frac.T + frac_vec).mean(axis=0)
    out = []
    for op in group.operations():
        rot = np.array(op.rot, dtype=float) / gemmi.Op.DEN
        tran = np.array(op.tran, dtype=float) / gemmi.Op.DEN
        is_identity = np.array_equal(rot, np.eye(3)) and not tran.any()
        # The translation that brings the image of the molecule's centre back to it, so that
        # -2..2 around it is wide enough wherever the molecule lies.
        base = np.round(centre - (rot @ centre + tran))
        for shift in np.ndindex(5, 5, 5):
            translation = base + np.array(shift) - 2
            if is_identity and not translation.any():
                continue
            for chain, f in fractional.items():
                image = (f @ rot.T + tran + translation - frac_vec) @ orth.T
                if (image.max(axis=0) < low).any() or (image.min(axis=0) > high).any():
                    continue
                if np.all(np.linalg.norm(image - chains[chain], axis=1) <= ON_ITSELF):
                    continue
                if _any_within(image, everything):
                    out.append((chain, image[0]))
    return out


def _any_within(points, others):
    """Whether a point lies within DISTANCE of one of others, by brute force over the points
    of each that lie in the box of the other widened by DISTANCE."""
    near = others[
        np.all(others >= points.min(axis=0) - DISTANCE, axis=1)
        & np.all(others <= points.max(axis=0) + DISTANCE, axis=1)
    ]
    if not len(near):
        return False
    points = points[
        np.all(points >= near.min(axis=0) - DISTANCE, axis=1)
        & np.all(points <= near.max(axis=0) + DISTANCE, axis=1)
    ]
    for start in range(0, len(points), 256):
        block = points[start : start + 256]
        d2 = ((block[:, None, :] - near[None, :, :]) ** 2).sum(axis=2)
        if (d2 <= DISTANCE * DISTANCE).any():
            return True
    return False


def _first_atoms(expansion):
    """(source chain, coordinates of its first atom) of every copy but those of x,y,z."""
    chains = _chains(expansion.molecule)
    return [
        (copy.source, chains[copy.chain][0])
        for copy in expansion.copies
        if copy.operation != "x,y,z"
    ]


@pytest.mark.parametrize("path", CRYSTALS, ids=lambda p: str(p.relative_to(DATA)))
def test_matches_gemmi(path):
    mol = _read(path)
    ours = _first_atoms(io.symmetry_mates(mol, DISTANCE))
    theirs = _gemmi_mates(path, mol)
    assert len(ours) == len(theirs), (len(ours), len(theirs))
    unmatched = list(theirs)
    for chain, xyz in ours:
        match = next(
            (
                i
                for i, (their_chain, their_xyz) in enumerate(unmatched)
                if their_chain == chain and np.allclose(xyz, their_xyz, atol=0.01)
            ),
            None,
        )
        assert match is not None, (chain, xyz)
        unmatched.pop(match)
    assert not unmatched


def test_crystals_found():
    names = {p.relative_to(DATA).as_posix() for p in CRYSTALS}
    expected = {"4INS.pdb", "mmcif/4INS.cif", "1CBN.pdb", "mmcif/1aho.pdb.gz", "1IEP.pdb"}
    # The fixtures are found in every directory under tests/data, as 8G66 of the Maestro tests.
    assert expected | {"maestro/8G66.pdb"} <= names
    assert "mmcif/1l2y.pdb.gz" not in names


@pytest.mark.parametrize("name", ["4INS.pdb", "mmcif/4INS.cif"])
def test_unchanged_asymmetric_unit(name):
    mol = _read(DATA / name)
    expansion = io.symmetry_mates(mol, DISTANCE)
    assert isinstance(expansion, io.Expansion)
    assert expansion.copies[0].operation == "x,y,z"
    before = [mol.GetCoords(atom) for atom in mol.GetAtoms()]
    after = [expansion.molecule.GetCoords(atom) for atom in expansion.molecule.GetAtoms()]
    assert len(after) > len(before)
    assert after[: len(before)] == before
    identity = [copy for copy in expansion.copies if copy.operation == "x,y,z"]
    assert [copy.chain for copy in identity] == ["A", "B", "C", "D"]
    assert expansion.copies[: len(identity)] == identity
    for copy in expansion.copies[len(identity) :]:
        assert "-" in copy.chain
        rotation = np.array(copy.transform.rotation)
        assert np.allclose(rotation @ rotation.T, np.eye(3), atol=1e-6)


def test_short_names():
    mol = _read(DATA / "4INS.pdb")
    expansion = io.symmetry_mates(mol, DISTANCE, names="short")
    assert all(len(copy.chain) == 1 for copy in expansion.copies)
    assert len({copy.chain for copy in expansion.copies}) == len(expansion.copies)


@pytest.mark.parametrize("distance", [0.0, -1.0, math.nan, math.inf])
def test_refuses_distance(distance):
    mol = _read(DATA / "4INS.pdb")
    with pytest.raises(ValueError, match="symmetry_mates"):
        io.symmetry_mates(mol, distance)


def test_refuses_without_crystal():
    mol = _read(DATA / "mmcif" / "1l2y.pdb.gz")
    with pytest.raises(ValueError, match="symmetry_mates"):
        io.symmetry_mates(mol, DISTANCE)
    with pytest.raises(ValueError, match="names"):
        io.symmetry_mates(_read(DATA / "4INS.pdb"), DISTANCE, names="long")


def _tiny_cell(length):
    """Two argon atoms 1.7 angstroms apart in a cubic P 1 cell of ``length`` angstroms."""
    a = f"{length:9.3f}"
    text = f"CRYST1{a}{a}{a}  90.00  90.00  90.00 P 1           1\n"
    for i in range(2):
        x, y, z = (f"{1.0 + i + k:8.3f}" for k in range(3))
        text += f"HETATM{i + 1:5d} AR    AR A{i + 1:4d}    {x}{y}{z}  1.00 20.00          AR\n"
    mol = oechem.OEGraphMol()
    ifs = oechem.oemolistream()
    ifs.SetFormat(oechem.OEFormat_PDB)
    assert ifs.openstring(text + "END\n")
    assert oechem.OEReadMolecule(ifs, mol)
    return mol


@pytest.mark.parametrize(("length", "limit"), [(0.1, "100000 operations"), (0.15, "10000 copies")])
def test_refuses_beyond_the_limit(length, limit):
    # 0.1 angstroms at 2 angstroms: some 227000 operations and translations; 0.15
    # angstroms: 69000, but more than 10000 copies of the chain.
    with pytest.raises(ValueError, match="symmetry_mates") as caught:
        io.symmetry_mates(_tiny_cell(length), 2.0)
    message = str(caught.value)
    assert limit in message
    assert f"{length} {length} {length}" in message
    assert "distance 2" in message


def test_within_the_limit():
    # A cell of 10 angstroms at 50 angstroms: some 600 copies.
    expansion = io.symmetry_mates(_tiny_cell(10.0), 50.0)
    assert len(expansion.copies) > 500
