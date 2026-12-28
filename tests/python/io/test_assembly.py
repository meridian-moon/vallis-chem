"""Listing and expanding the biological assemblies of a molecule."""

from pathlib import Path

import numpy as np
import pytest

oechem = pytest.importorskip("openeye.oechem")

from vallis.chem import geometry, io  # noqa: E402

DATA = Path(__file__).parents[2] / "data"
INSULIN = ["4INS.pdb", "mmcif/4INS.cif"]
KEPT_ALTERNATES = ("", "A", "1")


def _read(path):
    """The first molecule of a file."""
    return next(iter(io.read(str(path))))


@pytest.fixture(params=INSULIN)
def insulin(request):
    """Insulin with its header, as a PDB file and as an mmCIF file."""
    return _read(DATA / request.param)


def _chains(mol):
    return {oechem.OEAtomGetResidue(atom).GetExtChainID() for atom in mol.GetAtoms()}


def _atoms(mol):
    """(chain, residue number, atom name) -> (coordinates, occupancy)."""
    out = {}
    for atom in mol.GetAtoms():
        residue = oechem.OEAtomGetResidue(atom)
        key = (residue.GetExtChainID(), residue.GetResidueNumber(), atom.GetName().strip())
        assert key not in out, key
        out[key] = (np.array(mol.GetCoords(atom)), residue.GetOccupancy())
    return out


def _wwpdb_atoms(path):
    gemmi = pytest.importorskip("gemmi")
    structure = gemmi.read_structure(str(path))
    out = {}
    for chain in structure[0]:
        for residue in chain:
            for atom in residue:
                if atom.altloc.strip("\0") not in KEPT_ALTERNATES:
                    continue
                key = (chain.name, residue.seqid.num, atom.name)
                out[key] = (np.array(atom.pos.tolist()), atom.occ)
    return out


@pytest.mark.parametrize("assembly", ["3", "5"])
def test_matches_wwpdb(insulin, assembly):
    expansion = io.expand_assembly(insulin, assembly)
    ours = _atoms(expansion.molecule)
    theirs = _wwpdb_atoms(DATA / "mmcif" / f"4INS-assembly{assembly}.cif.gz")
    assert {key[0] for key in ours} == {key[0] for key in theirs}
    assert ours.keys() == theirs.keys()
    for key, (xyz, occupancy) in ours.items():
        np.testing.assert_allclose(xyz, theirs[key][0], atol=0.002, err_msg=str(key))
        assert occupancy == pytest.approx(theirs[key][1], abs=1e-6), key


def test_zinc_copies_coincide(insulin):
    # The two zinc ions lie on the three-fold axis: each place has three copies, of 0.33 each.
    molecule = io.expand_assembly(insulin, "3").molecule
    zinc = [atom for atom in molecule.GetAtoms() if atom.GetAtomicNum() == 30]
    assert len(zinc) == 6
    places = {tuple(np.round(molecule.GetCoords(atom), 2)) for atom in zinc}
    assert len(places) == 2
    assert {round(oechem.OEAtomGetResidue(atom).GetOccupancy(), 2) for atom in zinc} == {0.33}


def _structures_with_assemblies():
    paths = sorted((DATA / "mmcif").glob("*.cif*")) + sorted((DATA / "mmcif").glob("*.pdb.gz"))
    paths += sorted(DATA.glob("*.pdb"))
    return [path for path in paths if "assembly" not in path.name]


def _points_match(ours, theirs, tolerance=0.002):
    """True when the two point sets are equal within the tolerance, one to one."""
    if ours.shape != theirs.shape:
        return False

    # Sorted on a coarse grid, nearly all points pair up by position; those that a grid line
    # separates are matched one by one.
    def by_grid(points):
        cells = np.round(points / 0.01).astype(np.int64)
        return points[np.lexsort((cells[:, 2], cells[:, 1], cells[:, 0]))]

    ours, theirs = by_grid(ours), by_grid(theirs)
    paired = np.all(np.abs(ours - theirs) <= tolerance, axis=1)
    ours, theirs = ours[~paired], theirs[~paired]
    order = np.argsort(theirs[:, 0])
    theirs = theirs[order]
    used = np.zeros(len(theirs), dtype=bool)
    for point in ours:
        start = np.searchsorted(theirs[:, 0], point[0] - tolerance)
        stop = np.searchsorted(theirs[:, 0], point[0] + tolerance, side="right")
        for index in range(start, stop):
            if not used[index] and np.all(np.abs(theirs[index] - point) <= tolerance):
                used[index] = True
                break
        else:
            return False
    return True


def test_matches_gemmi():
    gemmi = pytest.importorskip("gemmi")
    compared = 0
    for path in _structures_with_assemblies():
        mol = _read(path)
        assemblies = io.list_assemblies(mol)
        if not assemblies:
            continue
        structure = gemmi.read_structure(str(path))
        structure.setup_entities()
        by_name = {assembly.name: assembly for assembly in structure.assemblies}
        for info in assemblies:
            try:
                model = gemmi.make_assembly(
                    by_name[info.id], structure[0], gemmi.HowToNameCopiedChain.AddNumber
                )
            except RuntimeError:
                # Test files cut from entries: an assembly names chains they lack, which gemmi
                # refuses and expand_assembly passes over.
                continue
            theirs = np.array(
                [
                    atom.pos.tolist()
                    for chain in model
                    for residue in chain
                    for atom in residue
                    if atom.altloc.strip("\0") in KEPT_ALTERNATES
                ]
            )
            molecule = io.expand_assembly(mol, info.id).molecule
            ours = np.array([molecule.GetCoords(atom) for atom in molecule.GetAtoms()])
            assert _points_match(ours, theirs), f"{path.name} assembly {info.id}"
            compared += 1
    assert compared >= 10


def test_result_lists_nothing(insulin):
    expansion = io.expand_assembly(insulin, "3")
    molecule = expansion.molecule
    assert io.list_assemblies(molecule) == []
    assert not oechem.OEHasCrystalSymmetry(molecule)
    tags = {pair.GetTag().strip() for pair in oechem.OEGetPDBDataPairs(molecule)}
    assert not tags & {"CRYST1", "SCALE1", "ORIGX1", "MTRIX1"}
    text = io.to_string(molecule, "cif")
    assert "_cell." not in text
    assert "_pdbx_struct_assembly" not in text
    assert "_pdbx_struct_oper_list" not in text


def test_short_names_survive_pdb(insulin):
    expansion = io.expand_assembly(insulin, "3", names="short")
    assert len(expansion.copies) == 12
    assert all(len(copy.chain) == 1 for copy in expansion.copies)
    assert _chains(expansion.molecule) == {copy.chain for copy in expansion.copies}
    again = io.from_string(io.to_string(expansion.molecule, "pdb"), "pdb")
    assert _chains(again) == _chains(expansion.molecule)
    assert again.NumAtoms() == expansion.molecule.NumAtoms()


def test_written_header(insulin):
    gemmi = pytest.importorskip("gemmi")
    text = io.to_string(io.expand_assembly(insulin, "3").molecule, "cif")
    again = io.from_string(text, "cif")
    assert len(_chains(again)) == 12
    block = gemmi.cif.read_string(text).sole_block()
    helices = block.find("_struct_conf.", ["beg_auth_asym_id", "beg_auth_seq_id"])
    by_place = {}
    for row in helices:
        chain, number = row[0], row[1]
        by_place.setdefault((chain.split("-")[0], number), []).append(chain)
    assert len(by_place) == 6
    assert all(len(chains) == 3 for chains in by_place.values())
    links = block.find(
        "_struct_conn.",
        ["conn_type_id", "ptnr1_auth_asym_id", "ptnr2_auth_asym_id", "ptnr2_symmetry"],
    )
    disulfides = [row for row in links if row[0] == "disulf"]
    assert len(disulfides) == 18
    assert all(row[3] in ("1_555", "?", ".") for row in links)
    # The sequence scheme has the strands of each entity, which a PDB file does not type.
    strands = {}
    for row in block.find("_pdbx_poly_seq_scheme.", ["entity_id", "pdb_strand_id"]):
        chains = strands.setdefault(row.str(0), [])
        if row.str(1) not in chains:
            chains.append(row.str(1))
    assert strands["1"] == ["A", "C", "A-2", "C-2", "A-3", "C-3"]
    assert strands["2"] == ["B", "D", "B-2", "D-2", "B-3", "D-3"]


def test_list_assemblies(insulin):
    assemblies = io.list_assemblies(insulin)
    assert [assembly.id for assembly in assemblies] == [str(i) for i in range(1, 8)]
    (part,) = assemblies[2].parts
    assert part == io.AssemblyPart(chains=["A", "B", "C", "D"], operations=["1", "2", "3"])
    assert isinstance(assemblies[2], io.AssemblyInfo)


def test_copies(insulin):
    expansion = io.expand_assembly(insulin, "3")
    assert isinstance(expansion, io.Expansion)
    molecule, copies = expansion
    assert [copy.chain for copy in copies[:5]] == ["A", "B", "C", "D", "A-2"]
    copy = copies[4]
    assert (copy.source, copy.operation) == ("A", "2")
    assert isinstance(copy.transform, geometry.RigidTransform)
    moved = copy.transform.apply([1.0, 0.0, 0.0])
    np.testing.assert_allclose(moved, [-0.5, 0.866025, 0.0], atol=1e-5)
    assert molecule.NumAtoms() == 3 * insulin.NumAtoms()


def test_refuses(insulin):
    with pytest.raises(ValueError, match="1, 2, 3, 4, 5, 6, 7"):
        io.expand_assembly(insulin, "9")
    with pytest.raises(ValueError, match="names"):
        io.expand_assembly(insulin, "1", names="long")
    bare = oechem.OEGraphMol()
    oechem.OESmilesToMol(bare, "CCO")
    with pytest.raises(ValueError):
        io.expand_assembly(bare)
    assert io.list_assemblies(bare) == []


def test_input_with_copy_names():
    # A molecule whose chains already include A-2: the names that are taken are passed over.
    mol = _read(DATA / "4INS.pdb")
    io.rename_chains(mol, {"B": "A-2"})
    expansion = io.expand_assembly(mol, "5")
    names = [copy.chain for copy in expansion.copies]
    assert names == ["A", "A-2", "A-3", "A-2-2", "A-4", "A-2-3"]
    assert len(set(names)) == len(names)
