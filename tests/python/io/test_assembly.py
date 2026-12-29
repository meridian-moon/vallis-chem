"""Listing and expanding the biological assemblies of a molecule."""

import gzip
import json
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


# Keys that are not the category's ``id`` alone; a category with an ``id`` item is keyed by it.
_COMPOSITE_KEYS = {
    "_struct_sheet_range": ["sheet_id", "id"],
    "_struct_sheet_order": ["sheet_id", "range_id_1", "range_id_2"],
    "_pdbx_struct_sheet_hbond": ["sheet_id", "range_id_1", "range_id_2"],
    "_struct_ref_seq": ["align_id"],
    "_struct_ref_seq_dif": ["pdbx_ordinal"],
    "_struct_mon_prot_cis": ["pdbx_id"],
    "_pdbx_poly_seq_scheme": ["asym_id", "seq_id"],
    "_pdbx_nonpoly_scheme": ["asym_id", "ndb_seq_num"],
    "_pdbx_branch_scheme": ["asym_id", "pdb_seq_num"],
    "_entity_poly": ["entity_id"],
    "_pdbx_entity_nonpoly": ["entity_id"],
}


def _written_problems(block):
    """Repeated keys in any category, and label asym ids that no atom of their chain has."""
    problems = []
    labels_of = {}
    for row in block.find("_atom_site.", ["auth_asym_id", "label_asym_id"]):
        labels_of.setdefault(row.str(0), set()).add(row.str(1))
    categories = {item.loop.tags[0].split(".")[0] for item in block if item.loop is not None}
    categories |= {item.pair[0].split(".")[0] for item in block if item.pair is not None}
    for category in sorted(categories - {"_atom_site"}):
        table = block.find_mmcif_category(category)
        tags = [tag.split(".")[1] for tag in table.tags]
        key = _COMPOSITE_KEYS.get(category, ["id"])
        if all(item in tags for item in key):
            columns = [tags.index(item) for item in key]
            seen = set()
            for row in table:
                value = tuple(row.str(i) for i in columns)
                if value in seen:
                    problems.append(f"{category} repeats {value}")
                seen.add(value)
        for i, tag in enumerate(tags):
            auth = tag.replace("label_asym_id", "auth_asym_id")
            if "label_asym_id" not in tag or auth not in tags:
                continue
            j = tags.index(auth)
            for row in table:
                chain = row.str(j)
                if not row.has(i) or chain not in labels_of:
                    continue
                if row.str(i) not in labels_of[chain]:
                    problems.append(f"{category}.{tag} {row.str(i)} of chain {chain}")
    return problems


def _strand_sequences(block):
    """Each author chain of the sequence scheme: its entity and its sequence."""
    out = {}
    for row in block.find("_pdbx_poly_seq_scheme.", ["pdb_strand_id", "entity_id", "mon_id"]):
        entity, sequence = out.setdefault(row.str(0), (row.str(1), []))
        assert entity == row.str(1)
        sequence.append(row.str(2))
    return out


@pytest.mark.parametrize(
    ("path", "assembly"),
    [
        ("mmcif/4INS.cif", "3"),
        ("mmcif/4INS.cif", "6"),
        ("mmcif/1a14.cif.gz", "1"),
        ("mmcif/2buk.cif.gz", "1"),
    ],
)
def test_written_ids_and_label_ids(path, assembly):
    # Copies of an mmCIF entry get ids of their own where a category needs them unique, and the
    # label ids of their own atoms in every kept item. Read again, every chain keeps the entity
    # and the sequence of its source.
    gemmi = pytest.importorskip("gemmi")
    mol = _read(DATA / path)
    expansion = io.expand_assembly(mol, assembly)
    text = io.to_string(expansion.molecule, "cif")
    block = gemmi.cif.read_string(text).sole_block()
    assert _written_problems(block) == []

    source = _strand_sequences(gemmi.cif.read_string(io.to_string(mol, "cif")).sole_block())
    written = _strand_sequences(block)
    copies = {copy.chain: copy.source for copy in expansion.copies}
    assert written == {chain: source[copies[chain]] for chain in written}
    assert {copies[chain] for chain in written} == {
        copy.source for copy in expansion.copies if copy.source in source
    }
    again = io.to_string(io.from_string(text, "cif"), "cif")
    assert _strand_sequences(gemmi.cif.read_string(again).sole_block()) == written


def _with_second_operator(text):
    """A wwPDB entry whose assemblies use operator 1 alone, each also by a translation along x."""
    gemmi = pytest.importorskip("gemmi")
    doc = gemmi.cif.read_string(text)
    block = doc.sole_block()
    table = block.find_mmcif_category("_pdbx_struct_oper_list.")
    tags = [tag.split(".", 1)[1] for tag in table.tags]
    first = [table[0][i] for i in range(len(tags))]
    moved = list(first)
    for i, tag in enumerate(tags):
        moved[i] = {"id": "2", "vector[1]": "60.0", "type": "'point symmetry operation'"}.get(
            tag, "?" if tag in ("name", "symmetry_operation") else first[i]
        )
    loop = block.init_mmcif_loop("_pdbx_struct_oper_list.", tags)
    loop.add_row(first)
    loop.add_row(moved)
    gen = block.find_mmcif_category("_pdbx_struct_assembly_gen.")
    column = [tag.split(".", 1)[1] for tag in gen.tags].index("oper_expression")
    for row in gen:
        row[column] = "'1,2'"
    return doc.as_string()


def _values(block, category, items):
    return [
        tuple("?" if not row.has(i) else row.str(i) for i in range(len(items)))
        for row in block.find(category + ".", items)
    ]


def _link_problems(block, operation_of):
    """Rows that name a row of another category (the PDBx dictionary's parent-child links among
    those that copies renumber or rename) that is missing, or that belongs to another copy."""
    problems = []
    alignments = dict(_values(block, "_struct_ref_seq", ["align_id", "pdbx_strand_id"]))
    for align, chain in _values(block, "_struct_ref_seq_dif", ["align_id", "pdbx_pdb_strand_id"]):
        if alignments.get(align) != chain:
            problems.append(f"difference of {chain} names alignment {align}")
    references = {ref for (ref,) in _values(block, "_struct_ref", ["id"])}
    for (ref,) in _values(block, "_struct_ref_seq", ["ref_id"]):
        if ref not in references:
            problems.append(f"alignment names reference {ref}")
    for parent, child, chain_items in (
        ("_struct_site", "_struct_site_gen", ["site_id", "auth_asym_id"]),
        ("_struct_sheet", "_struct_sheet_range", ["sheet_id", "beg_auth_asym_id"]),
        ("_struct_sheet", "_struct_sheet_order", ["sheet_id"]),
        ("_struct_sheet", "_pdbx_struct_sheet_hbond", ["sheet_id", "range_1_auth_asym_id"]),
    ):
        ids = {row[0] for row in _values(block, parent, ["id"])}
        operations = {}
        for row in _values(block, child, chain_items):
            if row[0] not in ids:
                problems.append(f"{child} names {parent} {row[0]}")
            if len(row) > 1:
                operations.setdefault(row[0], set()).add(operation_of[row[1]])
        problems += [f"{parent} {key} has {ops}" for key, ops in operations.items() if len(ops) > 1]
    ranges = set(_values(block, "_struct_sheet_range", ["sheet_id", "id"]))
    for category in ("_struct_sheet_order", "_pdbx_struct_sheet_hbond"):
        for sheet, first, second in _values(
            block, category, ["sheet_id", "range_id_1", "range_id_2"]
        ):
            if not {(sheet, first), (sheet, second)} <= ranges:
                problems.append(f"{category} names ranges {first}, {second} of sheet {sheet}")
    asyms = dict(_values(block, "_struct_asym", ["id", "entity_id"]))
    for label, entity in set(_values(block, "_atom_site", ["label_asym_id", "label_entity_id"])):
        if asyms.get(label) != entity:
            problems.append(
                f"atoms of {label} (entity {entity}) have _struct_asym {asyms.get(label)}"
            )
    for category, item in (
        ("_pdbx_poly_seq_scheme", "asym_id"),
        ("_pdbx_nonpoly_scheme", "asym_id"),
        ("_pdbx_unobs_or_zero_occ_residues", "label_asym_id"),
        ("_pdbx_refine_tls_group", "beg_label_asym_id"),
    ):
        for (label,) in _values(block, category, [item]):
            if label not in asyms and label not in ("?", "."):
                problems.append(f"{category}.{item} names {label}")
    entities = {entity for (entity,) in _values(block, "_entity", ["id"])}
    for category in ("_entity_poly", "_pdbx_poly_seq_scheme", "_struct_asym", "_struct_ref"):
        for (entity,) in _values(block, category, ["entity_id"]):
            if entity not in entities:
                problems.append(f"{category} names entity {entity}")
    return problems


@pytest.mark.parametrize(
    ("path", "second_operator", "assembly"),
    [
        ("mmcif/3htb.cif.gz", True, "1"),
        ("mmcif/2rh1.cif.gz", True, "1"),
        ("mmcif/1l63.cif.gz", True, "1"),
        ("mmcif/4INS.cif", False, "3"),
        ("mmcif/4INS.cif", False, "6"),
        ("mmcif/1a14.cif.gz", False, "1"),
    ],
)
def test_links_of_copies(path, second_operator, assembly):
    # Each copy's rows name rows of the same copy: its differences its own alignment, its site
    # residues and strands its own site and sheet. Read again, the links and every chain's entity
    # and sequence stay.
    gemmi = pytest.importorskip("gemmi")
    file = DATA / path
    text = gzip.open(file, "rt").read() if file.suffix == ".gz" else file.read_text()
    if second_operator:
        text = _with_second_operator(text)
    expansion = io.expand_assembly(io.from_string(text, "cif"), assembly)
    operation_of = {copy.chain: copy.operation for copy in expansion.copies}
    written = io.to_string(expansion.molecule, "cif")
    again = io.to_string(io.from_string(written, "cif"), "cif")
    blocks = [gemmi.cif.read_string(t).sole_block() for t in (written, again)]
    for block in blocks:
        assert _link_problems(block, operation_of) == []
    assert _strand_sequences(blocks[1]) == _strand_sequences(blocks[0])
    if second_operator:
        differences = _values(blocks[0], "_struct_ref_seq_dif", ["pdbx_pdb_strand_id"])
        assert differences.count(("A-2",)) == differences.count(("A",)) > 0


def _stereo_ligand_in_chain_a(mol):
    """Adds to chain A a ligand C1/C2=C3\\[C4@@](O5)(N6)C7, with a cis bond and a centre; its bonds
    have a type of their own."""
    ligand = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(ligand, r"C/C=C\[C@@](O)(N)C")
    for i, atom in enumerate(ligand.GetAtoms()):
        residue = oechem.OEResidue()
        residue.SetName("LIG")
        residue.SetChainID("A")
        residue.SetExtChainID("A")
        residue.SetResidueNumber(101)
        residue.SetHetAtom(True)
        oechem.OEAtomSetResidue(atom, residue)
        atom.SetName(["C1", "C2", "C3", "C4", "O5", "N6", "C7"][i])
        ligand.SetCoords(atom, oechem.OEFloatArray([float(i), float(i % 2), 0.5 * (i % 3)]))
    for bond in ligand.GetBonds():
        bond.SetType("probe")
    oechem.OEAddMols(mol, ligand)


def _ligand_stereo(mol, chain):
    """(cis/trans of C2=C3 from C1 and C4, stereo of C4 from C3, O5 and N6, types of the bonds)."""
    atoms = {
        atom.GetName(): atom
        for atom in mol.GetAtoms()
        if oechem.OEAtomGetResidue(atom).GetName() == "LIG"
        and oechem.OEAtomGetResidue(atom).GetExtChainID() == chain
    }
    bond = atoms["C2"].GetBond(atoms["C3"])
    cis = (
        bond.GetStereo([atoms["C1"], atoms["C4"]], oechem.OEBondStereo_CisTrans)
        if bond.HasStereoSpecified(oechem.OEBondStereo_CisTrans)
        else None
    )
    centre = atoms["C4"]
    tetra = (
        centre.GetStereo([atoms["C3"], atoms["O5"], atoms["N6"]], oechem.OEAtomStereo_Tetra)
        if centre.HasStereoSpecified(oechem.OEAtomStereo_Tetra)
        else None
    )
    types = {b.GetType() for a in atoms.values() for b in a.GetBonds()}
    return cis, tetra, types


def test_copies_keep_stereo(insulin):
    # A cis bond and a chiral centre of the source are those of every copy, seen from the copy's
    # own neighbours; the bonds keep their data.
    _stereo_ligand_in_chain_a(insulin)
    source = _ligand_stereo(insulin, "A")
    assert source[0] == oechem.OEBondStereo_Cis
    assert source[1] is not None
    molecule = io.expand_assembly(insulin, "3").molecule
    for chain in ("A", "A-2", "A-3"):
        assert _ligand_stereo(molecule, chain) == source, chain


def test_tls_groups_of_copies():
    # 2rh1's TLS groups name chain A; with a second operator they are there for A and A-2, with
    # ids of their own and the label ids of their own atoms. The TLS parameters are there once.
    gemmi = pytest.importorskip("gemmi")
    text = _with_second_operator(gzip.open(DATA / "mmcif/2rh1.cif.gz", "rt").read())
    expansion = io.expand_assembly(io.from_string(text, "cif"), "1")
    written = io.to_string(expansion.molecule, "cif")
    again = io.to_string(io.from_string(written, "cif"), "cif")
    for block in (gemmi.cif.read_string(t).sole_block() for t in (written, again)):
        labels = {}
        for chain, label in _values(block, "_atom_site", ["auth_asym_id", "label_asym_id"]):
            labels.setdefault(chain, set()).add(label)
        groups = _values(
            block,
            "_pdbx_refine_tls_group",
            ["id", "refine_tls_id", "beg_auth_asym_id", "beg_label_asym_id", "end_label_asym_id"],
        )
        assert len(groups) == 10
        assert len({group[0] for group in groups}) == 10
        by_chain = {}
        for _, tls, chain, first, last in groups:
            assert {first, last} <= labels[chain], chain
            by_chain.setdefault(chain, []).append(tls)
        assert by_chain.keys() == {"A", "A-2"}
        assert by_chain["A-2"] == by_chain["A"]
        assert len(_values(block, "_pdbx_refine_tls", ["id"])) == 3


def _insulin_two_first(fmt, product=False):
    """4INS with assembly 2 before assembly 1; with ``product``, assembly 2 is made by a product of
    operators, which REMARK 350 cannot express (listing does not need X0 to be defined)."""
    if fmt == "pdb":
        text = (DATA / "4INS.pdb").read_text()
        one = text.index("REMARK 350 BIOMOLECULE: 1 ")
        two = text.index("REMARK 350 BIOMOLECULE: 2 ")
        three = text.index("REMARK 350 BIOMOLECULE: 3 ")
        return text[:one] + text[two:three] + text[one:two] + text[three:]
    lines = (DATA / "mmcif/4INS.cif").read_text().splitlines(keepends=True)
    first = next(i for i, x in enumerate(lines) if x.startswith("1 author_and_software"))
    assert lines[first + 1].startswith("2 author_and_software")
    lines[first], lines[first + 1] = lines[first + 1], lines[first]
    text = "".join(lines)
    if product:
        assert "\n2 1     C,D,F,I,J" in text
        text = text.replace("\n2 1     C,D,F,I,J", "\n2 '(X0)(1)' C,D,F,I,J")
    return text


def test_assembly_file_order():
    # Assemblies are listed in the order of the file, also when their ids do not ascend.
    two_first = ["2", "1", "3", "4", "5", "6", "7"]
    for fmt in ("pdb", "cif"):
        mol = io.from_string(_insulin_two_first(fmt), fmt)
        assert [a.id for a in io.list_assemblies(mol)] == two_first, fmt
    # A file that mixes assemblies REMARK 350 can express with one it cannot, as OEChem reads it.
    ifs = oechem.oemolistream()
    ifs.SetFormat(oechem.OEFormat_MMCIF)
    assert ifs.openstring(_insulin_two_first("cif", product=True))
    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(ifs, mol)
    assert [a.id for a in io.list_assemblies(mol)] == two_first


def _read_cif_text(text, reader):
    """mmCIF text through this library's reader ("cif") or OEChem's ("oechem")."""
    if reader == "cif":
        return io.from_string(text, "cif")
    ifs = oechem.oemolistream()
    ifs.SetFormat(oechem.OEFormat_MMCIF)
    assert ifs.openstring(text)
    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(ifs, mol)
    return mol


def _chainless_rows(block):
    """The rows of every category that names no chain and no atom, sorted, by category."""
    gemmi = pytest.importorskip("gemmi")
    out = {}
    for name in block.get_mmcif_category_names():
        table = block.find_mmcif_category(name)
        items = [tag.split(".", 1)[1].lower() for tag in table.tags]
        if name.lower().startswith(("_atom_site", "_vallis_")):
            continue
        if any("asym_id" in item or "strand_id" in item for item in items):
            continue
        out[name.rstrip(".").lower()] = sorted(
            tuple("?" if gemmi.cif.is_null(value) else gemmi.cif.as_string(value) for value in row)
            for row in table
        )
    return out


_ENTITY_CATEGORIES = (
    "_pdbx_entity_nonpoly",
    "_pdbx_entity_branch",
    "_pdbx_entity_branch_descriptor",
    "_pdbx_entity_branch_list",
    "_pdbx_entity_branch_link",
)


@pytest.mark.parametrize("reader", ["cif", "oechem"])
def test_entity_rows_in_either_generator_order(reader):
    # 1a14 with operator 1 on the Fab and operator 2 on the neuraminidase with its sugars and its
    # calcium: the rows of the sugar and ligand entities name no chain and are written whichever
    # generator comes first. Nothing that names no chain depends on that order.
    gemmi = pytest.importorskip("gemmi")
    text = gzip.open(DATA / "mmcif/1a14.cif.gz", "rt").read()
    one = (
        "_pdbx_struct_assembly_gen.assembly_id       1 \n"
        "_pdbx_struct_assembly_gen.oper_expression   1,2,3,4 \n"
        "_pdbx_struct_assembly_gen.asym_id_list      A,B,C,D,E,F,G,H \n"
    )
    assert one in text
    loop = (
        "loop_\n_pdbx_struct_assembly_gen.assembly_id\n_pdbx_struct_assembly_gen.oper_expression\n"
        "_pdbx_struct_assembly_gen.asym_id_list\n"
    )
    source = _chainless_rows(gemmi.cif.read_string(text).sole_block())
    results = []
    for gens in ("1 1 B,C\n1 2 A,D,E,F,G,H\n", "1 2 A,D,E,F,G,H\n1 1 B,C\n"):
        mol = _read_cif_text(text.replace(one, loop + gens), reader)
        expansion = io.expand_assembly(mol, "1")
        assert {(copy.source, copy.operation) for copy in expansion.copies} == {
            ("H", "1"),
            ("L", "1"),
            ("N", "2"),
            ("A", "2"),
        }
        written = io.to_string(expansion.molecule, "cif")
        rows = _chainless_rows(gemmi.cif.read_string(written).sole_block())
        for category in _ENTITY_CATEGORIES:
            assert source[category], category
            assert rows.get(category) == source[category], category
        results.append(rows)
    assert results[0].keys() == results[1].keys()
    for category, rows in results[0].items():
        assert rows == results[1][category], category


@pytest.mark.parametrize("reader", ["cif", "oechem"])
@pytest.mark.parametrize(
    ("gens", "ligands"),
    [
        ("1 1 A,G\n1 2 B,E,H\n", [("3", "ZN"), ("4", "HOH")]),
        ("1 2 B,E,H\n1 1 A,G\n", [("3", "ZN"), ("4", "HOH")]),
        ("1 1 A,G\n", [("4", "HOH")]),
    ],
)
def test_ligand_entity_of_a_moved_chain(reader, gens, ligands):
    # Insulin's chain A by the identity and chain B, which has the zinc, by a crystal operator: the
    # zinc's entity row is written in either order, and the waters of both chains are counted.
    # Without chain B no copy has the zinc, and its row is left out.
    gemmi = pytest.importorskip("gemmi")
    text = (DATA / "mmcif/4INS.cif").read_text()
    one = "1 1     A,B,E,G,H           \n"
    assert one in text
    expansion = io.expand_assembly(_read_cif_text(text.replace(one, gens), reader), "1")
    written = io.to_string(expansion.molecule, "cif")
    again = io.to_string(io.from_string(written, "cif"), "cif")
    for block in (gemmi.cif.read_string(t).sole_block() for t in (written, again)):
        assert sorted(_values(block, "_pdbx_entity_nonpoly", ["entity_id", "comp_id"])) == ligands
        entities = [row[0] for row in _values(block, "_atom_site", ["label_entity_id"])]
        assert set(entities) >= {ligand[0] for ligand in ligands}
        # Each water is one atom, and the entity counts those of every copy.
        counts = dict(_values(block, "_entity", ["id", "pdbx_number_of_molecules"]))
        assert counts["4"] == str(entities.count("4"))


def _with_translation(text, before):
    """A PDB file with a translation along x as operator 9 of biomolecule 1, before the operators
    of its first group of chains or after them."""
    added = [
        f"REMARK 350   BIOMT{k}   9  {'1.000000' if k == 1 else '0.000000'}  "
        f"{'1.000000' if k == 2 else '0.000000'}  {'1.000000' if k == 3 else '0.000000'}"
        f"       {'60.00000' if k == 1 else ' 0.00000'}            \n"
        for k in (1, 2, 3)
    ]
    lines = text.splitlines(keepends=True)
    start = next(i for i, x in enumerate(lines) if x.startswith("REMARK 350 BIOMOLECULE: 1"))
    at = next(i for i in range(start, len(lines)) if lines[i].startswith("REMARK 350   BIOMT1"))
    if not before:
        while lines[at].startswith("REMARK 350   BIOMT"):
            at += 1
    return "".join(lines[:at] + added + lines[at:])


def _read_pdb_text(text, reader):
    """PDB text through this library's reader ("pdb") or OEChem's ("oechem")."""
    if reader == "pdb":
        return io.from_string(text, "pdb")
    ifs = oechem.oemolistream()
    ifs.SetFormat(oechem.OEFormat_PDB)
    assert ifs.openstring(text)
    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(ifs, mol)
    return mol


_SCHEMES = (
    ("_pdbx_poly_seq_scheme.", "pdb_strand_id"),
    ("_pdbx_nonpoly_scheme.", "pdb_strand_id"),
    ("_pdbx_branch_scheme.", "pdb_asym_id"),
)


def _strand_problems(text):
    """The scheme rows of mmCIF text whose strand is not the author chain of the atoms that have
    the row's label id, and the number of sequence scheme rows of copies."""
    gemmi = pytest.importorskip("gemmi")
    block = gemmi.cif.read_string(text).sole_block()
    chains = {}
    for row in block.find("_atom_site.", ["label_asym_id", "auth_asym_id"]):
        chains.setdefault(row.str(0), set()).add(row.str(1))
    problems = []
    of_copies = 0
    for category, strand in _SCHEMES:
        for row in block.find(category, ["asym_id", strand]):
            if gemmi.cif.is_null(row[1]):
                continue
            if chains.get(row.str(0)) != {row.str(1)}:
                problems.append((category, row.str(0), row.str(1)))
            elif category == "_pdbx_poly_seq_scheme." and "-" in row.str(1):
                of_copies += 1
    return problems, of_copies


def _assert_strands(result, copy_rows):
    written = io.to_string(result, "cif")
    assert _strand_problems(written) == ([], copy_rows)
    # The file read again says the same.
    again = io.to_string(io.from_string(written, "cif"), "cif")
    assert _strand_problems(again) == ([], copy_rows)


@pytest.mark.parametrize("reader", ["pdb", "oechem"])
@pytest.mark.parametrize("before", [False, True], ids=["identity-first", "moved-first"])
@pytest.mark.parametrize(("path", "copy_rows"), [("mmcif/1crn.pdb.gz", 46), ("4INS.pdb", 51)])
def test_strands_of_copies_of_a_pdb_molecule(path, copy_rows, before, reader):
    # A PDB molecule has no label ids on its atoms, and a reader derives them from the order of
    # the chains: also with the moved copy first, the scheme rows name the chain of their own
    # atoms.
    source = DATA / path
    text = gzip.open(source, "rt").read() if source.suffix == ".gz" else source.read_text()
    mol = _read_pdb_text(_with_translation(text, before), reader)
    expansion = io.expand_assembly(mol, "1")
    assert expansion.copies[0].operation == ("9" if before else "1")
    assert expansion.copies[0].chain == ("A-2" if before else "A")
    _assert_strands(expansion.molecule, copy_rows)


@pytest.mark.parametrize("reader", ["cif", "oechem"])
@pytest.mark.parametrize("expression", ["'1,2'", "'2,1'"])
@pytest.mark.parametrize(("path", "copy_rows"), [("mmcif/1crn.cif.gz", 46), ("mmcif/4INS.cif", 51)])
def test_strands_of_copies_of_an_mmcif_molecule(path, copy_rows, expression, reader):
    source = DATA / path
    text = gzip.open(source, "rt").read() if source.suffix == ".gz" else source.read_text()
    text = _with_second_operator(text).replace("'1,2'", expression)
    expansion = io.expand_assembly(_read_cif_text(text, reader), "1")
    assert expansion.copies[0].operation == expression.strip("'").split(",")[0]
    _assert_strands(expansion.molecule, copy_rows)


def _annotated(mol):
    """What annotate_from_header says of each chain of a molecule: its sequence maps and its
    missing residues and atoms, without ids and provenance."""
    annotation = pytest.importorskip("vallis.chem.annotation")
    found = annotation.AnnotationSet()
    annotation.annotate_from_header(mol, found)
    saved = json.loads(annotation.to_json(found))
    maps = {}
    for one in saved["sequence_maps"]:
        maps.setdefault(one["chain"], []).append(one)
    missing = {}
    for one in saved["annotations"]:
        if one["kind"] != "missing":
            continue
        chains = {t["chain"] for t in one["targets"] if "chain" in t}
        assert len(chains) == 1
        kept = {k: v for k, v in one.items() if k not in ("id", "provenance")}
        missing.setdefault(chains.pop(), []).append(kept)
    return maps, missing


def _renamed(value, old, new):
    """JSON data with the chain \\p old called \\p new."""
    if isinstance(value, dict):
        return {k: _renamed(v, old, new) for k, v in value.items()}
    if isinstance(value, list):
        # A residue of a sequence map is [chain, number, insertion code, name].
        if len(value) == 4 and value[0] == old and isinstance(value[1], int):
            return [new, *value[1:]]
        return [_renamed(v, old, new) for v in value]
    return value


def _chain_renamed(entries, old, new):
    out = []
    for entry in entries:
        entry = _renamed(entry, old, new)
        if entry.get("chain") == old:
            entry["chain"] = new
        for target in entry.get("targets", []):
            if target.get("chain") == old:
                target["chain"] = new
        out.append(entry)
    return out


_DERIVED = [
    # (file, chains that annotate_from_header gives a sequence map)
    ("mmcif/2rh1.pdb.gz", {"A"}),
    ("4INS.pdb", {"A", "B", "C", "D"}),
    # Derived label ids say nothing of a position, so a nucleic acid gets no map.
    ("mmcif/1bna.pdb.gz", set()),
]


@pytest.mark.parametrize("reader", ["pdb", "oechem"])
@pytest.mark.parametrize("before", [False, True], ids=["identity-first", "moved-first"])
@pytest.mark.parametrize(("path", "mapped"), _DERIVED)
def test_copies_of_a_pdb_molecule_annotate_like_their_sources(path, mapped, before, reader):
    # The label_seq_id of a PDB molecule is derived, and annotation places its residues by
    # alignment instead (2rh1: ASP 29 is position 36 of the construct, after the expression tag).
    # A copy is placed the same way as its source, whichever operator comes first.
    source = DATA / path
    text = gzip.open(source, "rt").read() if source.suffix == ".gz" else source.read_text()
    mol = _read_pdb_text(_with_translation(text, before), reader)
    expansion = io.expand_assembly(mol, "1")
    assert {c.operation for c in expansion.copies} >= {"1", "9"}
    assert expansion.copies[0].operation == ("9" if before else "1")
    maps, missing = _annotated(mol)
    assert set(maps) == mapped
    if path.startswith("mmcif/2rh1"):
        residues = maps["A"][0]["residues"]
        assert residues[35][1:] == [29, " ", "ASP"]
        assert maps["A"][0]["expression_tags"] == [1, 2, 3, 4, 5, 6, 7]
        assert any("reference_id" in t for one in missing["A"] for t in one["targets"])
    for results in (
        _annotated(expansion.molecule),
        # The file read again says the same.
        _annotated(io.from_string(io.to_string(expansion.molecule, "cif"), "cif")),
    ):
        copy_maps, copy_missing = results
        assert set(copy_maps) == {c.chain for c in expansion.copies if c.source in mapped}
        for copy in expansion.copies:
            assert _chain_renamed(copy_maps.get(copy.chain, []), copy.chain, copy.source) == (
                maps.get(copy.source, [])
            ), copy
            assert _chain_renamed(copy_missing.get(copy.chain, []), copy.chain, copy.source) == (
                missing.get(copy.source, [])
            ), copy


def _residue_order(text):
    """The residues of each chain of PDB text, in the order of its ATOM and HETATM records."""
    order = {}
    for line in text.splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        residues = order.setdefault(line[21], [])
        residue = (line[17:20], line[22:27])
        if not residues or residues[-1] != residue:
            residues.append(residue)
    return order


def _oechem_pdb_text(mol):
    ofs = oechem.oemolostream()
    ofs.SetFormat(oechem.OEFormat_PDB)
    ofs.openstring()
    oechem.OEWriteMolecule(ofs, mol)
    return ofs.GetString().decode()


@pytest.mark.parametrize("writer", ["pdb", "oechem"])
@pytest.mark.parametrize("before", [False, True], ids=["identity-first", "moved-first"])
@pytest.mark.parametrize("path", [path for path, _ in _DERIVED])
def test_pdb_text_of_copies_keeps_the_residue_order(path, before, writer):
    # OEChem's PDB writer orders the residues of a chain by the entity id of their atoms, which a
    # PDB molecule lacks: its copies lack it too, so their ligands and waters stay where they are.
    source = DATA / path
    text = gzip.open(source, "rt").read() if source.suffix == ".gz" else source.read_text()
    mol = _read_pdb_text(_with_translation(text, before), "pdb")
    write = _oechem_pdb_text if writer == "oechem" else (lambda m: io.to_string(m, "pdb"))
    expansion = io.expand_assembly(mol, "1", names="short")
    for atom in expansion.molecule.GetAtoms():
        assert not oechem.OEAtomGetResidue(atom).GetEntityID().strip()
    of_source = _residue_order(write(mol))
    of_copies = _residue_order(write(expansion.molecule))
    assert set(of_copies) == {c.chain for c in expansion.copies}
    for copy in expansion.copies:
        assert of_copies[copy.chain] == of_source[copy.source], copy


@pytest.mark.parametrize("reader", ["pdb", "oechem"])
@pytest.mark.parametrize("names", ["numbered", "short"])
def test_a_moved_copy_of_one_chain_before_the_others(names, reader):
    # Insulin's chain A by a translation, then chains A and B as they are: the waters of the copy
    # come before the zinc of chain B, so a reader that derives the entities from the PDB records
    # numbers them otherwise than the source's were. The ids stay derived all the same.
    lines = (DATA / "4INS.pdb").read_text().splitlines(keepends=True)
    start = next(i for i, x in enumerate(lines) if x.startswith("REMARK 350 BIOMOLECULE: 1"))
    at = next(i for i in range(start, len(lines)) if "APPLY THE FOLLOWING TO CHAINS" in lines[i])
    group = ["REMARK 350 APPLY THE FOLLOWING TO CHAINS: A\n"] + [
        f"REMARK 350   BIOMT{k}   9  {'1.000000' if k == 1 else '0.000000'}  "
        f"{'1.000000' if k == 2 else '0.000000'}  {'1.000000' if k == 3 else '0.000000'}"
        f"       {'60.00000' if k == 1 else ' 0.00000'}\n"
        for k in (1, 2, 3)
    ]
    mol = _read_pdb_text("".join(lines[:at] + group + lines[at:]), reader)
    expansion = io.expand_assembly(mol, "1", names=names)
    assert [(c.source, c.operation) for c in expansion.copies] == [
        ("A", "9"),
        ("A", "1"),
        ("B", "1"),
    ]
    for atom in expansion.molecule.GetAtoms():
        assert not oechem.OEAtomGetResidue(atom).GetEntityID().strip()
    written = io.to_string(expansion.molecule, "cif")
    assert _strand_problems(written)[0] == []
    assert _strand_problems(io.to_string(io.from_string(written, "cif"), "cif"))[0] == []
    maps, missing = _annotated(mol)
    copy_maps, copy_missing = _annotated(expansion.molecule)
    for copy in expansion.copies:
        assert maps[copy.source]
        assert _chain_renamed(copy_maps[copy.chain], copy.chain, copy.source) == maps[copy.source]
        assert _chain_renamed(copy_missing.get(copy.chain, []), copy.chain, copy.source) == (
            missing.get(copy.source, [])
        )


def _insulin_with_expression(expression):
    """4INS.cif, which defines operators 1 to 3, with assembly 2 made by ``expression``."""
    text = (DATA / "mmcif/4INS.cif").read_text()
    assert "\n2 1     C,D,F,I,J" in text
    return text.replace("\n2 1     C,D,F,I,J", f"\n2 '{expression}' C,D,F,I,J")


@pytest.mark.parametrize(
    ("expression", "reason", "reader"),
    [
        # OEChem's mmCIF reader spells out a range itself, before this library sees the
        # molecule, so the huge one is read by this library's reader only.
        pytest.param("(1-999999999)", "the file defines 3", "cif", id="huge-range-cif"),
        *(
            pytest.param(expression, reason, reader, id=f"{name}-{reader}")
            for name, expression, reason in [
                ("ranges-beyond", "(1-400)(1-400)", "the file defines 3"),
                ("product-beyond", "(1-3)" * 11, "more than 100000 operations"),
                ("product-overflow", "(1-3)" * 64, "more than 100000 operations"),
            ]
            for reader in ("cif", "oechem")
        ),
    ],
)
def test_refuses_expressions_beyond_the_operators(expression, reason, reader):
    # A range names only operators the file defines, and an expression gives at most 100000
    # operations; a file with more is refused whole, before the operations are spelled out.
    mol = _read_cif_text(_insulin_with_expression(expression), reader)
    with pytest.raises(ValueError, match=r"assembly '2'") as listed:
        io.list_assemblies(mol)
    assert expression in str(listed.value) and reason in str(listed.value)
    for asked in ("2", "1"):
        with pytest.raises(ValueError, match=r"assembly '2'") as expanded:
            io.expand_assembly(mol, asked)
        assert expression in str(expanded.value) and reason in str(expanded.value)


@pytest.mark.parametrize("reader", ["cif", "oechem"])
def test_product_of_ranges(reader):
    mol = _read_cif_text(_insulin_with_expression("(1-2)(2-3)"), reader)
    assert io.list_assemblies(mol)[1].parts[0].operations == ["1-2", "1-3", "2-2", "2-3"]
    expansion = io.expand_assembly(mol, "2")
    assert [c.operation for c in expansion.copies[::2]] == ["1-2", "1-3", "2-2", "2-3"]
    assert len(expansion.copies) == 8
