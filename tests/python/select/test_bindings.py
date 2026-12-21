"""Contracts of the SWIG extension ``vallis.chem._select``.

The package ``vallis.chem.select`` builds its Python API on these bindings;
the tests here pin what the extension itself wraps, renames and hides, and the
ownership of the ``OEAtomBondSet`` objects it hands to OpenEye's runtime.
"""

import subprocess
import sys
import textwrap

import pytest


@pytest.fixture
def protein_mol():
    """Create a simple peptide-like molecule with residue info."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CC(N)C(=O)NCC(=O)O")  # Simplified dipeptide

    # Set up residue information and atom names
    atom_idx = 0
    ala_names = ["CB", "CA", "N", "C", "O"]
    gly_names = ["N", "CA", "C", "O"]
    for atom in mol.GetAtoms():
        res = oechem.OEResidue()
        if atom_idx < 5:
            res.SetName("ALA")
            res.SetResidueNumber(1)
            res.SetChainID("A")
            res.SetInsertCode(" ")
            if atom_idx < len(ala_names):
                atom.SetName(ala_names[atom_idx])
        else:
            res.SetName("GLY")
            res.SetResidueNumber(2)
            res.SetChainID("A")
            res.SetInsertCode(" ")
            gly_idx = atom_idx - 5
            if gly_idx < len(gly_names):
                atom.SetName(gly_names[gly_idx])
        oechem.OEAtomSetResidue(atom, res)
        atom_idx += 1

    return mol


def test_atom_bond_set_from_string_is_native(protein_mol):
    from openeye import oechem

    from vallis.chem import _select

    abset = _select._atom_bond_set_from_string(protein_mol, "resn ALA")
    assert isinstance(abset, oechem.OEAtomBondSet)
    assert abset.NumAtoms() == 5  # the ALA atoms in protein_mol
    assert abset.NumBonds() == 4  # bonds with both ends in ALA


def test_atom_bond_set_from_selection_and_select_agree(protein_mol):
    from vallis.chem import _select

    sele = _select.Selection.parse("resn GLY")
    results = [
        _select._atom_bond_set_from_string(protein_mol, "resn GLY"),
        _select._atom_bond_set_from_selection(protein_mol, sele),
        _select._atom_bond_set_from_select(_select.Select(protein_mol, sele)),
    ]
    assert {(r.NumAtoms(), r.NumBonds()) for r in results} == {(5, 4)}


def test_atom_bond_set_owns_its_pointer(protein_mol):
    # The swapped-in set must belong to the proxy, so OpenEye deletes it once
    # when the proxy goes; many round trips would crash on a double free.
    import gc

    from vallis.chem import _select

    for _ in range(200):
        abset = _select._atom_bond_set_from_string(protein_mol, "all")
        assert abset.this.own()
        assert abset.NumAtoms() == protein_mol.NumAtoms()
        del abset
    gc.collect()


def test_get_selection_outlives_select(protein_mol):
    import gc

    from vallis.chem import _select

    s = _select.Select(protein_mol, "name CA")
    sele = s.get_selection()
    del s
    gc.collect()
    assert sele.to_canonical() == "name CA"


def test_parse_error_is_value_error():
    from vallis.chem import _select

    with pytest.raises(ValueError):
        _select.Selection.parse("name CA and (")


def test_unwrapped_names_absent():
    from vallis.chem import _select

    for name in ("SelectionError", "Tagger", "Predicate", "ComponentFlag", "atom_bond_set"):
        assert not hasattr(_select, name)
    assert not hasattr(_select.Selection, "root")
    assert not hasattr(_select.Select, "create_copy")
    assert not hasattr(_select.Select, "get_mol")


def test_methods_are_snake_case(protein_mol):
    from openeye import oechem

    from vallis.chem import _select

    sele = _select.Selection.parse("name CA")
    assert not sele.is_empty()
    assert sele.contains_predicate(_select.PredicateType_NAME)
    assert repr(sele) == "Selection('name CA')"
    assert str(sele) == "name CA"

    # The SWIG classes are not OpenEye predicates (the package's adapters are), so
    # the ALA CA atom is fetched by index.
    atom = protein_mol.GetAtom(oechem.OEHasAtomIdx(1))
    assert _select.Select(protein_mol, "name CA")(atom)
    assert _select.HasAtomName("CA")(atom)
    assert _select.HasResidueName("ALA")(atom)
    assert _select.ResidueSelector("ALA:1: :A")(atom)

    selector = _select.Selector.from_atom(atom)
    assert selector == _select.Selector.from_string("ALA:1: :A")
    assert selector == _select.Selector.from_residue(_residue_of(atom))
    assert selector.to_string() == "ALA:1: :A"
    assert repr(selector) == "Selector('ALA:1: :A')"
    assert hash(selector) == hash(_select.Selector.from_string("ALA:1: :A"))


def _residue_of(atom):
    from openeye import oechem

    return oechem.OEAtomGetResidue(atom)


def test_predicate_type_constants():
    from vallis.chem import _select

    names = [n for n in dir(_select) if n.startswith("PredicateType_")]
    assert len(names) == 38
    assert _select.PredicateType_AND == 0
    assert _select.PredicateType_NO_MATCH == 37


def test_index_and_count_helpers(protein_mol):
    from vallis.chem import _select

    assert list(_select._select_indices(protein_mol, "resn ALA")) == [0, 1, 2, 3, 4]
    assert _select._select_count(protein_mol, "name CA") == 2


# The atom-bond-set wrapper looks OEAtomBondSet up on every call, so replacing
# the class in the child makes it read 'this' from an object it did not expect.
# A crash must not take pytest down, so each case runs in a child process.
def _atom_bond_set_with_replaced_class(class_body, error, replacement="Fake"):
    # The fake class is needed only when it is the replacement.
    fake_class = f"class Fake:\n    {class_body}\n" if replacement == "Fake" else ""
    script = (
        "from openeye import oechem\n"
        "from vallis.chem import _select\n\n"
        f"{fake_class}\n"
        + textwrap.dedent(
            f"""\
            mol = oechem.OEGraphMol()
            oechem.OESmilesToMol(mol, "CCO")
            oechem.OEAtomBondSet = {replacement}
            try:
                _select._atom_bond_set_from_string(mol, "all")
            except {error} as e:
                print("{error}", e, flush=True)
            # Only the wrapper is under test, so skip finalization.
            __import__("os")._exit(0)
            """
        )
    )
    return subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, timeout=120
    )


def test_forged_atom_bond_set_this_raises_type_error():
    result = _atom_bond_set_with_replaced_class("this = object()", "TypeError")
    assert result.returncode == 0, result.stderr
    assert "TypeError OpenEye object's 'this' is not a SWIG pointer" in result.stdout


def test_atom_bond_set_wrapper_without_this_raises_attribute_error():
    result = _atom_bond_set_with_replaced_class("pass", "AttributeError")
    assert result.returncode == 0, result.stderr
    assert "AttributeError" in result.stdout
    assert "'this'" in result.stdout


def test_substituted_swig_class_for_atom_bond_set_raises_type_error():
    # A real OpenEye class passes the SWIG-pointer check, so only the type
    # record tells its pointer apart from an atom-bond set's.
    result = _atom_bond_set_with_replaced_class(
        "pass", "TypeError", replacement="oechem.OEGraphMol"
    )
    assert result.returncode == 0, result.stderr
    assert "TypeError OpenEye object's 'this' is not an OEAtomBondSet" in result.stdout


# The C++ Select holds a reference to its molecule, so the Python Select must
# keep that molecule alive. Using freed memory can crash, so each case runs in
# a child process.
_SELECT_FROM_LOCAL_MOL = textwrap.dedent(
    """\
    import gc

    from openeye import oechem

    from vallis.chem import _select


    def make_select():
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, "CC(N)C(=O)NCC(=O)O")
        for i, atom in enumerate(mol.GetAtoms()):
            res = oechem.OEResidue()
            res.SetName("ALA" if i < 5 else "GLY")
            res.SetResidueNumber(1 if i < 5 else 2)
            res.SetChainID("A")
            oechem.OEAtomSetResidue(atom, res)
        return _select.Select(mol, "resn ALA")

    """
)


def _run_select_child(body):
    script = _SELECT_FROM_LOCAL_MOL + textwrap.dedent(body)
    return subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, timeout=120
    )


def test_select_keeps_its_molecule_alive():
    result = _run_select_child(
        """\
        sel = make_select()
        gc.collect()
        # Reuse the freed memory, so a dangling reference reads garbage.
        junk = [oechem.OEGraphMol() for _ in range(100)]
        print(_select._atom_bond_set_from_select(sel).NumAtoms(), len(_select.selector_set(sel)))
        """
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.split() == ["5", "1"]


def test_select_copy_keeps_the_molecule_alive():
    result = _run_select_child(
        """\
        original = make_select()
        sel = _select.Select(original)
        del original
        gc.collect()
        junk = [oechem.OEGraphMol() for _ in range(100)]
        print(_select._atom_bond_set_from_select(sel).NumAtoms(), len(_select.selector_set(sel)))
        """
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.split() == ["5", "1"]
