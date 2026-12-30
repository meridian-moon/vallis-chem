"""Tests of the ``vallis.chem.select`` Python API, ported from oeselect.

These tests require the OpenEye Toolkits Python package to be installed.
"""

import gc

import pytest
from openeye import oechem


@pytest.fixture
def simple_mol():
    """Create a simple molecule (aspirin) for testing."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CC(=O)OC1=CC=CC=C1C(=O)O")  # Aspirin
    oechem.OEAssignAromaticFlags(mol)
    return mol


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


class TestSelection:
    """Tests for Selection parsing."""

    def test_parse_empty(self):
        """Empty selection should be valid."""
        from vallis.chem.select import parse

        sele = parse("")
        assert sele.is_empty()
        assert sele.to_canonical() == "all"

    def test_parse_name(self):
        """Name selection should parse correctly."""
        from vallis.chem.select import parse

        sele = parse("name CA")
        assert not sele.is_empty()
        assert "name" in sele.to_canonical().lower()

    def test_parse_logical_and(self):
        """AND expression should parse."""
        from vallis.chem.select import parse

        sele = parse("name CA and chain A")
        canonical = sele.to_canonical()
        assert "and" in canonical.lower()

    def test_parse_logical_or(self):
        """OR expression should parse."""
        from vallis.chem.select import parse

        sele = parse("name CA or name CB")
        canonical = sele.to_canonical()
        assert "or" in canonical.lower()

    def test_parse_invalid_raises(self):
        """Invalid selection should raise ValueError."""
        from vallis.chem.select import parse

        with pytest.raises(ValueError):
            parse("invalid_keyword xyz")

    def test_repr_and_str(self):
        """Selection should have repr and str methods."""
        from vallis.chem.select import parse

        sele = parse("name CA")
        assert "Selection" in repr(sele)
        assert str(sele) == sele.to_canonical()


class TestSelectFunction:
    """Tests for select() function."""

    def test_select_elem_carbon(self, simple_mol):
        """Select carbon atoms."""
        from vallis.chem.select import select

        indices = select(simple_mol, "elem C")
        assert len(indices) > 0

        # Verify all selected atoms are carbon
        for idx in indices:
            atom = simple_mol.GetAtom(oechem.OEHasAtomIdx(idx))
            assert atom.GetAtomicNum() == 6

    def test_select_all(self, simple_mol):
        """'all' should select all atoms."""
        from vallis.chem.select import select

        indices = select(simple_mol, "all")
        assert len(indices) == simple_mol.NumAtoms()

    def test_select_none(self, simple_mol):
        """'none' should select no atoms."""
        from vallis.chem.select import select

        indices = select(simple_mol, "none")
        assert len(indices) == 0

    def test_select_resn(self, protein_mol):
        """Select by residue name -- works with direct molecule passing."""
        from vallis.chem.select import select

        ala_indices = select(protein_mol, "resn ALA")
        assert len(ala_indices) == 5  # First 5 atoms are ALA

    def test_select_chain(self, protein_mol):
        """Select by chain -- works with direct molecule passing."""
        from vallis.chem.select import select

        chain_a_indices = select(protein_mol, "chain A")
        assert len(chain_a_indices) == protein_mol.NumAtoms()

    def test_select_whole_chain_id(self, protein_mol):
        """A chain is named by its whole id, in quotes where the id needs them."""
        from vallis.chem.select import parse, select

        chains = ["A", "AA", "A-2", "A B", ""]
        for atom, chain in zip(protein_mol.GetAtoms(), chains, strict=False):
            residue = oechem.OEAtomGetResidue(atom)
            residue.SetExtChainID(chain)
            oechem.OEAtomSetResidue(atom, residue)

        # The atoms after the first five keep chain A.
        assert list(select(protein_mol, "chain A")) == [0, *range(5, protein_mol.NumAtoms())]
        assert list(select(protein_mol, "chain AA")) == [1]
        assert list(select(protein_mol, "chain A-2")) == [2]
        assert list(select(protein_mol, 'chain "A B"')) == [3]
        assert list(select(protein_mol, 'chain ""')) == [4]
        assert list(select(protein_mol, "//A-2/1/")) == [2]
        assert list(select(protein_mol, "byres index 2")) == [2]
        assert list(select(protein_mol, "bychain index 2")) == [2]
        assert parse('chain "A-2"').to_canonical() == "chain A-2"
        assert parse('chain "A B"').to_canonical() == 'chain "A B"'

    def test_select_resi_range(self, protein_mol):
        """Select by residue number range."""
        from vallis.chem.select import select

        indices = select(protein_mol, "resi 1-2")
        assert len(indices) == protein_mol.NumAtoms()

    def test_select_resi_single(self, protein_mol):
        """Select by single residue number."""
        from vallis.chem.select import select

        indices = select(protein_mol, "resi 1")
        assert len(indices) == 5  # First 5 atoms in residue 1

    def test_select_index_comparison(self, simple_mol):
        """Select by index comparison."""
        from vallis.chem.select import select

        # Select first 5 atoms
        indices = select(simple_mol, "index < 5")
        assert len(indices) == 5
        assert set(indices) == {0, 1, 2, 3, 4}


class TestSelect:
    """Tests for Select predicate class."""

    def test_select_call(self, simple_mol):
        """Select should evaluate atoms."""
        from vallis.chem.select import Select

        pred = Select(simple_mol, "elem C")
        # Test first atom
        atom = simple_mol.GetAtom(oechem.OEHasAtomIdx(0))
        result = pred(atom)
        assert isinstance(result, bool)

    def test_select_with_getatoms(self, simple_mol):
        """Select should work with mol.GetAtoms()."""
        from vallis.chem.select import Select

        pred = Select(simple_mol, "elem C")
        atoms = list(simple_mol.GetAtoms(pred))
        assert len(atoms) > 0
        for atom in atoms:
            assert atom.GetAtomicNum() == 6

    def test_select_with_oecount(self, simple_mol):
        """Select should work with oechem.OECount()."""
        from vallis.chem.select import Select

        pred = Select(simple_mol, "elem C")
        count = oechem.OECount(simple_mol, pred)
        assert count > 0

        # Verify against manual count
        manual_count = sum(1 for a in simple_mol.GetAtoms() if a.GetAtomicNum() == 6)
        assert count == manual_count

    def test_select_iter(self, simple_mol):
        """Select should be iterable."""
        from vallis.chem.select import Select

        pred = Select(simple_mol, "elem O")
        atoms = list(pred)
        assert len(atoms) > 0
        for atom in atoms:
            assert atom.GetAtomicNum() == 8

    def test_select_residue_info(self, protein_mol):
        """Select should preserve residue info with direct molecule passing."""
        from vallis.chem.select import Select

        pred = Select(protein_mol, "resn ALA")
        atoms = list(protein_mol.GetAtoms(pred))
        assert len(atoms) == 5

        for atom in atoms:
            res = oechem.OEAtomGetResidue(atom)
            assert res.GetName().strip() == "ALA"

    def test_select_get_selection(self, simple_mol):
        """Select.get_selection() should return the underlying Selection."""
        from vallis.chem.select import Select

        pred = Select(simple_mol, "elem C")
        sele = pred.get_selection()
        assert "elem" in sele.to_canonical().lower()

    def test_select_repr(self, simple_mol):
        """Select should have a repr."""
        from vallis.chem.select import Select

        pred = Select(simple_mol, "elem C")
        assert "Select" in repr(pred)


class TestCount:
    """Tests for count() function."""

    def test_count_all(self, simple_mol):
        """Count all atoms."""
        from vallis.chem.select import count

        num = count(simple_mol, "all")
        assert num == simple_mol.NumAtoms()

    def test_count_elem(self, simple_mol):
        """Count carbon atoms."""
        from vallis.chem.select import count

        num_carbons = count(simple_mol, "elem C")
        assert num_carbons > 0

        # Verify by manual count
        manual_count = sum(1 for a in simple_mol.GetAtoms() if a.GetAtomicNum() == 6)
        assert num_carbons == manual_count

    def test_count_resn(self, protein_mol):
        """Count by residue name -- works with direct molecule passing."""
        from vallis.chem.select import count

        num_ala = count(protein_mol, "resn ALA")
        assert num_ala == 5

        num_gly = count(protein_mol, "resn GLY")
        assert num_gly == protein_mol.NumAtoms() - 5


class TestMultiValueSyntax:
    """Tests for multi-value syntax (name CA+CB+N)."""

    def test_multi_value_name(self, protein_mol):
        """Multi-value name syntax should work with direct molecule passing."""
        from vallis.chem.select import select

        indices = select(protein_mol, "name CA+CB+N")
        assert len(indices) > 0

        for idx in indices:
            atom = protein_mol.GetAtom(oechem.OEHasAtomIdx(idx))
            assert atom.GetName().strip() in ["CA", "CB", "N"]


class TestHierarchicalMacro:
    """Tests for hierarchical macro syntax (//chain/resi/name)."""

    def test_macro_chain(self, protein_mol):
        """Select by chain using macro syntax."""
        from vallis.chem.select import select

        indices = select(protein_mol, "//A//")
        assert len(indices) == protein_mol.NumAtoms()

    def test_macro_chain_resi(self, protein_mol):
        """Select by chain and residue using macro syntax."""
        from vallis.chem.select import select

        indices = select(protein_mol, "//A/1/")
        assert len(indices) == 5  # 5 atoms in residue 1


class TestLogicalOperators:
    """Tests for logical operators."""

    def test_and_operator(self, simple_mol):
        """AND operator should work."""
        from vallis.chem.select import count

        # elem C and index < 5 should select carbons in first 5 atoms
        total_c = count(simple_mol, "elem C")
        c_first_5 = count(simple_mol, "elem C and index < 5")
        assert c_first_5 <= total_c
        assert c_first_5 <= 5

    def test_or_operator(self, simple_mol):
        """OR operator should work."""
        from vallis.chem.select import count

        c_count = count(simple_mol, "elem C")
        o_count = count(simple_mol, "elem O")
        c_or_o = count(simple_mol, "elem C or elem O")
        assert c_or_o == c_count + o_count

    def test_not_operator(self, simple_mol):
        """NOT operator should work."""
        from vallis.chem.select import count

        total = simple_mol.NumAtoms()
        c_count = count(simple_mol, "elem C")
        not_c = count(simple_mol, "not elem C")
        assert not_c == total - c_count


class TestSelector:
    """Tests for Selector struct."""

    def test_selector_from_string(self):
        """Parse selector from string."""
        from vallis.chem.select import Selector

        sel = Selector.from_string("ALA:123: :A")
        assert sel.name == "ALA"
        assert sel.residue_number == 123
        assert sel.chain == "A"
        assert sel.insert_code == " "

    def test_selector_to_string(self):
        """Convert selector to string."""
        from vallis.chem.select import Selector

        sel = Selector("ALA", 123, "A", " ")
        assert sel.to_string() == "ALA:123: :A"

    def test_selector_from_atom(self, protein_mol):
        """Extract selector from atom."""
        from vallis.chem.select import Selector

        atom = next(iter(protein_mol.GetAtoms()))
        sel = Selector.from_atom(atom)
        assert sel.name.strip() == "ALA"
        assert sel.residue_number == 1
        assert sel.chain == "A"

    def test_selector_roundtrip(self):
        """from_string -> to_string should roundtrip."""
        from vallis.chem.select import Selector

        original = "ALA:123: :A"
        sel = Selector.from_string(original)
        assert sel.to_string() == original

    def test_selector_comparison(self):
        """Selectors should compare by (chain, residue_number, insert_code)."""
        from vallis.chem.select import Selector

        sel_a1 = Selector("ALA", 1, "A")
        sel_a2 = Selector("GLY", 2, "A")
        sel_b1 = Selector("ALA", 1, "B")

        assert sel_a1 < sel_a2
        assert sel_a2 < sel_b1
        assert sel_a1 == Selector("ALA", 1, "A")
        assert sel_a1 != sel_a2

    def test_selector_equality(self):
        """Selector equality includes name."""
        from vallis.chem.select import Selector

        sel1 = Selector("ALA", 1, "A")
        sel2 = Selector("GLY", 1, "A")
        assert sel1 != sel2  # Different name

    def test_selector_hash(self):
        """Selectors should be hashable for use in sets."""
        from vallis.chem.select import Selector

        sel1 = Selector.from_string("ALA:1: :A")
        sel2 = Selector.from_string("ALA:1: :A")
        assert hash(sel1) == hash(sel2)
        assert {sel1, sel2} == {sel1}

    def test_selector_invalid_string(self):
        """Invalid selector string should raise."""
        from vallis.chem.select import Selector

        with pytest.raises(ValueError):
            Selector.from_string("invalid")

    def test_selector_invalid_residue_number(self):
        """Residue selector numbers should be fully validated."""
        from vallis.chem.select import Selector

        with pytest.raises(ValueError):
            Selector.from_string("ALA:12A: :A")
        with pytest.raises(ValueError):
            Selector.from_string("ALA:9999999999999999999999999: :A")

    def test_wildcard_fields(self):
        """An empty field matches anything, but does not equal it."""
        from vallis.chem.select import Selector

        sel = Selector.from_string(":300::")
        assert Selector.from_string(":::A").any_residue_number
        assert not sel.any_residue_number
        assert sel.matches(Selector("ARG", 300, "A"))
        assert not sel.matches(Selector("ARG", 301, "A"))
        assert sel != Selector("ARG", 300, "A")
        assert sel.to_string() == ":300::"

    def test_wildcard_hash_differs_from_exact(self):
        """A wildcard number and number 0 are two members of a set."""
        from vallis.chem.select import Selector

        any_number = Selector.from_string("ARG:: :A")
        zero = Selector.from_string("ARG:0: :A")
        assert len({any_number, zero}) == 2
        assert hash(any_number) != hash(zero)

    def test_residue_selector_accepts_wildcards(self, protein_mol):
        """ResidueSelector applies the wildcards of its selectors."""
        from vallis.chem.select import ResidueSelector

        atoms = list(protein_mol.GetAtoms(ResidueSelector(":1::")))
        assert [atom.GetIdx() for atom in atoms] == [0, 1, 2, 3, 4]


class TestResidueSelector:
    """Tests for ResidueSelector predicate."""

    def test_residue_selector_single(self, protein_mol):
        """Select atoms by single residue selector."""
        from vallis.chem.select import ResidueSelector

        sel = ResidueSelector("ALA:1: :A")
        atoms = list(protein_mol.GetAtoms(sel))
        assert len(atoms) == 5

    def test_residue_selector_multiple(self, protein_mol):
        """Select atoms by multiple residue selectors."""
        from vallis.chem.select import ResidueSelector

        sel = ResidueSelector("ALA:1: :A,GLY:2: :A")
        atoms = list(protein_mol.GetAtoms(sel))
        assert len(atoms) == protein_mol.NumAtoms()

    def test_residue_selector_distinguishes_residue_name(self):
        """Selectors at the same position should still respect residue name."""
        from openeye import oechem

        from vallis.chem.select import ResidueSelector

        mol = oechem.OEGraphMol()
        ala = mol.NewAtom(6)
        gly = mol.NewAtom(6)

        for atom, name in [(ala, "ALA"), (gly, "GLY")]:
            res = oechem.OEResidue()
            res.SetName(name)
            res.SetResidueNumber(1)
            res.SetChainID("A")
            res.SetInsertCode(" ")
            oechem.OEAtomSetResidue(atom, res)

        sel = ResidueSelector("ALA:1: :A")
        atoms = list(mol.GetAtoms(sel))

        assert atoms == [ala]


class TestCustomPredicates:
    """Tests for custom predicate classes."""

    def test_has_residue_name_case_insensitive(self, protein_mol):
        """HasResidueName should be case-insensitive by default."""
        from vallis.chem.select import HasResidueName

        pred = HasResidueName("ala")  # Lowercase
        atoms = list(protein_mol.GetAtoms(pred))
        assert len(atoms) == 5

    def test_has_residue_name_case_sensitive(self, protein_mol):
        """HasResidueName should respect case when case_sensitive=True."""
        from vallis.chem.select import HasResidueName

        pred_upper = HasResidueName("ALA", case_sensitive=True)
        pred_lower = HasResidueName("ala", case_sensitive=True)

        upper_atoms = list(protein_mol.GetAtoms(pred_upper))
        lower_atoms = list(protein_mol.GetAtoms(pred_lower))

        assert len(upper_atoms) == 5
        assert len(lower_atoms) == 0

    def test_has_atom_name_case_insensitive(self, protein_mol):
        """HasAtomName should be case-insensitive by default."""
        from vallis.chem.select import HasAtomName

        pred = HasAtomName("ca")  # Lowercase
        atoms = list(protein_mol.GetAtoms(pred))
        assert len(atoms) > 0
        for atom in atoms:
            assert atom.GetName().strip().upper() == "CA"

    def test_has_atom_name_case_sensitive(self, protein_mol):
        """HasAtomName should respect case when case_sensitive=True."""
        from vallis.chem.select import HasAtomName

        pred = HasAtomName("CA", case_sensitive=True)
        atoms = list(protein_mol.GetAtoms(pred))
        assert len(atoms) > 0


class TestSelectorUtilities:
    """Tests for selector utility functions."""

    def test_str_selector_set(self, protein_mol):
        """str_selector_set should return selector strings for matching atoms."""
        from vallis.chem.select import str_selector_set

        selectors = str_selector_set(protein_mol, "all")
        assert len(selectors) == 2  # ALA:1 and GLY:2
        assert any("ALA" in s for s in selectors)
        assert any("GLY" in s for s in selectors)

    def test_selector_set_parse(self):
        """selector_set should parse multi-selector strings."""
        from vallis.chem.select import selector_set

        sels = selector_set("ALA:1: :A,GLY:2: :A")
        assert len(sels) == 2

    def test_selector_set_from_selection_string(self, protein_mol):
        """selector_set should extract Selector objects from a molecule selection."""
        from vallis.chem.select import selector_set

        selectors = selector_set(protein_mol, "all")

        assert [selector.to_string() for selector in selectors] == [
            "ALA:1: :A",
            "GLY:2: :A",
        ]

    def test_selector_set_from_parsed_selection(self, protein_mol):
        """selector_set should accept an existing Selection object."""
        from vallis.chem.select import parse, selector_set

        selectors = selector_set(protein_mol, parse("resi 2"))

        assert [selector.to_string() for selector in selectors] == ["GLY:2: :A"]

    def test_selector_set_from_select(self, protein_mol):
        """selector_set should accept a molecule-bound Select object."""
        from vallis.chem.select import Select, selector_set

        pred = Select(protein_mol, "resi 2")
        selectors = selector_set(pred)

        assert [selector.to_string() for selector in selectors] == ["GLY:2: :A"]

    def test_selector_set_can_seed_residue_selector(self, protein_mol):
        """selector_set results should be reusable with ResidueSelector."""
        from vallis.chem.select import ResidueSelector, selector_set

        selectors = selector_set(protein_mol, "resi 1")
        pred = ResidueSelector(selectors)

        assert len(list(protein_mol.GetAtoms(pred))) == 5

    def test_mol_to_selector_set(self, protein_mol):
        """mol_to_selector_set should extract all unique residue selectors."""
        from vallis.chem.select import mol_to_selector_set

        selectors = mol_to_selector_set(protein_mol)
        assert len(selectors) == 2

    def test_get_selector_string(self, protein_mol):
        """get_selector_string should return selector for an atom."""
        from vallis.chem.select import get_selector_string

        atom = next(iter(protein_mol.GetAtoms()))
        sel_str = get_selector_string(atom)
        assert "ALA" in sel_str
        assert "1" in sel_str
        assert "A" in sel_str


class TestAtomBondSet:
    """Tests for atom_bond_set."""

    @staticmethod
    def _propane():
        from openeye import oechem

        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, "CCC")  # atoms 0,1,2; bonds 0-1, 1-2
        return mol

    def test_atom_bond_set_all(self):
        """'all' includes every atom and bond, as a native OEAtomBondSet."""
        from openeye import oechem

        from vallis.chem.select import atom_bond_set

        mol = self._propane()
        abset = atom_bond_set(mol, "all")
        assert isinstance(abset, oechem.OEAtomBondSet)
        assert abset.NumAtoms() == 3
        assert abset.NumBonds() == 2

    def test_atom_bond_set_internal_bond(self):
        """Both endpoints selected -> the connecting bond is included."""
        from vallis.chem.select import atom_bond_set

        abset = atom_bond_set(self._propane(), "index 0-1")
        assert abset.NumAtoms() == 2
        assert abset.NumBonds() == 1

    def test_atom_bond_set_excludes_dangling_bond(self):
        """One endpoint selected -> the dangling bond is excluded."""
        from vallis.chem.select import atom_bond_set

        abset = atom_bond_set(self._propane(), "index 0")
        assert abset.NumAtoms() == 1
        assert abset.NumBonds() == 0

    def test_atom_bond_set_from_parsed_selection(self):
        """atom_bond_set accepts (mol, Selection)."""
        from vallis.chem.select import atom_bond_set, parse

        abset = atom_bond_set(self._propane(), parse("index 0-1"))
        assert abset.NumAtoms() == 2
        assert abset.NumBonds() == 1

    def test_atom_bond_set_from_select(self):
        """atom_bond_set accepts a molecule-bound Select."""
        from vallis.chem.select import Select, atom_bond_set

        mol = self._propane()
        pred = Select(mol, "index 0-2")
        abset = atom_bond_set(pred)
        assert abset.NumAtoms() == 3
        assert abset.NumBonds() == 2

    def test_atom_bond_set_residue_excludes_inter_residue_bond(self, protein_mol):
        """A single-residue selection excludes the bond crossing to the next
        residue, but selecting both residues includes it (the both-endpoints
        rule on real chemistry)."""
        from vallis.chem.select import atom_bond_set

        res1 = atom_bond_set(protein_mol, "resi 1")
        assert res1.NumAtoms() == 5
        assert res1.NumBonds() == 4

        res2 = atom_bond_set(protein_mol, "resi 2")
        assert res2.NumAtoms() == 5
        assert res2.NumBonds() == 4

        # 4 + 4 = 8 internal bonds, but the union has 9: the inter-residue
        # amide bond is dangling for each residue alone and only included when
        # both endpoints are selected.
        both = atom_bond_set(protein_mol, "resi 1 or resi 2")
        assert both.NumAtoms() == 10
        assert both.NumBonds() == 9


class TestPredicateType:
    """Tests for PredicateType enum."""

    def test_contains_predicate(self):
        """contains_predicate should work."""
        from vallis.chem.select import PredicateType, parse

        sele = parse("name CA")
        assert sele.contains_predicate(PredicateType.NAME)
        assert not sele.contains_predicate(PredicateType.PROTEIN)

        sele2 = parse("protein and chain A")
        assert sele2.contains_predicate(PredicateType.PROTEIN)
        assert sele2.contains_predicate(PredicateType.CHAIN)
        assert sele2.contains_predicate(PredicateType.AND)


class TestPortAdditions:
    """Behavior the port adds or pins beyond oeselect's own tests."""

    def test_selector_from_residue_matches_from_atom(self, protein_mol):
        """Selector.from_residue gives the same Selector as from_atom on its atom."""
        from vallis.chem.select import Selector

        atom = next(iter(protein_mol.GetAtoms()))
        assert Selector.from_residue(oechem.OEAtomGetResidue(atom)) == Selector.from_atom(atom)

    def test_parse_errors_raise_value_error(self, protein_mol):
        """A selection that fails to parse raises ValueError from every entry point."""
        from vallis.chem.select import Select, count, parse, select

        bad = "name CA and ("
        with pytest.raises(ValueError):
            parse(bad)
        with pytest.raises(ValueError):
            select(protein_mol, bad)
        with pytest.raises(ValueError):
            count(protein_mol, bad)
        with pytest.raises(ValueError):
            Select(protein_mol, bad)

    def test_select_keeps_molecule_alive(self):
        """A Select adapter keeps its molecule alive after the caller drops it."""
        from vallis.chem.select import Select

        # Built here rather than taken from a fixture, which would hold a
        # second reference and hide a missing one in the adapter.
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, "CC(=O)OC1=CC=CC=C1C(=O)O")
        pred = Select(mol, "all")
        n = mol.NumAtoms()
        del mol
        gc.collect()
        assert len(list(pred)) == n

    def test_adapters_in_openeye_combinators(self, protein_mol):
        """OpenEye's and/not combinators over adapters count as the selection language does.

        The combinators keep references to the Python adapters rather than
        copies, so this does not exercise CreateCopy; see
        test_getatoms_uses_copy_after_original_is_collected.
        """
        from vallis.chem.select import HasAtomName, ResidueSelector, Select, count

        and_pred = oechem.OEAndAtom(Select(protein_mol, "resn ALA"), HasAtomName("CA"))
        not_pred = oechem.OENotAtom(ResidueSelector("ALA:1: :A"))
        gc.collect()
        assert oechem.OECount(protein_mol, and_pred) == count(protein_mol, "resn ALA and name CA")
        assert oechem.OECount(protein_mol, not_pred) == count(protein_mol, "not resn ALA")

    @pytest.mark.parametrize(
        ("make_pred", "selection"),
        [
            (lambda mol, m: m.Select(mol, "resn ALA"), "resn ALA"),
            (lambda mol, m: m.ResidueSelector("ALA:1: :A"), "resn ALA and resi 1 and chain A"),
            (lambda mol, m: m.HasResidueName("ala"), "resn ALA"),
            (lambda mol, m: m.HasAtomName("ca"), "name CA"),
        ],
        ids=["Select", "ResidueSelector", "HasResidueName", "HasAtomName"],
    )
    def test_getatoms_uses_copy_after_original_is_collected(
        self, protein_mol, make_pred, selection
    ):
        """GetAtoms iterates the adapter's CreateCopy copy after the original is collected."""
        import vallis.chem.select as vcs

        # The adapter is created inline so that the iterator's copy is the
        # only thing left once garbage is collected.
        it = protein_mol.GetAtoms(make_pred(protein_mol, vcs))
        gc.collect()
        assert len(list(it)) == vcs.count(protein_mol, selection)

    def test_empty_selection_selects_all(self, simple_mol):
        """An empty selection selects every atom; whitespace alone does not parse.

        This keeps oeselect's behavior: only the empty string is special-cased.
        """
        from vallis.chem.select import parse, select

        assert select(simple_mol, "") == list(range(simple_mol.NumAtoms()))
        assert parse("").is_empty()
        with pytest.raises(ValueError):
            select(simple_mol, "   ")

    def test_non_molecule_raises_type_error(self):
        """A non-OpenEye molecule raises TypeError rather than crashing."""
        from vallis.chem.select import Select, select

        with pytest.raises(TypeError):
            select("not a mol", "all")
        with pytest.raises(TypeError):
            Select(None, "all")

    @pytest.mark.parametrize(
        "call",
        [
            lambda mol, select: select.select(mol, None),
            lambda mol, select: select.count(mol, None),
            lambda mol, select: select.Select(mol, None),
            lambda mol, select: select.atom_bond_set(mol, None),
            lambda mol, select: select.selector_set(mol, None),
            lambda mol, select: select.parse(None),
            lambda mol, select: select.parse_selector_set(None),
            lambda mol, select: select.str_selector_set(mol, None),
        ],
        ids=[
            "select",
            "count",
            "Select",
            "atom_bond_set",
            "selector_set",
            "parse",
            "parse_selector_set",
            "str_selector_set",
        ],
    )
    def test_none_selection_raises_type_error(self, simple_mol, call):
        """An explicit None selection is a TypeError in every entry point."""
        from vallis.chem import select

        with pytest.raises(TypeError, match="selection must not be None"):
            call(simple_mol, select)

    def test_select_without_a_selection_selects_every_atom(self, simple_mol):
        """Omitting the selection (unlike passing None) selects every atom."""
        from vallis.chem.select import Select

        assert oechem.OECount(simple_mol, Select(simple_mol)) == simple_mol.NumAtoms()
