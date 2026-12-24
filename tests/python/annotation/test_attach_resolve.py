"""Tests for resolving annotation targets against molecules and design units."""

import gc

import pytest


def _read(name):
    from openeye import oechem

    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(oechem.oemolistream(f"tests/data/{name}"), mol)
    return mol


def _key(number, chain="A", name=""):
    from vallis.chem.annotation import ResidueKey

    key = ResidueKey()
    key.chain = chain
    key.number = number
    key.name = name
    return key


def _atom_key(number, atom_name):
    from vallis.chem.annotation import AtomKey

    key = AtomKey()
    key.residue = _key(number)
    key.atom_name = atom_name
    return key


def _add(s, target):
    from vallis.chem.annotation import Annotation

    note = Annotation("note")
    note.add_target(target)
    return s.add(note)


def _index_of(mol, number, atom_name):
    from openeye import oechem

    for atom in mol.GetAtoms():
        residue = oechem.OEAtomGetResidue(atom)
        if residue.GetResidueNumber() == number and atom.GetName().strip() == atom_name:
            return atom.GetIdx()
    raise AssertionError(f"no atom {atom_name} in residue {number}")


def test_resolution_outlives_the_set_and_the_molecule():
    from vallis.chem.annotation import AnnotationSet, Target, resolve

    mol = _read("1crn.pdb")
    sg = _index_of(mol, 3, "SG")
    s = AnnotationSet()
    sg_id = _add(s, Target.of_atom(_atom_key(3, "SG")))
    residue_id = _add(s, Target.of_residue(_key(9)))
    missing_id = _add(s, Target.of_residue(_key(999)))
    r = resolve(s, mol)
    del mol, s
    gc.collect()

    positions = r.atoms_for(sg_id)
    assert [p.index for p in positions] == [sg]
    assert positions[0].component == ""
    assert positions[0].conformer == -1
    assert len(r.atoms_for(residue_id)) == 5  # ALA 9: N, CA, C, O, CB
    assert list(r.annotations_on(sg)) == [sg_id]
    assert list(r.annotations_on(positions[0])) == [sg_id]

    unresolved = r.unresolved()
    assert len(unresolved) == 1
    assert unresolved[0].annotation_id == missing_id
    assert unresolved[0].target_index == 0
    assert unresolved[0].reason == "no residue A:999"


def test_values_taken_from_a_resolution_survive_it():
    from vallis.chem.annotation import AnnotationSet, Target, resolve

    mol = _read("1crn.pdb")
    s = AnnotationSet()
    sg_id = _add(s, Target.of_atom(_atom_key(3, "SG")))
    _add(s, Target.of_residue(_key(999)))
    r = resolve(s, mol)
    position = r.atoms_for(sg_id)[0]
    unresolved = r.unresolved()[0]
    assert position.thisown
    assert unresolved.thisown
    del r
    gc.collect()
    assert position.index == _index_of(mol, 3, "SG")
    assert unresolved.reason == "no residue A:999"


def test_roles_and_names():
    from vallis.chem.annotation import ROLE_ANCHOR, ROLE_SUBJECT, AnnotationSet, Target, resolve

    mol = _read("1crn.pdb")
    s = AnnotationSet()
    anchored = _add(s, Target.of_atom(_atom_key(3, "SG"), ROLE_ANCHOR))
    wrong_name = _add(s, Target.of_residue(_key(9, name="GLY")))
    r = resolve(s, mol)
    assert len(r.atoms_for(anchored, ROLE_ANCHOR)) == 1
    assert len(r.atoms_for(anchored, ROLE_SUBJECT)) == 0
    assert len(r.atoms_for("unknown")) == 0
    assert r.unresolved()[0].annotation_id == wrong_name
    assert r.unresolved()[0].reason == "residue name GLY does not match ALA"


def test_strict_mode_raises_value_error():
    from vallis.chem.annotation import AnnotationSet, ResolveOptions, Target, resolve

    s = AnnotationSet()
    _add(s, Target.of_residue(_key(999)))
    options = ResolveOptions()
    options.strict = True
    with pytest.raises(ValueError, match="annotation a1 target 0: no residue A:999"):
        resolve(s, _read("1crn.pdb"), options)


def test_design_unit_positions_carry_component_tags():
    from openeye import oechem

    from vallis.chem.annotation import AnnotationSet, Target, resolve

    ligand, protein, water, other = (oechem.OEGraphMol() for _ in range(4))
    assert oechem.OESplitMolComplex(ligand, protein, water, other, _read("1IEP.pdb"))
    du = oechem.OEDesignUnit(protein, ligand)
    expected = [
        sorted(a.GetIdx() for a in mol.GetAtoms())
        for tag, mol in du.GetTaggedComponents(oechem.OEDesignUnitComponents_All)
        if tag == "ligand"
    ]
    assert len(expected) == 1
    assert expected[0]
    s = AnnotationSet()
    component_id = _add(s, Target.of_component("ligand"))
    r = resolve(s, du)
    del du, s
    gc.collect()
    positions = r.atoms_for(component_id)
    assert {p.component for p in positions} == {"ligand"}
    assert [p.index for p in positions] == expected[0]


def _catalytic_cys3_set():
    from vallis.chem.annotation import AnnotationSet, SiteAnnotation

    s = AnnotationSet()
    s.add(SiteAnnotation.catalytic(_key(3, name="CYS"), _atom_key(3, "SG")))
    return s


def _design_unit():
    from openeye import oechem

    ligand, protein, water, other = (oechem.OEGraphMol() for _ in range(4))
    assert oechem.OESplitMolComplex(ligand, protein, water, other, _read("1IEP.pdb"))
    return oechem.OEDesignUnit(protein, ligand)


def _structure(kind):
    from openeye import oechem

    if kind == "graph":
        return _read("1crn.pdb")
    if kind == "mol":
        return oechem.OEMol(_read("1crn.pdb"))
    return _design_unit()


STRUCTURE_KINDS = ["graph", "mol", "design_unit"]


@pytest.mark.parametrize("kind", STRUCTURE_KINDS)
def test_set_and_get_annotations_round_trip(kind):
    from vallis.chem.annotation import get_annotations, set_annotations

    obj = _structure(kind)
    s = _catalytic_cys3_set()
    set_annotations(obj, s)
    assert get_annotations(obj).to_json() == s.to_json()


@pytest.mark.parametrize("kind", STRUCTURE_KINDS)
def test_clear_annotations_leaves_an_empty_set(kind):
    from vallis.chem.annotation import (
        ANNOTATIONS_TAG,
        clear_annotations,
        get_annotations,
        set_annotations,
    )

    obj = _structure(kind)
    assert len(get_annotations(obj)) == 0
    set_annotations(obj, _catalytic_cys3_set())
    assert obj.HasData(ANNOTATIONS_TAG)
    clear_annotations(obj)
    assert not obj.HasData(ANNOTATIONS_TAG)
    assert len(get_annotations(obj)) == 0


@pytest.mark.parametrize("kind", STRUCTURE_KINDS)
def test_non_string_annotations_tag_raises_value_error(kind):
    from vallis.chem.annotation import ANNOTATIONS_TAG, get_annotations

    obj = _structure(kind)
    obj.SetIntData(ANNOTATIONS_TAG, 3)
    with pytest.raises(ValueError, match=r"generic data 'vallis\.annotations' is not a string"):
        get_annotations(obj)


def test_attaching_rejects_other_objects():
    from vallis.chem.annotation import AnnotationSet, get_annotations, set_annotations

    with pytest.raises(TypeError):
        set_annotations("not a molecule", AnnotationSet())
    with pytest.raises(TypeError):
        get_annotations(3)


@pytest.mark.parametrize("kind", ["graph", "mol"])
def test_mirror_to_atoms_and_clear(kind):
    from vallis.chem.annotation import (
        ANNOTATION_IDS_TAG,
        ANNOTATION_MIRROR_TAGS_TAG,
        MirrorOptions,
        StringVector,
        clear_atom_mirror,
        mirror_to_atoms,
    )

    mol = _structure(kind)
    options = MirrorOptions()
    options.kinds = StringVector(["site.catalytic"])
    mirror_to_atoms(mol, _catalytic_cys3_set(), options)
    marked = [a for a in mol.GetAtoms() if a.HasData(ANNOTATION_IDS_TAG)]
    assert len(marked) == 6  # CYS 3: N, CA, C, O, CB, SG
    assert all(a.GetStringData(ANNOTATION_IDS_TAG) == "a1" for a in marked)
    assert all(a.GetBoolData("vallis.site.catalytic") for a in marked)
    assert mol.GetStringData(ANNOTATION_MIRROR_TAGS_TAG) == (
        "vallis.annotation_ids vallis.site.catalytic"
    )

    clear_atom_mirror(mol)
    assert not any(a.HasData(ANNOTATION_IDS_TAG) for a in mol.GetAtoms())
    assert not any(a.HasData("vallis.site.catalytic") for a in mol.GetAtoms())
    assert not mol.HasData(ANNOTATION_MIRROR_TAGS_TAG)


def test_mirror_to_atoms_uses_default_options():
    from vallis.chem.annotation import ANNOTATION_IDS_TAG, mirror_to_atoms

    mol = _read("1crn.pdb")
    mirror_to_atoms(mol, _catalytic_cys3_set())
    assert sum(1 for a in mol.GetAtoms() if a.HasData(ANNOTATION_IDS_TAG)) == 6
    assert not any(a.HasData("vallis.site") for a in mol.GetAtoms())


def test_mirror_options_kinds_survive_the_options():
    from vallis.chem.annotation import MirrorOptions, StringVector

    options = MirrorOptions()
    options.kinds = StringVector(["site", "region.helix"])
    kinds = options.kinds
    del options
    gc.collect()
    assert list(kinds) == ["site", "region.helix"]


def test_mirror_rejects_ids_with_whitespace_and_keeps_the_old_mirror():
    from vallis.chem.annotation import (
        ANNOTATION_IDS_TAG,
        ANNOTATION_MIRROR_TAGS_TAG,
        SiteAnnotation,
        mirror_to_atoms,
    )

    mol = _read("1crn.pdb")
    mirror_to_atoms(mol, _catalytic_cys3_set())
    s = _catalytic_cys3_set()
    site = SiteAnnotation.catalytic(_key(3, name="CYS"), _atom_key(3, "SG"))
    site.set_id("active site")
    s.add(site)
    with pytest.raises(ValueError, match="annotation id 'active site' contains whitespace"):
        mirror_to_atoms(mol, s)
    assert mol.GetStringData(ANNOTATION_MIRROR_TAGS_TAG) == ANNOTATION_IDS_TAG
    assert sum(1 for a in mol.GetAtoms() if a.HasData(ANNOTATION_IDS_TAG)) == 6


def test_clear_atom_mirror_keeps_data_the_mirror_does_not_own():
    from vallis.chem.annotation import ANNOTATION_MIRROR_TAGS_TAG, clear_atom_mirror

    mol = _read("1crn.pdb")
    for atom in mol.GetAtoms():
        atom.SetStringData("other", "kept")
        atom.SetIntData("vallis.site", 5)
    mol.SetStringData(ANNOTATION_MIRROR_TAGS_TAG, "other vallis.site")
    clear_atom_mirror(mol)
    assert all(a.GetStringData("other") == "kept" for a in mol.GetAtoms())
    assert all(a.GetIntData("vallis.site") == 5 for a in mol.GetAtoms())
    assert not mol.HasData(ANNOTATION_MIRROR_TAGS_TAG)


def _perceived_hints():
    """The interaction hints of 6LU7 (protein against its HETATM ligand), with their molecules."""
    from openeye import oechem

    mol = _read("6LU7.pdb")
    protein = oechem.OEGraphMol()
    ligand = oechem.OEGraphMol()

    class Het(oechem.OEUnaryAtomPred):
        def __init__(self, ligand):
            oechem.OEUnaryAtomPred.__init__(self)
            self.ligand = ligand

        def __call__(self, atom):
            residue = oechem.OEAtomGetResidue(atom)
            het = residue.IsHetAtom() and residue.GetName().strip() != "HOH"
            return het if self.ligand else not residue.IsHetAtom()

        def CreateCopy(self):
            copy = Het(self.ligand)
            copy.__disown__()
            return copy

    oechem.OESubsetMol(protein, mol, Het(False))
    oechem.OESubsetMol(ligand, mol, Het(True))
    container = oechem.OEInteractionHintContainer(protein, ligand)
    assert oechem.OEPerceiveInteractionHints(container)
    return protein, ligand, container, list(container.GetInteractions())


def test_interaction_hints_are_matched_by_key():
    from vallis.chem.annotation import (
        AnnotationSet,
        InteractionAnnotation,
        annotations_for_hint,
        find_hint,
        find_hint_index,
        interaction_target,
    )

    _protein, _ligand, container, hints = _perceived_hints()
    assert len(hints) >= 2
    s = AnnotationSet()
    s.add(InteractionAnnotation.for_target(interaction_target(hints[0])))
    found = annotations_for_hint(s, hints[0])
    assert [type(a) for a in found] == [InteractionAnnotation]
    assert [a.get_id() for a in s.for_interaction(hints[0])] == [found[0].get_id()]
    assert find_hint_index(container, s.get("a1")) == 0
    hint = find_hint(container, s.get("a1"))
    assert hint is not None
    assert hint.GetInteractionType().GetName() == found[0].get_type()


def test_other_hints_and_unrelated_annotations_do_not_match():
    from vallis.chem.annotation import (
        Annotation,
        AnnotationSet,
        InteractionAnnotation,
        annotations_for_hint,
        find_hint,
        find_hint_index,
        interaction_target,
    )

    _protein, _ligand, container, hints = _perceived_hints()
    first = interaction_target(hints[0])
    other = next(h for h in hints[1:] if interaction_target(h) != first)
    s = AnnotationSet()
    s.add(InteractionAnnotation.for_target(first))
    assert annotations_for_hint(s, other) == []
    assert s.for_interaction(other) == []

    note = Annotation("note")
    note.add_target(_target_atom(3, "SG"))
    assert find_hint_index(container, note) == -1
    assert find_hint(container, note) is None


def _target_atom(number, atom_name):
    from vallis.chem.annotation import Target

    return Target.of_atom(_atom_key(number, atom_name))


def test_interaction_key_ignores_atom_order_within_a_side():
    from vallis.chem.annotation import (
        AnnotationSet,
        AtomKeyVector,
        InteractionAnnotation,
        annotations_for_hint,
        interaction_target,
    )

    _protein, _ligand, _container, hints = _perceived_hints()
    # Most hints have one atom per side, where reversing is a no-op; pick one with several.
    hint = next(
        h
        for h in hints
        if len(interaction_target(h).begin_atoms) > 1 and len(interaction_target(h).end_atoms) > 1
    )
    target = interaction_target(hint)
    target.begin_atoms = AtomKeyVector(list(reversed(list(target.begin_atoms))))
    target.end_atoms = AtomKeyVector(list(reversed(list(target.end_atoms))))
    s = AnnotationSet()
    s.add(InteractionAnnotation.for_target(target))
    assert len(annotations_for_hint(s, hint)) == 1


def test_find_hint_matches_only_the_subject_interaction():
    from vallis.chem.annotation import (
        ROLE_CONTEXT,
        Annotation,
        InteractionAnnotation,
        find_hint,
        find_hint_index,
        interaction_target,
    )

    _protein, _ligand, container, hints = _perceived_hints()
    first = interaction_target(hints[0])
    other = next(i for i, h in enumerate(hints) if i > 0 and interaction_target(h) != first)
    # A scan over every INTERACTION target would return hint 0 through the context target.
    annotation = InteractionAnnotation.for_target(interaction_target(hints[other]))
    annotation.add_target(interaction_target(hints[0], ROLE_CONTEXT))
    assert find_hint_index(container, annotation) == other
    found = find_hint(container, annotation)
    assert found is not None
    assert interaction_target(found) == interaction_target(hints[other])

    note = Annotation("note")
    note.add_target(interaction_target(hints[0], ROLE_CONTEXT))
    assert find_hint_index(container, note) == -1
    assert find_hint(container, note) is None


def test_interaction_target_role_argument():
    from vallis.chem.annotation import (
        ROLE_CONTEXT,
        ROLE_PARTNER,
        ROLE_SUBJECT,
        Annotation,
        interaction_target,
    )

    _protein, _ligand, _container, hints = _perceived_hints()
    assert interaction_target(hints[0]).role == ROLE_SUBJECT
    for role in (ROLE_PARTNER, ROLE_CONTEXT, "custom"):
        target = interaction_target(hints[0], role)
        assert target.role == role
        assert target.interaction_type == hints[0].GetInteractionType().GetName()
        note = Annotation("note")
        note.add_target(target)
        assert [t.role for t in note.get_targets()] == [role]
    with pytest.raises(TypeError):
        interaction_target(hints[0], 3)
