"""Keys, provenance and targets."""

import gc

from openeye import oechem


def _crambin():
    from vallis.chem import annotation  # noqa: F401  (loads the OpenEye runtime first)

    mol = oechem.OEGraphMol()
    ifs = oechem.oemolistream("tests/data/1crn.pdb")
    assert oechem.OEReadMolecule(ifs, mol)
    return mol


def test_atom_target_keeps_the_atom_name():
    from vallis.chem import annotation

    mol = _crambin()
    atom = mol.GetAtom(oechem.OEHasAtomIdx(0))
    key = annotation.atom_key_of(atom)
    target = annotation.Target.of_atom(key, annotation.ROLE_SUBJECT)
    assert target.atom.atom_name == "N"
    assert target.atom.residue.chain == "A"
    assert target.atom.residue.name == "THR"


def test_target_survives_its_list():
    from vallis.chem import annotation

    targets = annotation.TargetVector()
    targets.push_back(annotation.Target.of_component("A", annotation.ROLE_SUBJECT))
    target = targets[0]
    del targets
    gc.collect()
    assert target.component == "A"


def test_role_constants_are_strings():
    from vallis.chem import annotation

    assert annotation.ROLE_REACTIVE_ATOM == "REACTIVE_ATOM"


def test_malformed_target_raises_value_error():
    import pytest

    from vallis.chem import annotation

    with pytest.raises(ValueError):
        annotation.Target.reference_range("r", 12, 10, annotation.ROLE_SUBJECT).check()


def test_provenance_empty_and_equality():
    from vallis.chem import annotation

    p = annotation.Provenance()
    assert p.empty()
    p.source = "x"
    assert not p.empty()
    assert p != annotation.Provenance()


def _atom_key():
    from vallis.chem import annotation

    mol = _crambin()
    return annotation.atom_key_of(mol.GetAtom(oechem.OEHasAtomIdx(0)))


def _garbage():
    return [bytearray(1024) for _ in range(2000)]


def test_atom_field_is_an_owned_copy():
    from vallis.chem import annotation

    target = annotation.Target.of_atom(_atom_key(), annotation.ROLE_SUBJECT)
    child = target.atom
    assert child.thisown
    del target
    gc.collect()
    _garbage()
    assert child.atom_name == "N"


def test_residue_field_is_an_owned_copy():
    key = _atom_key()
    child = key.residue
    assert child.thisown
    del key
    gc.collect()
    _garbage()
    assert child.name == "THR"


def test_point_field_is_an_owned_copy():
    from vallis.chem import annotation

    target = annotation.Target.of_point(annotation.Point3(1.0, 2.0, 3.0), annotation.ROLE_SUBJECT)
    child = target.point
    assert child.thisown
    del target
    gc.collect()
    _garbage()
    assert (child.x, child.y, child.z) == (1.0, 2.0, 3.0)


def test_vector_element_is_an_owned_copy():
    from vallis.chem import annotation

    targets = annotation.TargetVector()
    targets.push_back(annotation.Target.of_component("A", annotation.ROLE_SUBJECT))
    element = targets[0]
    assert element.thisown
    del targets
    gc.collect()
    _garbage()
    assert element.component == "A"


def test_mutating_a_copy_leaves_the_parent_alone():
    from vallis.chem import annotation

    target = annotation.Target.of_atom(_atom_key(), annotation.ROLE_SUBJECT)
    child = target.atom
    child.atom_name = "ZZ"
    assert target.atom.atom_name == "N"
    key = _atom_key()
    key.residue.name = "ALA"
    assert key.residue.name == "THR"


def test_setting_a_field_still_works():
    from vallis.chem import annotation

    target = annotation.Target.of_atom(_atom_key(), annotation.ROLE_SUBJECT)
    other = _atom_key()
    other.atom_name = "CA"
    target.atom = other
    assert target.atom.atom_name == "CA"
