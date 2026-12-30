"""Annotations from mmCIF and PDB headers."""

from pathlib import Path

import pytest

DATA_DIR = Path(__file__).resolve().parents[2] / "data"


def read_molecule(name: str):
    from openeye import oechem

    mol = oechem.OEGraphMol()
    stream = oechem.oemolistream(str(DATA_DIR / name))
    assert oechem.OEReadMolecule(stream, mol)
    return mol


def test_6lu7_header_gives_the_covalent_link():
    from vallis.chem.annotation import (
        AnnotationSet,
        ConnectionAnnotation,
        annotate_from_header,
    )

    s = AnnotationSet()
    ids = list(annotate_from_header(read_molecule("6LU7.pdb"), s))
    assert ids
    assert len(ids) == len(s)
    assert all(i in s for i in ids)

    covalent = s.find(kind="connection", type="covalent")
    links = [
        a
        for a in covalent
        if [
            (t.atom.residue.chain, t.atom.residue.number, t.atom.atom_name) for t in a.get_targets()
        ]
        == [("A", 145, "SG"), ("C", 5, "C20")]
    ]
    assert len(links) == 1
    assert isinstance(links[0], ConnectionAnnotation)
    assert links[0].get_provenance().source == "PDB"
    assert links[0].get_provenance().record_id == "6LU7"


def test_2rh1_mmcif_header_maps_the_entity():
    from vallis.chem.annotation import AnnotationSet, annotate_from_header

    s = AnnotationSet()
    annotate_from_header(read_molecule("mmcif/2rh1.cif.gz"), s)
    assert s.has_sequence_map("entity:1", "A")
    engineered = [a for a in s.find(kind="variant") if a.get_origin() == "engineered"]
    assert len(engineered) == 3
    assert {a.get_provenance().source for a in s} == {"mmCIF"}


def test_headerless_molecule_adds_nothing():
    from vallis.chem.annotation import AnnotationSet, annotate_from_header

    s = AnnotationSet()
    assert list(annotate_from_header(read_molecule("STI_ideal.sdf"), s)) == []
    assert len(s) == 0


def test_conflicting_entity_reference_raises_value_error_and_keeps_the_set():
    from vallis.chem.annotation import AnnotationSet, ReferenceSequence, annotate_from_header

    s = AnnotationSet()
    other = ReferenceSequence()
    other.id = "entity:1"
    other.sequence = "ACDE"
    s.add_reference(other)
    with pytest.raises(ValueError):
        annotate_from_header(read_molecule("mmcif/1crn.cif.gz"), s)
    assert len(s) == 0
    assert [r.sequence for r in s.references()] == ["ACDE"]
