"""Tests for sequence maps."""

import gc

import pytest


def _key(number, chain="A"):
    from vallis.chem.MolAnnotation import ResidueKey

    key = ResidueKey()
    key.chain = chain
    key.number = number
    return key


def _set_with_reference():
    from vallis.chem.MolAnnotation import AnnotationSet, ReferenceSequence

    s = AnnotationSet()
    r = ReferenceSequence()
    r.id = "r"
    r.sequence = "M" * 30
    s.AddReference(r)
    return s


def test_map_from_pairs_is_added_and_looked_up():
    from vallis.chem.MolAnnotation import sequence_map_from_pairs

    s = _set_with_reference()
    s.AddSequenceMap(sequence_map_from_pairs("r", "A", [(10, _key(1)), (11, _key(2))]))
    m = s.GetSequenceMap("r", "A")
    assert m.ReferenceToConstruct(11) == 2
    assert m.ReferenceToConstruct(12) == -1
    assert m.ResidueToReference(_key(1)) == 10
    assert len(s.GetSequenceMaps("r")) == 1
    assert s.HasSequenceMap("r", "A")


def test_unknown_reference_and_missing_map_raise():
    from vallis.chem.MolAnnotation import AnnotationSet, sequence_map_from_pairs

    with pytest.raises(ValueError, match="unknown reference"):
        AnnotationSet().AddSequenceMap(sequence_map_from_pairs("r", "A", [(1, _key(1))]))
    with pytest.raises(IndexError):
        _set_with_reference().GetSequenceMap("r", "A")
    with pytest.raises(ValueError):
        sequence_map_from_pairs("r", "A", [(2, _key(1)), (1, _key(2))])


def test_residue_query_goes_through_the_map_and_json_round_trips():
    from vallis.chem.MolAnnotation import (
        AnnotationSet,
        RegionAnnotation,
        sequence_map_from_pairs,
    )

    s = _set_with_reference()
    s.AddSequenceMap(sequence_map_from_pairs("r", "A", [(10, _key(1)), (11, _key(2))]))
    s.Add(RegionAnnotation.Domain("r", 11, 12, "d"))
    assert len(s.ForResidue(_key(2))) == 1
    assert s.ForResidue(_key(1)) == []
    back = AnnotationSet.from_json(s.to_json())
    assert back.GetSequenceMap("r", "A").SameContent(s.GetSequenceMap("r", "A"))
    assert len(back.ForResidue(_key(2))) == 1


def test_map_parts_survive_their_parent():
    from vallis.chem.MolAnnotation import sequence_map_from_pairs

    m = sequence_map_from_pairs("r", "A", [(10, _key(1)), (12, _key(2))])
    runs = m.GetRuns()
    residues = m.GetResidues()
    first = runs[0]
    residue = residues[0]
    del m, runs, residues
    gc.collect()
    assert first.reference_begin == 10
    assert residue.observed
    assert residue.key.number == 1


def _mpro_set():
    from pathlib import Path

    from vallis.chem.MolAnnotation import AnnotationSet, ReferenceSequence

    fasta = Path("tests/data/sequences/P0DTD1.fasta").read_text().splitlines()
    reference = ReferenceSequence()
    reference.id = "UniProtKB:P0DTD1"
    reference.sequence = "".join(line for line in fasta if not line.startswith(">"))
    s = AnnotationSet()
    s.AddReference(reference)
    return s


def _read_6lu7():
    from openeye import oechem

    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(oechem.oemolistream("tests/data/6LU7.pdb"), mol)
    return mol


def test_align_to_reference_maps_mpro_inside_the_polyprotein():
    from vallis.chem.MolAnnotation import align_to_reference

    s = _mpro_set()
    m = align_to_reference(s, "UniProtKB:P0DTD1", _read_6lu7(), "A")
    assert m.ConstructToReference(1) == 3264
    assert m.ConstructToReference(306) == 3569
    assert m.GetIdentity() == 1.0
    assert s.HasSequenceMap("UniProtKB:P0DTD1", "A")


def test_align_to_reference_options_and_errors():
    from vallis.chem.MolAnnotation import AlignmentOptions, align_to_reference

    options = AlignmentOptions()
    assert options.min_identity == 0.9
    assert options.min_coverage == 0.5
    assert (options.gap_open, options.gap_extend) == (10, 1)
    options.min_coverage = 1.1
    with pytest.raises(ValueError, match="coverage"):
        align_to_reference(_mpro_set(), "UniProtKB:P0DTD1", _read_6lu7(), "A", options)
    with pytest.raises(ValueError, match="unknown reference"):
        align_to_reference(_mpro_set(), "nope", _read_6lu7(), "A")
    with pytest.raises(ValueError, match="has no protein residues"):
        align_to_reference(_mpro_set(), "UniProtKB:P0DTD1", _read_6lu7(), "Z")


def test_align_to_reference_design_unit_component():
    from openeye import oechem

    from vallis.chem.MolAnnotation import align_to_reference

    ligand, protein, water, other = (oechem.OEGraphMol() for _ in range(4))
    assert oechem.OESplitMolComplex(ligand, protein, water, other, _read_6lu7())
    du = oechem.OEDesignUnit(protein, ligand)
    s = _mpro_set()
    m = align_to_reference(s, "UniProtKB:P0DTD1", du, "protein", "A")
    assert m.GetComponent() == "protein"
    assert s.HasSequenceMap("UniProtKB:P0DTD1", "A", "protein")
    with pytest.raises(ValueError, match="no component"):
        align_to_reference(s, "UniProtKB:P0DTD1", du, "nothing", "A")


def test_annotate_sequence_differences_adds_typed_annotations():
    from vallis.chem.MolAnnotation import (
        ORIGIN_ENGINEERED,
        ORIGIN_UNCLASSIFIED,
        SEGMENT_REFERENCE,
        ConstructResidue,
        DifferenceOptions,
        Provenance,
        Run,
        RunType_MATCH,
        SegmentAnnotation,
        SequenceMap,
        VariantAnnotation,
        annotate_sequence_differences,
    )

    s = _set_with_reference()
    residues = []
    for number, code in enumerate("MMMTMM", start=1):
        residue = ConstructResidue()
        residue.code = code
        residue.observed = True
        residue.key = _key(number)
        residues.append(residue)
    run = Run()
    run.type = RunType_MATCH
    run.reference_begin = 5
    run.construct_begin = 1
    run.length = 6
    m = SequenceMap("r", "A", "", [run], residues)

    options = DifferenceOptions()
    assert options.origin == ORIGIN_UNCLASSIFIED
    options.origin = ORIGIN_ENGINEERED
    provenance = Provenance()
    provenance.source = "test"
    options.provenance = provenance
    ids = list(annotate_sequence_differences(s, m, options))

    assert len(ids) == 2
    segment = s.Get(ids[0])
    assert isinstance(segment, SegmentAnnotation)
    assert segment.GetSegmentType() == SEGMENT_REFERENCE
    assert (segment.GetSourceBegin(), segment.GetSourceEnd()) == (5, 10)
    variant = s.Get(ids[1])
    assert isinstance(variant, VariantAnnotation)
    assert variant.GetReferenceResidues() == "M"
    assert variant.GetObservedResidues() == "T"
    assert variant.GetOrigin() == ORIGIN_ENGINEERED
    assert variant.GetProvenance().source == "test"
    assert [k.number for k in variant.ObservedResidueKeys()] == [4]
    kept = options.provenance
    del options
    gc.collect()
    assert kept.source == "test"


def test_find_motifs_in_references_and_errors():
    from vallis.chem.MolAnnotation import (
        AnnotationSet,
        MotifOptions,
        MotifSyntax_REGEX,
        ReferenceSequence,
        RegionAnnotation,
        find_motifs,
        prosite_to_regex,
    )

    assert prosite_to_regex("<M-{P}-x.") == "^M[^P]."
    s = AnnotationSet()
    reference = ReferenceSequence()
    reference.id = "r"
    reference.sequence = "NNTT"
    s.AddReference(reference)
    options = MotifOptions()
    options.label = "sequon"
    ids = list(find_motifs(s, "N-x-T", options))
    assert len(ids) == 2
    region = s.Get(ids[1])
    assert isinstance(region, RegionAnnotation)
    assert region.GetPattern() == "N-x-T"
    assert region.GetLabel() == "sequon"
    target = region.GetTargets()[0]
    assert (target.reference_id, target.begin, target.end) == ("r", 2, 4)

    with pytest.raises(ValueError, match="invalid PROSITE pattern: C-"):
        prosite_to_regex("C-?")
    regex = MotifOptions()
    regex.syntax = MotifSyntax_REGEX
    with pytest.raises(ValueError, match=r"C\("):
        find_motifs(s, "C(", regex)
    chain = MotifOptions()
    chain.chain = "Z"
    with pytest.raises(ValueError, match="no sequence map for chain Z"):
        find_motifs(s, "N-x-T", chain)
    assert s.Size() == 2
