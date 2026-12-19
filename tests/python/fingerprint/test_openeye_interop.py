"""Tests for OpenEye fingerprint interop."""

import pytest


def _with_source_type(fp, source_type: str):
    """Return a copy of a fingerprint whose spec carries another source_type.

    ``Fingerprint.spec`` returns a copy, so the spec is edited and the
    fingerprint rebuilt from it rather than changed in place.
    """
    from vallis.chem import fingerprint

    spec = fp.spec
    spec.source_type = source_type
    return fingerprint.Fingerprint(spec, fp.words.tolist())


def test_openeye_import_matches_openeye_tanimoto(aspirin_mol, ethanol_mol):
    from openeye import oegraphsim

    from vallis.chem import fingerprint

    similarity = pytest.importorskip("vallis.chem.similarity")

    oe_a = oegraphsim.OEFingerPrint()
    oe_b = oegraphsim.OEFingerPrint()
    assert oegraphsim.OEMakeCircularFP(oe_a, aspirin_mol)
    assert oegraphsim.OEMakeCircularFP(oe_b, ethanol_mol)

    fp_a = fingerprint.from_openeye(oe_a)
    fp_b = fingerprint.from_openeye(oe_b)

    assert similarity.compare(fp_a, fp_b, similarity.Metric.tanimoto()) == pytest.approx(
        oegraphsim.OETanimoto(oe_a, oe_b)
    )


def test_openeye_export_roundtrip(ethanol_mol):
    from openeye import oegraphsim

    from vallis.chem import fingerprint

    original = oegraphsim.OEFingerPrint()
    assert oegraphsim.OEMakeCircularFP(original, ethanol_mol)

    fp = fingerprint.from_openeye(original)
    exported = fingerprint.to_openeye(fp)

    assert oegraphsim.OEIsSameFPType(original, exported)
    assert oegraphsim.OETanimoto(original, exported) == pytest.approx(1.0)


def test_openeye_import_exposes_numeric_type_metadata(ethanol_mol):
    from openeye import oegraphsim

    from vallis.chem import fingerprint

    original = oegraphsim.OEFingerPrint()
    assert oegraphsim.OEMakeCircularFP(original, ethanol_mol)
    assert original.GetFPTypeBase() is not None

    fp = fingerprint.from_openeye(original)
    spec = fp.spec

    assert spec.has_source_type_id
    assert spec.source_type_id == original.GetFPTypeBase().GetFPType()


def test_openeye_export_uses_numeric_type_metadata_when_string_empty(ethanol_mol):
    from openeye import oegraphsim

    from vallis.chem import fingerprint

    original = oegraphsim.OEFingerPrint()
    assert oegraphsim.OEMakeCircularFP(original, ethanol_mol)

    fp = fingerprint.from_openeye(original)
    fp = _with_source_type(fp, "")

    exported = fingerprint.to_openeye(fp)

    assert oegraphsim.OEIsSameFPType(original, exported)
    assert oegraphsim.OETanimoto(original, exported) == pytest.approx(1.0)


def test_openeye_export_rejects_invalid_string_before_numeric_fallback(ethanol_mol):
    from openeye import oegraphsim

    from vallis.chem import fingerprint

    original = oegraphsim.OEFingerPrint()
    assert oegraphsim.OEMakeCircularFP(original, ethanol_mol)

    fp = fingerprint.from_openeye(original)
    fp = _with_source_type(fp, "not-a-valid-openeye-fingerprint-type")

    with pytest.raises(ValueError, match="could not be resolved"):
        fingerprint.to_openeye(fp)
