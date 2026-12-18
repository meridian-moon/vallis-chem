"""Tests for reading and writing annotation sets as JSON."""

import json

import pytest


def _catalytic_set():
    from vallis.chem.MolAnnotation import AnnotationSet, AtomKey, ResidueKey, SiteAnnotation

    s = AnnotationSet()
    cys = ResidueKey()
    cys.chain = "A"
    cys.number = 145
    cys.name = "CYS"
    atom = AtomKey()
    atom.residue = cys
    atom.atom_name = "SG"
    s.Add(SiteAnnotation.Catalytic(cys, atom))
    return s


def test_to_json_from_json_round_trip_in_python():
    from vallis.chem.MolAnnotation import AnnotationSet, SiteAnnotation

    back = AnnotationSet.from_json(_catalytic_set().to_json())
    assert isinstance(next(iter(back)), SiteAnnotation)
    assert back.Get("a1").GetSiteType() == "catalytic"


def test_document_shape():
    doc = json.loads(_catalytic_set().to_json())
    assert doc["schema"] == "vallis.annotations"
    assert doc["schema_version"] == 1
    assert doc["annotations"][0]["kind"] == "site"


def test_write_options_apply():
    from vallis.chem.MolAnnotation import JsonWriteOptions, StringVector

    options = JsonWriteOptions()
    options.kinds = StringVector(["region"])
    options.indent = 2
    text = _catalytic_set().to_json(options)
    assert json.loads(text)["annotations"] == []
    assert "\n  " in text


def test_module_functions_match_the_methods():
    from vallis.chem import MolAnnotation as ma

    s = _catalytic_set()
    assert ma.to_json(s) == s.to_json()
    assert len(ma.from_json(ma.to_json(s))) == 1
    assert ma.ANNOTATION_JSON_SCHEMA == "vallis.annotations"
    assert ma.ANNOTATION_JSON_SCHEMA_VERSION == 1


def test_bad_document_raises_value_error():
    from vallis.chem.MolAnnotation import AnnotationSet

    with pytest.raises(ValueError, match=r"^schema: "):
        AnnotationSet.from_json(
            '{"schema":"x","schema_version":1,"references":[],"sequence_maps":[],"annotations":[]}'
        )
    with pytest.raises(ValueError, match=r"^\$: "):
        AnnotationSet.from_json("not json")


def test_file_round_trip_and_file_errors(tmp_path):
    from vallis.chem.MolAnnotation import read_json, write_json

    path = tmp_path / "set.json"
    write_json(str(path), _catalytic_set())
    assert len(read_json(str(path))) == 1
    with pytest.raises(RuntimeError, match="cannot read "):
        read_json(str(tmp_path / "missing.json"))
    with pytest.raises(RuntimeError, match="cannot write "):
        write_json(str(tmp_path / "no_dir" / "set.json"), _catalytic_set())
