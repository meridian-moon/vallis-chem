"""Point3, Blob and Value, the value types shared by structure annotations."""

import pytest


def test_module_imports_from_its_own_extension():
    from vallis.chem import annotation

    assert annotation.Point3(1.0, 2.0, 3.0).y == 2.0


def test_blob_round_trips_binary_bytes():
    from vallis.chem import annotation

    blob = annotation.Blob(b"\x00\xff\x10", "image/png")
    assert blob.get_bytes() == b"\x00\xff\x10"
    assert blob.mime_type == "image/png"


def test_blob_accepts_only_bytes():
    from vallis.chem import annotation

    with pytest.raises(TypeError):
        annotation.Blob("text", "text/plain")
    blob = annotation.Blob(b"", "text/plain")
    with pytest.raises(TypeError):
        blob.set_bytes("text")
    blob.set_bytes(b"ab")
    assert blob.get_bytes() == b"ab"


@pytest.mark.parametrize("obj", [True, 3, 8.3, "text", [1, "a", [2.5]]])
def test_native_values_round_trip(obj):
    from vallis.chem.annotation import from_value, to_value

    back = from_value(to_value(obj))
    assert back == obj and type(back) is type(obj)


def test_bool_is_not_converted_to_integer():
    from vallis.chem.annotation import ValueKind_BOOL, to_value

    assert to_value(True).kind() == ValueKind_BOOL


def test_molecule_value_returns_a_new_oemol():
    from openeye import oechem

    from vallis.chem.annotation import from_value, to_value

    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CCO")
    out = from_value(to_value(mol))
    assert isinstance(out, oechem.OEMol) and out.NumAtoms() == 3


def test_empty_molecule_is_rejected():
    from openeye import oechem

    from vallis.chem.annotation import to_value

    with pytest.raises(ValueError, match="empty molecules"):
        to_value(oechem.OEMol())


def test_query_molecule_is_rejected():
    from openeye import oechem

    from vallis.chem.annotation import to_value

    qmol = oechem.OEQMol()
    oechem.OEParseSmarts(qmol, "[#6]~[#8]")
    with pytest.raises(ValueError, match="query molecules"):
        to_value(qmol)


def test_unsupported_type_raises_type_error():
    from vallis.chem.annotation import to_value

    with pytest.raises(TypeError):
        to_value({"a": 1})


def test_bytes_point_and_blob_conversions():
    from vallis.chem.annotation import Blob, Point3, from_value, to_value

    with pytest.raises(TypeError, match="use Blob"):
        to_value(b"raw")
    assert from_value(to_value(Point3(1.0, 2.0, 3.0))).z == 3.0
    assert from_value(to_value(Blob(b"\x00a", "x/y"))).get_bytes() == b"\x00a"
    assert from_value(to_value((1, 2))) == [1, 2]


def test_value_vector_element_is_an_owned_copy():
    import gc

    from vallis.chem import annotation

    values = annotation.ValueVector()
    values.push_back(annotation.Value.from_int(7))
    element = values[0]
    assert element.thisown
    del values
    gc.collect()
    assert element.as_int() == 7
