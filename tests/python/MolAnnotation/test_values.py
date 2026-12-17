"""Point3 and Blob, the value types shared by structure annotations."""


def test_module_imports_from_its_own_extension():
    from vallis.chem import MolAnnotation

    assert MolAnnotation.Point3(1.0, 2.0, 3.0).y == 2.0


def test_blob_round_trips_binary_bytes():
    from vallis.chem import MolAnnotation

    blob = MolAnnotation.Blob(b"\x00\xff\x10", "image/png")
    assert blob.GetBytes() == b"\x00\xff\x10"
    assert blob.mime_type == "image/png"


def test_blob_accepts_only_bytes():
    import pytest

    from vallis.chem import MolAnnotation

    with pytest.raises(TypeError):
        MolAnnotation.Blob("text", "text/plain")
    blob = MolAnnotation.Blob(b"", "text/plain")
    with pytest.raises(TypeError):
        blob.SetBytes("text")
    blob.SetBytes(b"ab")
    assert blob.GetBytes() == b"ab"
