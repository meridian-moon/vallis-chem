"""Chain break detection."""


def test_intact_crambin_has_no_chain_breaks(crambin):
    from vallis.chem.annotation import AnnotationSet, annotate_chain_breaks

    annotations = AnnotationSet()
    assert list(annotate_chain_breaks(annotations, crambin)) == []
    assert annotations.size() == 0
