"""Tests for the sequence aligner."""


def test_identical_sequences_give_one_match_run():
    from vallis.chem.MolAnnotation import RunType_MATCH, align_sequences

    runs = align_sequences("MKVLAT", "MKVLAT")
    assert len(runs) == 1
    assert runs[0].type == RunType_MATCH
    assert (runs[0].reference_begin, runs[0].construct_begin, runs[0].length) == (1, 1, 6)


def test_global_mode_and_runs_survive_their_parent():
    import gc

    from vallis.chem.MolAnnotation import (
        AlignmentMode_GLOBAL,
        RunType_REFERENCE_ONLY,
        align_sequences,
    )

    runs = align_sequences("AAAAMKVLAT", "MKVLAT", AlignmentMode_GLOBAL)
    first = runs[0]
    del runs
    gc.collect()
    assert first.type == RunType_REFERENCE_ONLY
    assert first.length == 4
    assert first.construct_begin == -1
