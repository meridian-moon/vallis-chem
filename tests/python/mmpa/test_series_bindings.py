"""The binding exposes the series types, reads and query records under the _mmpa_ext names.

oemmpa tested its raw binding apart from its facade; here the SWIG classes are
the public classes, so these tests call the snake_case methods directly.
"""

from __future__ import annotations

import gc
import inspect
import itertools
import sys
import threading
import weakref
from pathlib import Path

import pytest

from vallis.chem import _mmpa, mmpa

# tests/python is not a package, and site-packages ships an unrelated ``tests``
# package that wins the dotted lookup, so the shared fixture is imported the way
# test_series_oracle.py imports _series_oracle.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _series_fixture import CREATED_STEREOCENTRE  # type: ignore[import-not-found]


def _phenyl_raw_analyzer():
    analyzer = _mmpa.Analyzer()
    analyzer.add_molecule("c1ccccc1", "benzene")
    analyzer.add_molecule("Oc1ccccc1", "phenol")
    analyzer.add_molecule("Cc1ccccc1", "toluene")
    analyzer.analyze()
    return analyzer


def _substituted_benzene_store():
    """Build an in-memory store holding a few dozen series per cut count.

    :returns: A ``DuckDBStore`` populated from disubstituted benzenes.
    """
    analyzer = _mmpa.Analyzer()
    groups = ["C", "O", "N", "F", "Cl", "CC", "OC", "CO", "CN", "Br"]
    for index, (left, right) in enumerate(itertools.combinations_with_replacement(groups, 2)):
        analyzer.add_molecule(f"{left}c1ccc({right})cc1", f"cmpd{index}")
    analyzer.analyze()
    return _mmpa.DuckDBStore().save_analyzer(analyzer)


def test_binding_exposes_the_series_types_and_the_selection_defaults():
    for name in ("Series", "SeriesMember", "SeriesSelection", "SeriesList", "SeriesMemberVector"):
        assert hasattr(_mmpa, name), name
    # Internal ordering helper must not leak into the binding.
    assert not hasattr(_mmpa, "order_atoms_for_label_stable_rendering")
    # Nor may the index's cache lock: a proxy for it would hand out a raw
    # std::mutex, so both the proxy class and its raw constructor stay absent.
    assert not hasattr(_mmpa, "CacheMutex")
    assert not hasattr(_mmpa._mmpa_ext, "new_CacheMutex")
    selection = _mmpa.SeriesSelection()
    assert selection.min_series_length == 2
    assert selection.max_variable_heavy_atoms == 0
    assert selection.min_constant_heavy_atoms == 0
    assert selection.cut_count == 0
    assert selection.constant == ""
    selection.max_variable_heavy_atoms = 12
    assert selection.max_variable_heavy_atoms == 12


def test_raw_analyzer_reports_series_with_members_and_external_ids():
    analyzer = _phenyl_raw_analyzer()
    assert analyzer.produces_series() is True
    series = [s for s in analyzer.get_series() if s.get_constant_smiles() == "[*:1]c1ccccc1"]
    assert len(series) == 1
    phenyl = series[0]
    assert phenyl.get_series_id() == 0
    assert phenyl.get_cut_count() == 1
    assert phenyl.get_constant_heavy_atom_count() == 6
    assert phenyl.size() == 3
    members = list(phenyl.get_members())
    assert [m.get_variable_smiles() for m in members] == ["[*:1]C", "[*:1]O", "[*:1][H]"]
    assert [m.get_heavy_atom_count() for m in members] == [1, 1, 0]
    assert [list(m.get_molecule_ids()) for m in members] == [[3], [2], [1]]
    assert [list(m.get_external_ids()) for m in members] == [["toluene"], ["phenol"], ["benzene"]]


def test_raw_mcs_analyzer_reports_no_series():
    analyzer = _mmpa.Analyzer("dmcss")
    analyzer.add_molecule("Cc1ccccc1", "toluene")
    analyzer.add_molecule("Oc1ccccc1", "phenol")
    analyzer.analyze()
    assert analyzer.produces_series() is False
    assert len(analyzer.get_series()) == 0


def test_raw_store_reads_series_and_summary_fields(tmp_path):
    analyzer = _phenyl_raw_analyzer()
    store = _mmpa.DuckDBStore(str(tmp_path / "series.duckdb"))
    store.save_analyzer(analyzer)

    stored = list(store.get_series())
    assert store.get_series_count() == len(stored)
    phenyl = next(s for s in stored if s.get_constant_smiles() == "[*:1]c1ccccc1")
    assert phenyl.get_series_id() > 0
    assert [list(m.get_external_ids()) for m in phenyl.get_members()] == [
        ["toluene"],
        ["phenol"],
        ["benzene"],
    ]

    selection = _mmpa.SeriesSelection()
    selection.min_series_length = 4
    assert len(store.get_series(selection)) == 0

    summary = store.get_summary()
    assert summary.get_num_series() == len(stored)
    assert summary.get_num_series_members() >= len(stored)
    assert summary.get_series_source() == "fragmentation"


def test_raw_store_series_read_sees_one_coherent_selection_under_mutation():
    # The read releases the GIL, so another thread can rewrite the selection while the
    # query runs: the cut count is read when the SQL parameters are bound and the
    # minimum length again for every grouped series. Each result must therefore reflect
    # a snapshot of one selection, never a mixture of the bounds in force at each read.
    store = _substituted_benzene_store()
    whole = {}
    for cut_count in (1, 2):
        coherent = _mmpa.SeriesSelection()
        coherent.cut_count = cut_count
        coherent.min_series_length = 2
        whole[cut_count] = len(store.get_series(coherent))
        coherent.min_series_length = 50
        assert len(store.get_series(coherent)) == 0
        # A torn read is only visible if dropping some series leaves a partial result.
        assert whole[cut_count] > 10, f"cut count {cut_count} yielded too few series to test"

    selection = _mmpa.SeriesSelection()
    selection.cut_count = 1
    selection.min_series_length = 2
    stop = threading.Event()

    def flip():
        while not stop.is_set():
            selection.cut_count = 2
            selection.min_series_length = 50
            selection.cut_count = 1
            selection.min_series_length = 2

    mutator = threading.Thread(target=flip)
    mutator.start()
    incoherent = []
    try:
        for _ in range(200):
            result = store.get_series(selection)
            cut_counts = {s.get_cut_count() for s in result}
            if len(cut_counts) > 1:
                incoherent.append(f"one result mixed cut counts {sorted(cut_counts)}")
            elif cut_counts:
                cut_count = cut_counts.pop()
                if cut_count not in whole:
                    incoherent.append(f"a result carried cut count {cut_count}")
                elif len(result) != whole[cut_count]:
                    incoherent.append(
                        f"cut count {cut_count} returned {len(result)} series, neither "
                        f"the {whole[cut_count]} of one bound nor the none of the other"
                    )
    finally:
        stop.set()
        mutator.join(timeout=30)
    assert not mutator.is_alive()
    assert not incoherent, incoherent[:5]


def _interleaving_raw_store():
    """Five para-substituted cores realizing H, F, Cl and Br with the spec 11.2 values."""
    analyzer = _mmpa.Analyzer()
    cores = ["C", "CC", "OC", "N", "C#N"]
    bromine = [4.0, 2.5, 1.5, 0.5, 3.0]
    for index, core in enumerate(cores):
        tag = f"s{index + 1}"
        # Ring first, so the ring bonds to the core's first atom as in the substituted forms.
        analyzer.add_molecule(f"c1ccccc1{core}", f"{tag}-H")
        analyzer.add_molecule(f"Fc1ccc({core})cc1", f"{tag}-F")
        analyzer.add_molecule(f"Clc1ccc({core})cc1", f"{tag}-Cl")
        analyzer.add_molecule(f"Brc1ccc({core})cc1", f"{tag}-Br")
        analyzer.add_property(f"{tag}-H", "act", 3.0)
        analyzer.add_property(f"{tag}-F", "act", 2.0)
        analyzer.add_property(f"{tag}-Cl", "act", 1.0)
        analyzer.add_property(f"{tag}-Br", "act", bromine[index])
    analyzer.analyze()
    return _mmpa.DuckDBStore().save_analyzer(analyzer)


def test_binding_exposes_the_query_records_enums_and_vectors():
    for name in (
        "SubstituentRankingRequest",
        "SubstituentRanking",
        "SubstituentRankingEvidence",
        "SubstituentRankingResult",
        "SeriesSimilarityRequest",
        "SeriesSimilarity",
        "SeriesSimilarityEvidence",
        "SeriesSimilarityResult",
        "DoubleVector",
        "SubstituentRankingVector",
        "SubstituentRankingEvidenceVector",
        "SeriesSimilarityVector",
        "SeriesSimilarityEvidenceVector",
        "PropertyDirection_UNSPECIFIED",
        "PropertyDirection_HIGHER_IS_BETTER",
        "PropertyDirection_LOWER_IS_BETTER",
        "SimilarityMeasure_SPEARMAN",
        "SimilarityMeasure_CENTRED_RMSD",
        "canonicalize_query_rgroup",
        "spearman_correlation",
        "centred_rmsd",
    ):
        assert hasattr(_mmpa, name), name
    request = _mmpa.SubstituentRankingRequest()
    assert request.direction == _mmpa.PropertyDirection_UNSPECIFIED
    assert list(request.support_ladder) == [20, 10, 5]
    assert request.shorten is True
    assert request.min_query_length == 3
    assert request.selection.min_series_length == 2
    request.query_variable_smiles = ["[*:1]F", "[*:1]Cl"]
    request.query_values = [2.0, 1.0]
    request.support_ladder = [3, 1]
    request.selection.max_variable_heavy_atoms = 4
    assert list(request.query_values) == [2.0, 1.0]
    assert list(request.support_ladder) == [3, 1]
    assert request.selection.max_variable_heavy_atoms == 4
    similarity = _mmpa.SeriesSimilarityRequest()
    assert similarity.min_overlap == 3
    assert similarity.measure == _mmpa.SimilarityMeasure_SPEARMAN
    assert similarity.top == 0
    assert _mmpa.canonicalize_query_rgroup("C[*:1]").variable_smiles == "[*:1]C"
    assert _mmpa.spearman_correlation([3.0, 2.0, 1.0], [1.0, 2.0, 3.0]).rho == -1.0
    assert _mmpa.centred_rmsd([3.0, 2.0, 1.0], [4.0, 3.0, 2.0]) == 0.0


def test_raw_store_ranks_and_finds_similar_series():
    store = _interleaving_raw_store()
    request = _mmpa.SubstituentRankingRequest()
    request.property_name = "act"
    request.direction = _mmpa.PropertyDirection_HIGHER_IS_BETTER
    request.query_variable_smiles = ["[*:1][H]", "[*:1]F", "[*:1]Cl"]
    request.query_values = [3.0, 2.0, 1.0]
    request.support_ladder = [5]
    request.include_evidence = True
    result = store.rank_next_substituents(request)
    assert list(result.query_used) == ["[*:1][H]", "[*:1]F", "[*:1]Cl"]
    assert list(result.dropped) == []
    assert result.support_level == 5
    assert result.matched_series == 5
    candidates = list(result.candidates)
    assert len(candidates) == 1
    assert candidates[0].variable_smiles == "[*:1]Br"
    assert (candidates[0].support, candidates[0].wins) == (5, 1)
    assert candidates[0].fraction == 0.2
    evidence = list(result.evidence)
    assert len(evidence) == 20
    assert evidence[0].role == "query" and evidence[0].position == 1
    assert sum(1 for row in evidence if row.role == "candidate" and row.win) == 1

    similarity = _mmpa.SeriesSimilarityRequest()
    similarity.property_name = "act"
    similarity.query_variable_smiles = ["[*:1][H]", "[*:1]F", "[*:1]Cl"]
    similarity.query_values = [3.0, 2.0, 1.0]
    found = store.find_similar_series(similarity)
    assert found.query_size == 3
    matches = list(found.matches)
    assert len(matches) == 5  # Every core orders H > F > Cl like the query.
    assert all(match.has_spearman and match.spearman == 1.0 for match in matches)
    assert all(match.centred_rmsd == 0.0 for match in matches)


def test_raw_validation_failures_carry_the_documented_prefix():
    # The C++ std::invalid_argument reaches Python as ValueError directly, so no
    # translation of oemmpa's RuntimeError is left to the helpers.
    store = _interleaving_raw_store()
    request = _mmpa.SubstituentRankingRequest()
    request.property_name = "act"
    request.query_variable_smiles = ["[*:1][H]", "[*:1]F"]
    request.query_values = [3.0, 2.0]
    with pytest.raises(ValueError) as unspecified:
        store.rank_next_substituents(request)  # Direction left UNSPECIFIED.
    assert str(unspecified.value).startswith("invalid series query: ")
    assert "direction" in str(unspecified.value)
    similarity = _mmpa.SeriesSimilarityRequest()
    similarity.property_name = "absent"
    similarity.query_variable_smiles = ["[*:1][H]", "[*:1]F"]
    similarity.query_values = [3.0, 2.0]
    with pytest.raises(ValueError) as missing:
        store.find_similar_series(similarity)
    assert str(missing.value).startswith("invalid series query: ")
    assert "absent" in str(missing.value)


def test_raw_similarity_rejects_a_measure_outside_the_enum():
    # The binding hands `measure` over as a plain integer, so a raw caller can set a
    # value the enum never names; unrejected it would sort by the centred RMSD, which
    # the CENTRED_RMSD leg below separates from a blanket rejection of the field.
    store = _interleaving_raw_store()
    similarity = _mmpa.SeriesSimilarityRequest()
    similarity.property_name = "act"
    similarity.query_variable_smiles = ["[*:1][H]", "[*:1]F", "[*:1]Cl"]
    similarity.query_values = [3.0, 2.0, 1.0]
    similarity.measure = 2
    with pytest.raises(ValueError) as unknown:
        store.find_similar_series(similarity)
    assert str(unknown.value).startswith("invalid series query: ")
    assert "measure must be SPEARMAN or CENTRED_RMSD" in str(unknown.value)

    similarity.measure = _mmpa.SimilarityMeasure_CENTRED_RMSD
    assert store.find_similar_series(similarity).query_size == 3


def test_result_vectors_survive_the_result_object():
    # The store returns its result records by value, so reading a vector straight off
    # the temporary is the natural spelling. A vector that stayed a view into the freed
    # record would read as empty, which no caller can tell apart from "no candidates".
    # Every vector member of both result records is read off a temporary here, so the
    # test guards all six: query_used, dropped, candidates and evidence of the ranking
    # result, and matches and evidence of the similarity result.
    store = _interleaving_raw_store()
    request = _mmpa.SubstituentRankingRequest()
    request.property_name = "act"
    request.direction = _mmpa.PropertyDirection_HIGHER_IS_BETTER
    # No series carries an iodine member, so shortening drops the weakest R-group.
    request.query_variable_smiles = ["[*:1][H]", "[*:1]F", "[*:1]Cl", "[*:1]I"]
    request.query_values = [3.0, 2.0, 1.0, 0.5]
    request.support_ladder = [5]
    request.shorten = True
    request.min_query_length = 3
    request.include_evidence = True
    query_used = store.rank_next_substituents(request).query_used
    dropped = store.rank_next_substituents(request).dropped
    candidates = store.rank_next_substituents(request).candidates
    evidence = store.rank_next_substituents(request).evidence
    gc.collect()
    assert query_used == ("[*:1][H]", "[*:1]F", "[*:1]Cl")
    assert dropped == ("[*:1]I",)
    assert isinstance(candidates, _mmpa.SubstituentRankingVector)
    assert len(candidates) == 1
    assert candidates[0].variable_smiles == "[*:1]Br"
    assert isinstance(evidence, _mmpa.SubstituentRankingEvidenceVector)
    assert len(evidence) == 20
    assert {row.variable_smiles for row in evidence} == {
        "[*:1][H]",
        "[*:1]F",
        "[*:1]Cl",
        "[*:1]Br",
    }

    similarity = _mmpa.SeriesSimilarityRequest()
    similarity.property_name = "act"
    similarity.query_variable_smiles = ["[*:1][H]", "[*:1]F", "[*:1]Cl"]
    similarity.query_values = [3.0, 2.0, 1.0]
    similarity.include_evidence = True
    matches = store.find_similar_series(similarity).matches
    rows = store.find_similar_series(similarity).evidence
    gc.collect()
    assert isinstance(matches, _mmpa.SeriesSimilarityVector)
    assert len(matches) == 5
    assert all(match.has_spearman for match in matches)
    assert isinstance(rows, _mmpa.SeriesSimilarityEvidenceVector)
    assert len(rows) == 15  # Five series, each sharing all three query R-groups.
    assert {(row.variable_smiles, row.query_value) for row in rows} == {
        ("[*:1][H]", 3.0),
        ("[*:1]F", 2.0),
        ("[*:1]Cl", 1.0),
    }


def test_request_selection_views_keep_their_request_alive():
    # `request.selection` is a live view into the request's own memory, so it has to keep
    # that request alive. A view whose request has been freed reads and writes whatever
    # the allocator hands the next request, answering for a record it never saw.
    for request_type in (
        _mmpa.SubstituentRankingRequest,
        _mmpa.SeriesSimilarityRequest,
        _mmpa.SeriesNetworkRequest,
    ):
        name = request_type.__name__
        request = request_type()
        view = request.selection
        pinned = weakref.ref(request)
        del request
        gc.collect()
        assert pinned() is not None, name
        assert view.max_variable_heavy_atoms == 0, name

        stale = request_type().selection  # The request is a temporary: only the view is kept.
        stale.max_variable_heavy_atoms = 4
        gc.collect()
        fresh = []
        for _ in range(12):
            other = request_type()
            other.selection.max_variable_heavy_atoms = 99
            fresh.append(other)
        assert stale.max_variable_heavy_atoms == 4, name
        stale.max_variable_heavy_atoms = 7
        assert [other.selection.max_variable_heavy_atoms for other in fresh] == [99] * 12, name

        # Mutating through the view still reaches the request the view came from.
        live = request_type()
        live.selection.max_variable_heavy_atoms = 4
        assert live.selection.max_variable_heavy_atoms == 4, name


def test_concurrent_cold_readers_of_one_analyzer_agree():
    def build():
        analyzer = _mmpa.Analyzer()
        groups = ["C", "O", "N", "F", "Cl", "CC", "OC", "Br"]
        for index, (left, right) in enumerate(itertools.product(groups, groups)):
            analyzer.add_molecule(f"{left}c1ccc({right})cc1", f"m{index}")
        analyzer.analyze()
        return analyzer

    reference = build()
    expected_series = [(s.get_constant_smiles(), s.size()) for s in reference.get_series()]
    expected_pairs = len(reference.get_pairs())
    shared = build()  # Cold caches: the threads race on the first fill.
    barrier = threading.Barrier(4)
    failures = []

    def read():
        barrier.wait()
        for _ in range(10):
            if [
                (s.get_constant_smiles(), s.size()) for s in shared.get_series()
            ] != expected_series:
                failures.append("series")
            if len(shared.get_pairs()) != expected_pairs:
                failures.append("pairs")

    threads = [threading.Thread(target=read) for _ in range(4)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert failures == []


def test_store_exposes_the_refresh_timer_and_the_linked_duckdb_version(tmp_path):
    store = _mmpa.DuckDBStore()
    assert store.get_last_series_count_refresh_seconds() == -1.0
    store.save_analyzer(_phenyl_raw_analyzer())
    assert store.get_last_series_count_refresh_seconds() > 0.0
    version = mmpa.duckdb_library_version()
    assert version == _mmpa.DuckDBStore.get_library_version()
    assert version.startswith("v") or version[0].isdigit()
    # oemmpa's facade read the same figure off its raw store; here the store is
    # the class, and a file store measures its own refresh too.
    on_disk = mmpa.DuckDBStore(str(tmp_path / "facade.duckdb"))
    assert on_disk.get_last_series_count_refresh_seconds() == -1.0
    on_disk.save_analyzer(_phenyl_raw_analyzer())
    assert on_disk.get_last_series_count_refresh_seconds() > 0.0


def test_series_member_keeps_its_one_python_constructor_and_no_raw_label_vector():
    # The labelled C++ constructor and the raw enum-vector accessor stay out of
    # Python: a second constructor would turn __init__ into an *args dispatcher
    # with an overload no Python caller can satisfy.
    signature = inspect.signature(_mmpa.SeriesMember.__init__)
    assert list(signature.parameters) == [
        "self",
        "variable_smiles",
        "heavy_atom_count",
        "molecule_ids",
        "external_ids",
    ]
    assert not hasattr(_mmpa.SeriesMember, "get_enumeration_labels")
    member = _mmpa.SeriesMember("[*:1]C", 1, [3], ["toluene"])
    assert member.has_baseline_compound() is True
    analyzer = _phenyl_raw_analyzer()
    labelled = list(analyzer.get_series(_mmpa.SeriesSelection(include_up_enumerated=True)))
    observed = list(analyzer.get_series())
    assert [s.get_constant_smiles() for s in labelled] == [
        s.get_constant_smiles() for s in observed
    ]


def test_the_store_label_spelling_helpers_stay_out_of_the_binding():
    # The store's writer and reader, and the binding's get_enumeration_label_names
    # and SeriesList.to_dicts, share these two C++ functions' spellings so they
    # cannot drift; they are not part of the Python surface, so neither is a
    # binding name.
    for name in ("enumeration_label_name", "parse_enumeration_label"):
        assert not hasattr(_mmpa, name)
        assert not hasattr(_mmpa._mmpa_ext, name)


def _created_stereocentre_raw_analyzer():
    analyzer = _mmpa.Analyzer()
    for smiles, name in CREATED_STEREOCENTRE:
        analyzer.add_molecule(smiles, name)
    analyzer.analyze()
    return analyzer


def test_series_members_report_labels_as_the_store_spellings():
    analyzer = _created_stereocentre_raw_analyzer()
    names = set()
    for series in analyzer.get_series(_mmpa.SeriesSelection(include_up_enumerated=True)):
        for member in series.get_members():
            labels = list(member.get_enumeration_label_names())
            assert len(labels) == len(member.get_molecule_ids())
            assert member.has_baseline_compound() == ("none" in labels)
            names.update(labels)
    assert names == {"none", "constant-up", "variable-up"}
    baseline = {
        name
        for series in analyzer.get_series()
        for member in series.get_members()
        for name in member.get_enumeration_label_names()
    }
    assert baseline == {"none"}


def test_selection_carries_the_include_flag_and_the_store_reads_guessed_rows_with_it():
    selection = _mmpa.SeriesSelection()
    assert selection.include_up_enumerated is False
    selection.include_up_enumerated = True
    assert selection.include_up_enumerated is True
    request = _mmpa.SubstituentRankingRequest()
    request.selection.include_up_enumerated = True
    assert request.selection.include_up_enumerated is True  # The live view reaches the request.
    analyzer = _created_stereocentre_raw_analyzer()
    store = _mmpa.DuckDBStore().save_analyzer(analyzer)
    observed = store.get_series().to_dicts()
    labelled = store.get_series(selection).to_dicts()
    assert {row["enumeration_label"] for row in observed} == {"none"}
    assert {row["enumeration_label"] for row in labelled} == {"none", "constant-up", "variable-up"}

    def without_ids(rows):
        return [{key: value for key, value in row.items() if key != "series_id"} for row in rows]

    # The store reads back exactly the analyzer's labelled view, row ids aside.
    assert without_ids(labelled) == without_ids(analyzer.get_series(selection).to_dicts())


def test_raw_analyzer_and_store_expose_the_series_flag_the_guessed_row_count_and_fragment_options():
    mcs = _mmpa.Analyzer("dmcss")
    assert mcs.get_series_enumeration() is False
    mcs.set_series_enumeration(True)
    assert mcs.get_series_enumeration() is True
    assert mcs.produces_series() is True
    with pytest.raises(_mmpa.InvalidQueryError, match="always enumerates series"):
        _mmpa.Analyzer().set_series_enumeration(False)
    store = _mmpa.DuckDBStore().save_analyzer(_created_stereocentre_raw_analyzer())
    summary = store.get_summary()
    assert summary.get_num_series_variant_members() > 0
    assert (
        store.get_summary(True).get_num_series_variant_members()
        == summary.get_num_series_variant_members()
    )
    assert store.get_fragment_options().to_dict()["max_cuts"] == 3


def test_binding_exposes_the_network_records_and_the_radius_defaults():
    for name in (
        "SeriesNetworkRequest",
        "SeriesNetworkNode",
        "SeriesNetworkEdge",
        "SeriesNetworkResult",
        "SeriesNetworkNodeVector",
        "SeriesNetworkEdgeVector",
    ):
        assert hasattr(_mmpa, name), name
    request = _mmpa.SeriesNetworkRequest()
    assert request.measure == _mmpa.SimilarityMeasure_SPEARMAN
    assert (request.min_overlap, request.top, request.threads) == (3, 10, 1)
    assert request.has_threshold is False and request.threshold == 0.0
    assert request.environment_radius == -1
    assert request.selection.min_series_length == 2
    assert request.selection.include_up_enumerated is False
    assert _mmpa.SubstituentRankingRequest().environment_radius == -1
    assert _mmpa.SeriesSimilarityRequest().environment_radius == -1
    assert _mmpa.SeriesNetworkResult().environment_radius == -1
    edge = _mmpa.SeriesNetworkEdge()
    assert (edge.cut_count, edge.source_id, edge.target_id, edge.overlap, edge.has_spearman) == (
        0,
        0,
        0,
        0,
        False,
    )
    node = _mmpa.SeriesNetworkNode()
    assert (node.id, node.label, node.cut_count, node.size) == (0, "", 0, 0)
    match = _mmpa.SeriesSimilarity()
    assert (match.environment_fingerprint_id, match.environment_smarts) == (0, "")


def test_network_result_vectors_survive_the_result_object():
    # As for the ranking and similarity results: a vector read off the temporary
    # result must stay valid once the result is gone.
    store = _interleaving_raw_store()
    request = _mmpa.SeriesNetworkRequest()
    request.property_name = "act"
    nodes = store.build_series_network(request).nodes
    edges = store.build_series_network(request).edges
    gc.collect()
    assert isinstance(nodes, _mmpa.SeriesNetworkNodeVector)
    assert isinstance(edges, _mmpa.SeriesNetworkEdgeVector)
    # Five para cores share four valued R-groups pairwise.
    assert len(nodes) >= 5 and len(edges) >= 10
    assert all(edge.source_id < edge.target_id for edge in edges)
    assert all(node.size >= 2 for node in nodes)
