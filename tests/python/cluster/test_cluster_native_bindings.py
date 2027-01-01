"""The SWIG surface of the cluster extension that the Python layer is built on.

These assertions are deliberately about names and shapes rather than behavior:
they fail loudly when an interface-file edit silently drops a symbol, which is
otherwise only visible as an AttributeError deep inside a builder. A few of them
do pin exact values, where reading the number back is the only way to show that
a typemap carried real data across rather than a zero-initialized struct; those
values are exact in binary, so the bare == is deliberate.

The score and diversity results keep their C++ fields under the field name with
a leading underscore, which the Python functions copy once; the native calls
here read them under those names. ``tests/python/distance/test_native_bindings.py``
tests the distance extension's surface.

The refusal tests keep oecluster's names, ending in ``is_a_runtime_error``,
while asserting the port's types: an invalid argument is a ValueError, and a
similarity comparison handed to a distance consumer is a ComparisonError, which
is still a RuntimeError.
"""

import math
import pathlib
import re

import pytest

from vallis.chem import _distance

_SWIG = pathlib.Path(__file__).resolve().parents[3] / "swig"

# Both comment forms SWIG honours. Stripped before the interface file is
# searched, so a directive that is only present inside a comment does not
# satisfy a check that it is present.
_SWIG_COMMENT = re.compile(r"/\*.*?\*/|//[^\n]*", re.DOTALL)


@pytest.fixture
def native():
    from vallis.chem import _cluster

    return _cluster


def _interface(name="cluster.i"):
    """Return an interface file's text with its comments stripped."""
    return _SWIG_COMMENT.sub("", (_SWIG / name).read_text(encoding="utf-8"))


def _registration(name):
    return f"VALLIS_POOL_SCOPED_CALL(vallis::chem::cluster::{name})"


def _assert_registered_before(text, names, header):
    """Assert each name's GIL registration precedes the %include of its header.

    ``%exception`` binds only to declarations SWIG parses after it, so a
    registration below the ``%include`` that declares the function reaches
    nothing, and SWIG says nothing about it.
    """
    include = f'%include "vallis/chem/cluster/{header}"'
    assert text.count(include) == 1, "the position check needs an unambiguous anchor"
    include_at = text.index(include)
    for name in names:
        invocation = _registration(name)
        assert invocation in text
        assert text.index(invocation) < include_at, (
            f"{invocation} must precede the %include that declares {name}, or "
            "SWIG applies the exception handler to nothing")


def _benzene_series():
    from openeye import oechem

    mols = []
    for smi in ("c1ccccc1", "c1ccc(O)cc1", "CCCCCCCC", "c1ccncc1"):
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, smi)
        mols.append(mol)
    return mols


def test_sar_coherence_is_bound(native):
    """The labels overload takes a plain list and returns the per-cluster table."""
    coherence = native.sar_coherence([0, 0, 1, 1], [1.0, 1.0, 5.0, 5.0])

    assert coherence._num_samples == 4
    assert coherence._num_scored == 4
    assert coherence._num_clusters == 2
    assert coherence._eta_squared == 1.0
    assert len(coherence._clusters) == 2
    assert coherence._clusters[0].label == 0
    assert coherence._clusters[0].mean_activity == 1.0


def test_sar_coherence_options_carry_the_excluded_default(native):
    options = native.SARCoherenceOptions()

    assert options.noise_handling == native.NoiseHandling_EXCLUDED


def test_activity_landscape_is_bound(native):
    storage = _distance.DenseStorage(3)
    storage.set(0, 1, 0.5)
    storage.set(0, 2, 0.25)
    storage.set(1, 2, 0.125)

    landscape = native.activity_landscape(storage, [0.0, 1.0, 3.0])

    assert landscape._num_samples == 3
    assert landscape._num_pairs_scored == 3
    assert landscape._max_sali == 16.0
    assert landscape._mean_sali == 10.0
    assert landscape._num_cliffs == 2


def test_activity_landscape_options_carry_the_published_defaults(native):
    options = native.ActivityLandscapeOptions()

    assert options.distance_threshold == 0.30
    assert options.activity_threshold == 1.0
    assert options.rmodi_delta == 0.625
    assert options.num_threads == 0


def test_modelability_is_bound(native):
    storage = _distance.DenseStorage(4)
    storage.set(0, 1, 0.5)
    storage.set(0, 2, 0.1)
    storage.set(0, 3, 0.6)
    storage.set(1, 2, 0.7)
    storage.set(1, 3, 0.8)
    storage.set(2, 3, 0.2)

    model = native.modelability(storage, ["A", "A", "B", "B"])

    assert model._num_classes == 2
    assert model._modi == 0.5
    assert len(model._classes) == 2
    assert model._classes[0].label == "A"
    assert model._classes[0].num_members == 2
    assert model._classes[0].fraction_same_class == 0.5


def test_modelability_options_carry_the_hardware_concurrency_default(native):
    options = native.ModelabilityOptions()

    assert options.num_threads == 0


def test_sar_coherence_accepts_a_result(native):
    """The other sar_coherence overload: a derived result, bound as a base ref.

    butina returns ButinaResult; the overload takes
    ``const Result&``. Nothing else in this file crosses that
    inheritance edge, and it is the form the Pythonic layer calls.

    The two-cluster split is forced by the fixture -- 0.1 within each pair,
    0.9 across -- so the effect size is the degenerate 1.0 rather than
    something the numerics could drift. The row order is the interesting part:
    Butina labels this input [1, 1, 0, 0], so a table ordered by first
    appearance among the scored samples starts at label 1, not at label 0.
    """
    storage = _distance.DenseStorage(4)
    storage.set(0, 1, 0.1)
    storage.set(0, 2, 0.9)
    storage.set(0, 3, 0.9)
    storage.set(1, 2, 0.9)
    storage.set(1, 3, 0.9)
    storage.set(2, 3, 0.1)

    butina = native.ButinaOptions()
    butina.distance_threshold = 0.5
    result = native.butina(storage, butina)
    assert list(result.labels) == [1, 1, 0, 0]

    coherence = native.sar_coherence(result, [1.0, 1.0, 5.0, 5.0])

    assert coherence._num_samples == 4
    assert coherence._num_scored == 4
    assert coherence._num_clusters == 2
    assert coherence._eta_squared == 1.0
    assert len(coherence._clusters) == 2
    assert coherence._clusters[0].label == 1
    assert coherence._clusters[0].mean_activity == 1.0
    assert coherence._clusters[1].label == 0
    assert coherence._clusters[1].mean_activity == 5.0


def test_the_options_object_changes_the_answer_it_governs(native):
    """The three-argument wrappers, with an option set to move the result.

    Every other call in this file takes the defaulted two-argument form, so the
    options wrapper is only reached here. Passing a *default-valued* options
    object would not test much: if the object failed to cross, the native
    defaults would apply and produce the same numbers, so the call could only
    fail by raising. Each option below is therefore set to a non-default value
    that changes a specific count, and the two forms are asserted to differ in
    exactly that count.

    sar_coherence: the fixture carries a -1, so noise_handling has something to
    do. The default drops it; Singletons promotes it, raising num_scored and
    num_clusters. A failure means either the options object did not cross or
    noise handling stopped being applied. Note this fixture has one noise
    sample, so it separates Excluded from the other two readings but not
    Singletons from Grouped.

    activity_landscape: raising distance_threshold past the 0.5 pair makes a
    third pair near, so num_cliffs rises. A failure means the threshold did not
    cross or is no longer consulted.
    """
    noisy = [0, 0, 1, -1]
    activity = [1.0, 1.0, 5.0, 9.0]

    dropped = native.sar_coherence(noisy, activity)
    assert dropped._num_samples == 4
    assert dropped._num_scored == 3
    assert dropped._num_clusters == 2
    assert [row.label for row in dropped._clusters] == [0, 1]

    singleton_options = native.SARCoherenceOptions()
    singleton_options.noise_handling = native.NoiseHandling_SINGLETONS
    promoted = native.sar_coherence(noisy, activity, singleton_options)

    assert promoted._num_samples == 4
    assert promoted._num_scored == 4
    assert promoted._num_clusters == 3
    assert [row.label for row in promoted._clusters] == [0, 1, -1]

    def landscape_storage():
        storage = _distance.DenseStorage(3)
        storage.set(0, 1, 0.5)
        storage.set(0, 2, 0.25)
        storage.set(1, 2, 0.125)
        return storage

    near = [0.0, 1.0, 3.0]
    narrow = native.activity_landscape(landscape_storage(), near)
    assert narrow._num_cliffs == 2

    wide_options = native.ActivityLandscapeOptions()
    wide_options.distance_threshold = 0.6
    wide = native.activity_landscape(landscape_storage(), near, wide_options)

    assert wide._num_cliffs == 3
    assert wide._cliff_density == 1.0


def test_the_modelability_options_overload_is_reachable(native):
    """Reachability only, because ModelabilityOptions has nothing that can move
    a result.

    Its single field is num_threads, which sar_coherence.h documents as leaving
    the result identical bit for bit. There is no value that would make the two
    forms differ, so equality is the correct expectation and the only defect
    this can catch is the three-argument wrapper raising -- a bad typemap on
    the options parameter, or the overload not being generated at all. It
    cannot show that the object's contents were read.
    """
    storage = _distance.DenseStorage(4)
    storage.set(0, 1, 0.5)
    storage.set(0, 2, 0.1)
    storage.set(0, 3, 0.6)
    storage.set(1, 2, 0.7)
    storage.set(1, 3, 0.8)
    storage.set(2, 3, 0.2)
    classes = ["A", "A", "B", "B"]

    options = native.ModelabilityOptions()
    options.num_threads = 1
    threaded = native.modelability(storage, classes, options)

    assert threaded._modi == native.modelability(storage, classes)._modi
    assert threaded._modi == 0.5


def test_the_row_vectors_are_wrapped_rather_than_opaque(native):
    """The member vectors come back as lists of the wrapped row structs.

    The extension wraps no std::vector as a class, so the rows cross as a
    Python list built element by element. If the struct-list typemap for one
    of these stopped applying, its member would come back as a bare
    SwigPyObject that implements neither __len__ nor __getitem__, so len() and
    [0] would raise TypeError before any row exists. The isinstance checks tie
    each member to its row type, and are asserted nowhere else in the suite.
    """
    assert not hasattr(native, "ClusterActivityVector")
    assert not hasattr(native, "ClassConcordanceVector")

    coherence = native.sar_coherence([0, 0, 1, 1], [1.0, 1.0, 5.0, 5.0])
    assert isinstance(coherence._clusters, list)
    assert all(isinstance(row, native._ClusterActivity) for row in coherence._clusters)

    storage = _distance.DenseStorage(2)
    storage.set(0, 1, 0.5)
    model = native.modelability(storage, ["A", "B"])
    assert isinstance(model._classes, list)
    assert all(isinstance(row, native._ClassConcordance) for row in model._classes)


def test_the_new_entry_points_release_the_gil():
    """All three sweeps are O(n^2) or O(N) over native data and must not hold
    the interpreter while they run.

    Asserted against the interface file rather than at runtime.

    Two ways a directive can be present but inert are both caught. Position:
    ``%exception`` binds only to declarations SWIG parses after the invocation,
    so an invocation sitting below the ``%include`` that declares the function
    reaches nothing. Commenting out: a ``//`` or a ``/* */`` around the
    invocation has the same effect. Either one removes the release from every
    generated wrapper and SWIG says nothing about it, so comments are stripped
    before the search and both anchors are measured on the stripped text.

    The limit of reading the source is that it describes the interface, not the
    artifact: a stale ``_cluster_ext`` whose wrappers predate the directives
    passes, as does a correctly placed directive naming a function that does
    not exist, which SWIG also accepts silently. Timing a call from a second
    thread would cover the first, but cannot separate "released the GIL" from
    "finished quickly" without a fixture large enough to hold the lock for a
    measurable stretch; the source is the better trade.
    """
    _assert_registered_before(
        _interface(),
        ("sar_coherence", "activity_landscape", "modelability"),
        "sar_coherence.h")


# Five points on a line at these coordinates; the distance is the gap. Farthest
# first from item 0 picks 4 (8 away), then 2 (3 from its nearest pick).
_LINE = (0.0, 1.0, 3.0, 7.0, 8.0)


def _line_storage(native, positions=_LINE):
    storage = _distance.DenseStorage(len(positions))
    for i in range(len(positions)):
        for j in range(i + 1, len(positions)):
            storage.set(i, j, abs(positions[i] - positions[j]))
    return storage


def test_maxmin_select_is_exposed(native):
    options = native.MaxMinOptions()
    assert options.count == 0
    assert math.isnan(options.threshold)
    assert options.seed_mode == native.MaxMinSeed_INDEX
    assert options.seed == 0
    assert options.num_threads == 0
    assert options.chunk_size == 256

    options.count = 3
    result = native.maxmin_select(_line_storage(native), options)
    assert list(result._indices) == [0, 4, 2]
    assert math.isnan(result._pick_distances[0])
    assert list(result._pick_distances)[1:] == [8.0, 3.0]
    assert result._stop == native.MaxMinStop_COUNT


def test_maxmin_select_takes_an_initial_selection(native):
    options = native.MaxMinOptions()
    options.count = 3
    options.initial = [1, 3]
    assert options.initial == [1, 3]
    result = native.maxmin_select(_line_storage(native), options)
    assert list(result._indices) == [1, 3, 2]
    assert list(result._pick_distances)[2] == 2.0


def test_maxmin_select_runs_on_a_comparison(native):
    options = native.MaxMinOptions()
    options.count = 2
    options.seed_mode = native.MaxMinSeed_FARTHEST
    comparison = _distance.FingerprintComparison(_benzene_series(),
                                              _distance.FingerprintOptions())
    result = native.maxmin_select(comparison, options)
    assert len(result._indices) == 2
    assert result._stop == native.MaxMinStop_COUNT


def test_the_stop_and_seed_enums_are_exposed(native):
    assert {native.MaxMinStop_COUNT, native.MaxMinStop_THRESHOLD,
            native.MaxMinStop_EXHAUSTED} == {0, 1, 2}
    assert {native.MaxMinSeed_INDEX, native.MaxMinSeed_MEDOID,
            native.MaxMinSeed_FARTHEST} == {0, 1, 2}
    assert {native.CirclesMethod_MAX_MIN,
            native.CirclesMethod_SEQUENTIAL} == {0, 1}


def test_circles_is_exposed(native):
    options = native.CirclesOptions()
    assert options.method == native.CirclesMethod_MAX_MIN
    assert options.num_threads == 0
    assert options.chunk_size == 256

    packing = native.circles(_line_storage(native), 2.5, options)
    assert packing._count == 3
    assert list(packing._members) == [0, 4, 2]
    assert packing._threshold == 2.5
    assert packing._method == native.CirclesMethod_MAX_MIN

    options.method = native.CirclesMethod_SEQUENTIAL
    packing = native.circles(_line_storage(native), 2.5, options)
    assert list(packing._members) == [0, 2, 3]
    assert packing._method == native.CirclesMethod_SEQUENTIAL


def test_maxmin_select_without_a_stop_condition_is_a_runtime_error(native):
    with pytest.raises(ValueError,
                       match="requires a count, a threshold, or both"):
        native.maxmin_select(_line_storage(native), native.MaxMinOptions())


def test_a_similarity_comparison_is_a_runtime_error(native):
    fingerprint_options = _distance.FingerprintOptions()
    fingerprint_options.similarity = True
    comparison = _distance.FingerprintComparison(_benzene_series(),
                                              fingerprint_options)
    options = native.MaxMinOptions()
    options.count = 2
    with pytest.raises(_distance.ComparisonError, match="requires distances"):
        native.maxmin_select(comparison, options)
    with pytest.raises(_distance.ComparisonError, match="requires distances"):
        native.circles(comparison, 0.5, native.CirclesOptions())


def test_the_medoid_seed_on_a_comparison_is_a_runtime_error(native):
    comparison = _distance.FingerprintComparison(_benzene_series(),
                                              _distance.FingerprintOptions())
    options = native.MaxMinOptions()
    options.count = 2
    options.seed_mode = native.MaxMinSeed_MEDOID
    with pytest.raises(ValueError,
                       match="Medoid requires a distance matrix"):
        native.maxmin_select(comparison, options)


def test_a_nan_circles_threshold_is_a_runtime_error(native):
    with pytest.raises(ValueError, match="finite and non-negative"):
        native.circles(_line_storage(native), math.nan,
                       native.CirclesOptions())


def test_a_non_finite_distance_read_is_a_runtime_error(native):
    """The Python matrix path refuses this up front through the gate, so the
    native refusal is only reachable through the raw binding."""
    storage = _line_storage(native)
    storage.set(0, 4, math.nan)
    options = native.MaxMinOptions()
    options.count = 2
    with pytest.raises(ValueError,
                       match="non-finite distance between items 0 and 4"):
        native.maxmin_select(storage, options)


def test_the_diversity_entry_points_release_the_gil():
    """Both entry points fold O(N) rows per pick over native data, and the
    comparison overloads run for as long as the comparisons do.

    Asserted against the interface file for the reasons given in
    test_the_new_entry_points_release_the_gil: a directive below the
    ``%include`` that declares its function, or one inside a comment, is
    silently inert.
    """
    _assert_registered_before(
        _interface(), ("maxmin_select", "circles"), "diversity_selection.h")

def test_sphere_exclusion_releases_the_gil():
    """sphere_exclusion reads O(N*k) native rows or builds the O(N^2)
    threshold graph, and its comparison overload runs for as long as the
    comparisons do.

    Asserted against the interface file for the reasons given in
    test_the_new_entry_points_release_the_gil.
    """
    _assert_registered_before(_interface(), ("sphere_exclusion",), "sphere_exclusion.h")

def test_knn_graph_and_jarvis_patrick_refuse_a_non_finite_read(native):
    """The Python matrix path refuses this up front through the gate, so the
    native refusal is only reachable through the raw binding."""
    storage = _line_storage(native)
    storage.set(0, 4, math.nan)
    knn_options = native.KNNGraphOptions()
    knn_options.k = 2
    with pytest.raises(RuntimeError,
                       match="knn_graph read a non-finite distance between "
                             "items 0 and 4"):
        native.knn_graph(storage, knn_options)
    jp_options = native.JarvisPatrickOptions()
    jp_options.k = 2
    jp_options.kmin = 1
    with pytest.raises(RuntimeError,
                       match="jarvis_patrick read a non-finite distance "
                             "between items 0 and 4"):
        native.jarvis_patrick(storage, jp_options)


def test_knn_graph_and_jarvis_patrick_release_the_gil():
    """knn_graph reads O(N^2) native distances or runs O(N^2) comparisons on
    worker threads, and jarvis_patrick builds the same graph.

    Asserted against the interface file for the reasons given in
    test_the_new_entry_points_release_the_gil.
    """
    text = _interface()
    _assert_registered_before(text, ("knn_graph",), "knn_graph.h")
    _assert_registered_before(text, ("jarvis_patrick",), "jarvis_patrick.h")

def test_leiden_releases_the_gil():
    """leiden builds the kNN graph (O(N^2) reads or comparisons on worker
    threads), weighs it in parallel and runs the serial optimizer.

    Asserted against the interface file for the reasons given in
    test_the_new_entry_points_release_the_gil.
    """
    _assert_registered_before(_interface(), ("leiden",), "leiden.h")

def test_isim_and_isim_report_release_the_gil():
    """isim is a linear pass over the batch, and isim_report adds an O(N K)
    centroid stage on worker threads.

    Asserted against the interface file for the reasons given in
    test_the_new_entry_points_release_the_gil.
    """
    _assert_registered_before(_interface(), ("isim", "isim_report"), "isim_report.h")

def test_memory_exception_macro_raises_memory_error():
    """report, isim and isim_report can exhaust memory on inputs a caller
    could plausibly pass; butina, dbscan and sphere_exclusion refuse an
    oversized threshold graph with std::length_error and can exhaust memory
    too; and hdbscan and agglomerative hold core-distance heaps and
    spanning-tree arrays that can. Their handler maps ``std::bad_alloc`` and
    ``std::length_error`` to MemoryError rather than RuntimeError.

    The extensions share one handler, ``vallis_distance_set_error`` in
    ``distance_in.i``, which every registration calls once the GIL is taken
    back. Asserted against the interface files for the reasons given in
    test_the_new_entry_points_release_the_gil; no test can exhaust memory on
    demand. The two clauses must precede the ``std::exception`` clause, since
    both types derive from it and C++ takes the first matching handler.
    """
    shared = _interface("distance_in.i")

    define = "void vallis_distance_set_error() {"
    assert shared.count(define) == 1
    start = shared.index(define)
    body = shared[start:shared.index("\n}\n", start)]
    generic = body.index("catch (const std::exception& error)")
    for clause in ("catch (const std::bad_alloc&)",
                   "catch (const std::length_error& error)"):
        assert clause in body
        position = body.index(clause)
        assert position < generic, f"{clause} is unreachable after std::exception"
        handler = body[position:body.index("}", position)]
        assert "PyExc_MemoryError" in handler

    macro = "%define VALLIS_POOL_SCOPED_CALL(function)"
    assert shared.count(macro) == 1
    start = shared.index(macro)
    body = shared[start:shared.index("%enddef", start)]
    # Before the release, the catch of the state reads has no GIL to take back.
    released = body[body.index("PyEval_SaveThread()"):]
    handler = released[released.index("catch (...)"):]
    assert handler.index("PyEval_RestoreThread") < handler.index(
        "vallis_distance_set_error()"), "the error is set before the GIL is taken back"

    text = _interface()
    for name in ("report", "isim", "isim_report", "butina", "dbscan",
                 "sphere_exclusion", "hdbscan", "agglomerative"):
        assert _registration(name) in text

def test_the_consensus_entry_points_release_the_gil():
    """Each kernel is an O(N^2) pass over native data and must not hold the
    interpreter while it runs.

    Asserted against the interface file, with comments stripped first, for
    the reasons ``test_the_new_entry_points_release_the_gil`` sets out: a
    directive below the ``%include`` that declares the function, or one
    commented out, is inert and SWIG says nothing about it.
    """
    _assert_registered_before(
        _interface(),
        ("coassociation_distances", "consensus_components", "consensus_strength"),
        "consensus.h")

def test_the_consensus_copy_typemaps_guard_their_allocation(native):
    """The consensus vectors cross as Python lists, with no owned C++ copy left
    to guard.

    oecluster returned these as SWIG vector proxies over a ``new
    std::vector`` copy, whose allocation needed a catch of its own after the
    ``%exception`` ladder had closed. Here the out typemaps build a list item
    by item (``vallis_list_from``), so a failed allocation is a NULL from the
    Python allocator, already a MemoryError. What remains to hold is that no
    typemap brings the unguarded copy back, and that the members are read
    through ``naturalvar``, so the getter passes the vector by const reference
    rather than copying it.

    Asserted against the interface files, as the tests above are, rather than
    against the generated wrapper, whose path follows the build directory.
    """
    allocation = "SWIG_NewPointerObj(new std::vector<"
    for name in ("cluster.i", "sequence_in.i", "distance_in.i"):
        assert allocation not in _interface(name), (
            f"{name} copies a vector into an owned proxy, which no catch guards")

    text = _interface()
    include = '%include "vallis/chem/cluster/consensus.h"'
    assert text.count(include) == 1
    include_at = text.index(include)
    natural = text.rfind('%feature("naturalvar", "1");', 0, include_at)
    assert natural >= 0
    assert '%feature("naturalvar", "0");' not in text[natural:include_at], (
        "the consensus members must be read through naturalvar")

    destination = _distance.DenseStorage(4)
    native.coassociation_distances(4, [0, 4], [0, 1, 2, 3], [0, 0, 1, 1], destination)
    assert native.consensus_components(destination, 0.5) == [0, 0, 1, 1]
    strength = native.consensus_strength(destination, [0, 0, 1, 1])
    assert strength.item_consensus == [1.0, 1.0, 1.0, 1.0]
    assert strength.cluster_consensus == [1.0, 1.0]

def test_the_consensus_strength_members_are_read_only(native):
    """The guarded typemaps above cover only the getters, so the members are
    ``%immutable`` and the setters are never generated.

    A generated setter assigns a ``std::vector`` with no catch ladder around
    it -- an out typemap is emitted on the read path only -- so a large
    assignment would let ``std::bad_alloc`` escape the extension and terminate
    the interpreter, the failure the getter guards exist to prevent. Dropping
    the setters is also the better API: a ``ConsensusStrength`` is a kernel
    return value, and writing into one changes nothing the kernel computed.

    Checked against a returned struct rather than a default-constructed one,
    so that it is the object callers actually hold that refuses.
    """
    destination = _distance.DenseStorage(4)
    native.coassociation_distances(4, [0, 4], [0, 1, 2, 3], [0, 0, 1, 1], destination)
    strength = native.consensus_strength(destination, [0, 0, 1, 1])

    for name, replacement in (("item_consensus", [9.0] * 4),
                              ("cluster_consensus", [9.0] * 2)):
        before = list(getattr(strength, name))
        with pytest.raises(AttributeError):
            setattr(strength, name, replacement)
        # A setter that raised after assigning would pass the check above, so
        # the read back is what proves nothing was written.
        assert list(getattr(strength, name)) == before

    # The getters must survive the change: each read builds a new list, so a
    # member read off a temporary stays valid.
    assert list(strength.item_consensus) == [1.0, 1.0, 1.0, 1.0]
    assert list(strength.cluster_consensus) == [1.0, 1.0]

