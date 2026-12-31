"""The SWIG surface the Python layer is built on.

These assertions are deliberately about names and shapes rather than behavior:
they fail loudly when an interface-file edit silently drops a symbol, which is
otherwise only visible as an AttributeError deep inside a builder. A few of them
do pin exact values, where reading the number back is the only way to show that
a typemap carried real data across rather than a zero-initialized struct; those
values are either exact in binary or, as with ``distance_threshold``, the
nearest double to the same decimal literal the header writes, so the bare == is
deliberate.
"""

import math
import pathlib
import re

import pytest

_SWIG = pathlib.Path(__file__).resolve().parents[3] / "swig"


# Both comment forms SWIG honours. Stripped before the interface file is
# searched, so a directive that is only present inside a comment does not
# satisfy a check that it is present.
_SWIG_COMMENT = re.compile(r"/\*.*?\*/|//[^\n]*", re.DOTALL)


@pytest.fixture
def native():
    from vallis.chem import _distance

    return _distance


def test_capability_enum_is_exposed(native):
    assert native.Capability_UNKNOWN != native.Capability_NO
    assert native.Capability_NO != native.Capability_YES
    assert native.Capability_YES != native.Capability_UNKNOWN


def test_data_integrity_enum_is_exposed(native):
    values = {
        native.DataIntegrity_COMPLETE,
        native.DataIntegrity_NAN_PRESENT,
        native.DataIntegrity_SUBSET_SCORED,
    }
    assert len(values) == 3


def test_gate_facts_defaults(native):
    facts = native.Facts()
    assert facts.is_distance == native.Capability_UNKNOWN
    assert facts.zero_self == native.Capability_UNKNOWN
    assert facts.triangle == native.Capability_UNKNOWN
    assert facts.data_integrity == native.DataIntegrity_COMPLETE


def _benzene_series():
    from openeye import oechem

    mols = []
    for smi in ("c1ccccc1", "c1ccc(O)cc1", "CCCCCCCC", "c1ccncc1"):
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, smi)
        mols.append(mol)
    return mols


def test_fingerprint_comparison_reports_facts(native):
    comparison = native.FingerprintComparison(_benzene_series(), native.FingerprintOptions())
    facts = comparison.facts()
    assert facts.is_distance == native.Capability_YES
    assert facts.zero_self == native.Capability_YES
    assert facts.triangle == native.Capability_YES
    assert facts.data_integrity == native.DataIntegrity_COMPLETE


def test_descriptor_comparison_is_exposed(native):
    comparison = native.DescriptorComparison(_benzene_series(), native.DescriptorOptions())
    assert comparison.comparison_name() == "descriptor"
    assert len(list(comparison.columns())) > 0
    assert len(list(comparison.variances())) == len(list(comparison.columns()))
    assert comparison.facts().data_integrity == native.DataIntegrity_COMPLETE


def test_descriptor_excluded_indices_is_exposed(native):
    excluded = native.descriptor_excluded_indices(_benzene_series(), native.DescriptorOptions())
    assert list(excluded) == []


def test_descriptor_statistics_is_exposed(native):
    stats = native.descriptor_statistics(_benzene_series(), native.DescriptorStatisticsOptions())
    assert stats.num_rows == 4
    assert len(list(stats.columns)) == len(list(stats.variance))
    assert len(list(stats.dropped_columns)) == len(list(stats.dropped_reasons))
    assert list(stats.inverse_covariance) == []


def test_descriptor_statistics_options_accept_lists(native):
    options = native.DescriptorStatisticsOptions()
    options.sources = ["openeye"]
    options.inverse_covariance = True
    stats = native.descriptor_statistics(_benzene_series(), options)
    k = len(list(stats.columns))
    assert len(list(stats.inverse_covariance)) == k * k


def test_rmsd_options_are_exposed(native):
    assert hasattr(native, 'RMSDComparison')
    assert hasattr(native, 'RMSDOptions')
    options = native.RMSDOptions()
    assert options.overlay is False
    assert options.automorph is True
    assert options.heavy_only is True
    options.overlay = True
    options.automorph = False
    options.heavy_only = False
    assert options.overlay is True
    assert options.automorph is False
    assert options.heavy_only is False


def test_rmsd_comparison_from_molecules(native):
    from openeye import oechem

    mols = []
    for shift in range(3):
        mol = oechem.OEMol()
        oechem.OESmilesToMol(mol, "c1ccccc1")
        oechem.OEGenerate2DCoordinates(mol)
        for atom in mol.GetAtoms():
            x, y, z = mol.GetCoords(atom)
            mol.SetCoords(atom, (x + shift, y, z))
        mols.append(mol)

    comparison = native.RMSDComparison(mols, native.RMSDOptions())
    assert comparison.comparison_name() == "rmsd"
    assert comparison.size() == 3
    assert comparison.compare(0, 0) == pytest.approx(0.0, abs=1e-6)
    assert comparison.facts().zero_self == native.Capability_YES


def _conformer_series():
    """Three benzenes with 3D coordinates, rigidly translated apart."""
    pytest.importorskip("openeye.oeomega")
    from openeye import oechem, oeomega

    omega = oeomega.OEOmega()
    omega.SetMaxConfs(1)
    omega.SetStrictStereo(False)

    mols = []
    for shift in range(3):
        mol = oechem.OEMol()
        oechem.OESmilesToMol(mol, "c1ccccc1")
        assert omega(mol)
        for atom in mol.GetAtoms():
            x, y, z = mol.GetCoords(atom)
            mol.SetCoords(atom, (x + shift, y, z))
        mols.append(mol)
    return mols


def test_rocs_comparison_accepts_molecules(native):
    """The typemap's other consumer. This path segfaulted before Task 19."""
    mols = _conformer_series()
    comparison = native.ROCSComparison(mols, native.ROCSOptions())
    assert comparison.comparison_name() == "rocs"
    assert comparison.size() == 3
    # Only that a finite score comes back. This is a typemap test, not a scoring
    # test: what it exists to prove is that molecules survive the crossing into
    # C++. The scores themselves are pinned in the C++ suite, and asserting a
    # value here would couple a binding test to the overlay numerics.
    value = comparison.compare(0, 1)
    assert math.isfinite(value)
    assert 0.0 <= value <= 2.0


def test_rocs_shape_self_distance_is_zero(native):
    """Shape-only distance has a zero diagonal, asserted apart from combo.

    Shape never depended on the color preparation that combo needs, so keeping
    it as its own case means a regression in that preparation cannot make this
    assertion fail, and a failure here points at the overlay itself.
    """
    options = native.ROCSOptions()
    options.score_type = native.ROCSScoreType_SHAPE
    comparison = native.ROCSComparison(_conformer_series(), options)
    assert comparison.compare(0, 0) == pytest.approx(0.0, abs=1e-5)


def test_typemap_preserves_conformers(native):
    """The shared_ptr typemap's copy must keep every conformer, not just one.

    ``ROCSComparison::Compare`` overlays the fit molecule with
    ``OEOverlay::BestOverlay``, which searches all of its conformers. A
    reference taken from a later conformer therefore scores a perfect overlay
    only if the copy kept them; against a single-conformer fit the same
    reference scores measurably worse. The second loop asserts that gap, so a
    fixture that stopped discriminating would fail rather than pass vacuously.
    """
    pytest.importorskip("openeye.oeomega")
    from openeye import oechem, oeomega

    omega = oeomega.OEOmega()
    omega.SetMaxConfs(3)
    omega.SetStrictStereo(False)
    multi = oechem.OEMol()
    oechem.OESmilesToMol(multi, "c1ccccc1CCCCc1ccccc1")
    assert omega(multi)
    assert multi.NumConfs() > 1

    def conformer_as_mol(conf):
        return oechem.OEMol(multi.GetConf(oechem.OEHasConfIdx(conf.GetIdx())))

    options = native.ROCSOptions()
    options.score_type = native.ROCSScoreType_SHAPE
    references = [conformer_as_mol(conf) for conf in multi.GetConfs()]

    for index, reference in enumerate(references):
        comparison = native.ROCSComparison([reference, multi], options)
        assert comparison.compare(0, 1) == pytest.approx(0.0, abs=1e-3), (
            f"conformer {index} was not reachable in the copied molecule")

    single = references[0]
    gaps = [native.ROCSComparison([reference, single], options).compare(0, 1)
            for reference in references[1:]]
    assert max(gaps) > 0.1, (
        "the conformers generated here are too similar for this test to "
        f"distinguish a dropped conformer from a kept one: gaps={gaps}")


def _graph_conformer_series():
    """``_conformer_series`` viewed as OEGraphMol, so each carries one pose."""
    from openeye import oechem

    return [oechem.OEGraphMol(mol) for mol in _conformer_series()]


def test_rocs_comparison_accepts_graph_molecules(native):
    """An OEGraphMol list, which every doc example builds, is accepted.

    Before the bindings accepted it this list raised a bare SWIG "Wrong number
    or type of arguments" TypeError, naming no argument and suggesting no
    remedy. It now goes through the same list conversion as an OEMol list,
    each OEGraphMol as the one conformer it carries.
    """
    comparison = native.ROCSComparison(_graph_conformer_series(), native.ROCSOptions())
    assert comparison.comparison_name() == "rocs"
    assert comparison.size() == 3
    # As in test_rocs_comparison_accepts_molecules: this is a conversion test,
    # not a scoring test, so it asks only that the molecules survived the
    # crossing into C++.
    value = comparison.compare(0, 1)
    assert math.isfinite(value)
    assert 0.0 <= value <= 2.0


def _flexible_multiconformer(native):
    """A molecule whose conformers differ enough to be told apart by shape.

    The ensemble is what the tests below use to tell a preserved
    multiconformer copy from a collapsed one, so "differ enough" is asserted
    rather than assumed: if Omega ever generates a tighter ensemble for this
    input, those tests would agree on a number for the wrong reason instead of
    failing. The same self-check, against the same threshold, guards the
    inlined fixture in ``test_typemap_preserves_conformers``.
    """
    pytest.importorskip("openeye.oeomega")
    from openeye import oechem, oeomega

    omega = oeomega.OEOmega()
    omega.SetMaxConfs(3)
    omega.SetStrictStereo(False)
    multi = oechem.OEMol()
    oechem.OESmilesToMol(multi, "c1ccccc1CCCCc1ccccc1")
    assert omega(multi)
    assert multi.NumConfs() > 1

    options = native.ROCSOptions()
    options.score_type = native.ROCSScoreType_SHAPE
    references = [oechem.OEMol(multi.GetConf(oechem.OEHasConfIdx(conf.GetIdx())))
                  for conf in multi.GetConfs()]
    gaps = [native.ROCSComparison([reference, references[0]], options).compare(0, 1)
            for reference in references[1:]]
    assert max(gaps) > 0.1, (
        "the conformers generated here are too similar for the tests using "
        f"this fixture to distinguish a dropped ensemble from a kept one: "
        f"gaps={gaps}")
    return multi


def _non_active_reference(multi):
    """An ``OEMol`` of a conformer that is *not* the active one.

    The active conformer is the only pose an ``OEMolBase`` view of ``multi``
    keeps, so a reference drawn from any other one is reachable through the
    ensemble and unreachable through the collapsed copy. That asymmetry is what
    makes the conformer tests below able to tell the two apart.
    """
    from openeye import oechem

    active_idx = multi.GetActive().GetIdx()
    others = [conf.GetIdx() for conf in multi.GetConfs() if conf.GetIdx() != active_idx]
    assert others, "fixture produced no conformer other than the active one"
    return oechem.OEMol(multi.GetConf(oechem.OEHasConfIdx(others[-1])))


def test_oemol_input_keeps_its_conformers_on_both_constructor_forms(native):
    """A multiconformer ``OEMol`` must arrive in C++ with its ensemble.

    ROCS's bindings take every molecule list through one conversion, which
    copies an ``OEMol`` through ``OEMol(const OEMCMolBase&)`` and so keeps
    every conformer. Before it, a second constructor took ``vector<OEMolBase*>``
    and copied through an ``OEMolBase&`` view, which for a multiconformer
    ``OEMol`` is its active conformer alone, and typemap precedence was all
    that kept an ``OEMol`` list off it. With equal precedence SWIG's tie-break
    ranked the two one way for one-argument calls and the opposite way for
    two-argument ones.

    Both forms are pinned because SWIG still emits a separate dispatch case
    for each. The two-argument one is what ``_comparisons.py`` builds, so it
    is the form ``pdist(..., "rocs")`` reaches, and it was the broken one
    while the one-argument form stayed correct.

    The assertion is a property, not a literal: the ensemble and the same
    molecule collapsed to its active conformer must score *differently*. A
    literal would pin the number while the property was what broke -- when the
    ensemble collapsed, these two scores became equal to the last digit.
    """
    from openeye import oechem

    multi = _flexible_multiconformer(native)
    options = native.ROCSOptions()
    options.score_type = native.ROCSScoreType_SHAPE
    reference = _non_active_reference(multi)

    # OEGraphMol is the active-conformer view, so round-tripping through it
    # produces exactly the loss a collapsing conversion would cause. Rebuilt as
    # an OEMol so that both lists hold the same types, leaving the ensemble as
    # the only difference between the two calls.
    collapsed_mol = oechem.OEMol(oechem.OEGraphMol(multi))
    assert collapsed_mol.NumConfs() == 1
    assert multi.NumConfs() > collapsed_mol.NumConfs()

    for form, extra in (("two-argument", (options,)), ("one-argument", ())):
        kept = native.ROCSComparison([reference, multi], *extra).compare(0, 1)
        collapsed = native.ROCSComparison(
            [reference, collapsed_mol], *extra).compare(0, 1)

        # The property. Dropping the ensemble makes the first call compute the
        # second, and this margin is what goes to zero when it does.
        assert collapsed - kept > 0.1, (
            f"the {form} form scored the multiconformer OEMol as its active "
            "conformer alone, so the ensemble was dropped crossing into C++: "
            f"kept={kept}, collapsed={collapsed}")

        # Corroboration, not the point: a reachable conformer overlays its own
        # reference exactly, which says the ensemble arrived intact rather than
        # merely arriving different. The exact overlay scores zero here under
        # shape and under the default score alike.
        assert kept == pytest.approx(0.0, abs=1e-3)


def test_mixed_molecule_lists_read_every_oemol_whatever_the_order(native):
    """Both orderings of a list mixing OEGraphMol with OEMol, on both forms.

    The conversion copies each element by its own type, so the ``OEMol`` keeps
    its ensemble whether it comes first or second. Both typechecks used to
    sample element 0 only: ``[OEGraphMol, OEMol]`` bound the ``OEMolBase``
    overload and scored the ``OEMol`` on its active conformer, while
    ``[OEMol, OEGraphMol]`` bound the strict one and refused the
    ``OEGraphMol``.

    ``Compare(i, j)`` overlays ``j`` onto ``i``, so the reversed list is read
    as ``(1, 0)`` to keep the same reference and fit.
    """
    from openeye import oechem

    multi = _flexible_multiconformer(native)
    options = native.ROCSOptions()
    options.score_type = native.ROCSScoreType_SHAPE
    reference = _non_active_reference(multi)
    graph_reference = oechem.OEGraphMol(reference)
    collapsed_mol = oechem.OEMol(oechem.OEGraphMol(multi))

    for form, extra in (("two-argument", (options,)), ("one-argument", ())):
        kept = native.ROCSComparison([reference, multi], *extra).compare(0, 1)
        collapsed = native.ROCSComparison(
            [reference, collapsed_mol], *extra).compare(0, 1)
        assert collapsed - kept > 0.1, "fixture cannot discriminate"

        forward = native.ROCSComparison(
            [graph_reference, multi], *extra).compare(0, 1)
        reverse = native.ROCSComparison(
            [multi, graph_reference], *extra).compare(1, 0)
        assert forward == pytest.approx(kept, abs=1e-6), form
        assert reverse == pytest.approx(kept, abs=1e-6), form


def test_take_pairs_and_take_fingerprints_release_the_gil():
    """The gathers read O(m^2) native distances or copy m rows and must not
    hold the interpreter.

    Asserted against the interface files, with comments stripped: a GIL
    registration that SWIG applies to nothing leaves the wrapper holding the
    GIL without any error. take_fingerprints became fingerprint.Batch.take,
    whose extension releases the GIL itself.
    """
    text = _SWIG_COMMENT.sub("", (_SWIG / "distance.i").read_text(encoding="utf-8"))

    include = '%include "vallis/chem/distance/subset.h"'
    assert text.count(include) == 1, "the position check needs an unambiguous anchor"
    invocation = "VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::take_pairs)"
    assert invocation in text
    assert text.index(invocation) < text.index(include), (
        f"{invocation} must precede the %include that declares take_pairs, "
        "or SWIG applies the exception handler to nothing")

    fingerprint = _SWIG_COMMENT.sub(
        "", (_SWIG / "fingerprint.i").read_text(encoding="utf-8"))
    take = ("vallis::chem::fingerprint::Batch take("
            "const std::vector< std::size_t >& indices) const {")
    assert fingerprint.count(take) == 1
    body = fingerprint[fingerprint.index(take):]
    body = body[:body.index("\n    }\n")]
    assert "const VallisGilRelease released;" in body


# Every call that can change whether the running thread holds the GIL, as
# test_gil_release.py counts them.
_GIL_CHANGE = re.compile(r"\b(?:Py_BEGIN_ALLOW_THREADS|Py_END_ALLOW_THREADS|Py_BLOCK_THREADS|"
                         r"Py_UNBLOCK_THREADS|PyEval_\w+|PyGILState_\w+|"
                         r"SWIG_PYTHON_THREAD_\w+)\b")


def test_both_gil_macros_open_the_one_pool_gate():
    """The pool-mode gate is defined once, in VALLIS_POOL_SCOPED_CALL.

    The gate skips the release, keeping the GIL, exactly when the caller's
    resolved memory-pool mode is not thread-safe, and re-acquires through one
    guarded line. The macro may change the GIL only through these two, and
    must restore before it sets the Python error in every catch and once after
    its try. The reads before the gate still hold the GIL, so their own catch
    restores nothing, and what a signal handler raised in them is set before
    the native work starts. oecluster's two GIL macros became this one, which every pool
    registration in distance.i uses.

    test_gil_release.py scans the wrapper SWIG expanded from it, and
    test_pool_mode.py and test_caller_pool_mode.py run both branches.
    """
    text = _SWIG_COMMENT.sub("", (_SWIG / "distance_in.i").read_text(encoding="utf-8"))

    define = "%define VALLIS_POOL_SCOPED_CALL(function)"
    assert text.count(define) == 1, define
    start = text.index(define) + len(define)
    body = text[start:text.index("%enddef", start)]

    def squeezed(code):
        return "".join(code.split())

    reads = squeezed("""
        std::optional<unsigned int> _vallis_python_mode;
        bool _vallis_main_thread = false;
        try {
            _vallis_python_mode = vallis_caller_pool_mode();
            _vallis_main_thread = vallis_on_main_thread();
        } catch (...) {
            vallis_distance_set_error();
            SWIG_fail;
        }
    """)
    gate = squeezed("""
        const bool _vallis_keep_gil = !vallis::chem::distance::detail::pool_is_thread_safe(
            vallis::chem::distance::detail::resolve_pool_mode(_vallis_python_mode));
        vallis::chem::distance::detail::CallerPoolModeScope _vallis_pool_scope(
            _vallis_python_mode, _vallis_keep_gil);
        const vallis::chem::detail::CheckpointScope _vallis_checkpoint(
            _vallis_main_thread ? &vallis_check_signals : nullptr);
        PyThreadState* _vallis_saved = _vallis_keep_gil ? nullptr : PyEval_SaveThread();
    """)
    restore = squeezed("if (_vallis_saved) PyEval_RestoreThread(_vallis_saved);")
    compact = squeezed(body)
    assert compact.count(reads + gate) == 1
    compact = compact.replace(reads, "")
    assert compact.index(gate) < compact.index("try{")
    without = compact.replace(gate, "").replace(restore, "")
    change = _GIL_CHANGE.search(without)
    assert change is None, f"the macro calls {change.group(0) if change else ''} itself"

    clauses = [match.start() for match in re.finditer(r"catch\(", compact)]
    assert clauses
    for position in clauses:
        handler = compact[position:compact.index("}", position)]
        assert restore in handler, handler
        assert handler.index(restore) < handler.index("vallis_distance_set_error()"), handler
    epilogue = compact[compact.index("}", clauses[-1]) + 1:]
    assert epilogue.count(restore) == 1
    assert compact.count(restore) == len(clauses) + 1


def test_by_value_returns_convert_inside_an_exception_handler():
    """Every by-value return is heap-allocated into its Python wrapper after
    ``%exception`` has closed, so SWIG's stock ``out`` typemap would let a
    ``std::bad_alloc`` from that allocation escape into the interpreter and
    abort it. The interface overrides the typemap with one that moves the value
    inside its own try block.

    Asserted against the interface file, with comments stripped. A typemap
    binds only to declarations parsed after it, so it must precede the first
    distance header, whose Facts structs are the first by-value returns.
    """
    text = _SWIG_COMMENT.sub("", (_SWIG / "distance.i").read_text(encoding="utf-8"))

    typemap = "%typemap(out, noblock=1) SWIGTYPE {"
    assert text.count(typemap) == 1
    start = text.index(typemap)
    anchor = '%include "vallis/chem/distance/facts.h"'
    assert text.count(anchor) == 1, "the position check needs an unambiguous anchor"
    assert start < text.index(anchor), (
        "the by-value typemap must precede the first by-value return")
    assert start < text.index('%include "vallis/chem/distance/'), (
        "the by-value typemap must precede every distance header")

    body = text[start:text.index("\n}\n", start)]
    assert "try {" in body
    assert "SWIG_STD_MOVE($1)" in body
    assert "catch (const std::bad_alloc&)" in body
    assert "SWIG_MemoryError" in body
    assert "catch (...)" in body


def test_sparse_storage_refuses_a_count_too_large_for_condensed_arithmetic(native):
    """SparseStorage allocates nothing per pair, so its constructor is the one
    place that bounds n; the bindings map the overflow_error to RuntimeError."""
    with pytest.raises(RuntimeError,
                       match="too large for condensed index arithmetic"):
        native.SparseStorage(2**32 + 1, 0.5)
    assert native.SparseStorage(2**32, 0.5).num_pairs() == 9223372034707292160
