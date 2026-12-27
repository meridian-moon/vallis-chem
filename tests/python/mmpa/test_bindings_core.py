"""Tests for the generated bindings, rewritten against the _mmpa_ext names.

oemmpa wrapped the bindings in a Python facade; here the SWIG classes are the
public classes, so these tests call the snake_case methods directly.
"""

import inspect
import subprocess
import sys

import pytest

from vallis.chem import _mmpa, mmpa


def _analyzed(*molecules, method="fragmentation"):
    analyzer = _mmpa.Analyzer(method)
    for molecule, external_id in molecules:
        analyzer.add_molecule(molecule, external_id)
    analyzer.analyze()
    return analyzer


def test_fresh_package_import_exposes_raw_module_without_prior_openeye_import():
    code = """
import sys
assert "openeye.oechem" not in sys.modules
from vallis.chem import mmpa
from vallis.chem import _mmpa
import vallis.chem._mmpa as low
assert _mmpa is low
assert hasattr(_mmpa, "Analyzer")
assert hasattr(_mmpa, "ScoringOptions")
assert mmpa.Analyzer is _mmpa.Analyzer
assert "openeye.oechem" not in sys.modules
"""
    subprocess.run([sys.executable, "-c", code], check=True)


def test_cpp_analyzer_binding_accepts_smiles():
    analyzer = _mmpa.Analyzer()
    assert analyzer.get_method_name() == "fragmentation"
    analyzer.add_molecule("Cc1ccccc1", "tol")
    analyzer.add_molecule("Oc1ccccc1", "phenol")
    analyzer.analyze()

    assert len(analyzer.get_pairs()) > 0


def test_pair_binding_reports_variable_fragment_heavy_atom_counts():
    pairs = _analyzed(("Clc1ccccc1", "chloro"), ("CCc1ccccc1", "ethyl")).get_pairs()
    counts = {
        (pair.get_source_external_id(), pair.get_target_external_id()): (
            pair.get_source_variable_heavy_atoms(),
            pair.get_target_variable_heavy_atoms(),
        )
        for pair in pairs
    }

    # The backend records what it measured; the getters would report the same
    # numbers from the SMILES even if it stopped, so assert the recording too.
    assert all(pair.has_recorded_variable_heavy_atom_counts() for pair in pairs)

    # The shared phenyl constant leaves [*:1]Cl (one heavy atom) against
    # [*:1]CC (two), reported in each pair's own direction.
    assert counts[("chloro", "ethyl")] == (1, 2)
    assert counts[("ethyl", "chloro")] == (2, 1)


def test_fragmentation_binding_exposes_hydrogen_constant():
    from openeye import oechem  # type: ignore[import-untyped]

    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, "c1ccccc1O")
    fragmenter = _mmpa.Fragmenter()
    fragmenter.set_max_cuts(1)
    benzene = _mmpa.MoleculeRecord.from_smiles(1, "c1ccccc1", "benzene")

    fragmentations = fragmenter.fragment(7, mol)

    assert any(
        fragmentation.get_constant_smiles() == "[*:1]c1ccccc1"
        and fragmentation.get_variable_smiles() == "[*:1]O"
        and fragmentation.get_constant_with_hydrogen_smiles() == benzene.get_canonical_smiles()
        for fragmentation in fragmentations
    )


def test_environment_fingerprint_helper_is_exposed_to_python():
    fingerprints = _mmpa.compute_constant_environment_fingerprints("[*:1]CCO", 0, 2)

    assert len(fingerprints) == 3
    assert fingerprints[0].get_radius() == 0
    assert fingerprints[0].get_smarts()
    assert fingerprints[0].get_pseudo_smiles()
    assert ":1]" in fingerprints[0].get_smarts()


def test_query_environment_binding_is_exposed_to_python():
    environments = mmpa.compute_query_environments("c1cccnc1O", 0, 2)

    assert isinstance(environments, mmpa.QueryEnvironmentList)
    assert len(environments) > 0
    assert {environment.get_radius() for environment in environments} >= {0, 1, 2}
    assert "[*:1]O" in {environment.get_variable_smiles() for environment in environments}
    assert all(environment.get_smarts() for environment in environments)
    assert all(environment.get_pseudo_smiles() for environment in environments)


def test_rule_environment_statistics_binding_is_exposed_to_python():
    analyzer = mmpa.Analyzer()
    analyzer.add_molecule("Cc1ccccc1", id="tol")
    analyzer.add_molecule("Oc1ccccc1", id="phenol")
    analyzer.add_property("tol", "pIC50", 6.0)
    analyzer.add_property("phenol", "pIC50", 7.5)
    analyzer.analyze()

    # oemmpa's store facade saved one orientation of each pair by default
    # (index_mode="mmpdb"); the SWIG method takes the equivalent options.
    one_orientation = _mmpa.QueryOptions()
    one_orientation.set_symmetric(False)
    store = mmpa.DuckDBStore()
    store.save_analyzer(analyzer, one_orientation)

    rows = store.get_rule_environment_statistics("pIC50")

    assert isinstance(rows, mmpa.RuleEnvironmentStatisticsList)
    assert len(rows) == 6
    assert rows[0].get_property_name() == "pIC50"
    assert rows[0].get_transform_smiles()
    assert rows[0].get_smarts()
    assert rows[0].get_pseudo_smiles()
    assert rows[0].get_count() == 1
    assert rows[0].get_avg() == pytest.approx(1.5)


def _accepts_method(method):
    analyzer = _analyzed(("Cc1ccccc1", "tol"), ("Oc1ccccc1", "phenol"), method=method)

    assert analyzer.get_method_name() == method
    assert len(analyzer.get_pairs()) > 0


def test_cpp_analyzer_binding_accepts_explicit_fragmentation_method():
    _accepts_method("fragmentation")


def test_cpp_analyzer_binding_accepts_dmcss_method():
    _accepts_method("dmcss")


def test_cpp_analyzer_binding_accepts_oemedchem_method():
    _accepts_method("oemedchem")


def test_cpp_analyzer_binding_accepts_openeye_molecules():
    from openeye import oechem  # type: ignore[import-untyped]

    toluene = oechem.OEGraphMol()
    phenol = oechem.OEGraphMol()
    oechem.OESmilesToMol(toluene, "Cc1ccccc1")
    oechem.OESmilesToMol(phenol, "Oc1ccccc1")

    assert len(_analyzed((toluene, "tol"), (phenol, "phenol")).get_pairs()) > 0


def test_query_options_and_scoring_options_binding():
    scoring = _mmpa.ScoringOptions()
    scoring.set_mode(_mmpa.ScoringMode_KEEP_ALL)
    options = _mmpa.QueryOptions()
    options.set_scoring_options(scoring)
    assert options.get_scoring_options().get_mode() == _mmpa.ScoringMode_KEEP_ALL


def test_query_options_variable_fragment_bounds_binding():
    options = _mmpa.QueryOptions()
    # The maximum defaults to 10 (mmpdb's default); the others default to the
    # -1 "no limit" sentinel.
    assert options.get_max_variable_heavies() == 10
    assert options.get_min_variable_heavies() == -1
    assert options.get_max_variable_ratio() == -1.0
    assert options.get_min_variable_ratio() == -1.0

    options.set_max_variable_heavies(10)
    options.set_min_variable_heavies(1)
    options.set_max_variable_ratio(0.99)
    options.set_min_variable_ratio(0.1)
    assert options.get_max_variable_heavies() == 10
    assert options.get_min_variable_heavies() == 1
    assert options.get_max_variable_ratio() == 0.99
    assert options.get_min_variable_ratio() == 0.1

    # Invalid bounds raise InvalidQueryError, a ValueError (oemmpa: RuntimeError).
    with pytest.raises(mmpa.InvalidQueryError):
        options.set_max_variable_heavies(-2)
    with pytest.raises(mmpa.InvalidQueryError):
        options.set_min_variable_ratio(-0.5)


def test_query_options_variable_heavies_filters_pairs_binding():
    analyzer = _analyzed(("CCc1ccccc1", "ethylbenzene"), ("CCCc1ccccc1", "propylbenzene"))

    asymmetric = _mmpa.QueryOptions()
    asymmetric.set_symmetric(False)
    assert len(analyzer.get_pairs(asymmetric)) == 1

    # The target variable fragment [*:1]CCC has 3 heavy atoms, so a max of 2
    # drops the pair (both sides must satisfy the bound).
    filtered = _mmpa.QueryOptions()
    filtered.set_symmetric(False)
    filtered.set_max_variable_heavies(2)
    assert len(analyzer.get_pairs(filtered)) == 0


def test_optional_duckdb_store_binding_loads_smiles_file(tmp_path):
    smiles_path = tmp_path / "molecules.smi"
    smiles_path.write_text(
        "Cc1ccccc1 toluene\nnot-a-smiles bad\nOc1ccccc1 phenol\n",
        encoding="utf-8",
    )

    store = mmpa.DuckDBStore()
    report = store.add_molecules_from_smiles_file(str(smiles_path))

    assert report.get_accepted_ids() == ("toluene", "phenol")
    assert report.get_accepted_count() == 2
    assert report.get_rejected_count() == 1
    assert report.get_errors()[0].row == 2
    assert store.get_row_count("compound") == 2


def test_cpp_exceptions_surface_as_runtime_error():
    # Each C++ error type now reaches Python as its own exception class.
    analyzer = _mmpa.Analyzer()
    analyzer.add_molecule("Cc1ccccc1", "tol")

    with pytest.raises(mmpa.DuplicateIdError, match="duplicate external id: tol"):
        analyzer.add_molecule("Oc1ccccc1", "tol")


def test_the_generated_module_says_how_to_read_its_raises_lines():
    """SWIG copies the headers' ``\\throws`` clauses, which name C++ types.

    The module docstring says that each such name is the Python exception
    class of the same name; the raw call shows a C++ error arriving as that
    class, and the class is a real exception, unlike oemmpa's wrapped one.
    """
    docstring = _mmpa.__doc__ or ""
    assert "RingPerceptionError" in docstring
    assert "exception class of the same name" in docstring

    with pytest.raises(mmpa.InvalidQueryError):
        _mmpa.TransformApplicator.build_variable_transform_smirks("not a transform")

    assert issubclass(_mmpa.RingPerceptionError, mmpa.FragmentationError)
    assert issubclass(_mmpa.RingPerceptionError, Exception)


def test_returned_pair_vector_elements_expose_getters():
    analyzer = _analyzed(("Cc1ccccc1", "tol"), ("Oc1ccccc1", "phenol"))

    pairs = analyzer.get_pairs()
    assert len(list(pairs)) == len(pairs)

    pair = pairs[0]
    assert pair.get_source_external_id() in {"tol", "phenol"}
    assert pair.get_target_external_id() in {"tol", "phenol"}
    assert pair.get_transform_smiles()

    transforms = analyzer.get_transforms()
    assert len(transforms) > 0
    assert len(list(transforms)) == len(transforms)
    assert transforms[0].get_evidence_count() > 0


def test_transform_addpair_exposes_only_the_copying_overload():
    """Pin the Python surface of ``Transform::AddPair`` to the copying overload.

    ``Transform::AddPair(MatchedPair&&)`` exists for the C++ grouping path only.
    Wrapped, its rvalue typemap would take ownership of the caller's
    ``MatchedPair`` and free an object Python still holds, so ``swig/mmpa.i``
    ignores it. The signature alone is not conclusive, because a build that
    exposed only the rvalue overload would present ``(self, pair)`` as well; the
    ownership half closes that gap.
    """
    signature = inspect.signature(_mmpa.Transform.add_pair)
    assert list(signature.parameters) == ["self", "pair"]
    assert not hasattr(_mmpa, "build_transforms")

    pair = _mmpa.MatchedPair(
        1, 2, "source", "target", "CC", "CO", "C[*:1]", "C[*:1]", "O[*:1]", 1, 0, 0
    )
    transform = _mmpa.Transform("C[*:1]>>O[*:1]")
    assert pair.thisown
    transform_smiles = pair.get_transform_smiles()

    transform.add_pair(pair)

    assert pair.thisown, "add_pair took ownership of the caller's MatchedPair"
    assert pair.get_transform_smiles() == transform_smiles
    stored_pairs = transform.get_pairs()
    assert len(stored_pairs) == 1
    assert stored_pairs[0].get_transform_smiles() == transform_smiles


def test_internal_cpp_helpers_are_not_exported_to_python():
    """Keep the stereo cleanup pass and the hydrogen-variable constant out of Python.

    ``render_fragment_smiles()`` runs the cleanup for its caller; exporting the
    pass as well would let Python mutate a molecule in place and render it
    with some other flag set. The constant is a C++ comparison value.
    """
    assert not hasattr(_mmpa, "clear_fragmentation_invalidated_stereo")
    assert not hasattr(_mmpa._mmpa_ext, "clear_fragmentation_invalidated_stereo")

    # SWIG publishes C++ globals on ``cvar``, so check there and on both modules.
    for name in ("HYDROGEN_VARIABLE_SMILES", "kHydrogenVariableSmiles"):
        assert not hasattr(_mmpa, name)
        assert not hasattr(_mmpa._mmpa_ext, name)
        swig_globals = getattr(_mmpa._mmpa_ext, "cvar", None)
        assert swig_globals is None or not hasattr(swig_globals, name)

    # Control: the renderer is deliberately exported and must survive the ignores.
    assert hasattr(_mmpa, "render_fragment_smiles")


def test_ring_search_queue_bound_seam_is_not_exported_to_python():
    """Keep the ring search's test seam out of the Python surface.

    It writes a process-wide value every worker reads, so a Python caller could
    only use it to make another thread's ring perception fail. The control
    half is the perception itself: decalin keeps its two six-membered rings.
    """
    from openeye import oechem  # type: ignore[import-untyped]

    for name in ("set_ring_search_queue_bound_for_tests", "ring_search_queue_bound"):
        assert not hasattr(_mmpa, name)
        assert not hasattr(_mmpa._mmpa_ext, name)

    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, "C1CCC2CCCCC2C1")
    assert sorted(len(ring) for ring in _mmpa.symmetrized_sssr(mol)) == [6, 6]


def test_explicit_threads_matches_default():
    pd = pytest.importorskip("pandas")

    df = pd.DataFrame({"smiles": ["Cc1ccccc1", "Oc1ccccc1"], "id": ["tol", "phenol"]})
    a = mmpa.analyze_dataframe(df, smiles="smiles", id="id")
    b = mmpa.analyze_dataframe(df, smiles="smiles", id="id", threads=2)
    assert len(a.get_pairs()) == len(b.get_pairs())
    assert b.last_analyze_worker_count() >= 1
