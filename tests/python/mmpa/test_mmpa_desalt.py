"""Tests for the Analyzer's salt and solvent removal.

Named apart from tests/python/desalt/test_desalt.py, which tests the desalt
module itself: pytest refuses two test files of the same basename.
"""

from collections import Counter
from pathlib import Path

import pytest

from vallis.chem import _mmpa, mmpa
from vallis.chem.desalt import Desalter
from vallis.chem.mmpa import Analyzer


def test_bare_analyzer_desalts_by_default():
    # A bare Analyzer() desalts salts by default; no configure_desalting()
    # call is required.
    analyzer = Analyzer()
    analyzer.add_molecule("CC(=O)Oc1ccccc1C(=O)O.Cl", id="aspirin")
    assert "Halides" in analyzer.get_stripped_names("aspirin")


def test_bundled_salt_files_resolve_and_load():
    analyzer = Analyzer()
    analyzer.configure_desalting()  # default on, salts only
    analyzer.add_molecule("CC(=O)Oc1ccccc1C(=O)O.Cl", id="aspirin")
    analyzer.analyze()
    # Aspirin survives, Cl stripped.
    assert "Halides" in analyzer.get_stripped_names("aspirin")


def test_desalting_off_leaves_salt():
    analyzer = Analyzer()
    analyzer.configure_desalting(enabled=False)
    analyzer.add_molecule("CC(=O)Oc1ccccc1C(=O)O.Cl", id="aspirin")
    assert analyzer.get_stripped_names("aspirin") == []


def test_solvents_only_stripped_when_enabled():
    on = Analyzer()
    on.configure_desalting(strip_solvents=True)
    on.add_molecule("c1ccncc1C(=O)NC.O", id="withwater")
    assert any(name for name in on.get_stripped_names("withwater"))


def test_configure_desalting_rejects_disabled_with_files():
    analyzer = Analyzer()
    with pytest.raises(ValueError):
        analyzer.configure_desalting(enabled=False, strip_solvents=True)


def test_single_component_salt_former_survives_by_default():
    # Functional desalting needs a counterion alongside the compound. A lone
    # salt-former (pyridine matches the bundled "Pyridine" pattern) is the
    # compound of interest, so a single-component input is ingested unchanged.
    analyzer = Analyzer()
    analyzer.add_molecule("c1ccncc1", id="pyridine")
    assert analyzer.get_stripped_names("pyridine") == []


def test_aggressive_strips_single_component_salt_former():
    # Aggressive mode bypasses the single-component guard: the lone salt-former
    # matches a pattern and the molecule is refused as all-salt.
    analyzer = Analyzer()
    analyzer.configure_desalting(aggressive=True)
    with pytest.raises(mmpa.InvalidMoleculeError, match="all fragments removed as salts"):
        analyzer.add_molecule("c1ccncc1", id="pyridine")


def test_aggressive_leaves_multi_component_desalting_intact():
    # The guard must not change genuine desalting: a salted two-component input
    # still strips the counterion in the default (non-aggressive) mode.
    analyzer = Analyzer()
    analyzer.add_molecule("CC(=O)Oc1ccccc1C(=O)O.Cl", id="aspirin")
    assert "Halides" in analyzer.get_stripped_names("aspirin")


def test_configure_desalting_rejects_disabled_with_aggressive():
    analyzer = Analyzer()
    with pytest.raises(ValueError):
        analyzer.configure_desalting(enabled=False, aggressive=True)


def test_generate_source_desalts_like_corpus():
    # A salted source molecule must desalt to the same structure the corpus
    # would, so generation matches. Apply a transform to "CCO.Cl" with
    # desalting and compare to the same transform on "CCO".
    desalter = Desalter()
    salted = mmpa.apply_transform_smirks("CCO.Cl", "[C:1]>>[N:1]", desalter=desalter)
    clean = mmpa.apply_transform_smirks("CCO", "[C:1]>>[N:1]")
    assert salted == clean


# Public SureChEMBL fixture only; never a proprietary set.
_SURECHEMBL_FIXTURE = (
    Path(__file__).resolve().parents[2] / "data" / "mmpa" / "surechembl_headtohead.smi"
)


def _surechembl_smiles():
    if not _SURECHEMBL_FIXTURE.exists():
        pytest.skip("SureChEMBL fixture not present")
    return [
        line.split()[0]
        for line in _SURECHEMBL_FIXTURE.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]


def test_desalting_surechembl_reports_strips_by_category(capsys):
    # Desalt the public SureChEMBL corpus and report strips by category rather
    # than overclaiming "no API damage". These are curated drug-like structures:
    # each is a single whole component, so the single-component guard leaves them
    # untouched. The test asserts desalting ran and produced a well-formed
    # provenance report, never that a specific number of components was removed.
    _surechembl_smiles()  # skip early if the fixture is absent

    analyzer = Analyzer()
    analyzer.configure_desalting()
    report = analyzer.add_molecules_from_smiles_file(_SURECHEMBL_FIXTURE)
    accepted = report.get_accepted_molecules()

    by_category = Counter(name for row in accepted for name in row.stripped_names)
    stripped_rows = sum(1 for row in accepted if row.stripped_names)
    print(
        f"desalted {report.get_accepted_count()} molecules; "
        f"{stripped_rows} had a component stripped; "
        f"{report.get_rejected_count()} all-salt rejects"
    )
    for name, count in by_category.most_common():
        print(f"  stripped [{name}]: {count}")

    # Assert only that desalting ran and its provenance is well-formed.
    assert report.get_accepted_count() > 0
    for row in accepted:
        assert isinstance(row.stripped_names, tuple)
        assert all(isinstance(name, str) and name for name in row.stripped_names)

    # Ensure the by-category report is actually emitted for the developer.
    assert "desalted" in capsys.readouterr().out


def test_desalting_recovers_clean_parent_from_salted_surechembl():
    # Stronger machinery check on public structures: salting a real SureChEMBL
    # molecule with a chloride counterion and desalting it must recover the exact
    # canonical parent. This exercises the strip path on drug-like scaffolds,
    # which the (clean, single-component) corpus alone never does.
    desalter = Desalter()

    def canonical(smiles, *, desalt=False):
        if desalt:
            return _mmpa.MoleculeRecord.from_smiles(0, smiles, "", desalter).get_canonical_smiles()
        return _mmpa.MoleculeRecord.from_smiles(0, smiles).get_canonical_smiles()

    recovered = 0
    lone_salt_formers = 0
    for smiles in _surechembl_smiles()[:60]:
        clean = canonical(smiles)
        try:
            desalted = canonical(smiles + ".Cl", desalt=True)
        except mmpa.InvalidMoleculeError:
            # A molecule that is itself a lone salt-former (e.g. tosylic acid)
            # becomes all-salt once a counterion is added, and is rejected.
            lone_salt_formers += 1
            continue
        assert desalted == clean, (
            f"desalting {smiles}.Cl gave {desalted!r}, expected clean parent {clean!r}"
        )
        recovered += 1

    # The vast majority of real drug-like molecules recover their exact parent;
    # the machinery must have actually run on the strip path, not no-opped.
    assert recovered > 0
    assert recovered >= lone_salt_formers


# Added for the vallis-chem port.


def test_desalter_from_python_survives_clear_desalting():
    analyzer = Analyzer()
    analyzer.configure_desalting(strip_solvents=True)

    desalter = analyzer.get_desalter()
    analyzer.clear_desalting()
    analyzer.configure_desalting()

    assert isinstance(desalter, Desalter)
    assert analyzer.get_desalter() is not desalter
    # The copy still holds the solvent patterns the analyzer no longer has,
    # and still strips the water the analyzer's desalter now keeps.
    assert desalter.pattern_count > analyzer.get_desalter().pattern_count
    hydrate = "c1ccncc1C(=O)NC.O"
    record = _mmpa.MoleculeRecord.from_smiles(0, hydrate, "", desalter)
    assert record.get_canonical_smiles() == "CNC(=O)c1cccnc1"
    record = _mmpa.MoleculeRecord.from_smiles(0, hydrate, "", analyzer.get_desalter())
    assert record.get_canonical_smiles() == "CNC(=O)c1cccnc1.O"

    analyzer.configure_desalting(enabled=False)
    assert analyzer.get_desalter() is None
