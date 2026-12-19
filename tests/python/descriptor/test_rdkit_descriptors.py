"""Conformance fixtures for the supported RDKit 2D descriptor surface."""

from __future__ import annotations

import json
from importlib import resources
from pathlib import Path

import pytest

from vallis.chem import descriptor

REFERENCE_FIXTURE = (
    Path(__file__).resolve().parents[2] / "data" / "descriptor" / "rdkit_references.json"
)

TIER_TOLERANCE = {"exact": 1e-8, "tight": 1e-4, "loose": 1e-2}


def _payload() -> dict:
    with REFERENCE_FIXTURE.open(encoding="utf-8") as handle:
        return json.load(handle)




def _openeye_mol(smiles: str):
    oechem = pytest.importorskip("openeye.oechem")
    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, smiles)
    return mol


def test_rdkit_source_registers_and_returns_full_width_row():

    calc = descriptor.Calculator([descriptor.RDKitSource()])
    assert len(calc.schema.names) == 213
    row = calc.compute(_openeye_mol("CCO"))
    # CountsWeights (Task 3), SurfacePolarity (Task 7), and Composite (Task 10) are
    # computed; the full RDKit 2D surface is now ported.
    assert row["HeavyAtomCount"] == 3
    assert row["TPSA"] == pytest.approx(20.23, rel=1e-4)
    assert row["qed"] == pytest.approx(0.4068, rel=1e-2)  # Composite family (Task 10)


def test_rdkit_schema_size_matches_fixture():

    payload = _payload()
    assert len(payload["definitions"]) == 213
    assert descriptor.rdkit_schema().names == tuple(d["name"] for d in payload["definitions"])


def test_packaged_rdkit_reference_matches_test_fixture():
    # vallis.chem builds the schema in C++ (test_reference_schemas.py compares it
    # with the fixture field by field), so the package ships no copy of the file.
    for package in ("vallis.chem", "vallis.chem.descriptor"):
        assert not resources.files(package).joinpath("rdkit_references.json").is_file()
    assert descriptor.rdkit_schema().names == tuple(d["name"] for d in _payload()["definitions"])


def test_rdkit_free_function_returns_full_width_row():

    row = descriptor.rdkit(_openeye_mol("CCO"))
    assert len(row.schema.names) == 213
    # CountsWeights (Task 3), Crippen (Task 7), and Composite (Task 10) are
    # computed; the full RDKit 2D surface is now ported.
    assert row["ExactMolWt"] == pytest.approx(46.0419, rel=1e-4)
    assert row["MolLogP"] == pytest.approx(-0.0014, abs=1e-3)
    assert row["qed"] == pytest.approx(0.4068, rel=1e-2)  # Composite family (Task 10)


def test_rdkit_native_free_functions_are_exported():
    from vallis.chem import _descriptor

    assert hasattr(_descriptor, "rdkit")
    assert hasattr(_descriptor, "rdkit_schema")


def test_rdkit_release_gil_for_concurrent_computation():
    """Verify rdkit releases the GIL during computation.

    A smoke test that exercises rdkit concurrently from multiple
    threads to confirm the exported trampoline releases the GIL (no deadlock,
    no serialization). Each thread computes the descriptor row for a small
    molecule and asserts the expected 213-column width. If the GIL were held,
    Python threads would serialize (functionally correct but not concurrent);
    this test simply confirms all threads complete successfully without error.
    """
    from concurrent.futures import ThreadPoolExecutor

    def compute_row(smiles: str) -> int:
        mol = _openeye_mol(smiles)
        row = descriptor.rdkit(mol)
        assert len(row.schema.names) == 213
        return len(row.schema.names)

    smiles_batch = ["CCO", "c1ccccc1", "CC(C)C", "CCCC", "C1CCCCC1"]
    with ThreadPoolExecutor(max_workers=4) as executor:
        results = list(executor.map(compute_row, smiles_batch))

    assert results == [213] * len(smiles_batch)


# Descriptors intentionally left uncomputed pending deep-dive follow-ups. The
# Gasteiger-dependent set has been resolved; SPS is now EXCLUDED from the schema
# (see RDKIT_EXCLUDED_DESCRIPTORS) rather than deferred, so it never appears here.
DEFERRED_DESCRIPTOR_NAMES: frozenset[str] = frozenset()


# Families enabled for conformance checking; grows as tasks land. This set
# enables the 21 dependency-free CountsWeights descriptors and the 11
# RingCounts descriptors.
ENABLED_DESCRIPTOR_NAMES: set[str] = {
    "MolWt", "HeavyAtomMolWt", "ExactMolWt", "NumValenceElectrons",
    "NumRadicalElectrons", "FpDensityMorgan1", "FpDensityMorgan2",
    "FpDensityMorgan3", "FractionCSP3", "HeavyAtomCount", "NHOHCount",
    "NOCount", "NumAmideBonds", "NumAtomStereoCenters", "NumBridgeheadAtoms",
    "NumHAcceptors", "NumHDonors", "NumHeteroatoms", "NumRotatableBonds",
    "NumSpiroAtoms", "NumUnspecifiedAtomStereoCenters",
    # RingCounts (Task 5): 11 dependency-free SSSR ring classifications.
    "RingCount", "NumAromaticRings", "NumAliphaticRings", "NumSaturatedRings",
    "NumAromaticCarbocycles", "NumAromaticHeterocycles", "NumAliphaticCarbocycles",
    "NumAliphaticHeterocycles", "NumSaturatedCarbocycles",
    "NumSaturatedHeterocycles", "NumHeterocycles",
    # Connectivity (Task 6): 20 float connectivity/shape indices.
    "Chi0", "Chi1", "Chi0n", "Chi1n", "Chi2n", "Chi3n", "Chi4n",
    "Chi0v", "Chi1v", "Chi2v", "Chi3v", "Chi4v", "HallKierAlpha",
    "Kappa1", "Kappa2", "Kappa3", "BertzCT", "BalabanJ", "Ipc", "AvgIpc",
    # Phi (Task 6): CountsWeights column wired to the Connectivity Kappa
    # artifacts via the group dependency resolver (first cross-group dependency).
    "Phi",
    # Crippen (Task 7): Wildman-Crippen atom-contribution sums over the H-added
    # molecule.
    "MolLogP", "MolMR",
    # SurfacePolarity (Task 7): Labute approximate surface area (total) and the
    # N/O-only topological polar surface area.
    "LabuteASA", "TPSA",
    # EState (Task 7): signed and absolute electrotopological-state extrema.
    "MaxEStateIndex", "MinEStateIndex", "MaxAbsEStateIndex", "MinAbsEStateIndex",
    # VSA (Task 8): 40 surface-area-binned descriptors across four sub-families,
    # each binning the shared per-atom vectors (Labute surface, Crippen SlogP/SMR,
    # EState) by RDKit's fixed bin bounds. SlogP_VSA9, SMR_VSA8, and EState_VSA11
    # are structurally-always-zero bins excluded from the schema. EState_VSA bins by
    # EState and accumulates the surface contribution; VSA_EState transposes that.
    "SlogP_VSA1", "SlogP_VSA2", "SlogP_VSA3", "SlogP_VSA4", "SlogP_VSA5",
    "SlogP_VSA6", "SlogP_VSA7", "SlogP_VSA8", "SlogP_VSA10", "SlogP_VSA11",
    "SlogP_VSA12",
    "SMR_VSA1", "SMR_VSA2", "SMR_VSA3", "SMR_VSA4", "SMR_VSA5", "SMR_VSA6",
    "SMR_VSA7", "SMR_VSA9", "SMR_VSA10",
    "EState_VSA1", "EState_VSA2", "EState_VSA3", "EState_VSA4", "EState_VSA5",
    "EState_VSA6", "EState_VSA7", "EState_VSA8", "EState_VSA9", "EState_VSA10",
    "VSA_EState1", "VSA_EState2", "VSA_EState3", "VSA_EState4", "VSA_EState5",
    "VSA_EState6", "VSA_EState7", "VSA_EState8", "VSA_EState9", "VSA_EState10",
    # Fragments (Task 9): all 85 of RDKit's fr_* SMARTS-count descriptors, each an
    # OESubSearch unique-match count on the H-suppressed, ring-perceived molecule.
    # 80 match RDKit's SMARTS directly. The other 5 (fr_bicyclic, fr_lactone,
    # fr_benzodiazepine, fr_HOCCN, fr_Ndealkylation2) constrain an atom with
    # RDKit's `R<n>` (SSSR ring-MEMBERSHIP) primitive, which OpenEye reads as a
    # ring-BOND count; they are computed by a relaxed match + SSSR-membership
    # post-filter using our own RDKit-faithful ring perception, and match RDKit
    # byte-exactly across the whole panel. See ring_constrained_fragments in
    # src/rdkit_descriptors.cpp.
    "fr_C_O", "fr_C_O_noCOO", "fr_Al_OH", "fr_Ar_OH", "fr_methoxy",
    "fr_oxime", "fr_ester", "fr_Al_COO", "fr_Ar_COO", "fr_COO", "fr_COO2",
    "fr_ketone", "fr_ether", "fr_phenol", "fr_aldehyde", "fr_quatN",
    "fr_NH2", "fr_NH1", "fr_NH0", "fr_Ar_N", "fr_Ar_NH", "fr_aniline",
    "fr_Imine", "fr_nitrile", "fr_hdrzine", "fr_hdrzone", "fr_nitroso",
    "fr_N_O", "fr_nitro", "fr_azo", "fr_diazo", "fr_azide", "fr_amide",
    "fr_priamide", "fr_amidine", "fr_guanido", "fr_Nhpyrrole", "fr_imide",
    "fr_isocyan", "fr_isothiocyan", "fr_thiocyan", "fr_halogen",
    "fr_alkyl_halide", "fr_sulfide", "fr_SH", "fr_C_S", "fr_sulfone",
    "fr_sulfonamd", "fr_prisulfonamd", "fr_barbitur", "fr_urea",
    "fr_term_acetylene", "fr_imidazole", "fr_furan", "fr_thiophene",
    "fr_thiazole", "fr_oxazole", "fr_pyridine", "fr_piperdine",
    "fr_piperzine", "fr_morpholine", "fr_lactam", "fr_tetrazole",
    "fr_epoxide", "fr_unbrch_alkane", "fr_benzene", "fr_phos_acid",
    "fr_phos_ester", "fr_nitro_arom", "fr_nitro_arom_nonortho",
    "fr_dihydropyridine", "fr_phenol_noOrthoHbond", "fr_Al_OH_noTert",
    "fr_para_hydroxylation", "fr_allylic_oxid", "fr_aryl_methyl",
    "fr_Ndealkylation1", "fr_alkyl_carbamate", "fr_ketone_Topliss",
    "fr_ArN",
    # The five R<n> ring-membership fragments (relaxed match + SSSR post-filter):
    "fr_bicyclic", "fr_lactone", "fr_benzodiazepine", "fr_HOCCN",
    "fr_Ndealkylation2",
    # BCUT2D (Task 10): the extreme eigenvalues of the Burden matrix under RDKit's
    # weightings (atomic mass / Gasteiger charge / Crippen logP / Crippen MR). RDKit
    # returns NaN (no Gasteiger parameters) on a handful of elements, marking all
    # eight nonfinite in the fixture for those molecules (comparison skipped there).
    # The six non-Gasteiger columns (MW/LOGP/MR HI/LOW) match RDKit within loose
    # across the panel and are enabled here.
    "BCUT2D_MWHI", "BCUT2D_MWLOW",
    "BCUT2D_CHGHI", "BCUT2D_CHGLO", "BCUT2D_LOGPHI", "BCUT2D_LOGPLOW",
    "BCUT2D_MRHI", "BCUT2D_MRLOW",
    # Composite (Task 10): RDKit's quantitative estimate of drug-likeness (qed),
    # the WEIGHT_MEAN geometric mean of eight ADS-mapped molecular properties.
    "qed",
    # PartialCharge (Task 11): Max/Min/MaxAbs/MinAbsPartialCharge reduce the shared
    # RDKit-Gasteiger charges per RDKit's _ChargeDescriptors semantics.
    "MaxPartialCharge", "MinPartialCharge", "MaxAbsPartialCharge", "MinAbsPartialCharge",
    # PEOE_VSA1..14: bucket the RDKit-faithful Gasteiger charges by RDKit's chgBins
    # and accumulate the Labute surface. The accessor now reproduces RDKit's
    # molecule-wide NaN on no-parameter elements and hypervalent main-group atoms,
    # so those charges route to the open tail bin (PEOE_VSA14) exactly like RDKit's
    # bisect_right (verified on C[Na], O=[Se]=O, [SiH5-]). All 14 match within loose.
    "PEOE_VSA1", "PEOE_VSA2", "PEOE_VSA3", "PEOE_VSA4", "PEOE_VSA5",
    "PEOE_VSA6", "PEOE_VSA7", "PEOE_VSA8", "PEOE_VSA9", "PEOE_VSA10",
    "PEOE_VSA11", "PEOE_VSA12", "PEOE_VSA13", "PEOE_VSA14",
}


def _tier_by_name(payload: dict) -> dict[str, str]:
    return {d["name"]: d["tier"] for d in payload["definitions"]}


def _values_by_name(payload: dict, row: dict) -> dict:
    names = [d["name"] for d in payload["definitions"]]
    return dict(zip(names, row["values"], strict=True))


def test_enabled_rdkit_descriptors_match_reference_at_tier():

    payload = _payload()
    tiers = _tier_by_name(payload)
    calc = descriptor.Calculator([descriptor.RDKitSource()])

    for row in payload["reference_rows"]:
        expected = _values_by_name(payload, row)
        actual = calc.compute(_openeye_mol(row["smiles"]))
        for name in ENABLED_DESCRIPTOR_NAMES:
            ref = expected[name]
            got = actual[name]
            assert got is not None, f"{name} @ {row['smiles']}"
            if isinstance(ref, dict):
                continue  # oracle error/missing; not enabled for exact match
            tol = TIER_TOLERANCE[tiers[name]]
            if isinstance(ref, bool) or isinstance(ref, int):
                assert got == ref, f"{name} @ {row['smiles']}: {got} != {ref}"
            else:
                assert got == pytest.approx(ref, rel=tol, abs=tol), \
                    f"{name} @ {row['smiles']} tier={tiers[name]}"


def test_full_213_surface_is_enabled_or_deferred():
    # SPS is EXCLUDED from the schema (not deferred), so all_names is the 213
    # schema descriptors and every one must be enabled; deferred stays empty.
    payload = _payload()
    all_names = {d["name"] for d in payload["definitions"]}

    missing_from_either = all_names - ENABLED_DESCRIPTOR_NAMES - DEFERRED_DESCRIPTOR_NAMES
    overlap = ENABLED_DESCRIPTOR_NAMES & DEFERRED_DESCRIPTOR_NAMES

    assert ENABLED_DESCRIPTOR_NAMES.isdisjoint(DEFERRED_DESCRIPTOR_NAMES), \
        f"enabled/deferred overlap: {overlap}"
    assert ENABLED_DESCRIPTOR_NAMES | DEFERRED_DESCRIPTOR_NAMES == all_names, \
        f"missing from enabled+deferred: {missing_from_either}"
    assert len(DEFERRED_DESCRIPTOR_NAMES) == 0, \
        f"deferred count changed: {len(DEFERRED_DESCRIPTOR_NAMES)} (expected 0)"
    assert len(ENABLED_DESCRIPTOR_NAMES) == 213, \
        f"enabled count changed: {len(ENABLED_DESCRIPTOR_NAMES)} (expected 213)"
