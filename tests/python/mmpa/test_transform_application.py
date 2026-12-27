"""Tests for the transform application functions.

An unreadable source molecule raises InvalidMoleculeError where oemmpa raised
ValueError (API map, apply_transform_smirks); a malformed transform raises
InvalidQueryError, which is a ValueError as before.
"""

import pytest

from vallis.chem import mmpa


def test_apply_transform_smirks_returns_canonical_product_smiles():
    products = mmpa.apply_transform_smirks(
        "Cc1ccccc1",
        "[CH3:2][*:1]>>[OH:2][*:1]",
    )

    assert products == ["c1ccc(cc1)O"]


def test_apply_transform_smirks_accepts_openeye_molecules():
    from openeye import oechem  # type: ignore[import-untyped]

    mol = oechem.OEGraphMol()
    assert oechem.OESmilesToMol(mol, "Cc1ccccc1")

    products = mmpa.apply_transform_smirks(
        mol,
        "[CH3:2][*:1]>>[OH:2][*:1]",
    )

    assert products == ["c1ccc(cc1)O"]


def test_apply_transform_smirks_deduplicates_symmetric_products():
    products = mmpa.apply_transform_smirks(
        "Cc1ccc(C)cc1",
        "[CH3:2][*:1]>>[OH:2][*:1]",
    )

    assert products == ["Cc1ccc(cc1)O"]


def test_apply_transform_smirks_returns_empty_list_for_non_matches():
    products = mmpa.apply_transform_smirks(
        "c1ccccc1",
        "[CH3:2][*:1]>>[OH:2][*:1]",
    )

    assert products == []


def test_apply_transform_smirks_raises_value_error_for_invalid_smiles():
    with pytest.raises(mmpa.InvalidMoleculeError, match="invalid SMILES: not a smiles"):
        mmpa.apply_transform_smirks(
            "not a smiles",
            "[CH3:2][*:1]>>[OH:2][*:1]",
        )


def test_apply_transform_smirks_raises_value_error_for_invalid_smirks():
    with pytest.raises(ValueError, match="invalid transform SMIRKS: not a smirks"):
        mmpa.apply_transform_smirks("Cc1ccccc1", "not a smirks")


def test_build_variable_transform_smirks_converts_single_atom_transform():
    assert mmpa.build_variable_transform_smirks("C[*:1]>>O[*:1]") == "[*:1][CH3:2]>>[*:1][OH:2]"


def test_apply_variable_transform_converts_and_applies_observed_transform():
    products = mmpa.apply_variable_transform("Cc1ccccc1", "C[*:1]>>O[*:1]")

    assert products == ["c1ccc(cc1)O"]


def test_apply_variable_transform_converts_and_applies_multi_atom_transform():
    assert mmpa.apply_variable_transform("CCc1ccccc1", "CC[*:1]>>O[*:1]") == [
        "c1ccc(cc1)O",
    ]
    assert mmpa.apply_variable_transform("Oc1ccccc1", "O[*:1]>>CC[*:1]") == [
        "CCc1ccccc1",
    ]


def test_apply_variable_transform_converts_and_applies_two_cut_transform():
    assert mmpa.apply_variable_transform(
        "c1ccc(CCc2ccccc2)cc1",
        "[*:1]CC[*:2]>>[*:1]O[*:2]",
    ) == ["c1ccc(cc1)Oc2ccccc2"]
    assert mmpa.apply_variable_transform(
        "c1ccc(CCc2ccccc2)cc1",
        "[*:2]CC[*:1]>>[*:1]O[*:2]",
    ) == ["c1ccc(cc1)Oc2ccccc2"]


def test_apply_variable_transform_converts_and_applies_three_cut_transform():
    assert mmpa.apply_variable_transform(
        "C(c1ccccc1)(c2ccccc2)c3ccccc3",
        "C([*:1])([*:2])[*:3]>>N([*:1])([*:2])[*:3]",
    ) == ["c1ccc(cc1)N(c2ccccc2)c3ccccc3"]


def test_build_variable_transform_smirks_rejects_mismatched_attachment_labels():
    with pytest.raises(
        ValueError,
        match=r"source and target variable attachment labels must match: "
        r"\[\*:1\]CC\[\*:2\]>>\[\*:1\]O\[\*:3\]",
    ):
        mmpa.build_variable_transform_smirks("[*:1]CC[*:2]>>[*:1]O[*:3]")


def test_apply_variable_transform_rejects_multi_cut_hydrogen_transform():
    transform = "C([*:1])[*:2]>>[*:1][H].O[*:2]"
    error = r"variable transform components must be connected: \[\*:1\]\[H\]\.O\[\*:2\]"

    with pytest.raises(ValueError, match=error):
        mmpa.build_variable_transform_smirks(transform)

    with pytest.raises(ValueError, match=error):
        mmpa.apply_variable_transform("CCO", transform)


def test_pair_result_applies_its_observed_transform():
    analyzer = mmpa.Analyzer()
    analyzer.add_molecule("Cc1ccccc1", id="tol")
    analyzer.add_molecule("Oc1ccccc1", id="phenol")

    pair = next(
        pair
        for pair in analyzer.analyze().get_pairs()
        if (pair.get_source_external_id(), pair.get_target_external_id()) == ("tol", "phenol")
    )

    assert pair.apply_transform() == ["c1ccc(cc1)O"]
    assert mmpa.apply_pair_transform(pair) == ["c1ccc(cc1)O"]


def test_generate_products_filters_transform_collection_by_evidence():
    analyzer = mmpa.Analyzer()
    analyzer.add_molecule("Cc1ccccc1", id="tol")
    analyzer.add_molecule("Oc1ccccc1", id="phenol")
    analyzer.add_molecule("Cc1ccccn1", id="methyl_pyridine")
    analyzer.add_molecule("Oc1ccccn1", id="hydroxy_pyridine")
    analyzer.add_molecule("Nc1ccccc1", id="aniline")
    transforms = analyzer.analyze().get_transforms()

    products = mmpa.generate_products(
        "Cc1ccccc1",
        transforms,
        min_evidence=2,
    )

    assert isinstance(products, mmpa.GeneratedProductList)
    assert len(products) == 2
    assert products[0].get_smiles() == "c1ccc(cc1)O"
    assert products[0].get_transform_smiles() == "[*:1]C>>[*:1]O"
    assert products[0].get_evidence_count() == 2
    assert products[1].get_smiles() == "Cc1ccccn1"
    assert products[1].get_transform_smiles() == "[*:1]c1ccccc1>>[*:1]c1ccccn1"
    assert products[1].get_evidence_count() == 2
    assert products.to_dicts() == [
        {
            "smiles": "c1ccc(cc1)O",
            "transform": "[*:1]C>>[*:1]O",
            "evidence_count": 2,
        },
        {
            "smiles": "Cc1ccccn1",
            "transform": "[*:1]c1ccccc1>>[*:1]c1ccccn1",
            "evidence_count": 2,
        },
    ]


def test_generate_products_rejects_removed_min_support_keyword():
    with pytest.raises(TypeError, match="min_support"):
        mmpa.generate_products(
            "Cc1ccccc1",
            [mmpa.Transform("[*:1]C>>[*:1]O")],
            min_support=0,  # pyright: ignore[reportCallIssue]
        )


def test_generate_products_deduplicates_equivalent_attachment_matches():
    transform = mmpa.Transform("C[*:1]>>O[*:1]")

    products = mmpa.generate_products(
        "Cc1ccc(C)cc1",
        [transform],
        min_evidence=0,
    )

    assert products.to_dicts() == [
        {
            "smiles": "Cc1ccc(cc1)O",
            "transform": "C[*:1]>>O[*:1]",
            "evidence_count": 0,
        }
    ]


def test_generate_products_keeps_distinct_transform_provenance_for_same_product():
    products = mmpa.generate_products(
        "Cc1ccccc1",
        [
            mmpa.Transform("C[*:1]>>O[*:1]"),
            mmpa.Transform("[*:1]C>>[*:1]O"),
        ],
        min_evidence=0,
    )

    assert products.to_dicts() == [
        {
            "smiles": "c1ccc(cc1)O",
            "transform": "C[*:1]>>O[*:1]",
            "evidence_count": 0,
        },
        {
            "smiles": "c1ccc(cc1)O",
            "transform": "[*:1]C>>[*:1]O",
            "evidence_count": 0,
        },
    ]


def test_generate_products_can_reject_unsupported_transform_collection_entries():
    unsupported = mmpa.Transform("C([*:1])[*:2]>>O[*:1]")

    with pytest.raises(
        ValueError,
        match=r"source and target variable attachment labels must match: "
        r"C\(\[\*:1\]\)\[\*:2\]>>O\[\*:1\]",
    ):
        mmpa.generate_products(
            "CCO",
            [unsupported],
            min_evidence=0,
            skip_unsupported=False,
        )


def test_generate_products_keeps_multi_cut_hydrogen_transform_unsupported():
    unsupported = mmpa.Transform("C([*:1])[*:2]>>[*:1][H].O[*:2]")

    assert len(mmpa.generate_products("CCO", [unsupported], min_evidence=0)) == 0

    with pytest.raises(
        ValueError,
        match=r"variable transform components must be connected: "
        r"\[\*:1\]\[H\]\.O\[\*:2\]",
    ):
        mmpa.generate_products(
            "CCO",
            [unsupported],
            min_evidence=0,
            skip_unsupported=False,
        )
