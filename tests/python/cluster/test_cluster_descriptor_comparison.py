"""Descriptor matrices clustered by Butina, which reads their data-integrity stamp.

``tests/python/distance/test_descriptor_comparison.py`` holds the rest of
oecluster's descriptor comparison tests.
"""

import numpy as np
import pytest
from openeye import oechem

from vallis.chem import cluster, distance

SMILES = ["CCO", "CCC", "CCCC", "c1ccccc1", "CCN", "CCOC", "CC(=O)O", "CCCCCC"]


# Spec section 2.4's measured missingness set: 19 molecules, of which OpenEye
# cannot assign XLogP types to the last 6.
MISSINGNESS = [
    ("benzene", "c1ccccc1"),
    ("phenol", "c1ccc(O)cc1"),
    ("octane", "CCCCCCCC"),
    ("aspirin", "CC(=O)Oc1ccccc1C(=O)O"),
    ("procaine", "CCN(CC)CCOC(=O)c1ccccc1"),
    ("pyridine", "c1ccncc1"),
    ("ethanol", "CCO"),
    ("toluene", "Cc1ccccc1"),
    ("aniline", "Nc1ccccc1"),
    ("caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
    ("acetaminophen", "CC(=O)Nc1ccc(O)cc1"),
    ("ibuprofen", "CC(C)Cc1ccc(cc1)C(C)C(=O)O"),
    ("naphthalene", "c1ccc2ccccc2c1"),
    ("sodium", "[Na+]"),
    ("iron", "[Fe]"),
    ("helium", "[He]"),
    ("platinum", "[Pt]"),
    ("uranium", "[U]"),
    ("silicon", "[Si]"),
]


UNTYPED = ["sodium", "iron", "helium", "platinum", "uranium", "silicon"]


def _mols(smiles_list=None):
    mols = []
    for idx, smi in enumerate(smiles_list or SMILES):
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, smi)
        mol.SetTitle(f"mol{idx}")
        mols.append(mol)
    return mols


def _missingness_mols():
    mols = []
    for title, smi in MISSINGNESS:
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, smi)
        mol.SetTitle(title)
        mols.append(mol)
    return mols


def test_pdist_descriptor_is_stamped_as_a_metric():
    dist = distance.pdist(_mols(), "descriptor")
    assert dist.metric_capabilities == {'zero_self': True, 'triangle': True}
    assert dist.data_integrity == "complete"
    cluster.butina(dist, 1.0)


def test_a_finite_propagate_matrix_is_stamped_complete_and_clusters():
    """The stamp describes the data, not the policy that permitted a NaN.

    ``missing='propagate'`` used to stamp ``nan_present`` from the policy name
    alone, so a matrix with no non-finite entry anywhere was refused with
    "contains non-finite entries" -- a claim that was not true of it.
    """
    dist = distance.pdist(_mols(), "descriptor", missing="propagate")
    assert np.isfinite(dist.condensed).all()
    assert dist.data_integrity == "complete"
    cluster.butina(dist, threshold=0.5)


def test_a_propagate_matrix_that_really_holds_a_nan_is_still_refused():
    """The half that proves the fix did not simply disable the refusal."""
    dist = distance.pdist(_missingness_mols(), "descriptor",
                          missing="propagate")
    assert not np.isfinite(dist.condensed).all()
    assert dist.data_integrity == "nan_present"
    with pytest.raises(ValueError, match="non-finite entries"):
        cluster.butina(dist, threshold=0.5)


def test_ignore_is_stamped_subset_scored_and_overridable():
    dist = distance.pdist(_mols(), "descriptor", metric="euclidean",
                          missing="ignore")
    assert dist.data_integrity == "subset_scored"
    with pytest.raises(ValueError, match="subset"):
        cluster.butina(dist, 1.0)
    cluster.butina(dist, 1.0, allow_nonmetric=True)


def test_complete_case_excludes_the_untyped_species_end_to_end():
    """The real oracle for spec section 2.4, with nothing monkeypatched.

    19 molecules in, 6 of which OpenEye cannot assign XLogP types to, so a
    13x13 matrix comes out and it is stamped ``complete``: the exclusions
    happened before scoring, so nothing that survived is missing anything.
    Asserted by title, because an assertion on the count alone still passes
    when the mask lands on the wrong rows.
    """
    mols = _missingness_mols()
    dist = distance.pdist(mols, "descriptor")

    assert dist.num_samples == 13
    assert len(dist.condensed) == 13 * 12 // 2
    assert dist.labels == [title for title, _ in MISSINGNESS
                           if title not in UNTYPED]
    excluded = [index for index, _ in dist.params['excluded_items']]
    assert [MISSINGNESS[index][0] for index in excluded] == UNTYPED
    assert all(reason == "missing-descriptor"
               for _, reason in dist.params['excluded_items'])

    assert dist.data_integrity == "complete"
    assert np.all(np.isfinite(dist.condensed))
    cluster.butina(dist, 1.0)


def test_overflow_during_scoring_downgrades_the_stamp():
    """Facts are read after the computation, never from the builder.

    Every descriptor here is present and finite; only the Minkowski
    accumulator overflows while pairs are scored. A gate that read facts at
    build time would stamp ``complete`` and admit an all-infinite matrix.
    """
    dist = distance.pdist(_mols(), "descriptor", metric="minkowski", p=400.0)
    assert dist.data_integrity == "nan_present"
    with pytest.raises(ValueError, match="cannot be overridden"):
        cluster.butina(dist, 1.0)
    with pytest.raises(ValueError, match="cannot be overridden"):
        cluster.butina(dist, 1.0, allow_nonmetric=True)

