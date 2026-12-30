"""An RMSD matrix claims zero self-distance only, and Butina clusters it.

``tests/python/distance/test_rmsd.py`` holds the rest of oecluster's RMSD tests.
"""

from openeye import oechem

from vallis.chem import cluster, distance


def _pose(smiles, shift=0.0, title="mol"):
    """Build a single-conformer OEMol translated `shift` angstroms along x."""
    mol = oechem.OEMol()
    oechem.OESmilesToMol(mol, smiles)
    oechem.OEGenerate2DCoordinates(mol)
    coords = oechem.OEFloatArray(3 * mol.NumAtoms())
    mol.GetCoords(coords)
    if shift:
        for idx in range(0, len(coords), 3):
            coords[idx] += shift
        mol.SetCoords(coords)
    mol.SetTitle(title)
    return mol


def test_rmsd_is_stamped_zero_self_with_an_unknown_triangle():
    """Geometric comparisons claim zero self-distance and nothing more.

    ``triangle`` is ``"unknown"`` rather than ``True``: OERMSD is not
    documented to attain the exact minimum over the automorphism group, so the
    quotient-metric argument that would prove ``True`` does not close. Unknown
    is permissive, so clustering still runs.
    """
    mols = [_pose("CCCO", shift, f"p{i}")
            for i, shift in enumerate((0.0, 1.0, 3.0))]
    dist = distance.pdist(mols, "rmsd")
    assert dist.is_distance is True
    assert dist.metric_capabilities == {'zero_self': True,
                                        'triangle': "unknown"}
    assert dist.data_integrity == "complete"
    cluster.butina(dist, 1.5)

