"""An MCS matrix is accepted by every clustering and scoring entry point.

``tests/python/distance/test_mcs.py`` holds the rest of oecluster's MCS tests.
"""

import pytest
from openeye import oechem

from vallis.chem import cluster, distance

BENZENE = "c1ccccc1"


TOLUENE = "Cc1ccccc1"


CYCLOHEXANE = "C1CCCCC1"


MORPHINE = "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5"


def _mol(smiles, title="mol"):
    """Parse a SMILES. MCS is topological, so no embedding step is needed."""
    mol = oechem.OEMol()
    oechem.OESmilesToMol(mol, smiles)
    mol.SetTitle(title)
    return mol


def _gate_mols():
    return [_mol(BENZENE, "b"), _mol(TOLUENE, "t"),
            _mol(CYCLOHEXANE, "c"), _mol(MORPHINE, "m")]


@pytest.mark.parametrize("call", [
    lambda dm: cluster.butina(dm, 0.9),
    lambda dm: cluster.dbscan(dm, 0.9),
    lambda dm: cluster.hdbscan(dm, min_cluster_size=2),
    lambda dm: cluster.agglomerative(dm, n_clusters=2),
    lambda dm: cluster.k_medoids(dm, n_clusters=2),
    lambda dm: cluster.activity_landscape(dm, [0.0, 1.0, 2.0, 3.0]),
    lambda dm: cluster.modelability(dm, ["A", "A", "B", "B"]),
    lambda dm: cluster.report(cluster.butina(dm, 0.9), dm),
])
def test_every_entry_point_accepts_an_mcs_matrix(call):
    # triangle = "unknown" is permissive at the gate and data_integrity is
    # complete, so no entry point needs allow_nonmetric=True.
    dm = distance.pdist(_gate_mols(), "mcs")
    assert call(dm) is not None

