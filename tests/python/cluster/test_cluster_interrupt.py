"""Ctrl-C stops a clustering or scoring run that computes its distances in C++.

Every case runs in a child interpreter (see ``_interrupts``) on molecules whose
pairs would keep it busy for minutes. ``tests/cpp/cluster/test_interruption.cpp``
checks every function that takes a comparison, and those that read a matrix.
"""

import pytest
from _interrupts import interrupt, needs_sigint

pytestmark = needs_sigint

_CASE = """
    from vallis.chem import cluster

    workers, call = int(sys.argv[1]), sys.argv[2]
    mols = molecules(1200)
    options = dict(comparison="mcs", search_mode="exhaustive", num_threads=workers)
    # Each stands for one way to share out the pairs: chunks of pairs, a team
    # of threads that lives for the whole run, and a scan of one row at a time.
    calls = {
        "butina": lambda: cluster.butina(mols, 0.4, **options),
        "hdbscan": lambda: cluster.hdbscan(mols, **options),
        "maxmin": lambda: cluster.maxmin_select(mols, count=600, **options),
    }
    try:
        started()
        calls[call]()
    except KeyboardInterrupt:
        print("interrupted")
"""


@pytest.mark.parametrize("workers", [4, 1])
@pytest.mark.parametrize("call", ["butina", "hdbscan", "maxmin"])
def test_ctrl_c_stops_a_run_from_a_comparison(call, workers):
    ended = interrupt(_CASE, workers, call)
    assert ended.stdout == "interrupted\n", ended.stderr[-4000:]
    assert ended.elapsed < 10.0


@pytest.mark.parametrize("existing", [False, True], ids=["new", "existing"])
def test_ctrl_c_ends_mol_cluster_and_leaves_no_file(tmp_path, existing):
    directory = tmp_path / "out"
    directory.mkdir()
    output = directory / "labels.csv"
    if existing:
        output.write_text("earlier\n")
    before = {path.name: path.read_bytes() for path in directory.iterdir()}
    mols = tmp_path / "mols.smi"
    ended = interrupt("""
        with open(sys.argv[1], "w") as stream:
            for index in range(1200):
                stream.write(f"{SMILES[index % len(SMILES)]} mol{index}\\n")

        from vallis.chem import _distance
        from vallis.chem.cluster.cli import main

        # mol_cluster shows no progress, so the native run announces itself.
        native = _distance._pdist

        def announced(*args):
            started()
            return native(*args)

        _distance._pdist = announced
        main(["cluster", sys.argv[1], "--algorithm", "butina", "--set", "threshold=0.4",
              "--distance", "mcs", "--distance-option", "search_mode=exhaustive",
              "--output", sys.argv[2]], prog_name="mol_cluster")
    """, mols, output)
    assert ended.returncode not in (0, -9), ended.stdout
    assert ended.stdout == ""
    assert "Aborted" in ended.stderr
    assert {path.name: path.read_bytes() for path in directory.iterdir()} == before
