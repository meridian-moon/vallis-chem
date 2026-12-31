"""Ctrl-C stops a clustering or scoring run that computes its distances in C++.

Every case that sends a signal runs in a child interpreter (see ``_interrupts``) on molecules whose
pairs would keep it busy for minutes. ``tests/cpp/cluster/test_interruption.cpp``
checks every function that takes a comparison, and those that read a matrix.
"""

import threading

import pytest
from _interrupts import interrupt, needs_sigint, raises_a_signal_once
from openeye import oechem

from vallis.chem import cluster, distance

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


@pytest.mark.parametrize(("module", "name"), [(oechem, "OEGetMemPoolMode"),
                                              (threading, "main_thread")],
                         ids=["pool-mode", "main-thread"])
@pytest.mark.parametrize("error", [KeyboardInterrupt("ctrl-c"), TimeoutError("too slow")],
                         ids=lambda error: type(error).__name__)
def test_a_handler_that_raises_while_the_wrapper_reads_the_state_stops_the_call(
        monkeypatch, module, name, error):
    matrix = distance.Matrix.from_condensed([0.1, 0.8, 0.9])

    def run():
        # The native code refuses member 99, so another exception shows that
        # it was not entered.
        cluster.representative((0, 1, 99), matrix)

    with monkeypatch.context() as patch:
        patch.setattr(module, name, raises_a_signal_once(getattr(module, name), error))
        with pytest.raises(type(error)) as raised:
            run()
    assert raised.value is error
    with pytest.raises(RuntimeError, match="Cluster member index"):
        run()
    assert cluster.butina(matrix, threshold=0.5).num_clusters == 2


@pytest.mark.parametrize("error", [KeyboardInterrupt, TimeoutError])
def test_butina_raises_what_a_handler_raised_during_a_read(monkeypatch, error):
    matrix = distance.Matrix.from_condensed([0.1, 0.8, 0.9])
    with monkeypatch.context() as patch:
        patch.setattr(threading, "main_thread",
                      raises_a_signal_once(threading.main_thread, error()))
        with pytest.raises(error):
            cluster.butina(matrix, threshold=0.5)
