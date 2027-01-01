"""Ctrl-C stops a distance run that is under way in C++.

Every case that sends a signal runs in a child interpreter (see
``_interrupts``), on input that would keep it busy for minutes. The chunks are
far larger than the default, so a run that looked for the signal only between
chunks would fail too.
"""

import json
import os
import re
import signal
import subprocess
import sys
import textwrap
import threading
from concurrent.futures import ThreadPoolExecutor

import pytest
from _interrupts import (
    BOUND,
    PRELUDE,
    child_environment,
    interrupt,
    needs_sigint,
    raises_a_signal_once,
)
from openeye import oechem

from vallis.chem import distance

pytestmark = needs_sigint

# The mode is set before the first molecule exists; 8 has neither the Mutexed
# nor the ThreadLocal bit, so the run keeps the GIL and one worker.
_CASE = """
    import threading

    mode, workers, call = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    if mode:
        oechem.OESetMemPoolMode(mode)

    from vallis.chem import distance

    options = dict(search_mode="exhaustive", num_threads=workers, chunk_size=100000)
    mols = molecules(1200)
    try:
        started()
        if call == "pdist":
            distance.pdist(mols, "mcs", **options)
        else:
            distance.cdist(mols[:600], mols[600:], "mcs", **options)
    except KeyboardInterrupt:
        print("interrupted", threading.active_count())
"""


@pytest.mark.parametrize("call", ["pdist", "cdist"])
@pytest.mark.parametrize(("mode", "workers"), [(0, 4), (0, 1), (8, 4)],
                         ids=["workers", "one-worker", "unsafe-pool-mode"])
def test_ctrl_c_stops_a_run(call, mode, workers):
    ended = interrupt(_CASE, mode, workers, call)
    assert ended.stdout == "interrupted 1\n", ended.stderr[-4000:]
    assert ended.returncode == 0
    assert ended.elapsed < 10.0


def test_ctrl_c_stops_a_run_with_the_default_chunks():
    script = _CASE.replace(", chunk_size=100000", "")
    ended = interrupt(script, 0, 4, "pdist")
    assert ended.stdout == "interrupted 1\n", ended.stderr[-4000:]


def test_ctrl_c_removes_the_output_of_an_interrupted_pdist(tmp_path):
    ended = interrupt("""
        import os

        from vallis.chem import distance

        try:
            mols = molecules(1200)
            started()
            distance.pdist(mols, "mcs", search_mode="exhaustive", output=sys.argv[1])
        except KeyboardInterrupt:
            print("interrupted")
    """, tmp_path / "matrix.bin")
    assert ended.stdout == "interrupted\n", ended.stderr[-4000:]
    assert os.listdir(tmp_path) == []


@pytest.mark.parametrize("workers", [4, 1])
def test_a_handler_that_returns_lets_the_run_finish(workers):
    ended = interrupt("""
        import numpy as np

        from vallis.chem import distance

        calls = []
        signal.signal(signal.SIGINT, lambda signum, frame: calls.append(signum))
        # More than a second of work, so that both signals arrive during the run.
        workers = int(sys.argv[1])
        mols = molecules(18 if workers == 1 else 35)
        options = dict(search_mode="exhaustive", num_threads=workers)
        started()
        interrupted = distance.pdist(mols, "mcs", **options)
        during = len(calls)
        reference = distance.pdist(mols, "mcs", **options)
        print(during, np.array_equal(interrupted.condensed, reference.condensed))
    """, workers, signals=2, delay=0.3)
    assert ended.stdout == "2 True\n", ended.stderr[-4000:]


def test_a_handler_exception_other_than_keyboard_interrupt_is_raised_unchanged():
    # A fingerprint pdist runs in the comparison's own bulk kernel, which
    # reports C++ failures as ComparisonError; the handler's must not be one.
    ended = interrupt("""
        import numpy as np

        from vallis.chem import distance

        class Stop(Exception):
            pass

        def handler(signum, frame):
            raise Stop("from the handler")

        signal.signal(signal.SIGINT, handler)
        mols = molecules(4) * 2000
        comparison = distance.FingerprintComparison(mols, metric="tanimoto")
        started()
        try:
            while True:
                distance.pdist(mols, comparison, num_threads=2)
        except BaseException as error:
            print(type(error).__name__, error)
    """)
    assert ended.stdout == "Stop from the handler\n", ended.stderr[-4000:]


# --- Runs on another thread ---

# The run is still under way when the interpreter finalizes. Until the process
# ends, a thread that asks for the GIL is ended, and with it the stack that the
# workers read. Lingering keeps that window open well past one checkpoint.
_LINGER = """
    import threading
    import time

    from vallis.chem import distance

    class Linger:
        def __del__(self, sleep=time.sleep):
            sleep(0.3)

    # Not a global of this script: the other thread keeps those alive.
    sys.linger = Linger()
    mols = molecules(int(sys.argv[1]))

    def run():
        distance.pdist(mols, "mcs", search_mode="exhaustive", num_threads=4)
"""

_ENDS_NORMALLY = _LINGER + """
    threading.Thread(target=run, daemon=True).start()
    started()
    time.sleep(0.3)
"""

_ENDS_BY_CTRL_C = _LINGER + """
    thread = threading.Thread(target=run)
    thread.start()
    started()
    thread.join()
"""


# From Python 3.13 on, an interrupted join() no longer lets the interpreter
# finalize under an ordinary thread, so that run is short enough to wait for.
@pytest.mark.parametrize(("script", "count", "signals", "status"),
                         [(_ENDS_NORMALLY, 300, 0, 0),
                          (_ENDS_BY_CTRL_C, 50, 1, -signal.SIGINT)],
                         ids=["daemon-thread", "ctrl-c-during-join"])
def test_the_interpreter_can_exit_during_a_run_on_another_thread(script, count, signals, status):
    # A read of freed memory need not crash, hence the repetitions.
    with ThreadPoolExecutor(4) as pool:
        ended = list(pool.map(lambda _: interrupt(script, count, signals=signals), range(4)))
    assert [child.returncode for child in ended] == [status] * len(ended), ended


# --- Calls from a progress callback ---

_NESTED = """
    import time

    from vallis.chem import distance, fingerprint, similarity

    workers, call = int(sys.argv[1]), sys.argv[2]
    mols = molecules(1200)
    batch = fingerprint.Batch.from_molecules(molecules(8000), fingerprint.MorganGenerator())
    calls = []

    def similarities():
        # Each call outlasts the interval of the outer run's checkpoint, and has
        # one worker, because threads of its own would not see the outer run.
        end = time.monotonic() + 1.5
        while time.monotonic() < end:
            similarity.pdist(batch, similarity.Metric.tanimoto(), num_threads=1)

    def distances():
        distance.pdist(mols, "mcs", search_mode="exhaustive", num_threads=2)

    def progress(completed, total):
        calls.append(completed)
        if len(calls) > 1:
            return
        started()
        try:
            {"similarity": similarities, "distance": distances}[call]()
        except Exception as error:
            print("inside:", type(error).__name__, error)
            raise

    try:
        distance.pdist(mols, "mcs", search_mode="exhaustive", num_threads=workers,
                       chunk_size=1, progress=progress)
    except KeyboardInterrupt:
        print("interrupted")
"""


# A distance run nested in a worker's callback is not on the main thread, so it
# would run to its end; only the main thread's is stopped.
@pytest.mark.parametrize(("workers", "call"),
                         [(1, "similarity"), (4, "similarity"), (1, "distance")])
def test_ctrl_c_during_a_call_from_a_progress_callback(workers, call):
    ended = interrupt(_NESTED, workers, call)
    assert ended.stdout == "interrupted\n", ended.stderr[-4000:]
    assert ended.elapsed < 10.0


# --- A signal while the wrapper reads the application's state ---

# The two Python functions that every wrapped call reads before its native work.
_READS = {"pool-mode": (oechem, "OEGetMemPoolMode"), "main-thread": (threading, "main_thread")}


def _raise(error):
    raise error


@pytest.fixture
def scored():
    """A comparison of three molecules, and the calls that its pdist makes."""
    mols = []
    for smiles in ("CCO", "CCN", "c1ccccc1"):
        mol = oechem.OEGraphMol()
        assert oechem.OESmilesToMol(mol, smiles)
        mols.append(mol)
    comparison = distance.FingerprintComparison(mols, metric="tanimoto")
    calls = []

    def run():
        return distance.pdist(mols, comparison, progress=lambda *args: calls.append(args))

    return run, calls


@pytest.mark.parametrize("read", _READS)
@pytest.mark.parametrize("error", [KeyboardInterrupt("ctrl-c"), SystemExit(3),
                                   TimeoutError("too slow")],
                         ids=lambda error: type(error).__name__)
def test_a_handler_that_raises_during_a_read_stops_the_call(monkeypatch, scored, read, error):
    run, calls = scored
    module, name = _READS[read]
    with monkeypatch.context() as patch:
        patch.setattr(module, name, raises_a_signal_once(getattr(module, name), error))
        with pytest.raises(type(error)) as raised:
            run()
    assert raised.value is error
    assert calls == []
    assert run().num_samples == 3


@pytest.mark.parametrize("read", _READS)
def test_a_read_that_always_fails_falls_back(monkeypatch, scored, read):
    run, calls = scored
    expected = run().condensed.tolist()
    calls.clear()
    with monkeypatch.context() as patch:
        patch.setattr(*_READS[read], lambda: _raise(RuntimeError("broken")))
        assert run().condensed.tolist() == expected
    assert calls


@pytest.mark.parametrize("read", _READS)
def test_a_keyboard_interrupt_during_the_second_read_stops_the_call(monkeypatch, scored, read):
    run, calls = scored
    errors = [RuntimeError("broken"), KeyboardInterrupt()]
    with monkeypatch.context() as patch:
        patch.setattr(*_READS[read], lambda: _raise(errors.pop(0)))
        with pytest.raises(KeyboardInterrupt):
            run()
    assert calls == []


# --- mol_distance ---

_COMMAND = PRELUDE + textwrap.dedent("""
    from vallis.chem.distance.cli import main

    main(sys.argv[1:], prog_name="mol_distance")
""")


@pytest.fixture
def large_input(tmp_path):
    path = tmp_path / "input" / "mols.smi"
    path.parent.mkdir()
    namespace = {}
    exec(PRELUDE[PRELUDE.index("SMILES ="):PRELUDE.index("def molecules")], namespace)
    smiles = namespace["SMILES"]
    path.write_text("".join(f"{smiles[i % len(smiles)]} mol{i}\n" for i in range(1200)))
    return path


@pytest.mark.parametrize("existing", [False, True], ids=["new", "existing"])
@pytest.mark.parametrize("extension", [".npy", ".npz"])
def test_ctrl_c_ends_mol_distance_and_leaves_no_file(large_input, tmp_path, extension, existing):
    directory = tmp_path / "out"
    directory.mkdir()
    output = directory / f"d{extension}"
    if existing:
        output.write_bytes(b"earlier array")
        output.with_suffix(".json").write_text(json.dumps({"earlier": True}))
    before = {path.name: path.read_bytes() for path in directory.iterdir()}

    # FORCE_COLOR makes rich draw its progress bar into the pipe: the bar shows
    # when pairs are being scored, and hides the cursor, which must come back.
    process = subprocess.Popen(
        [sys.executable, "-c", _COMMAND, str(large_input), "-o", str(output),
         "--distance", "mcs", "--distance-option", "search_mode=exhaustive"],
        stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
        env={**child_environment(), "FORCE_COLOR": "1", "TERM": "xterm-256color",
             "COLUMNS": "100"})
    watchdog = threading.Timer(120.0, process.kill)
    watchdog.start()
    try:
        shown = b""
        # total=None shows no percentage, so this is the first finished chunk.
        while not re.search(rb"\d%", shown):
            read = os.read(process.stderr.fileno(), 65536)
            assert read, shown[-2000:]
            shown += read
        process.send_signal(signal.SIGINT)
        try:
            shown += process.communicate(timeout=BOUND)[1]
        except subprocess.TimeoutExpired:
            process.kill()
            process.communicate()
        assert process.returncode not in (0, -signal.SIGKILL)
    finally:
        watchdog.cancel()
        if process.poll() is None:
            process.kill()
            process.wait()

    assert b"Aborted" in shown
    assert b"\x1b[?25l" in shown
    assert shown.rindex(b"\x1b[?25h") > shown.rindex(b"\x1b[?25l")
    assert {path.name: path.read_bytes() for path in directory.iterdir()} == before
