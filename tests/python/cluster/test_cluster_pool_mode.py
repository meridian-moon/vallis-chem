"""Under an OpenEye memory-pool mode that is not thread-safe, vallis.chem.cluster
runs OpenEye work one call and one thread at a time.

``tests/python/distance/test_pool_mode.py`` holds the comparison cases; the
cases here run ``murcko_scaffolds``, which perceives scaffolds with OpenEye.

``OESetMemPoolMode`` is fatal on a second call, so every case runs in a fresh
child interpreter that sets the mode before it creates a molecule. Mode 8
(UnboundedCache) has neither the Mutexed nor the ThreadLocal bit and is
unsafe; mode 10 (Default) is the control.
"""

import ctypes
import ctypes.util
import json
import os
import queue
import subprocess
import sys
import textwrap
import threading
import time

import pytest

pytest.importorskip("openeye.oechem")

SAFE = 10
UNSAFE = 8

_PRELUDE = textwrap.dedent(r'''
    import hashlib
    import json
    import sys

    mode, case = int(sys.argv[1]), sys.argv[2]

    from openeye import oechem

    oechem.OESetMemPoolMode(mode)

    from vallis.chem import cluster

    SMILES = ["c1ccc2ccccc2c1CCN", "C1CCC(CC1)c1ccncc1",
              "O=C(Nc1ccccc1)c1ccco1", "c1ccc(cc1)C1CCNCC1",
              "CC(=O)Nc1ccc(O)cc1", "c1ccc2c(c1)[nH]c1ccccc12",
              "O=C1CCCN1c1ccccc1", "CCOC(=O)c1ccc(N)cc1",
              "c1ccc(-c2ccccn2)nc1", "CN1CCN(CC1)c1ccc2ncccc2c1"]


    def molecules(count):
        """Deterministic, varied graphs."""
        made = []
        for index in range(count):
            mol = oechem.OEGraphMol()
            oechem.OESmilesToMol(mol, SMILES[index % len(SMILES)])
            made.append(mol)
        return made


    def murcko_digest(mols):
        found = cluster.murcko_scaffolds(mols, num_threads=8)
        return hashlib.sha256(repr(list(found)).encode()).hexdigest()[:16]


    # case -> (prepare inputs, run on them)
    CASES = {
        "murcko": (lambda: molecules(5000), murcko_digest),
    }
    prepare, execute = CASES[case]
''')

_RUN = '''
inputs = prepare()
print(json.dumps(execute(inputs)))
'''


# The parent samples this child's thread count between its ready and done
# lines. A sampler inside the child could not run while an unsafe-mode call
# keeps the GIL, so it would pass without measuring anything.
_READY = "__vallis_sampled_ready__"


_DONE = "__vallis_sampled_done__"


_SAMPLED = f'''
inputs = prepare()
print("{_READY}", flush=True)
sys.stdin.readline()
execute(inputs)
print("{_DONE}", flush=True)
'''


def _run(mode, case, timeout=900):
    result = subprocess.run(
        [sys.executable, "-X", "faulthandler", "-c", _PRELUDE + _RUN,
         str(mode), case],
        capture_output=True, text=True, timeout=timeout, check=False)
    assert result.returncode == 0, (
        mode, case, result.returncode, result.stderr[-3000:])
    return json.loads(result.stdout.strip().splitlines()[-1])


def _thread_counter():
    """A function from a process id to its OS thread count, or None where
    this platform offers no simple way to count."""
    if sys.platform.startswith("linux"):
        return lambda pid: len(os.listdir(f"/proc/{pid}/task"))
    if sys.platform == "darwin":
        # libSystem (find_library("c")) re-exports proc_pidinfo from libproc;
        # the C1-8 probe called it this way.
        libc = ctypes.CDLL(ctypes.util.find_library("c"), use_errno=True)

        class TaskInfo(ctypes.Structure):
            _fields_ = [("virtual", ctypes.c_uint64), ("resident", ctypes.c_uint64),
                        ("tuser", ctypes.c_uint64), ("tsys", ctypes.c_uint64),
                        ("thuser", ctypes.c_uint64), ("thsys", ctypes.c_uint64),
                        ("policy", ctypes.c_int32), ("faults", ctypes.c_int32),
                        ("pageins", ctypes.c_int32), ("cow", ctypes.c_int32),
                        ("msent", ctypes.c_int32), ("mrecv", ctypes.c_int32),
                        ("smach", ctypes.c_int32), ("sunix", ctypes.c_int32),
                        ("csw", ctypes.c_int32), ("threadnum", ctypes.c_int32),
                        ("numrunning", ctypes.c_int32), ("priority", ctypes.c_int32)]

        info = TaskInfo()
        libc.proc_pidinfo.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
                                      ctypes.POINTER(TaskInfo), ctypes.c_int]
        libc.proc_pidinfo.restype = ctypes.c_int

        def count(pid):
            # PROC_PIDTASKINFO is 4.
            size = libc.proc_pidinfo(pid, 4, ctypes.c_uint64(0),
                                     ctypes.byref(info), ctypes.sizeof(info))
            if size != ctypes.sizeof(info):
                raise OSError(ctypes.get_errno(), "proc_pidinfo")
            return info.threadnum

        return count
    return None


_COUNT_THREADS = _thread_counter()


def _peak_workers(mode, case, deadline=600):
    """Threads above the ready-time baseline at the busiest moment of the
    child's call. Both of the child's streams are drained by their own
    threads and one absolute deadline covers the whole run, so neither a
    missing sentinel nor a full pipe can block the parent; diagnostics are
    read only after the child has gone."""
    process = subprocess.Popen(
        [sys.executable, "-X", "faulthandler", "-c", _PRELUDE + _SAMPLED,
         str(mode), case],
        stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        text=True)
    lines = queue.Queue()
    errors = []

    def forward_out():
        for line in process.stdout:  # pyright: ignore[reportOptionalIterable]
            lines.put(line.strip())
        lines.put(None)

    def drain_err():
        errors.append(process.stderr.read())  # pyright: ignore[reportOptionalMemberAccess]

    out_reader = threading.Thread(target=forward_out, daemon=True)
    err_reader = threading.Thread(target=drain_err, daemon=True)
    out_reader.start()
    err_reader.start()
    finish = time.monotonic() + deadline
    failure = None
    baseline = peak = 0
    try:
        while True:
            remaining = finish - time.monotonic()
            if remaining <= 0:
                failure = f"{case}: no {_READY} line within {deadline} s"
                break
            try:
                line = lines.get(timeout=remaining)
            except queue.Empty:
                continue
            if line is None:
                failure = f"{case}: the child exited before it was ready"
                break
            if line == _READY:
                break
        if failure is None:
            for _ in range(50):
                baseline = max(baseline, _COUNT_THREADS(process.pid))
                time.sleep(0.001)
            process.stdin.write("go\n")  # pyright: ignore[reportOptionalMemberAccess]
            process.stdin.flush()  # pyright: ignore[reportOptionalMemberAccess]
            peak = baseline
            done = False
            while not done and failure is None:
                if time.monotonic() > finish:
                    failure = f"{case}: no {_DONE} line within {deadline} s"
                    break
                try:
                    peak = max(peak, _COUNT_THREADS(process.pid))
                except OSError:
                    pass  # the child may be exiting; the queue decides
                while True:
                    try:
                        line = lines.get_nowait()
                    except queue.Empty:
                        break
                    if line == _DONE:
                        done = True
                    elif line is None:
                        failure = f"{case}: the child exited before {_DONE}"
                        break
                time.sleep(0.0002)
        if failure is None:
            # The done line can arrive before the interpreter has shut down:
            # wait for a graceful exit within what is left of the deadline,
            # never kill a child that is finishing normally.
            remaining = finish - time.monotonic()
            if remaining <= 0:
                failure = f"{case}: the child did not exit within {deadline} s"
            else:
                try:
                    process.wait(timeout=remaining)
                except subprocess.TimeoutExpired:
                    failure = f"{case}: the child did not exit within {deadline} s"
    finally:
        if process.poll() is None:
            process.kill()
        process.wait()
        out_reader.join(timeout=30)
        err_reader.join(timeout=30)
    diagnostics = "".join(errors)[-3000:]
    assert failure is None, (failure, diagnostics)
    assert process.returncode == 0, diagnostics
    return peak - baseline


@pytest.mark.parametrize("case", ["murcko"])
def test_an_unsafe_pool_gives_the_default_pool_s_answer(case):
    assert _run(UNSAFE, case) == _run(SAFE, case)


@pytest.mark.skipif(_COUNT_THREADS is None,
                    reason="counts OS threads on Linux and macOS only")
def test_murcko_runs_one_worker_under_an_unsafe_pool():
    assert _peak_workers(SAFE, "murcko") >= 2
    assert _peak_workers(UNSAFE, "murcko") <= 1
