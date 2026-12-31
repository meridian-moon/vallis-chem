"""Run a script in a child interpreter and interrupt it once its work is under way.

A Ctrl-C test cannot run in pytest's own process, and the child has to set its
own SIGINT handler: a shell that starts a background job leaves SIGINT ignored,
and children inherit that.
"""

import os
import signal
import subprocess
import sys
import textwrap
import threading
import time
from typing import NamedTuple

import pytest

needs_sigint = pytest.mark.skipif(
    sys.platform == "win32", reason="Windows cannot send SIGINT to one child process"
)

# Far above what an interrupted run needs, even on a loaded machine, and far
# below what the runs in these tests take to finish.
BOUND = 30.0

# Defines ``molecules(count)``: drug-sized graphs whose exhaustive MCS search
# takes about 10 ms a pair, identical molecules included, so that a thousand of
# them keep any number of workers busy for minutes while no single pair does.
# started() tells the parent that the next statement is the long call.
PRELUDE = textwrap.dedent('''
    import signal
    import sys

    signal.signal(signal.SIGINT, signal.default_int_handler)

    from openeye import oechem

    SMILES = ["COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
              "COc1cc2ncnc(Nc3ccc(F)c(F)c3)c2cc1OCCCN1CCCCC1",
              "COc1cc2ncnc(Nc3ccc(C)c(Cl)c3)c2cc1OCCN1CCOCC1"]


    def molecules(count):
        made = []
        for index in range(count):
            mol = oechem.OEGraphMol()
            oechem.OESmilesToMol(mol, SMILES[index % len(SMILES)])
            made.append(mol)
        return made


    def started():
        print("STARTED", flush=True)
''')


class Interrupted(NamedTuple):
    """How an interrupted child ended.

    :ivar returncode: Its exit status.
    :ivar stdout: What it printed after ``STARTED``.
    :ivar stderr: What it wrote to standard error.
    :ivar elapsed: Seconds from the signal to its end.
    """

    returncode: int
    stdout: str
    stderr: str
    elapsed: float


def raises_a_signal_once(function, error):
    """Wrap a function so that its first call runs a signal handler that raises.

    The handler runs inside the call, as that of a signal does which arrives
    while the function runs.

    :param function: The function; later calls only call it.
    :param error: The exception that the handler raises.
    :returns: The wrapped function.
    """
    def handler(signum, frame):
        raise error

    pending = [handler]

    def wrapped():
        if pending:
            previous = signal.signal(signal.SIGINT, pending.pop())
            try:
                signal.raise_signal(signal.SIGINT)
            finally:
                signal.signal(signal.SIGINT, previous)
        return function()

    return wrapped


def child_environment():
    """Return the environment of a child, without what makes rich draw."""
    return {key: value for key, value in os.environ.items()
            if key not in ("FORCE_COLOR", "PY_COLORS", "GITHUB_ACTIONS")}


def interrupt(script, *args, signals=1, delay=0.4):
    """Run a script after :data:`PRELUDE` and send it SIGINT while it works.

    :param script: Python source that calls ``started()`` just before the call
        to interrupt.
    :param args: Its command-line arguments.
    :param signals: How many signals to send, ``delay`` apart.
    :param delay: Seconds from ``STARTED`` to the first signal, for the call
        to reach its loop.
    :returns: An :class:`Interrupted`.
    """
    process = subprocess.Popen(
        [sys.executable, "-c", PRELUDE + textwrap.dedent(script), *map(str, args)],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=child_environment())
    # A child that never starts must fail its test, not hang the suite.
    watchdog = threading.Timer(120.0, process.kill)
    watchdog.start()
    try:
        line = process.stdout.readline()
        assert line == "STARTED\n", line + process.communicate()[1][-4000:]
        for _ in range(signals):
            time.sleep(delay)
            process.send_signal(signal.SIGINT)
        begin = time.monotonic()
        try:
            stdout, stderr = process.communicate(timeout=BOUND)
        except subprocess.TimeoutExpired:
            process.kill()
            process.communicate()
            stdout = None
        if stdout is None:  # Outside the handler, which would show the whole script.
            pytest.fail(f"the child still ran {BOUND:.0f} s after SIGINT")
        return Interrupted(process.returncode, stdout, stderr, time.monotonic() - begin)
    finally:
        watchdog.cancel()
        if process.poll() is None:
            process.kill()
            process.wait()
