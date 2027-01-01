"""The cluster extension's registered entry points release the GIL in the built module.

The first test scans the cluster wrapper source in the build tree whose shadow
module the import uses, with the parser and replay of
``tests/python/distance/test_gil_release.py``, which explains them and tests
them on synthetic wrappers. For each function that runs a call registered
with VALLIS_POOL_SCOPED_CALL in swig/cluster.i, the call must be reached with
the GIL released, unless the caller's memory-pool mode is not thread-safe;
test_cluster_pool_mode.py checks that branch.

The second times calls into the imported extension while a second thread tries
to run, which is the check for a re-acquire the text does not spell out, on
the calls it covers.
"""

import logging
import pathlib
import random
import sys
import threading
import time

import pytest
from distance.test_gil_release import _registered_names, _unreleased

_LOG = logging.getLogger(__name__)

_REPO = pathlib.Path(__file__).resolve().parents[3]
_INTERFACE = _REPO / "swig" / "cluster.i"
_BUILD_ROOT = _REPO / "build"
# Under build/, this repository builds into build/<preset> (the CMake presets)
# and build/{wheel_tag} (pyproject's build-dir).
_SHADOW_MODULE_PATTERNS = ("swig/__cluster.py", "*/swig/__cluster.py")
_WRAPPER_SOURCE = "clusterPYTHON_wrap.cxx"


def _bound_wrapper(build_root, module_file):
    """Return the wrapper source in the build tree the import uses, or skip.

    The build copies a tree's swig/__cluster.py to python/vallis/chem/_cluster.py,
    so a byte-identical copy identifies the build tree whose shadow module is
    imported; the distance copy of this function says what that cannot tell.

    :param build_root: Directory whose swig/ and */swig/ subdirectories are
        searched for __cluster.py.
    :param module_file: The imported vallis.chem._cluster module's file.
    :returns: Path of the matching tree's wrapper source.
    """
    module_bytes = module_file.read_bytes()
    candidates = (sorted(path for pattern in _SHADOW_MODULE_PATTERNS
                         for path in build_root.glob(pattern))
                  if build_root.is_dir() else [])
    matches = [path.parent for path in candidates if path.read_bytes() == module_bytes]
    if len(matches) == 1:
        return matches[0] / _WRAPPER_SOURCE
    if matches:
        pytest.skip(f"{len(matches)} build trees hold a shadow module identical "
                    f"to {module_file}, so which wrapper to scan is ambiguous: "
                    f"{', '.join(map(str, matches))}")
    inspected = ", ".join(str(path.parent) for path in candidates) or "none found"
    pytest.skip(f"no {build_root}/swig/__cluster.py or {build_root}/*/swig/__cluster.py "
                f"is identical to {module_file}; directories inspected: {inspected}")


def test_every_registered_wrapper_releases_the_gil():
    """Every function that runs a registered call releases the GIL, unless
    the caller's memory-pool mode is not thread-safe.

    Skips when no single build tree's shadow module matches the imported one.
    A registration SWIG never applied fails it: one naming a function SWIG
    does not wrap has no wrapper function, and one placed after the
    declaration leaves the call outside any release.
    """
    from vallis.chem import _cluster

    wrapper = _bound_wrapper(_BUILD_ROOT, pathlib.Path(_cluster.__file__))
    names = _registered_names(_INTERFACE.read_text(encoding="utf-8"))
    assert names, f"no GIL registrations found in {_INTERFACE}"
    problems = _unreleased(names, wrapper.read_text(encoding="utf-8"))
    assert not problems, "\n".join(problems)


# A call reads as released when the ticker's longest gap stays under this
# fraction of the call's duration.
_RELEASED_FRACTION = 0.25


# Shorter than this, the switch interval and scheduler jitter are too large a
# share of a released call for the fraction to separate it from a held one.
_MIN_DURATION = 0.050


_SWITCH_INTERVAL = 0.005


_ATTEMPTS = 3


_THREAD_TIMEOUT = 10.0


# _PROBE_ITEMS, with the multiples of it that murcko_scaffolds and the control
# take, was sized so that every released probe ran for at least twice
# _MIN_DURATION on the machine this test was written on.
_PROBE_ITEMS = 3000


_PROBE_SMILES = (
    "CC(=O)Oc1ccccc1C(=O)O", "c1ccc2c(c1)cccc2CCN", "O=C(Nc1ccc(F)cc1)c1ccncc1",
    "CN1CCN(CC1)c1ccc(cc1)C(=O)Nc1ccccc1", "c1ccc(cc1)C1CCCCC1",
    "Cc1ccc(S(=O)(=O)N)cc1", "COc1ccc2[nH]cc(CCN(C)C)c2c1",
    "OC(=O)C1CCN(Cc2ccccc2)CC1",
)


def _longest_gap(call):
    """Run ``call`` on this thread while another ticks, and time both.

    The ticker is pure Python, so it can only tick while it holds the GIL. A
    call that releases the GIL around its native work leaves it free to tick
    during that work; one that holds it stops the ticker for the whole native
    call, even when the call is so short that no tick lands inside it. The
    ticker starts before the call and stops after it, so the longest gap can
    only overstate the call's own, which can make a released call look held but
    never the reverse.

    :param call: Zero-argument callable to time.
    :returns: The longest gap between ticks, and the call's duration, in
        seconds.
    """
    stop = threading.Event()
    started = threading.Event()
    longest = 0.0

    def tick():
        nonlocal longest
        last = time.perf_counter()
        started.set()
        while True:
            # Reading the flag before the clock puts the last tick after stop
            # was set, and so after the call returned: the gap that spans the
            # end of the call is always counted.
            stopping = stop.is_set()
            now = time.perf_counter()
            longest = max(longest, now - last)
            last = now
            if stopping:
                return

    ticker = threading.Thread(target=tick, name="gil-probe-ticker", daemon=True)
    previous = sys.getswitchinterval()
    sys.setswitchinterval(_SWITCH_INTERVAL)
    try:
        ticker.start()
        assert started.wait(_THREAD_TIMEOUT), "the ticker thread never started"
        begin = time.perf_counter()
        call()
        duration = time.perf_counter() - begin
    finally:
        stop.set()
        if ticker.is_alive():
            ticker.join(_THREAD_TIMEOUT)
        sys.setswitchinterval(previous)
    assert not ticker.is_alive(), "the ticker thread outlived its probe"
    return longest, duration



# The held control: sorting a shuffled list of ints is C code that never
# releases the GIL. oecluster's control was a native call it had not
# registered; every long vallis-chem entry point releases the GIL, so none is
# left to serve.
_CONTROL_ITEMS = 1_000_000


@pytest.fixture(scope="module")
def probe_inputs():
    """Molecules, their fingerprint comparison, and its distance storage."""
    from openeye import oechem

    from vallis.chem import _distance

    mols = []
    for index in range(_PROBE_ITEMS):
        mol = oechem.OEGraphMol()
        assert oechem.OESmilesToMol(mol, _PROBE_SMILES[index % len(_PROBE_SMILES)])
        mols.append(mol)
    comparison = _distance.FingerprintComparison(mols, _distance.FingerprintOptions())
    storage = _distance.DenseStorage(len(mols))
    _distance._pdist(comparison, storage, _distance.PDistOptions())
    return mols, comparison, storage


# Every probe asks for one worker thread, so on a runner with more than one
# core the call leaves a core free for the ticker.
def _butina_on_a_comparison(native, mols, comparison, storage):
    options = native.ButinaOptions()
    options.distance_threshold = 0.3
    options.num_threads = 1
    return lambda: native.butina(comparison, options)


def _k_medoids_on_a_matrix(native, mols, comparison, storage):
    options = native.KMedoidsOptions()
    options.n_clusters = 6
    options.num_threads = 1
    return lambda: native.k_medoids(storage, options)


def _murcko_scaffolds(native, mols, comparison, storage):
    options = native.MurckoOptions()
    options.num_threads = 1
    doubled = mols * 2
    return lambda: native.murcko_scaffolds(doubled, options)


@pytest.mark.parametrize("probe", [
    _butina_on_a_comparison,
    _k_medoids_on_a_matrix,
    _murcko_scaffolds,
], ids=["butina-comparison", "k_medoids-matrix", "murcko_scaffolds"])
def test_a_released_call_lets_another_thread_run(probe, probe_inputs):
    """A registered call leaves the GIL to a second thread while it runs.

    The held control must read as held first: without that, a probe that read
    every call as released would pass vacuously.
    """
    from vallis.chem import _cluster as native

    mols, comparison, storage = probe_inputs
    name = probe.__name__.lstrip("_")

    # The control is not held to _MIN_DURATION: the ticker cannot run while
    # the call holds the GIL, so its longest gap covers the call however long
    # that takes.
    control = list(range(_CONTROL_ITEMS))
    random.Random(0).shuffle(control)
    gap, duration = _longest_gap(lambda: sorted(control))
    _LOG.info("held control: %.3f of %.1f ms", gap / duration, duration * 1e3)
    assert gap >= _RELEASED_FRACTION * duration, (
        f"the held control read as released (longest gap {gap * 1e3:.1f} ms of "
        f"a {duration * 1e3:.1f} ms call), so the probe cannot see a held GIL")

    # A released call passes on the first of up to _ATTEMPTS attempts that
    # reads as released. Retrying cannot pass a call that holds the GIL: each
    # probe spends nearly all of its duration in native work, and a held call
    # stops the ticker for that work on every attempt. What retrying absorbs is
    # the descheduling of the ticker itself, which on a loaded runner can make
    # a released attempt read as held. The control above runs once, because
    # passing it on any of several attempts would weaken the proof that the
    # probe can see a held GIL.
    call = probe(native, mols, comparison, storage)
    attempts = []
    for _ in range(_ATTEMPTS):
        gap, duration = _longest_gap(call)
        _LOG.info("%s: %.3f of %.1f ms", name, gap / duration, duration * 1e3)
        if duration < _MIN_DURATION:
            pytest.skip(f"{name} took {duration * 1e3:.1f} ms, under the "
                        f"{_MIN_DURATION * 1e3:.0f} ms a released call needs to "
                        "be told apart from a held one")
        attempts.append((gap, duration))
        if gap < _RELEASED_FRACTION * duration:
            return
    pytest.fail(f"{name} read as held on all {_ATTEMPTS} attempts; longest gap "
                "as a fraction of the call: " + ", ".join(
                    f"{gap / duration:.2f} ({gap * 1e3:.1f} of {duration * 1e3:.1f} ms)"
                    for gap, duration in attempts))
