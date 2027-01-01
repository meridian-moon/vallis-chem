"""The cluster extension's input conversions: what they keep alive, what they report.

The molecule-list conversion is shared with the distance extension, whose
own lifetime tests cover the comparisons; the tests here name a cluster
entry point, ``murcko``, ``murcko_scaffolds``, ``bitbirch`` or ``isim``.
"""

import subprocess
import sys
import textwrap

import pytest

from vallis.chem import _cluster, cluster, fingerprint

oechem = pytest.importorskip("openeye.oechem")

_CLEAR_MID_CALL = textwrap.dedent("""
    import threading, time
    from openeye import oechem
    from vallis.chem import cluster
    smiles = ["c1ccc2ccccc2c1CCN", "C1CCC(CC1)c1ccncc1",
              "O=C(Nc1ccccc1)c1ccco1", "c1ccc(cc1)C1CCNCC1"]
    mols = []
    for i in range(20000):
        m = oechem.OEGraphMol(); oechem.OESmilesToMol(m, smiles[i % 4])
        mols.append(m)
    stamps = {{}}
    def clear_later():
        time.sleep(0.2)
        mols.clear()
        stamps["cleared"] = time.perf_counter()
    worker = threading.Thread(target=clear_later)
    stamps["start"] = time.perf_counter()
    worker.start()
    out = {call}
    stamps["end"] = time.perf_counter()
    worker.join()
    print(stamps["start"], stamps["cleared"], stamps["end"], len(out))
""")


@pytest.mark.parametrize("call", [
    "cluster.murcko_scaffolds(mols, num_threads=1)",
    "cluster.murcko(mols, num_threads=1)",
])
def test_clearing_the_list_mid_call_does_not_crash(call):
    """Another thread emptying the list must not free molecules the call reads.

    Run in a child process: before the fix this crashed the interpreter, which
    would take the whole test session down with it. The clear is stamped after
    it finishes and the end by the statement after the call, so the ordering
    shows the list was empty before the main thread got past the call; without
    it a fast machine could finish first and pass without testing anything.
    """
    result = subprocess.run(
        [sys.executable, "-X", "faulthandler", "-c",
         _CLEAR_MID_CALL.format(call=call)],
        check=False, capture_output=True, text=True, timeout=600)
    assert result.returncode == 0, (result.returncode, result.stderr[-2000:])
    start, cleared, end, count = result.stdout.split()
    assert float(start) < float(cleared) < float(end), (
        "the list was not emptied during the call; enlarge the input")
    assert int(count) > 0


class _RaisingClass:
    """An object whose ``isinstance`` check raises instead of answering.

    ``isinstance`` falls back to reading ``__class__``, which this refuses.
    """

    @property  # type: ignore[misc]
    def __class__(self):
        raise LookupError("no class")


def test_a_raising_fingerprint_batch_check_propagates():
    """The same rule on the fingerprint-batch conversion.

    The native ``bitbirch`` has a single wrapper, so the object reaches the
    in typemap itself rather than an overload dispatcher's typecheck, which
    has no way to report an error.
    """
    with pytest.raises(LookupError, match=r"^no class$"):
        _cluster.bitbirch(_RaisingClass(), _cluster.BitBirchOptions())


def _benzene(kind):
    mol = kind()
    oechem.OESmilesToMol(mol, "c1ccccc1")
    return mol


def _raising_pointer(base, attribute):
    """An instance of a ``base`` subclass whose ``attribute`` read raises.

    Built with ``__new__`` so ``__init__`` never tries to set the attribute.
    The isinstance check passes, so the failure comes from reading the
    wrapped pointer.
    """
    def refuse(self):
        raise LookupError("no pointer")

    subclass = type("Raising" + base.__name__, (base,),
                    {attribute: property(refuse)})
    return subclass.__new__(subclass)


@pytest.mark.parametrize("route", ["molbase", "batch"])
def test_a_raising_pointer_read_propagates(route):
    """Reading the wrapped pointer can raise, too; that is not "no pointer".

    Only a missing attribute means the object wraps nothing. Any other
    exception used to be cleared and reported as a type or null-reference
    error naming the wrong cause.
    """
    if route == "molbase":
        def call():
            cluster.murcko_scaffolds(
                [_benzene(oechem.OEGraphMol),
                 _raising_pointer(oechem.OEGraphMol, "this")])
    else:
        def call():
            _cluster.bitbirch(_raising_pointer(fingerprint.Batch, "this"),
                              _cluster.BitBirchOptions())
    with pytest.raises(LookupError, match=r"^no pointer$"):
        call()


def test_a_raising_batch_check_on_an_overloaded_function_propagates():
    """``isim`` has two overloads, so its typecheck runs before the typemap.

    As above, this holds for a check that raises on every read.
    """
    with pytest.raises(LookupError, match=r"^no class$"):
        _cluster.isim(_RaisingClass())


class _RaisesOnceClass:
    """An object whose first type read raises and whose later reads answer.

    The first read of ``__class__`` raises ``LookupError``; every later read
    reports ``target``. The keyword arguments lend it a real object's wrapped
    pointer attribute, ``this``, so a conversion that believes a later read
    has something real to convert.
    """

    def __init__(self, target, **lent):
        self.reads = 0
        self._target = target
        for name, value in lent.items():
            setattr(self, name, value)

    @property  # type: ignore[misc]
    def __class__(self):
        self.reads += 1
        if self.reads == 1:
            raise LookupError("first read")
        return self._target


@pytest.mark.parametrize("route", ["isim"])
def test_a_check_that_raises_only_once_is_lost(route):
    """The accepted limit of the propagation guarantee, chosen deliberately.

    This outcome is not desired. It is pinned so that it stays visible and
    any change to it shows up here.

    A typecheck cannot report an error, so on a raising check it answers yes
    and leaves the conversion to repeat the check and raise. That reports the
    exception only when the repeat raises too. This object raises on its
    first type read and answers on every later one, so the typecheck's read
    raises, the conversion's read passes, and the call succeeds with the
    ``LookupError`` lost. The binding layer accepts that rather than carry the
    first exception across, because only a contrived object changes its type
    answer between reads.

    ``isim`` reads the argument in an overload typecheck before converting
    it. The native module is called directly so that no Python-layer check
    reads the object first. oecluster's ``superpose`` route belongs to
    vallis-bio, which tests it there.
    """
    real = fingerprint.Batch.from_fingerprints(
        [fingerprint.Fingerprint.from_on_bits(8, [1]),
         fingerprint.Fingerprint.from_on_bits(8, [1, 2])])
    flaky = _RaisesOnceClass(fingerprint.Batch, this=real.this)
    assert _cluster.isim(flaky) == _cluster.isim(real)
    # The first read raised, so its exception was swallowed by the typecheck;
    # a later read answered, and the call went ahead on that answer.
    assert flaky.reads >= 2


_DEGRADED_FINGERPRINT = textwrap.dedent("""
    from vallis.chem import _cluster, _fingerprint, fingerprint
    batch = fingerprint.Batch.from_fingerprints(
        [fingerprint.Fingerprint.from_on_bits(8, [1]),
         fingerprint.Fingerprint.from_on_bits(8, [2])])
    del fingerprint.Batch
    del _fingerprint.Batch
    try:
        result = _cluster.bitbirch(batch, _cluster.BitBirchOptions())
    except Exception as exc:
        print(type(exc).__name__, exc)
    else:
        print("accepted", len(result.labels))
""")


def test_a_degraded_fingerprint_batch_is_reported_as_itself():
    """A broken fingerprint module must not read as "Expected a fingerprint.Batch".

    oecluster looked ``oefp.OEFPBatch`` up by name on each conversion, so
    deleting it made the lookup fail, and the test pinned that the failure
    was reported as an AttributeError rather than as a refused batch. The
    vallis conversion checks against the class recorded in the SWIG type
    descriptor, which deleting the module attribute does not reach, so the
    real batch the caller holds is accepted. Run in a child process:
    deleting ``fingerprint.Batch`` here would break every later test that
    builds a batch.
    """
    result = subprocess.run(
        [sys.executable, "-c", _DEGRADED_FINGERPRINT],
        check=False, capture_output=True, text=True, timeout=600)
    assert result.returncode == 0, result.stderr[-2000:]
    assert result.stdout.split() == ["accepted", "2"], result.stdout
