"""The cluster extension's conversions decide an object's type from its ``this``.

``vallis.chem._cluster`` takes molecules through the OEMolBase list
conversion in ``swig/openeye_typemaps.i`` (``murcko`` and
``murcko_scaffolds``) and fingerprints through its own ``fingerprint.Batch``
conversion (``bitbirch`` and its variants). oecluster decided both questions
through ``_swig_cast_verdict``; vallis-chem has no such helper, so the tests
of it that name a cluster entry point are ported here as tests of those
conversions. The molecule-list tests that name a comparison live in
``tests/python/distance/test_swig_type_verification.py``. Inputs that once
reached undefined behaviour run in a child interpreter under faulthandler,
so a crash fails the test instead of ending the session.
"""

import subprocess
import sys
import textwrap

import pytest
from openeye import oechem

from vallis.chem import _cluster, fingerprint


def _batch():
    return fingerprint.Batch.from_fingerprints(
        [fingerprint.Fingerprint.from_on_bits(8, [1]),
         fingerprint.Fingerprint.from_on_bits(8, [1, 2])])


def test_a_fingerprint_batch_converts_through_this_module_s_runtime():
    result = _cluster.bitbirch(_batch(), _cluster.BitBirchOptions())
    assert len(result.labels) == 2


# Run ahead of each child's own body. ``Producing``'s ``this`` is a new
# object on each read, which nothing but the reader keeps alive. OpenEye's
# own ``__init__`` reads ``this`` while it constructs, so ``Producing``
# raises AttributeError for ``this``, as an instance with none does, until
# that ``__init__`` has stored its own.
_CHILD_PRELUDE = textwrap.dedent(r'''
    import sys

    from openeye import oechem
    from vallis.chem import _cluster, cluster, fingerprint


    def report(label, call):
        """Prints the label, a tab, then what the call returned or raised."""
        try:
            value = call()
        except Exception as error:
            outcome = f"raised {type(error).__name__}: {error}"
        else:
            outcome = f"returned {value!r}"
        print(label, outcome, sep="\t", flush=True)


    def parsed(kind, smiles):
        mol = kind()
        oechem.OESmilesToMol(mol, smiles)
        return mol


    def read(path):
        stream = oechem.oemolistream(path)
        mols = [oechem.OEGraphMol(mol) for mol in stream.GetOEGraphMols()]
        stream.close()
        return mols


    class Producing(oechem.OEGraphMol):
        """Once constructed, each read of ``this`` copies source into a new
        OEGraphMol and answers the copy's ``this``, which owns the copy and
        which nothing else refers to."""

        def __init__(self, source):
            super().__init__()
            self.__dict__["_source"] = source

        @property
        def this(self):
            try:
                source = self.__dict__["_source"]
            except KeyError:
                raise AttributeError("this") from None
            return oechem.OEGraphMol(source).this

        @this.setter
        def this(self, value):
            self.__dict__["_own_this"] = value
''')


def _run_child(body, *args):
    """Runs the prelude and ``body`` in a fresh interpreter under
    faulthandler, with ``args`` as ``sys.argv[1:]``, and returns what each
    label reported, as ``{label: "returned ..." or "raised ..."}``."""
    script = _CHILD_PRELUDE + textwrap.dedent(body)
    result = subprocess.run(
        [sys.executable, "-X", "faulthandler", "-c", script,
         *(str(arg) for arg in args)],
        check=False, capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, (
        result.returncode, result.stdout[-2000:], result.stderr[-2000:])
    return dict(line.split("\t", 1) for line in result.stdout.splitlines())


@pytest.fixture(scope="module")
def ring_pair(tmp_path_factory):
    """The path of an OEB file holding two ring-bearing molecules, so every
    child reads the same two and each has a scaffold to report."""
    path = tmp_path_factory.mktemp("rings") / "pair.oeb"
    stream = oechem.oemolostream(str(path))
    for smiles in ("c1ccc2ccccc2c1CCN", "Oc1ccc(cc1)C1CCCC1"):
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, smiles)
        oechem.OEWriteMolecule(stream, mol)
    stream.close()
    return path


_PRODUCED = r'''
    call, path = sys.argv[1:3]
    calls = {
        "murcko_scaffolds":
            lambda items: cluster.murcko_scaffolds(items, num_threads=2),
    }
    first, second = read(path)
    report("plain", lambda: calls[call]([first, second] * 40))
    report("produced",
           lambda: calls[call]([Producing(first), Producing(second)] * 40))
'''


@pytest.mark.parametrize("call", ["murcko_scaffolds"])
def test_a_this_produced_on_each_read_is_computed_on(call, ring_pair):
    """Each read of a ``Producing`` item's ``this`` makes a molecule that
    only that ``this`` keeps alive. The OEMolBase list conversion holds the
    ``this`` it verified until the call returns, so Murcko computes on the
    molecules the reads produced, as on the plain molecules they copy.

    The list repeats two items 40 times each, and the conversion reads each
    element's ``this`` once, so 80 molecules are produced. What this pins is
    that the verified ``this`` objects outlive the call, which reads the
    molecules with the GIL released. Eighty items make two of Murcko's
    64-item chunks, and with ``num_threads=2`` it may start two workers,
    which it does when OpenEye's memory pool mode allows threads, as the
    default does. Workers claim chunks as they become free, so which worker
    reads which chunk is not fixed, and one may read both. The test
    therefore allows two workers to read at once but does not claim that
    they do."""
    outcomes = _run_child(_PRODUCED, call, ring_pair)
    assert outcomes["plain"].startswith("returned "), outcomes
    assert outcomes["produced"] == outcomes["plain"]


_BATCH_HOLDING_A_MOLECULE = r'''
    class Posing(fingerprint.Batch):
        """A real ``fingerprint.Batch`` subclass, so the class check passes,
        whose ``this`` answers a molecule's."""

        def __init__(self, mol):
            self.__dict__["_mol"] = mol

        @property
        def this(self):
            return self.__dict__["_mol"].this


    mol = parsed(oechem.OEGraphMol, "c1ccccc1")
    report("batch",
           lambda: _cluster.bitbirch(Posing(mol), _cluster.BitBirchOptions()))
'''


def test_a_batch_that_wraps_a_molecule_is_refused():
    """An object the batch check accepts, because it is an instance of
    ``fingerprint.Batch``, but whose ``this`` wraps a molecule, is refused as
    no batch rather than read as one.

    oecluster had two batch types, the high-level ``oefp.OEFPBatch`` and its
    native class, and posed as each. vallis-chem's ``fingerprint.Batch`` is
    the SWIG class itself, so there is one route."""
    outcomes = _run_child(_BATCH_HOLDING_A_MOLECULE)
    assert outcomes == {
        "batch": "raised TypeError: Expected a fingerprint.Batch."}


def test_a_batch_conversion_releases_the_this_it_verified():
    """The conversion holds the ``this`` it verified until the call returns
    or fails, and releases it then.

    A batch is converted by a call that returns and by one that fails after
    the conversion, on a threshold the native call refuses. A leak would add
    400 references."""
    batch = _batch()
    options = _cluster.BitBirchOptions()
    refused = _cluster.BitBirchOptions()
    refused.threshold = -1.0
    this = batch.this
    before = sys.getrefcount(this)
    for _ in range(200):
        _cluster.bitbirch(batch, options)
        with pytest.raises(ValueError, match="threshold must be non-negative"):
            _cluster.bitbirch(batch, refused)
    assert sys.getrefcount(this) == before
