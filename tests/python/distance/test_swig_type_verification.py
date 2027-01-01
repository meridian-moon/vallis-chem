"""A cross-runtime molecule's C++ type comes from its SWIG ``this``.

A molecule from OpenEye's own SWIG modules reaches a comparison through one
of the molecule list conversions in ``swig/openeye_typemaps.i``. Each decides
an item's type from the ``this`` it carries, after the ``isinstance`` check:
``this`` must be a SWIG pointer object, which no class Python code creates
can imitate, and its SWIG type must be in the expected class's allowlist.
oecluster decided the same question through ``_swig_cast_verdict`` and the
cast graphs of SWIG runtimes 4 and 5; vallis-chem has neither, so the tests
of that helper are ported here as tests of the conversions that replace it.
The inputs that once reached undefined behaviour run in a child interpreter
under faulthandler, so a crash fails the test instead of ending the session.
"""

import subprocess
import sys
import textwrap

import pytest
from openeye import oechem

from vallis.chem import _distance as native
from vallis.chem import distance


def _benzene(kind=None):
    mol = (kind or oechem.OEGraphMol)()
    oechem.OESmilesToMol(mol, "c1ccccc1")
    return mol


def _conversion_outcome(comparison, item):
    """Converts ``[benzene, item]`` for ``comparison``, as an OEMol list for
    RMSD and an OEMolBase list otherwise, and returns the conversion's
    refusal, or None when the list converted. An error the comparison raises
    after the conversion, such as RMSD's for a molecule with no coordinates,
    means the list converted."""
    first = _benzene(oechem.OEMol if comparison is native.RMSDComparison
                     else oechem.OEGraphMol)
    try:
        comparison([first, item])
    except TypeError as error:
        return str(error)
    except distance.ComparisonError:
        pass
    return None


@pytest.mark.parametrize("make, comparison, converts", [
    (oechem.OEGraphMol, native.RMSDComparison, False),
    (oechem.OEMol, native.RMSDComparison, True),
    (oechem.OEGraphMol, native.FingerprintComparison, True),
    (oechem.OEMol, native.FingerprintComparison, True),
    (oechem.OEQMol, native.FingerprintComparison, True),
    (oechem.OEDesignUnit, native.FingerprintComparison, False),
], ids=["graph-mcmol", "mol-mcmol", "graph-molbase", "mol-molbase",
        "qmol-molbase", "du-molbase"])
def test_the_verdict_follows_openeye_s_cast_graph(make, comparison, converts):
    """Pins the OpenEye type facts the allowlists depend on: RMSD's strict
    list takes what converts to OEMCMolBase, and the OEMolBase list takes
    every molecule but no design unit. If OpenEye changes its type
    hierarchy, these fail instead of a conversion changing silently."""
    refusal = _conversion_outcome(comparison, make())
    assert (refusal is None) == converts, refusal


def test_an_object_made_by_new_wraps_nothing():
    item = oechem.OEGraphMol.__new__(oechem.OEGraphMol)
    assert _conversion_outcome(native.FingerprintComparison, item) == (
        "molecule list item 1 is a OEGraphMol that wraps no molecule")


def test_an_object_without_this_wraps_nothing():
    assert _conversion_outcome(native.FingerprintComparison, object()) == (
        "molecule list item 1 is a object, not an OEMolBase")


class _RaisingThis(oechem.OEGraphMol):
    @property
    def this(self):
        raise LookupError("no this")

    @this.setter
    def this(self, value):
        self.__dict__["_own_this"] = value


def test_an_exception_reading_this_propagates():
    with pytest.raises(LookupError, match="no this"):
        native.FingerprintComparison([_benzene(), _RaisingThis()])


class _Holder(oechem.OEGraphMol):
    """Once constructed, ``this`` answers whatever it is given, so the
    conversion's ``isinstance`` check passes and its check of ``this`` is the
    one that decides. OEGraphMol's own ``__init__`` stores its ``this``
    first, which the setter keeps aside."""

    def __init__(self, this):
        super().__init__()
        self.__dict__["_given"] = this

    @property
    def this(self):
        try:
            return self.__dict__["_given"]
        except KeyError:
            raise AttributeError("this") from None

    @this.setter
    def this(self, value):
        self.__dict__["_own_this"] = value


_NOT_A_MOLBASE = "molecule list item 1 is a _Holder, not an OEMolBase"


def test_a_this_that_is_not_a_swig_object_is_not_the_type():
    """A ``this`` whose type is not a SWIG pointer type is not the target
    type, and nothing in it is read."""
    assert _conversion_outcome(native.FingerprintComparison, _Holder(5)) == (
        _NOT_A_MOLBASE)


class _MisreportingMeta(type):
    """Makes every class it builds report itself, through ordinary attribute
    lookup, as a ``SwigPyObject`` far larger than any real one."""

    @property
    def __name__(cls):
        return "SwigPyObject"

    @property  # type: ignore[misc]
    def __basicsize__(cls):
        return 1_000_000_000


@pytest.mark.parametrize("real_name, slots", [
    ("SwigPyObject", ()),
    ("_Small", ("ptr", "ty")),
], ids=["real-size-too-small", "real-name-wrong"])
def test_a_type_that_misreports_its_name_and_size_is_not_the_type(
        real_name, slots):
    """A ``this`` whose class reports the name and size of a SWIG pointer
    type is still refused, and nothing in it is read. The first case is
    really named ``SwigPyObject`` but holds only an object header, too small
    for ``ptr`` and ``ty``; the second is large enough, with both slots set,
    but is really named ``_Small``. The conversion refuses both before it
    reads either value, since every class Python code creates is
    garbage-collected and no SWIG pointer type is."""
    cls = _MisreportingMeta(real_name, (), {"__slots__": slots})
    assert (cls.__name__, cls.__basicsize__) == ("SwigPyObject", 1_000_000_000)
    fake = cls()
    for slot in slots:
        setattr(fake, slot, object())
    assert _conversion_outcome(native.FingerprintComparison, _Holder(fake)) == (
        _NOT_A_MOLBASE)


def _unreadable_swig_object():
    """An object whose class is really named ``SwigPyObject`` and is large
    enough for ``ptr`` and ``ty``. Both slots hold Python objects, so ``ty``
    is non-null and is no SWIG type."""
    swig_object = type("SwigPyObject", (), {"__slots__": ("ptr", "ty")})
    fake = swig_object()
    fake.ptr = object()
    fake.ty = object()
    return fake


def test_a_descriptor_in_no_readable_runtime_is_unreadable():
    """oecluster answered 3 here, for a ``ty`` no SWIG runtime holds. The
    conversion refuses the object before it reads ``ty``, because its class
    is garbage-collected, so the item is refused as no OEMolBase."""
    item = _Holder(_unreadable_swig_object())
    assert _conversion_outcome(native.FingerprintComparison, item) == (
        _NOT_A_MOLBASE)


_RETRY_IMPORT = textwrap.dedent("""
    import sys

    sys.modules["openeye.oechem"] = None

    from vallis.chem import _distance as native

    try:
        native.FingerprintComparison([object()])
    except TypeError as error:
        print("refused")

    del sys.modules["openeye.oechem"]
    from openeye import oechem

    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "c1ccccc1")
    native.FingerprintComparison([mol, mol])
    print("converted")
""")


def test_a_failed_runtime_4_import_is_retried():
    """Pins that a failed import of ``openeye.oechem`` is never cached.

    In a fresh interpreter where ``openeye.oechem`` cannot be imported, a
    conversion cannot load the class it checks against and refuses the
    item. Once the module imports, the next conversion must load it, and a
    comparison accepts molecules. A conversion that kept the first failure
    would refuse the molecules.
    """
    result = subprocess.run(
        [sys.executable, "-X", "faulthandler", "-c", _RETRY_IMPORT],
        check=False, capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, (result.returncode, result.stderr[-2000:])
    assert result.stdout.split() == ["refused", "converted"]


class _FreshThis(oechem.OEGraphMol):
    """Once constructed, each read of ``this`` builds a benzene and returns
    its SwigPyObject, which owns the molecule and which nothing else refers
    to."""

    def __init__(self):
        super().__init__()
        self.__dict__["_ready"] = True

    @property
    def this(self):
        if "_ready" not in self.__dict__:
            raise AttributeError("this")
        return _benzene().this

    @this.setter
    def this(self, value):
        self.__dict__["_own_this"] = value


def test_a_this_produced_on_each_read_is_held():
    """Pins that the conversion's path nets zero references.

    A ``this`` made on each read, which only the conversion's reference
    keeps alive, converts on every one of many conversions. A molecule's
    ``this`` keeps its reference count across many conversions, so nothing
    leaks and nothing is released twice, and the molecule is still usable
    afterwards. ``test_a_this_produced_on_each_read_is_computed_on`` is where
    computing on the held molecule is visible.
    """
    fresh = _FreshThis()
    for _ in range(200):
        assert _conversion_outcome(native.FingerprintComparison, fresh) is None

    mol = _benzene()
    this = mol.this
    before = sys.getrefcount(this)
    for _ in range(1000):
        native.FingerprintComparison([mol])
    assert sys.getrefcount(this) == before
    assert oechem.OEMolToSmiles(mol) == "c1ccccc1"


# ---- The molecule list conversions ----

# Run ahead of each child's own body. Each class is an object whose own
# account of itself a conversion must not trust: a ``Borrowing`` item's
# ``this`` is another object's, and ``Producing``'s ``this`` is a new object
# on each read, which nothing but the reader keeps alive. OpenEye's own
# ``__init__`` reads ``this`` while it constructs, and a ``this`` that
# answered another object then would be linked to the new one, so both
# raise AttributeError for ``this``, as an instance with none does, until
# that ``__init__`` has stored its own.
_CHILD_PRELUDE = textwrap.dedent(r'''
    import sys

    from openeye import oechem
    from vallis.chem import _distance as native
    from vallis.chem import distance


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


    class Spoof(oechem.OEGraphMol):
        """``isinstance`` calls it an OEMol, since its ``__class__`` answers
        OEMol, while its ``this`` wraps the OEGraphMol it really is."""

        __class__ = property(lambda self: oechem.OEMol)


    class Borrowing:
        """Once constructed, ``this`` answers the object given instead."""

        def __init__(self, borrowed):
            super().__init__()
            self.__dict__["_borrowed"] = borrowed

        @property
        def this(self):
            try:
                return self.__dict__["_borrowed"]
            except KeyError:
                raise AttributeError("this") from None

        @this.setter
        def this(self, value):
            self.__dict__["_own_this"] = value


    class BorrowingGraphMol(Borrowing, oechem.OEGraphMol):
        pass


    class BorrowingMol(Borrowing, oechem.OEMol):
        pass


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


def _run_child(body, *args, imports_first=""):
    """Runs ``imports_first``, the prelude and ``body`` in a fresh
    interpreter under faulthandler, with ``args`` as ``sys.argv[1:]``, and
    returns what each label reported, as
    ``{label: "returned ..." or "raised ..."}``. ``imports_first`` runs
    before the prelude imports ``openeye.oechem``."""
    script = imports_first + _CHILD_PRELUDE + textwrap.dedent(body)
    result = subprocess.run(
        [sys.executable, "-X", "faulthandler", "-c", script,
         *(str(arg) for arg in args)],
        check=False, capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, (
        result.returncode, result.stdout[-2000:], result.stderr[-2000:])
    return dict(line.split("\t", 1) for line in result.stdout.splitlines())


@pytest.fixture(scope="module")
def shaped_pair(tmp_path_factory):
    """The path of an OEB file holding two single-conformer molecules with
    3D coordinates, which ROCS requires, so every child reads the same two."""
    oeomega = pytest.importorskip("openeye.oeomega")
    path = tmp_path_factory.mktemp("shaped") / "pair.oeb"
    stream = oechem.oemolostream(str(path))
    for smiles in ("c1ccc2ccccc2c1CCN", "Oc1ccc(cc1)C1CCCC1"):
        mol = oechem.OEMol()
        oechem.OESmilesToMol(mol, smiles)
        omega = oeomega.OEOmega()
        omega.SetMaxConfs(1)
        omega.SetStrictStereo(False)
        assert omega(mol)
        oechem.OEWriteMolecule(stream, mol)
    stream.close()
    return path


_ROUTES = ("class", "pdist", "cdist", "native", "native with options")

_SPOOF_SCORES = r'''
    comparison, name, path = sys.argv[1:4]
    native_class = getattr(native, comparison)
    options = getattr(native, comparison.replace("Comparison", "Options"))
    first, second = read(path)
    for label, items in (("plain", [first, second]),
                         ("spoof", [Spoof(first), second])):
        report(label + " class",
               lambda: getattr(distance, comparison)(items).compare(0, 1))
        report(label + " pdist",
               lambda: distance.pdist(items, name).condensed[0])
        report(label + " cdist",
               lambda: distance.cdist(items[:1], items[1:], name).matrix[0][0])
        report(label + " native", lambda: native_class(items).compare(0, 1))
        report(label + " native with options",
               lambda: native_class(items, options()).compare(0, 1))
'''


@pytest.mark.parametrize("comparison, name", [
    ("ROCSComparison", "rocs"), ("MCSComparison", "mcs")], ids=["rocs", "mcs"])
def test_rocs_and_mcs_read_a_spoof_as_the_molecule_it_wraps(
        comparison, name, shaped_pair):
    """A spoof passes both of the conversion's ``isinstance`` checks, as an
    OEMolBase and as an OEMCMolBase, but wraps an OEGraphMol, which does not
    convert to OEMCMolBase. It is copied as the one-conformer molecule it is,
    so every route scores it exactly as the plain OEGraphMol."""
    outcomes = _run_child(_SPOOF_SCORES, comparison, name, shaped_pair)
    for route in _ROUTES:
        assert outcomes[f"plain {route}"].startswith("returned "), outcomes
        assert outcomes[f"spoof {route}"] == outcomes[f"plain {route}"], route


_RMSD_SPOOF = r'''
    first = read(sys.argv[1])[0]
    items = [oechem.OEMol(first), Spoof(first)]
    report("class", lambda: distance.RMSDComparison(items))
    report("pdist", lambda: distance.pdist(items, "rmsd"))
    report("cdist", lambda: distance.cdist(items, [items[0]], "rmsd"))
    report("native", lambda: native.RMSDComparison(items))
    report("native with options",
           lambda: native.RMSDComparison(items, native.RMSDOptions()))
'''


def test_rmsd_refuses_a_spoof_by_position(shaped_pair):
    """RMSD's ``isinstance(OEMol)`` accepts the spoof, which wraps an
    OEGraphMol, so the conversion refuses it as not an OEMol. ``cdist``
    names the set the spoof is in. The pose is the same molecule as the
    OEMol beside it, so a conversion that accepted the spoof would build a
    comparison."""
    outcomes = _run_child(_RMSD_SPOOF, shaped_pair)
    refused = "raised TypeError: {} item 1 is a Spoof, not an OEMol"
    assert outcomes == {
        route: refused.format("items_a" if route == "cdist" else "molecule list")
        for route in _ROUTES}


_REFUSAL = r'''
    comparison, holder, good, donor = sys.argv[1:5]
    native_class = getattr(native, comparison)
    options = getattr(native, comparison.replace("Comparison", "Options"))


    def made(kind):
        if kind == "OEDesignUnit":
            return oechem.OEDesignUnit()
        return parsed(getattr(oechem, kind), "c1ccccc1")


    borrowed = 5 if donor == "int" else made(donor).this
    items = [made(good), globals()[holder](borrowed)]
    report("native", lambda: native_class(items))
    report("native with options", lambda: native_class(items, options()))
'''

# Per comparison: the holder class, whose OpenEye base passes the
# conversion's isinstance check; the kind of a good item; the list's name;
# and the type the conversion requires, as its message names it.
# Fingerprint uses the OEMolBase list conversion, ROCS and MCS the one
# that copies any molecule, and RMSD the strict OEMol one. Superpose, which
# takes design units, is in vallis-bio.
_HOLDERS = {
    "FingerprintComparison": (
        "BorrowingGraphMol", "OEGraphMol", "molecule list", "OEMolBase"),
    "ROCSComparison": (
        "BorrowingGraphMol", "OEGraphMol", "molecule list", "OEMolBase"),
    "MCSComparison": (
        "BorrowingGraphMol", "OEGraphMol", "molecule list", "OEMolBase"),
    "RMSDComparison": ("BorrowingMol", "OEMol", "molecule list", "OEMol"),
}


def _assert_refused_by_position(comparison, donor):
    holder, good, list_name, required = _HOLDERS[comparison]
    outcomes = _run_child(_REFUSAL, comparison, holder, good, donor)
    refused = (f"raised TypeError: {list_name} item 1 is a {holder}, "
               f"not an {required}")
    assert outcomes == {"native": refused, "native with options": refused}


@pytest.mark.parametrize("comparison, donor", [
    ("FingerprintComparison", "OEDesignUnit"),
    ("ROCSComparison", "OEDesignUnit"),
    ("MCSComparison", "OEDesignUnit"),
    ("RMSDComparison", "OEDesignUnit"),
], ids=["fingerprint", "rocs", "mcs", "rmsd"])
def test_an_item_holding_another_object_s_this_is_refused(comparison, donor):
    """An item whose class passes the conversion's ``isinstance`` check, but
    whose ``this`` is another object's genuine SwigPyObject, is refused as
    the wrong type: a molecule holding a design unit."""
    _assert_refused_by_position(comparison, donor)


@pytest.mark.parametrize("comparison", sorted(_HOLDERS))
def test_an_item_whose_this_is_a_plain_object_is_refused(comparison):
    """An int is no SwigPyObject, so nothing in it is read as one."""
    _assert_refused_by_position(comparison, "int")


_PDIST_LABELS = r'''
    donor = sys.argv[1]
    borrowed = 5 if donor == "int" else oechem.OEDesignUnit().this
    items = [parsed(oechem.OEGraphMol, "c1ccccc1"), BorrowingGraphMol(borrowed)]
    report("pdist", lambda: distance.pdist(items, "fingerprint"))
'''


@pytest.mark.parametrize("donor", ["OEDesignUnit", "int"])
def test_pdist_converts_before_it_reads_a_label(donor):
    """pdist builds the comparison, whose conversion verifies each item,
    before it reads any title: an item that only claims to be a molecule is
    refused by this module's conversion rather than reaching OEChem's own
    binding first."""
    outcomes = _run_child(_PDIST_LABELS, donor)
    assert outcomes == {"pdist": (
        "raised TypeError: molecule list item 1 is a BorrowingGraphMol, "
        "not an OEMolBase")}


_EXPAND_RMSD = r'''
    donor = sys.argv[1]
    borrowed = 5 if donor == "int" else oechem.OEDesignUnit().this
    items = [parsed(oechem.OEMol, "c1ccccc1"), BorrowingMol(borrowed)]
    report("pdist", lambda: distance.pdist(
        items, "rmsd", expand_conformers=True))
    report("cdist", lambda: distance.cdist(
        items, items, "rmsd", expand_conformers=True))
'''


@pytest.mark.parametrize("donor", ["OEDesignUnit", "int"])
def test_conformer_expansion_verifies_an_item_before_it_reads_it(donor):
    """The expansion reads NumConfs and titles before the comparison is
    built, so it must verify each item with the conversion's own check
    rather than reach OEChem's binding with one that only claims to be a
    molecule."""
    outcomes = _run_child(_EXPAND_RMSD, donor)
    assert outcomes == {
        "pdist": ("raised TypeError: molecule list item 1 is a "
                  "BorrowingMol, not an OEMol"),
        "cdist": ("raised TypeError: items_a item 1 is a "
                  "BorrowingMol, not an OEMol")}


_PRODUCED = r'''
    call, path = sys.argv[1:3]
    calls = {
        "FingerprintComparison":
            lambda items: distance.FingerprintComparison(items).compare(0, 1),
        "ROCSComparison":
            lambda items: distance.ROCSComparison(items).compare(0, 1),
        "MCSComparison":
            lambda items: distance.MCSComparison(items).compare(0, 1),
    }
    first, second = read(path)
    report("plain", lambda: calls[call]([first, second] * 40))
    report("produced",
           lambda: calls[call]([Producing(first), Producing(second)] * 40))
'''


@pytest.mark.parametrize("call", [
    "FingerprintComparison", "ROCSComparison", "MCSComparison"])
def test_a_this_produced_on_each_read_is_computed_on(call, shaped_pair):
    """Each read of a ``Producing`` item's ``this`` makes a molecule that
    only that ``this`` keeps alive. The conversion holds the ``this`` it
    verified until it has no further use for the pointer: until the call
    returns for the OEMolBase list, which Fingerprint takes, and until the
    element is copied for ROCS and MCS. So each computes on the molecules
    the reads produced, as on the plain molecules they copy.

    The list repeats two items 40 times each, and each conversion reads an
    element's ``this`` once, so 80 molecules are produced."""
    outcomes = _run_child(_PRODUCED, call, shaped_pair)
    assert outcomes["plain"].startswith("returned "), outcomes
    assert outcomes["produced"] == outcomes["plain"]


def test_converting_one_list_repeatedly_gives_one_answer(shaped_pair):
    """Pins unchanged behaviour: the same molecules, through Fingerprint's
    OEMolBase list conversion and through ROCS's own, score the same every
    time. It pins stability, not caching: no verdict is cached."""
    stream = oechem.oemolistream(str(shaped_pair))
    mols = [oechem.OEGraphMol(mol) for mol in stream.GetOEGraphMols()]
    stream.close()
    for comparison in (distance.FingerprintComparison,
                       distance.ROCSComparison):
        scores = {comparison(mols).compare(0, 1) for _ in range(50)}
        assert len(scores) == 1, (comparison.__name__, scores)


_UNREADABLE = r'''
    swig_object = type("SwigPyObject", (), {"__slots__": ("ptr", "ty")})
    fake = swig_object()
    fake.ptr = object()
    fake.ty = object()
    items = [parsed(oechem.OEGraphMol, "c1ccccc1"), BorrowingGraphMol(fake)]
    report("class", lambda: distance.FingerprintComparison(items))
    report("native", lambda: native.FingerprintComparison(items))
'''


def test_an_item_whose_descriptor_no_runtime_holds_is_refused():
    """An item whose ``this`` is really named ``SwigPyObject`` but carries a
    ``ty`` that is no SWIG type is refused as no OEMolBase, by position.
    oecluster raised a RuntimeError naming the SWIG runtimes it had looked
    in; the conversion here refuses the object before it reads ``ty``,
    since its class is garbage-collected."""
    outcomes = _run_child(_UNREADABLE)
    refused = ("raised TypeError: molecule list item 1 is a BorrowingGraphMol, "
               "not an OEMolBase")
    assert outcomes == {"class": refused, "native": refused}


def _good_item(kind):
    if kind == "OEDesignUnit":
        return oechem.OEDesignUnit()
    mol = getattr(oechem, kind)()
    oechem.OESmilesToMol(mol, "c1ccccc1")
    return mol


@pytest.mark.parametrize("comparison", sorted(_HOLDERS))
def test_a_refused_list_releases_every_this_it_verified(comparison):
    """Guards the new reference handling, so it is not red before it: the
    conversions used to keep no reference to ``this`` at all.

    Each good item's ``this`` is verified and held, for the call by the
    OEMolBase list and until the item is copied by the others. The last
    item is refused, after every good one has been verified, so each of
    those holds must be released on the way out. A leak would add 200
    references to the good item's ``this`` per call."""
    _, good_kind, list_name, required = _HOLDERS[comparison]
    good = _good_item(good_kind)
    this = good.this
    before = sys.getrefcount(this)
    refused = rf"^{list_name} item 200 is a int, not an {required}$"
    for _ in range(50):
        with pytest.raises(TypeError, match=refused):
            getattr(native, comparison)([good] * 200 + [5])
    assert sys.getrefcount(this) == before


def test_a_converted_list_releases_every_this_it_verified():
    """The same guard on the path where the OEMolBase list converts: the
    tuple of verified ``this`` objects is released when the call returns."""
    good = _good_item("OEGraphMol")
    this = good.this
    before = sys.getrefcount(this)
    for _ in range(50):
        native.FingerprintComparison([good] * 200)
    assert sys.getrefcount(this) == before


_LATE_OECHEM = r'''
    from openeye import oedepict


    def conformers(oeomega, n):
        mol = parsed(oechem.OEMol, "CCCCCC(=O)NCCc1ccccc1")
        omega = oeomega.OEOmega()
        omega.SetMaxConfs(n)
        omega.SetStrictStereo(False)
        assert omega(mol)
        return mol


    # The molecules live in a function, which frees them when it returns. In
    # this import order, molecules still held by module globals at exit can
    # make SWIG print "memory leak" lines on stdout, with or without
    # vallis-chem imported.
    def check():
        mol = parsed(oechem.OEMol, "CCO")
        # RMSD refuses a molecule with no coordinates; 2D ones are enough.
        assert oedepict.OEPrepareDepiction(mol)
        graph = parsed(oechem.OEGraphMol, "CCO")

        def converts(item):
            """1 when RMSD's strict OEMol list conversion takes ``item``."""
            try:
                native.RMSDComparison([mol, item])
            except TypeError:
                return 0
            return 1

        report("OEMol", lambda: converts(mol))
        report("OEGraphMol", lambda: converts(graph))
        report("rmsd",
               lambda: type(distance.RMSDComparison([mol, mol])).__name__)
        try:
            from openeye import oeomega
        except ImportError:
            print("rocs", "skipped", sep="\t")
            return
        query_graph = oechem.OEGraphMol(conformers(oeomega, 1))
        flex = conformers(oeomega, 30)
        # Each conformer's distance from the query, as a one-conformer copy.
        alone = {
            conf.GetIdx(): distance.ROCSComparison(
                [query_graph, oechem.OEGraphMol(conf)]).compare(0, 1)
            for conf in flex.GetConfs()}
        worst = max(alone, key=alone.get)
        for conf in flex.GetConfs():
            if conf.GetIdx() == worst:
                flex.SetActive(conf)
        report("best conformer", lambda: min(alone.values()))
        report("active conformer", lambda: alone[worst])
        report("rocs", lambda: float(distance.pdist(
            [query_graph, flex], "rocs", num_threads=1).condensed[0]))


    check()
'''


def test_casts_are_found_whatever_the_openeye_import_order():
    """Runtime 4 merges a cast list that more than one OpenEye module
    defines, so with ``openeye.oegraphsim`` and ``openeye.oedepict`` imported
    before ``openeye.oechem`` the type records an OEMol's ``this`` carries
    can come from another module than usual. The conversions' allowlists
    must still recognise them. The rest of this suite imports
    ``openeye.oechem`` first, so this child is the one place the other
    order is tested.

    oecluster asked ``_swig_cast_verdict`` directly; vallis-chem has no such
    helper, so the child asks RMSD's strict OEMol list conversion instead. An
    OEMol converts and an OEGraphMol still does not. ROCS reads all 30
    conformers of an OEMol whose active conformer is its worst overlay, so it
    scores the best one. The ROCS part needs ``openeye.oeomega``; the child
    skips it without Omega, and the test then reports a skip after checking
    the rest.
    """
    outcomes = _run_child(
        _LATE_OECHEM,
        imports_first="from openeye import oedepict, oegraphsim\n")
    assert outcomes["OEMol"] == "returned 1", outcomes
    assert outcomes["OEGraphMol"] == "returned 0", outcomes
    assert outcomes["rmsd"] == "returned 'RMSDComparison'", outcomes
    if outcomes["rocs"] == "skipped":
        pytest.skip("openeye.oeomega is unavailable, so the child did not "
                    "check ROCS's conformer reading")
    scores = {}
    for label in ("best conformer", "active conformer", "rocs"):
        assert outcomes[label].startswith("returned "), outcomes
        scores[label] = float(outcomes[label].removeprefix("returned "))
    assert scores["active conformer"] - scores["best conformer"] > 0.1, (
        "fixture cannot discriminate")
    assert scores["rocs"] == pytest.approx(scores["best conformer"], abs=1e-6)
