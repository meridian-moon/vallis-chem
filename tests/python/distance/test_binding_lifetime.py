"""The SWIG layer's input conversions: what they keep alive, what they report."""

import sys

import pytest

from vallis.chem import distance

oechem = pytest.importorskip("openeye.oechem")


@pytest.mark.parametrize("name, kind, list_name, expected", [
    ("FingerprintComparison", "OEGraphMol", "molecule list", "OEMolBase"),
    ("ROCSComparison", "OEGraphMol", "molecule list", "OEMolBase"),
    ("MCSComparison", "OEGraphMol", "molecule list", "OEMolBase"),
    ("RMSDComparison", "OEMol", "molecule list", "OEMol"),
], ids=["fingerprint", "rocs", "mcs", "rmsd"])
def test_a_refused_list_releases_its_molecules(name, kind, list_name, expected):
    """The error path must drop the references the conversion took.

    A leaked reference is otherwise invisible: nothing crashes, the molecules
    simply never die. The bad element sits last, so the refusal comes only
    after every good element has been converted. The constructor passes the
    list to the native one unread, so no Python-layer check can refuse it
    before the typemap sees it; the anchored message proves the typemap is
    what refused it. Fingerprint uses the ``OEMolBase`` list conversion, ROCS
    and MCS their own, and RMSD the strict ``OEMol`` one, and each releases
    its tuple in its own freearg.
    """
    good = getattr(oechem, kind)()
    oechem.OESmilesToMol(good, "c1ccccc1")
    items = [good] * 199 + [1]
    before = sys.getrefcount(good)
    for _ in range(2000):
        with pytest.raises(
                TypeError,
                match=rf"^{list_name} item 199 is a int, not an {expected}$"):
            getattr(distance, name)(items)
    assert sys.getrefcount(good) == before


class _RaisingClass:
    """An object whose ``isinstance`` check raises instead of answering.

    ``isinstance`` falls back to reading ``__class__``, which this refuses.
    """

    @property  # type: ignore[misc]
    def __class__(self):
        raise LookupError("no class")


@pytest.mark.parametrize("comparison", [
    distance.ROCSComparison, distance.MCSComparison, distance.RMSDComparison],
    ids=["rocs", "mcs", "rmsd"])
def test_a_raising_later_element_in_a_molecule_list_propagates(comparison):
    """A check that raised has not answered, so its exception must surface.

    The element after the OEMol makes the isinstance check raise, which used
    to be replaced by a generic TypeError about the element's type. ROCS and
    MCS take the list through their own conversion, and RMSD through the
    strict ``OEMol`` list conversion.
    """
    mol = oechem.OEMol()
    oechem.OESmilesToMol(mol, "c1ccccc1")
    with pytest.raises(LookupError, match=r"^no class$"):
        comparison([mol, _RaisingClass()])


def _benzene(kind):
    mol = kind()
    oechem.OESmilesToMol(mol, "c1ccccc1")
    return mol


@pytest.mark.parametrize("route", ["fingerprint", "rocs", "mcs", "rmsd"])
def test_a_raising_first_element_propagates(route):
    """A first element whose type check raises surfaces that exception, on
    every constructor, rather than the dispatcher's generic TypeError.

    The dispatchers test only that the argument is a list, so the
    conversion's check is the first read of the element.
    """
    comparison, rest = {
        "fingerprint": (
            distance.FingerprintComparison, [_benzene(oechem.OEGraphMol)]),
        "rocs": (distance.ROCSComparison, [_benzene(oechem.OEMol)]),
        "mcs": (distance.MCSComparison, [_benzene(oechem.OEMol)]),
        "rmsd": (distance.RMSDComparison, [_benzene(oechem.OEMol)]),
    }[route]
    with pytest.raises(LookupError, match=r"^no class$"):
        comparison([_RaisingClass(), *rest])


def _raising_pointer(base, attribute):
    """An instance of a ``base`` subclass whose ``attribute`` raises.

    Built with ``__new__`` so ``__init__`` never tries to set the attribute.
    The isinstance check passes, so the failure comes from reading the
    wrapped pointer.
    """
    def refuse(self):
        raise LookupError("no pointer")

    subclass = type("Raising" + base.__name__, (base,),
                    {attribute: property(refuse)})
    return subclass.__new__(subclass)


@pytest.mark.parametrize(
    "route", ["oemol", "any_molecule_oemol", "any_molecule_graph"])
def test_a_raising_pointer_read_propagates(route):
    """Reading the wrapped pointer can raise, too; that is not "no pointer".

    Only a missing attribute means the object wraps nothing. Any other
    exception used to be cleared and reported as a type or null-reference
    error naming the wrong cause. ``oemol`` is the strict ``OEMol`` list
    conversion, which RMSD uses; the two ``any_molecule`` routes are the
    ROCS and MCS conversion, given an OEMol and an OEGraphMol.
    """
    if route == "oemol":
        def call():
            distance.RMSDComparison(
                [_benzene(oechem.OEMol),
                 _raising_pointer(oechem.OEMol, "this")])
    elif route == "any_molecule_oemol":
        def call():
            distance.ROCSComparison(
                [_benzene(oechem.OEGraphMol),
                 _raising_pointer(oechem.OEMol, "this")])
    else:
        def call():
            distance.MCSComparison(
                [_benzene(oechem.OEMol),
                 _raising_pointer(oechem.OEGraphMol, "this")])
    with pytest.raises(LookupError, match=r"^no pointer$"):
        call()
