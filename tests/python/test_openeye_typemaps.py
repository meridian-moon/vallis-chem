"""The cross-runtime OpenEye typemaps check SWIG's class record and ownership.

``swig/openeye_typemaps.i`` reads raw pointers out of OpenEye's SWIG objects,
so a wrong pointer crashes the interpreter or frees memory OpenEye still uses.
Every test runs its script in a child interpreter: the patches below must
happen before an extension caches the class it checks against, and a crash
shows up as a non-zero exit status instead of taking pytest down with it.
"""

import importlib
import re
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

pytest.importorskip("openeye.oechem")

CUBE = str(Path(__file__).resolve().parents[1] / "data" / "h2o-dens.cube")


def _run(body):
    """Run ``body`` in a child interpreter and return the finished process.

    The script ends with ``os._exit(0)`` so that finalizing patched OpenEye
    classes or disowned objects cannot change the exit status; only the calls
    in ``body`` are under test.
    """
    script = textwrap.dedent(body) + "\n__import__('os')._exit(0)\n"
    return subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, timeout=60
    )


def test_wrong_swig_class_with_spoofed_metadata_is_refused():
    # Python class metadata is assignable, so only the SWIG type record of the
    # object's 'this' can tell a molecule from a grid.
    result = _run(
        f"""
        from openeye import oechem, oegrid
        from vallis.chem import io

        oechem.OEGraphMol.__module__ = "oegrid"
        oechem.OEGraphMol.__name__ = "OEScalarGrid"
        oegrid.OEScalarGrid = oechem.OEGraphMol
        try:
            next(iter(io.read({CUBE!r}).with_grids()))
        except TypeError as e:
            print("TypeError", e, flush=True)
        else:
            print("no error", flush=True)
        """
    )
    assert result.returncode == 0, result.stderr
    assert "TypeError OpenEye object's 'this' is not an OEScalarGrid" in result.stdout
    assert "_p_OEGraphMolWrapper" in result.stdout


def test_wrong_swig_object_passed_as_a_molecule_is_refused():
    # With OEMolBase rebound, isinstance accepts a grid as a molecule; the SWIG
    # type check must refuse it before its pointer is used as an OEMolBase.
    result = _run(
        """
        from openeye import oechem, oegrid

        grid = oegrid.OEScalarGrid(3, 4, 5, 0.0, 0.0, 0.0, 0.5)
        oechem.OEMolBase = oegrid.OEScalarGrid

        from vallis.chem import select

        try:
            select.count(grid, "all")
        except TypeError as e:
            print("TypeError", e, flush=True)
        else:
            print("no error", flush=True)
        """
    )
    assert result.returncode == 0, result.stderr
    assert "TypeError OpenEye object's 'this' is not an OEMolBase" in result.stdout
    assert "_p_OESystem__OEScalarGrid" in result.stdout


def test_derived_molecule_classes_are_still_accepted():
    # Each class carries its own SWIG type name, and every one of them must be
    # in the OEMolBase allowlist.
    result = _run(
        """
        from openeye import oechem
        from vallis.chem import select

        graph = oechem.OEGraphMol()
        assert oechem.OESmilesToMol(graph, "CCO")
        multi = oechem.OEMol(graph)
        query = oechem.OEQMol(graph)
        conf = next(iter(multi.GetConfs()))
        for mol in (graph, multi, query, conf):
            print(type(mol).__name__, select.count(mol, "all"), flush=True)
        """
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.splitlines() == [
        "OEGraphMol 3",
        "OEMol 3",
        "OEQMol 3",
        "OEConfBase 3",
    ]


def test_shared_grid_instance_is_not_overwritten():
    # A factory that hands out one shared grid keeps ownership elsewhere; the
    # wrapper must neither delete its C++ grid nor install a new one.
    result = _run(
        f"""
        from openeye import oegrid
        from vallis.chem import io

        shared = oegrid.OEScalarGrid(3, 4, 5, 0.0, 0.0, 0.0, 0.5)
        shared.thisown = False
        before = (int(shared.this), shared.GetXDim(), shared.GetYDim(), shared.GetZDim())
        oegrid.OEScalarGrid = lambda: shared
        try:
            next(iter(io.read({CUBE!r}).with_grids()))
        except TypeError as e:
            print("TypeError", e, flush=True)
        else:
            print("no error", flush=True)
        after = (int(shared.this), shared.GetXDim(), shared.GetYDim(), shared.GetZDim())
        print("unchanged" if after == before else f"changed {{before}} -> {{after}}", flush=True)
        """
    )
    assert result.returncode == 0, result.stderr
    assert "TypeError" in result.stdout
    assert "ownership" in result.stdout
    assert "unchanged" in result.stdout.splitlines()


def test_shared_atom_bond_set_is_not_overwritten():
    result = _run(
        """
        from openeye import oechem
        from vallis.chem import select

        mol = oechem.OEGraphMol()
        assert oechem.OESmilesToMol(mol, "CCO")
        shared = oechem.OEAtomBondSet()
        shared.AddAtom(mol.GetAtom(oechem.OEHasAtomIdx(0)))
        shared.thisown = False
        before = (int(shared.this), shared.NumAtoms())
        oechem.OEAtomBondSet = lambda: shared
        try:
            select.atom_bond_set(mol, "all")
        except TypeError as e:
            print("TypeError", e, flush=True)
        else:
            print("no error", flush=True)
        after = (int(shared.this), shared.NumAtoms())
        print("unchanged" if after == before else f"changed {before} -> {after}", flush=True)
        """
    )
    assert result.returncode == 0, result.stderr
    assert "TypeError" in result.stdout
    assert "ownership" in result.stdout
    assert "unchanged" in result.stdout.splitlines()


def test_atom_predicate_allowlist_names_every_openeye_predicate():
    # No vallis-chem function takes a predicate: downstream modules use the
    # typemap, so a class missing from the list would only fail there.
    interface = Path(__file__).resolve().parents[2] / "swig" / "openeye_typemaps.i"
    listing = re.search(
        r"^DEFINE_OE_TYPE_CHECKER\(oeunaryatompred,(.*?)\)$",
        interface.read_text(),
        re.DOTALL | re.MULTILINE,
    )
    listed = set(re.findall(r'"(_p_\w+)"', listing[1]))

    base = importlib.import_module("openeye.oechem").OEUnaryAtomPred
    expected = set()
    for module_name in ["oechem", "oequacpac", "oeshape", "oespruce"]:
        for cls in vars(importlib.import_module(f"openeye.{module_name}")).values():
            if not (isinstance(cls, type) and issubclass(cls, base)):
                continue
            # Classes without this docstring are directors, which carry the base's name.
            proxied = re.match(r"\s*Proxy of C\+\+ (.*) class\.", cls.__doc__ or "")
            if proxied:
                name = proxied[1].replace("< ", "T_").replace(" >", "_t").replace("::", "__")
                expected.add("_p_" + name)
    assert listed == expected
