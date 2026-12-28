"""Import behavior and public names of ``vallis.chem.mmpa``."""

import csv
import inspect
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[3]
API_MAP = REPO_ROOT / "docs" / "hyperpowers" / "specs" / "2026-12-24-mmpa-port-api-map.tsv"
# SWIG's generated C++ wrapper: the one place that records which class each
# wrapped method takes and returns, as type descriptors.
SWIG_WRAPPER = REPO_ROOT / "build" / "debug" / "swig" / "mmpaPYTHON_wrap.cxx"

# A top-level name of the package: vallis.chem.mmpa.<name>, with no further dot.
_TOP_LEVEL = re.compile(r"^vallis\.chem\.mmpa\.([A-Za-z_][A-Za-z0-9_]*)$")
# Rows name a public Python class (exception, request, option, summary) in a "Python:" note.
_NOTE_DESTINATION = re.compile(r"^Python: (vallis\.chem\.mmpa\.[A-Za-z_][A-Za-z0-9_]*) ")


def map_top_level_destinations() -> list[str]:
    """Return the top-level Python names the API map gives ``vallis.chem.mmpa``.

    :returns: The names, sorted.
    """
    with API_MAP.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    names = set()
    for row in rows:
        destinations = [row["new"]]
        note = _NOTE_DESTINATION.match(row["note"])
        if note is not None:
            destinations.append(note.group(1))
        for destination in destinations:
            match = _TOP_LEVEL.match(destination)
            if match is not None:
                names.add(match.group(1))
    return sorted(names)


def test_all_is_the_map_destinations():
    from vallis.chem import mmpa

    assert mmpa.__all__ == map_top_level_destinations()


def test_every_all_name_resolves():
    from vallis.chem import mmpa

    assert [name for name in mmpa.__all__ if not hasattr(mmpa, name)] == []
    # A fresh interpreter, so the star import sees only what the package binds.
    result = subprocess.run(
        [sys.executable, "-c", "from vallis.chem.mmpa import *"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr


def signature_types(wrapper: str) -> dict[str, set[str]]:
    """Read which wrapped classes each wrapped method or function uses.

    Every ``_wrap_<Class>_<method>`` function (``_wrap_new_<Class>`` for a
    constructor, ``_wrap_<function>`` for a free function) names the type
    descriptor of each argument it converts and of its result. Each
    ``<Class>_swigregister`` ties a descriptor to its Python class. Data
    member accessors (``<Class>_<field>_get`` and ``_set``) and private
    methods are left out: they are not method signatures.

    :param wrapper: The text of the generated wrapper.
    :returns: For each class or free function, the Python classes its public
        methods take or return.
    """
    from vallis.chem import _mmpa

    registered = dict(
        (descriptor, name)
        for name, descriptor in re.findall(
            r"PyObject \*(\w+)_swigregister\(.*?SWIG_TypeNewClientData\((SWIGTYPE_\w+)",
            wrapper,
            re.DOTALL,
        )
    )
    used: dict[str, set[str]] = defaultdict(set)
    for body in wrapper.split("\nSWIGINTERN PyObject *_wrap_")[1:]:
        name = re.sub(r"__SWIG_\d+$", "", body.split("(", 1)[0])
        if name.startswith(("new_", "delete_")):
            owner, member = name.split("_", 1)[1], "__init__"
        elif name[0].isupper():
            # Class names have no underscore, so the first one ends it.
            owner, member = name.split("_", 1)
        else:
            owner, member = name, name
        cls = getattr(_mmpa, owner, None)
        field = re.sub(r"_[gs]et$", "", member)
        if field != member and isinstance(inspect.getattr_static(cls, field, None), property):
            continue
        if member.startswith("_") and not member.startswith("__"):
            continue
        for descriptor in set(re.findall(r"SWIGTYPE_\w+", body)):
            if descriptor in registered and registered[descriptor] != owner:
                used[owner].add(registered[descriptor])
    return used


def test_every_public_signature_type_is_exported():
    # A class that a public method takes or returns is part of the public API
    # (spec: the SWIG classes are the public classes), so a caller must be
    # able to import it from the package rather than from the private module.
    if not SWIG_WRAPPER.is_file():
        pytest.skip("no generated SWIG wrapper (configure and build build/debug)")
    from vallis.chem import _mmpa, mmpa

    used = signature_types(SWIG_WRAPPER.read_text())
    exported = {name for name in dir(mmpa) if getattr(mmpa, name) is getattr(_mmpa, name, None)}
    assert used.keys() & exported, "no exported class or function found in the wrapper"
    missing = {
        (owner, name)
        for owner in exported
        for name in used.get(owner, ())
        # SWIG's iterator protocol class, behind iter() on its vectors.
        if name not in exported and name != "SwigPyIterator"
    }
    assert sorted(missing) == []


def test_package_exports_notebook_friendly_workflow_names():
    from vallis.chem import mmpa

    assert mmpa.analyze is mmpa.analyze_dataframe
    assert mmpa.open is mmpa.open_store
    assert mmpa.Objective("pIC50").higher_is_better() is True
    assert mmpa.RuleSelection(property_name="pIC50").property_name == "pIC50"


def test_import_loads_no_optional_dependency():
    # A fresh interpreter, because this one may have imported them already.
    code = (
        "import sys, vallis.chem.mmpa; "
        "names = ('openeye.oechem', 'pandas', 'polars', 'rdkit', 'scipy', 'duckdb'); "
        "print(sorted(n for n in names if n in sys.modules))"
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    assert result.stdout.strip() == "[]"


def test_duckdb_library_version_is_pinned():
    from vallis.chem import mmpa

    assert mmpa.duckdb_library_version() == "v1.5.4"
