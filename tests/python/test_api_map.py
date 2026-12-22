"""Acceptance test: the built API matches the oefp API map.

The map (``docs/hyperpowers/specs/2026-12-17-fingerprint-integration-api-map.tsv``)
records where each oefp name went. These tests check the destinations against
the built Python modules and against an independent Clang inventory of the C++
headers, so a rename that was planned but never made fails here.
"""

import csv
import importlib
import os
import re
import shutil
import subprocess
import sys
from collections.abc import Iterable
from functools import cache
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
API_MAP = (
    REPO_ROOT / "docs" / "hyperpowers" / "specs" / "2026-12-17-fingerprint-integration-api-map.tsv"
)
INVENTORY_SCRIPT = REPO_ROOT / "scripts" / "migration" / "api_inventory.py"
INCLUDE_ROOT = REPO_ROOT / "include" / "vallis" / "chem"
MODULES = ("fingerprint", "descriptor", "similarity")


def api_rows(
    language: str | None = None, dispositions: Iterable[str] | None = None
) -> list[dict[str, str]]:
    """Read the API map, optionally filtered.

    :param language: ``"C++"`` or ``"Python"``; ``None`` keeps both.
    :param dispositions: Dispositions to keep; ``None`` keeps all.
    :returns: One dict per map row.
    """
    wanted = None if dispositions is None else set(dispositions)
    with API_MAP.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    return [
        row
        for row in rows
        if (language is None or row["language"] == language)
        and (wanted is None or row["disposition"] in wanted)
    ]


def short_name(qualified: str) -> str:
    """Return the last component of a ``::`` or ``.`` qualified name.

    :param qualified: For example ``OEFP::Foo`` or ``oefp.bar``.
    :returns: ``Foo`` or ``bar``.
    """
    return re.split(r"::|\.", qualified)[-1]


def _openeye_include_dir() -> Path | None:
    """Find OpenEye's C++ headers from ``OPENEYE_ROOT`` or the debug build cache."""
    candidates = []
    if os.environ.get("OPENEYE_ROOT"):
        candidates.append(Path(os.environ["OPENEYE_ROOT"]))
    cache_file = REPO_ROOT / "build" / "debug" / "CMakeCache.txt"
    if cache_file.is_file():
        match = re.search(r"^OPENEYE_ROOT:PATH=(.+)$", cache_file.read_text(), re.MULTILINE)
        if match:
            candidates.append(Path(match.group(1)))
    for root in candidates:
        if (root / "include").is_dir():
            return root / "include"
    return None


@cache
def inventory(include_root: Path, namespace: str, methods: bool = False) -> frozenset[str]:
    """Run ``api_inventory.py cpp`` and return the declared names.

    :param include_root: Header directory to inventory.
    :param namespace: Namespace the names are written relative to.
    :param methods: Also list public methods as ``Class::Method``.
    :returns: The ``name`` column of the inventory.
    """
    openeye = _openeye_include_dir()
    if openeye is None:
        pytest.skip("no OpenEye include directory (set OPENEYE_ROOT or configure build/debug)")
    if shutil.which("clang++") is None:
        pytest.skip("clang++ is not installed")
    if sys.platform == "win32":
        # clang++ on Windows parses against the MSVC STL, which rejects any
        # clang older than the one it was released with (STL1000). The
        # headers are the same on every platform and POSIX runs cover them.
        pytest.skip("the clang++ header inventory does not run against the MSVC STL")
    result = subprocess.run(
        [
            sys.executable,
            str(INVENTORY_SCRIPT),
            "cpp",
            "--include-root",
            str(include_root),
            "--namespace",
            namespace,
            *(["--methods"] if methods else []),
            "-I",
            str(openeye),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    lines = result.stdout.splitlines()
    header = lines[0].split("\t")
    column = header.index("name")
    return frozenset(line.split("\t")[column] for line in lines[1:] if line)


_OPERATOR = re.compile(r"^(?:(?P<scope>.*)::)?(?P<op>operator[^(]+)\((?P<args>.*)\)$")


def _operator_key(name: str, scope: str | None = None) -> tuple[str, str, str] | None:
    """Reduce an operator signature to ``(namespace, operator, argument types)``.

    The inventory writes ``fingerprint::operator==(CountBatch, CountBatch)``
    with each type as spelled in the header, while the map writes
    ``operator==(fingerprint::CountBatch, fingerprint::CountBatch)``. Both
    reduce to the same key once qualifiers are dropped from the arguments.

    :param name: An inventory name or a map ``new`` value.
    :param scope: Namespace to use when ``name`` carries none, as in the map.
    :returns: The key, or ``None`` when ``name`` is not an operator signature.
    """
    match = _OPERATOR.match(name)
    if match is None:
        return None
    args = [a.strip() for a in match["args"].split(",")]
    namespace = match["scope"]
    if namespace is None:
        first = args[0]
        namespace = first.rpartition("::")[0] if scope is None else scope
    types = ", ".join(a.rpartition("::")[2] for a in args)
    return namespace, match["op"], types


def test_python_destinations_exist():
    rows = api_rows(language="Python", dispositions={"renamed", "replaced"})
    assert rows
    for row in rows:
        module, _, name = row["new"].rpartition(".")
        assert hasattr(importlib.import_module(module), name), row["new"]


def test_removed_and_internal_names_are_not_public():
    public = {n for m in MODULES for n in dir(importlib.import_module(f"vallis.chem.{m}"))}
    removed = api_rows(dispositions={"removed"})
    internal = api_rows(dispositions={"internal"})
    assert removed
    assert internal
    for row in removed:
        assert short_name(row["old"]) not in public, row["old"]
    for row in internal:
        assert short_name(row["new"]) not in public, row["new"]


def test_cpp_destinations_exist():
    declared = inventory(INCLUDE_ROOT, "vallis::chem")
    rows = api_rows(language="C++", dispositions={"renamed", "internal"})
    assert rows
    operators = {key for key in map(_operator_key, declared) if key is not None}
    for row in rows:
        key = _operator_key(row["new"])
        if key is None:
            assert row["new"] in declared, row["new"]
        else:
            assert key in operators, row["new"]


_QUALIFIED = re.compile(r"[A-Za-z_]\w*(?:::[A-Za-z_]\w*)+")


def test_cpp_replacement_destinations_exist():
    declared = inventory(INCLUDE_ROOT, "vallis::chem", methods=True)
    rows = api_rows(language="C++", dispositions={"replaced"})
    assert rows
    for row in rows:
        # "descriptor::Batch::FromArrow(io::read_table(path))" names both
        # descriptor::Batch::FromArrow and io::read_table.
        names = _QUALIFIED.findall(row["new"])
        assert names, row["new"]
        for name in names:
            assert name in declared, (row["old"], name)


def test_arrow_headers_are_gone():
    assert not list(INCLUDE_ROOT.rglob("*arrow.h"))
    assert not (INCLUDE_ROOT / "descriptor" / "arrow.h").exists()
    assert not (INCLUDE_ROOT / "descriptor" / "atom_arrow.h").exists()
