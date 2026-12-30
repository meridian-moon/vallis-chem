"""Acceptance test: the built API matches the API maps.

Each map records where the names of one retired library went: oefp's
(``docs/hyperpowers/specs/2026-12-17-fingerprint-integration-api-map.tsv``)
and oecluster's (``docs/hyperpowers/specs/2026-12-27-cluster-port-api-map.tsv``).
These tests check the destinations against the built Python modules and
against an independent Clang inventory of the C++ headers, so a rename that was
planned but never made fails here. oecluster's public Python functions and
constructors are also compared, parameter by parameter, with the signatures
recorded from oecluster 5.30.0.
"""

import csv
import importlib
import inspect
import json
import os
import re
import shutil
import subprocess
import sys
from collections.abc import Iterable
from dataclasses import dataclass
from functools import cache
from pathlib import Path
from typing import Any, NoReturn

import pytest
from _openeye_headers import openeye_include_dir

REPO_ROOT = Path(__file__).resolve().parents[2]
SPECS = REPO_ROOT / "docs" / "hyperpowers" / "specs"
INVENTORY_SCRIPT = REPO_ROOT / "scripts" / "migration" / "api_inventory.py"
INCLUDE_ROOT = REPO_ROOT / "include" / "vallis" / "chem"
SIGNATURES = REPO_ROOT / "docs" / "migration" / "oecluster-signatures.json"


@dataclass(frozen=True)
class ApiMap:
    """One API map and the vallis-chem modules its names went to.

    :ivar name: Short name, for messages.
    :ivar path: The TSV file.
    :ivar modules: Modules of ``vallis.chem`` in which no removed or internal
        name of the map may be public.
    """

    name: str
    path: Path
    modules: tuple[str, ...]


MAPS = (
    ApiMap(
        "oefp",
        SPECS / "2026-12-17-fingerprint-integration-api-map.tsv",
        ("fingerprint", "descriptor", "similarity"),
    ),
    ApiMap("oecluster", SPECS / "2026-12-27-cluster-port-api-map.tsv", ("distance", "cluster")),
)
OEFP_MAP, CLUSTER_MAP = MAPS


def api_rows(
    api_map: ApiMap = OEFP_MAP,
    language: str | None = None,
    dispositions: Iterable[str] | None = None,
) -> list[dict[str, str]]:
    """Read an API map, optionally filtered.

    :param api_map: The map to read.
    :param language: ``"C++"`` or ``"Python"``; ``None`` keeps both.
    :param dispositions: Dispositions to keep; ``None`` keeps all.
    :returns: One dict per map row.
    """
    wanted = None if dispositions is None else set(dispositions)
    with api_map.path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    return [
        row
        for row in rows
        if (language is None or row["language"] == language)
        and (wanted is None or row["disposition"] in wanted)
    ]


def python_destination(new: str) -> str:
    """Return the fully qualified Python name a map's ``new`` column gives.

    oecluster's map writes names below ``vallis.chem`` without that prefix:
    ``cluster.butina`` is ``vallis.chem.cluster.butina``.

    :param new: The ``new`` value of a Python row.
    :returns: The name with its package.
    """
    return new if new.startswith("vallis.") else f"vallis.chem.{new}"


def resolve(qualified: str) -> Any:
    """Import the longest module prefix of a dotted name and read the rest as attributes.

    :param qualified: For example ``vallis.chem.distance.Matrix.take``.
    :returns: The object the name gives.
    :raises AttributeError: When an attribute is missing.
    :raises ModuleNotFoundError: When not even the first component imports.
    """
    parts = qualified.split(".")
    for end in range(len(parts), 0, -1):
        try:
            found: Any = importlib.import_module(".".join(parts[:end]))
        except ModuleNotFoundError:
            if end == 1:
                raise
            continue
        break
    for part in parts[end:]:
        found = getattr(found, part)
    return found


def short_name(qualified: str) -> str:
    """Return the last component of a ``::`` or ``.`` qualified name.

    :param qualified: For example ``OEFP::Foo`` or ``oefp.bar``.
    :returns: ``Foo`` or ``bar``.
    """
    return re.split(r"::|\.", qualified)[-1]


# A module global, looked up at call time, so tests can replace the lookup.
_openeye_include_dir = openeye_include_dir


def _skip_or_fail(reason: str) -> NoReturn:
    """Skip the test, or fail it when ``VALLIS_CHEM_REQUIRE_API_INVENTORY=1``.

    A run that must check the C++ destinations (CI, a release gate) sets the
    variable so a missing tool cannot make the checks pass by not running.

    :param reason: Why the inventory cannot run.
    """
    if os.environ.get("VALLIS_CHEM_REQUIRE_API_INVENTORY") == "1":
        pytest.fail(reason)
    pytest.skip(reason)


@cache
def inventory(include_root: Path, namespace: str, methods: bool = False) -> frozenset[str]:
    """Run ``api_inventory.py cpp`` and return the declared names.

    :param include_root: Header directory to inventory.
    :param namespace: Namespace the names are written relative to.
    :param methods: Also list public methods as ``Class::Method``.
    :returns: The ``name`` column of the inventory.
    """
    if sys.platform == "win32":
        # clang++ on Windows parses against the MSVC STL, which rejects any
        # clang older than the one it was released with (STL1000). The
        # headers are the same on every platform and POSIX runs cover them.
        # This precedes the require checks so Windows always skips.
        pytest.skip("the clang++ header inventory does not run against the MSVC STL")
    openeye = _openeye_include_dir()
    if openeye is None:
        _skip_or_fail("no OpenEye include directory (set OPENEYE_ROOT or configure build/debug)")
    if shutil.which("clang++") is None:
        _skip_or_fail("clang++ is not installed")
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
    reduce to the same key once an unqualified argument type takes the
    operator's namespace; a qualified one keeps its own qualifiers, so
    ``a::Batch`` and ``b::Batch`` stay distinct.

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
    types = ", ".join(a if "::" in a else f"{namespace}::{a}" for a in args)
    return namespace, match["op"], types


# The tests below keep one name each and check every map in turn, so that their
# IDs stay those of the baseline the migration checks compare against.


def test_python_destinations_exist():
    for api_map in MAPS:
        rows = api_rows(api_map, "Python", {"renamed", "replaced"})
        assert rows, api_map.name
        for row in rows:
            qualified = python_destination(row["new"])
            # vallis-bio checks the names that moved there.
            if qualified.startswith("vallis.bio."):
                continue
            try:
                resolve(qualified)
            except (AttributeError, ImportError):
                pytest.fail(f"{api_map.name}: {row['old']} -> {qualified} does not exist")


def _internal_short_name(row: dict[str, str]) -> str:
    # A destination that is a file ("src/detail/thread_pool.h") keeps the old
    # name's last component as the name that must stay private.
    return short_name(row["old"] if "/" in row["new"] else row["new"])


def test_removed_and_internal_names_are_not_public():
    for api_map in MAPS:
        public = {
            n for m in api_map.modules for n in dir(importlib.import_module(f"vallis.chem.{m}"))
        }
        removed = api_rows(api_map, dispositions={"removed"})
        internal = api_rows(api_map, dispositions={"internal"})
        assert removed, api_map.name
        assert internal, api_map.name
        for row in removed:
            assert short_name(row["old"]) not in public, (api_map.name, row["old"])
        for row in internal:
            assert _internal_short_name(row) not in public, (api_map.name, row["new"])


@pytest.mark.slow
def test_cpp_destinations_exist():
    declared = inventory(INCLUDE_ROOT, "vallis::chem")
    operators = {key for key in map(_operator_key, declared) if key is not None}
    for api_map in MAPS:
        rows = api_rows(api_map, "C++", {"renamed", "internal"})
        assert rows, api_map.name
        for row in rows:
            if "/" in row["new"]:
                # An internal destination that is a private source file.
                assert (REPO_ROOT / row["new"]).is_file(), (api_map.name, row["new"])
                continue
            key = _operator_key(row["new"])
            if key is None:
                assert row["new"] in declared, (api_map.name, row["new"])
            else:
                assert key in operators, (api_map.name, row["new"])


_QUALIFIED = re.compile(r"[A-Za-z_]\w*(?:::[A-Za-z_]\w*)+")
_MACRO = re.compile(r"[A-Z][A-Z0-9_]*")


def macro_is_defined(name: str) -> bool:
    """Tell whether a public header defines the macro ``name``.

    :param name: For example ``VALLIS_CHEM_VERSION_MAJOR``.
    :returns: True when a header under ``include/vallis/chem`` has ``#define name``.
    """
    pattern = re.compile(rf"^\s*#\s*define\s+{re.escape(name)}\b", re.MULTILINE)
    return any(pattern.search(h.read_text(encoding="utf-8")) for h in INCLUDE_ROOT.rglob("*.h"))


@pytest.mark.slow
def test_cpp_replacement_destinations_exist():
    declared = inventory(INCLUDE_ROOT, "vallis::chem", methods=True)
    for api_map in MAPS:
        rows = api_rows(api_map, "C++", {"replaced"})
        assert rows, api_map.name
        for row in rows:
            if _MACRO.fullmatch(row["new"]):
                # A version macro replaced by vallis-chem's.
                assert macro_is_defined(row["new"]), (api_map.name, row["new"])
                continue
            # "descriptor::Batch::FromArrow(io::read_table(path))" names both
            # descriptor::Batch::FromArrow and io::read_table.
            names = _QUALIFIED.findall(row["new"])
            assert names, (api_map.name, row["new"])
            for name in names:
                assert name in declared, (api_map.name, row["old"], name)


# --- oecluster's signatures ---------------------------------------------------

# The parameter renames and default changes the spec's member table lists.
RENAMED_PARAMETERS = {"numbits": "num_bits"}
RENAMED_DEFAULTS = {"'topological_torsions'": "'topological_torsion'"}

# Parameters that are not oecluster's, and the default each changes, by old name.
# The spec makes the SWIG classes the public classes, so a comparison's
# constructor is also the native one, which took an options object after the
# molecules; a keyword that the options object also carries defaults to None,
# so that giving both forms is refused. Each addition is in CHANGELOG.md.
_OPTIONS = ("options", "POSITIONAL_OR_KEYWORD", "None")
_SIMILARITY = {"similarity": "None"}
# SWIG writes the enumerator as an int; the test reads its value from the module.
_MMAP_MODE = ("mode", "POSITIONAL_OR_KEYWORD", "_distance.MMapOpenMode_CREATE_OR_OPEN")
ADDED_PARAMETERS: dict[str, tuple[tuple[int, tuple[str, str, str | None]], ...]] = {
    "oecluster.FingerprintComparison": ((1, _OPTIONS),),
    "oecluster.DescriptorComparison": ((1, _OPTIONS),),
    "oecluster.ROCSComparison": (
        (1, _OPTIONS),
        # pdist took these for "rocs"; the constructor now takes them too.
        (2, ("score_type", "KEYWORD_ONLY", "None")),
        (3, ("color_ff_type", "KEYWORD_ONLY", "None")),
    ),
    "oecluster.RMSDComparison": ((1, _OPTIONS),),
    "oecluster.MCSComparison": ((1, _OPTIONS),),
    # The open mode that pdist uses to write a new output file safely.
    "oecluster.MMapStorage": ((2, _MMAP_MODE),),
}
CHANGED_DEFAULTS: dict[str, dict[str, str]] = {
    "oecluster.FingerprintComparison": _SIMILARITY,
    "oecluster.ROCSComparison": _SIMILARITY,
    "oecluster.MCSComparison": _SIMILARITY,
}

# A bare object() default only says "not given"; its name is private to each library.
_SENTINEL = "<sentinel>"
_SENTINEL_LABEL = re.compile(r"<\w+>")


@cache
def recorded_signatures() -> dict[str, list[list[str | None]]]:
    """Read ``oecluster-signatures.json``: parameters by old public name."""
    return json.loads(SIGNATURES.read_text(encoding="utf-8"))


def _cluster_python_rows() -> dict[str, dict[str, str]]:
    return {row["old"]: row for row in api_rows(CLUSTER_MAP, "Python")}


def _signature_names() -> list[str]:
    """Return the recorded names that vallis-chem must keep: neither removed nor moved."""
    rows = _cluster_python_rows()
    return [
        name
        for name in recorded_signatures()
        if rows[name]["disposition"] not in ("removed", "moved")
    ]


def _default_label(value: Any) -> str | None:
    if value is inspect.Parameter.empty:
        return None
    if type(value) is object:
        return _SENTINEL
    # SWIG writes an enumerator default as the value of a module constant.
    return repr(value)


def _read_signature(target: Any) -> list[list[str | None]]:
    return [
        [p.name, p.kind.name, _default_label(p.default)]
        for p in inspect.signature(target).parameters.values()
    ]


def expected_signature(old: str) -> list[list[str | None]]:
    """Return oecluster's parameters as vallis-chem must have them.

    :param old: The old public name, for example ``oecluster.butina``.
    """
    changed = CHANGED_DEFAULTS.get(old, {})
    expected: list[list[str | None]] = []
    for recorded_name, kind, default in recorded_signatures()[old]:
        name = str(recorded_name)
        name = RENAMED_PARAMETERS.get(name, name)
        if default is not None:
            if _SENTINEL_LABEL.fullmatch(default):
                default = _SENTINEL
            default = RENAMED_DEFAULTS.get(default, default)
        expected.append([name, kind, changed.get(name, default)])
    for position, (name, kind, default) in ADDED_PARAMETERS.get(old, ()):
        if default is not None and default.startswith("_distance."):
            from vallis.chem import _distance

            default = repr(getattr(_distance, default.removeprefix("_distance.")))
        expected.insert(position, [name, kind, default])
    return expected


def test_every_recorded_signature_is_checked_or_gone():
    rows = _cluster_python_rows()
    unchecked = set(recorded_signatures()) - set(_signature_names())
    assert {rows[name]["disposition"] for name in unchecked} <= {"removed", "moved"}
    assert set(ADDED_PARAMETERS) | set(CHANGED_DEFAULTS) <= set(_signature_names())


@pytest.mark.parametrize("old", _signature_names())
def test_signature(old: str):
    row = _cluster_python_rows()[old]
    target = resolve(python_destination(row["new"]))
    actual = _read_signature(target)
    expected = expected_signature(old)
    if row["disposition"] == "replaced":
        # take(items, indices) became items.take(indices): the first argument
        # is the object the method is called on.
        assert actual[0][0] == "self", (old, actual)
        actual, expected = actual[1:], expected[1:]
    assert actual == expected


def test_arrow_headers_are_gone():
    assert not list(INCLUDE_ROOT.rglob("*arrow.h"))


def test_operator_key_keeps_argument_namespaces():
    # Same operator namespace, argument types from different namespaces.
    assert _operator_key("operator==(a::Batch, a::Batch)", scope="ns") != _operator_key(
        "operator==(b::Batch, b::Batch)", scope="ns"
    )
    assert _operator_key("fingerprint::operator==(CountBatch, CountBatch)") == _operator_key(
        "operator==(fingerprint::CountBatch, fingerprint::CountBatch)", scope="fingerprint"
    )


@pytest.mark.skipif(sys.platform == "win32", reason="the inventory skips on Windows")
def test_required_inventory_turns_a_skip_into_a_failure(monkeypatch, tmp_path: Path):
    monkeypatch.setattr(sys.modules[__name__], "_openeye_include_dir", lambda: None)
    monkeypatch.delenv("VALLIS_CHEM_REQUIRE_API_INVENTORY", raising=False)
    # A fresh argument keeps a cached result from an earlier test out of the way.
    with pytest.raises(pytest.skip.Exception):
        inventory(tmp_path / "plain", "ns")
    monkeypatch.setenv("VALLIS_CHEM_REQUIRE_API_INVENTORY", "1")
    with pytest.raises(pytest.fail.Exception):
        inventory(tmp_path / "required", "ns")


def test_windows_skips_even_when_the_inventory_is_required(monkeypatch, tmp_path: Path):
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys.modules[__name__], "_openeye_include_dir", lambda: None)
    monkeypatch.setenv("VALLIS_CHEM_REQUIRE_API_INVENTORY", "1")
    # A fresh argument keeps a cached result from an earlier test out of the way.
    with pytest.raises(pytest.skip.Exception):
        inventory(tmp_path / "windows", "ns")
