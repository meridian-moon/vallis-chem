"""Acceptance test: the built API matches the API maps of the ported libraries.

Each map (``docs/hyperpowers/specs/*-api-map.tsv``) records where each name of
a ported library went. These tests check the destinations against the built
Python modules and against an independent Clang inventory of the C++ headers,
so a rename that was planned but never made fails here.
"""

import csv
import importlib
import os
import re
import shutil
import subprocess
import sys
from collections.abc import Iterable, Iterator, Mapping
from functools import cache
from importlib.metadata import entry_points
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SPECS = REPO_ROOT / "docs" / "hyperpowers" / "specs"
INVENTORY_SCRIPT = REPO_ROOT / "scripts" / "migration" / "api_inventory.py"
INCLUDE_ROOT = REPO_ROOT / "include" / "vallis" / "chem"
FINGERPRINT_MAP = "2026-12-17-fingerprint-integration-api-map.tsv"
MMPA_MAP = "2026-12-24-mmpa-port-api-map.tsv"
# Each map with the vallis.chem modules its public Python names went to.
API_MAPS = {
    FINGERPRINT_MAP: ("fingerprint", "descriptor", "similarity"),
    MMPA_MAP: ("mmpa",),
}
CONSOLE_SCRIPT = " (console script)"
# Internal names declared in private headers, which the inventory of the public
# headers cannot see, keyed by their namespace relative to vallis::chem.
PRIVATE_HEADERS = {
    "detail": tuple(sorted((REPO_ROOT / "src" / "detail").glob("*.h"))),
    # Private since the mmpa port made the MCS helpers an implementation detail.
    "mmpa::detail::mcs": (REPO_ROOT / "src" / "mmpa" / "mcs_common.h",),
}
# The DuckDB store is its own library, libvallis_chem_mmpa_store, and this is
# its public header: oemmpa's store names and every DuckDBStore name go there.
STORE_HEADER = "vallis/chem/mmpa/duckdb_store.h"
STORE_SOURCE_HEADER = "oemmpa/DuckDBStore.h"
STORE_SCOPE = "mmpa::DuckDBStore"

by_map = pytest.mark.parametrize("map_name", API_MAPS, ids=lambda name: name[11:-12])


@cache
def read_map(map_name: str) -> tuple[dict[str, str], ...]:
    """Read an API map.

    :param map_name: File name under ``docs/hyperpowers/specs``.
    :returns: One dict per row.
    """
    with (SPECS / map_name).open(newline="") as handle:
        return tuple(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def api_rows(
    map_name: str, language: str | None = None, dispositions: Iterable[str] | None = None
) -> list[dict[str, str]]:
    """Read an API map, optionally filtered.

    :param map_name: File name under ``docs/hyperpowers/specs``.
    :param language: ``"C++"`` or ``"Python"``; ``None`` keeps both.
    :param dispositions: Dispositions to keep; ``None`` keeps all.
    :returns: One dict per map row.
    """
    wanted = None if dispositions is None else set(dispositions)
    return [
        row
        for row in read_map(map_name)
        if (language is None or row["language"] == language)
        and (wanted is None or row["disposition"] in wanted)
    ]


def short_name(qualified: str) -> str:
    """Return the last component of a ``::`` or ``.`` qualified name.

    :param qualified: For example ``OEFP::Foo`` or ``oefp.bar``.
    :returns: ``Foo`` or ``bar``.
    """
    return re.split(r"::|\.", qualified)[-1]


def resolve_python(dotted: str) -> object:
    """Import the longest module prefix of a dotted name and follow the rest as attributes.

    :param dotted: For example ``vallis.chem.mmpa.Analyzer.get_pairs``.
    :returns: The object the name refers to.
    :raises AttributeError: When an attribute after the module is missing.
    :raises ModuleNotFoundError: When no prefix is a module.
    """
    parts = dotted.split(".")
    for end in range(len(parts), 0, -1):
        module_name = ".".join(parts[:end])
        try:
            target = importlib.import_module(module_name)
        except ModuleNotFoundError as err:
            # Only "this prefix, or its parent, is not a module" moves on to a
            # shorter one; a module that fails to import its own dependencies
            # is an error.
            if err.name is None or not f"{module_name}.".startswith(f"{err.name}."):
                raise
            continue
        for attribute in parts[end:]:
            target = getattr(target, attribute)
        return target
    raise ModuleNotFoundError(dotted)


def python_destination_exists(dotted: str) -> bool:
    """Return whether a dotted Python destination resolves.

    :param dotted: A map ``new`` value.
    :returns: ``True`` when :func:`resolve_python` finds it.
    """
    try:
        resolve_python(dotted)
    except (AttributeError, ModuleNotFoundError):
        return False
    return True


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
def inventory(
    include_root: Path, namespace: str, methods: bool = False
) -> Mapping[str, frozenset[str]]:
    """Run ``api_inventory.py cpp`` and return the declared names.

    :param include_root: Header directory to inventory.
    :param namespace: Namespace the names are written relative to.
    :param methods: Also list public methods and data members as ``Class::name``.
    :returns: Each declared name with the headers that declare it.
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
    rows = csv.DictReader(result.stdout.splitlines(), delimiter="\t", quoting=csv.QUOTE_NONE)
    headers: dict[str, set[str]] = {}
    for row in rows:
        headers.setdefault(row["name"], set()).add(row["header"])
    return {name: frozenset(found) for name, found in headers.items()}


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


# A comment, string literal or character literal: braces inside one are text.
_NOT_CODE = re.compile(r"//[^\n]*|/\*.*?\*/|\"(?:\\.|[^\"\\\n])*\"|'(?:\\.|[^'\\\n])*'", re.DOTALL)
_TYPE_KEYWORD = r"(?:struct|class|union|enum(?:\s+class|\s+struct)?)"
# Export macros may stand between the keyword and the name
# (class VALLIS_MMPA_STORE_EXPORT DuckDBStore).
_MACROS = r"(?:[A-Z][A-Z0-9_]*\s+)*"


def _bodies(text: str, opener: re.Pattern[str]) -> Iterator[str]:
    """Yield the text inside the braces of every top-level block ``opener`` starts.

    A block nested in another block of ``text`` belongs to that block's
    scope, so it is skipped.

    :param text: Code without comments or literals.
    :param opener: Matches a block header up to and including its ``{``.
    :returns: An iterator of block bodies.
    """
    for match in opener.finditer(text):
        if text.count("{", 0, match.start()) != text.count("}", 0, match.start()):
            continue
        depth, end = 1, match.end()
        while depth and end < len(text):
            depth += {"{": 1, "}": -1}.get(text[end], 0)
            end += 1
        yield text[match.end() : end - 1]


def _shallow(body: str, pairs: str = "{}()") -> str:
    """Empty every nested bracket pair of a block body.

    What is left are the block's own declarations: a call in a function body
    or a parameter name cannot pass for one.

    :param body: A block body.
    :param pairs: Opening and closing brackets, alternating.
    :returns: The body with nested pairs emptied.
    """
    kept, depth = [], 0
    for char in body:
        if char in pairs[1::2]:
            depth -= 1
        if depth == 0:
            kept.append(char)
        if char in pairs[0::2]:
            depth += 1
    return "".join(kept)


def _declares(body: str, name: str) -> bool:
    """Return whether a block declares a name at its own level.

    :param body: A block body.
    :param name: An unqualified name; an operator is written ``operator<``.
    :returns: ``True`` for a type, alias, function, operator or variable.
    """
    level = _shallow(body)
    escaped = re.escape(name)
    if name.startswith("operator"):
        symbol = re.escape(name[len("operator") :].strip())
        return re.search(rf"\boperator\s*{symbol}\s*\(", level) is not None
    patterns = (
        rf"\b{_TYPE_KEYWORD}\s+{_MACROS}{escaped}\b",
        rf"\busing\s+{escaped}\s*=",
        # A declarator: the name after its type, then a parameter list,
        # initializer or end of declaration.
        rf"[\w>*&]\s*\b{escaped}\s*[(={{;\[,]",
    )
    return any(re.search(pattern, level) for pattern in patterns)


def _scope_bodies(text: str, namespace: str, owners: list[str]) -> list[str]:
    """Return the bodies of a namespace, descended through nested types.

    :param text: Code without comments or literals.
    :param namespace: Namespace relative to ``vallis::chem``.
    :param owners: Types to descend into, outermost first.
    :returns: The bodies of the innermost scope.
    """
    opener = re.compile(rf"\bnamespace\s+vallis::chem::{re.escape(namespace)}\s*\{{")
    bodies = list(_bodies(text, opener))
    for owner in owners:
        opener = re.compile(rf"\b{_TYPE_KEYWORD}\s+{_MACROS}{re.escape(owner)}\b[^;{{]*\{{")
        bodies = [inner for body in bodies for inner in _bodies(body, opener)]
    return bodies


def _parameter_types(parameters: str) -> list[str]:
    """Reduce a parameter list to unqualified type names.

    :param parameters: For example ``const mcs::StandInKey& other``.
    :returns: ``["StandInKey"]``.
    """
    types = []
    for parameter in filter(None, (p.strip() for p in parameters.split(","))):
        words = re.sub(r"\b(?:const|volatile)\b|[&*]", " ", parameter).split()
        types.append(words[0].rpartition("::")[2])
    return types


@cache
def _private_code(namespace: str) -> Mapping[Path, str]:
    """Read the private headers of a namespace without comments or literals.

    :param namespace: A key of :data:`PRIVATE_HEADERS`.
    :returns: Each header with its code.
    """
    return {path: _NOT_CODE.sub(" ", path.read_text()) for path in PRIVATE_HEADERS[namespace]}


def private_headers(name: str) -> frozenset[str]:
    """Find an internal name declared in a private header, by reading its text.

    :param name: A map destination relative to ``vallis::chem``, such as
        ``detail::for_each_index``, ``mmpa::detail::mcs::Boundary::label`` or
        ``operator<(mmpa::detail::mcs::StandInKey, mmpa::detail::mcs::StandInKey)``.
    :returns: The headers, relative to the repository, that declare it.
    """
    key = _operator_key(name)
    qualified = name if key is None else f"{key[0]}::{key[1]}"
    for namespace in sorted(PRIVATE_HEADERS, key=len, reverse=True):
        if qualified.startswith(namespace + "::"):
            break
    else:
        return frozenset()
    *owners, last = qualified[len(namespace) + 2 :].split("::")
    found = set()
    for path, code in _private_code(namespace).items():
        if key is None:
            hit = any(_declares(body, last) for body in _scope_bodies(code, namespace, owners))
        else:
            hit = _declares_operator(code, namespace, key)
        if hit:
            found.add(path.relative_to(REPO_ROOT).as_posix())
    return frozenset(found)


def _declares_operator(code: str, namespace: str, key: tuple[str, str, str]) -> bool:
    """Return whether code declares an operator, as a free function or a member.

    A member operator's left operand is its class, as in the inventory.

    :param code: Code without comments or literals.
    :param namespace: Namespace relative to ``vallis::chem``.
    :param key: An :func:`_operator_key`.
    :returns: ``True`` when a matching declaration is found.
    """
    _, operator, types = key
    wanted = types.split(", ")
    symbol = re.escape(operator[len("operator") :].strip())
    signature = re.compile(rf"\boperator\s*{symbol}\s*\(([^()]*)\)")
    scopes = [(wanted, _scope_bodies(code, namespace, []))]
    scopes.append((wanted[1:], _scope_bodies(code, namespace, [wanted[0]])))
    return any(
        _parameter_types(match[1]) == parameters
        for parameters, bodies in scopes
        for body in bodies
        # Parameter lists stay; only nested blocks are emptied.
        for match in signature.finditer(_shallow(body, "{}"))
    )


_QUALIFIED = re.compile(r"[A-Za-z_]\w*(?:::[A-Za-z_]\w*)+")


def destination_names(row: dict[str, str]) -> list[str]:
    """List the C++ names a map row's destination names.

    :param row: A C++ map row.
    :returns: The ``new`` value; for a ``replaced`` row, every qualified name
        in it, since ``descriptor::Batch::FromArrow(io::read_table(path))``
        names both ``descriptor::Batch::FromArrow`` and ``io::read_table``.
    """
    if row["disposition"] == "replaced":
        return _QUALIFIED.findall(row["new"])
    return [row["new"]]


def declared_headers(name: str, declared: Mapping[str, frozenset[str]]) -> frozenset[str]:
    """Find the public headers that declare a C++ destination.

    :param name: A destination relative to ``vallis::chem``.
    :param declared: The inventory, from :func:`inventory`.
    :returns: The headers; empty when the inventory does not list the name.
    """
    key = _operator_key(name)
    if key is None:
        return declared.get(name, frozenset())
    return frozenset(
        header
        for candidate, headers in declared.items()
        if _operator_key(candidate) == key
        for header in headers
    )


@by_map
def test_python_destinations_exist(map_name: str):
    rows = api_rows(map_name, language="Python", dispositions={"renamed", "replaced", "internal"})
    destinations = [row["new"] for row in rows if not row["new"].endswith(CONSOLE_SCRIPT)]
    assert destinations
    assert [name for name in destinations if not python_destination_exists(name)] == []


@pytest.mark.parametrize(
    "map_name",
    [
        FINGERPRINT_MAP,
        pytest.param(
            MMPA_MAP,
            marks=pytest.mark.xfail(
                strict=True, reason="mol_mmpa's entry point comes with the CLI (plan Task 27)"
            ),
        ),
    ],
    ids=lambda name: name[11:-12],
)
def test_console_script_destinations_exist(map_name: str):
    scripts = {script.name: script for script in entry_points(group="console_scripts")}
    rows = api_rows(map_name, language="Python", dispositions={"renamed", "replaced"})
    names = [row["new"].removesuffix(CONSOLE_SCRIPT) for row in rows]
    wanted = [name for row, name in zip(rows, names, strict=True) if row["new"] != name]
    assert [name for name in wanted if name not in scripts] == []
    assert all(callable(scripts[name].load()) for name in wanted)


@by_map
def test_removed_and_internal_names_are_not_public(map_name: str):
    public = {
        name
        for module in API_MAPS[map_name]
        for name in dir(importlib.import_module(f"vallis.chem.{module}"))
    }
    removed = api_rows(map_name, dispositions={"removed"})
    internal = api_rows(map_name, dispositions={"internal"})
    assert removed
    assert internal
    assert [row["old"] for row in removed if short_name(row["old"]) in public] == []
    assert [row["new"] for row in internal if short_name(row["new"]) in public] == []


@by_map
def test_cpp_destinations_exist(map_name: str):
    declared = inventory(INCLUDE_ROOT, "vallis::chem", methods=True)
    rows = api_rows(map_name, language="C++", dispositions={"renamed", "internal", "replaced"})
    assert rows
    missing = []
    for row in rows:
        names = destination_names(row)
        if not names:
            missing.append((row["old"], row["new"]))
        for name in names:
            headers = declared_headers(name, declared)
            if not headers and row["disposition"] == "internal":
                headers = private_headers(name)
            if not headers:
                missing.append((row["old"], name))
    assert missing == []


@by_map
def test_store_destinations_are_in_the_store_header(map_name: str):
    declared = inventory(INCLUDE_ROOT, "vallis::chem", methods=True)
    names = [
        name
        for row in api_rows(map_name, language="C++", dispositions={"renamed", "replaced"})
        for name in destination_names(row)
        if row["source_header"] == STORE_SOURCE_HEADER
        or name == STORE_SCOPE
        or name.startswith(STORE_SCOPE + "::")
    ]
    if map_name == MMPA_MAP:
        assert names
    assert [name for name in names if STORE_HEADER not in declared_headers(name, declared)] == []


def test_private_headers_resolve_members_operators_and_free_names():
    # The text check must find what is there and nothing that is not, or the
    # internal rows it resolves prove nothing.
    assert private_headers("mmpa::detail::mcs::Boundary::label")
    assert private_headers("mmpa::detail::mcs::StandInKey::operator<")
    assert private_headers(
        "operator<(mmpa::detail::mcs::StandInKey, mmpa::detail::mcs::StandInKey)"
    )
    assert private_headers("detail::for_each_index")
    assert not private_headers("mmpa::detail::mcs::Boundary::no_such_field")
    assert not private_headers("mmpa::detail::mcs::McsMatch::label")
    assert not private_headers("mmpa::detail::mcs::StandInKey::operator==")
    assert not private_headers(
        "operator<(mmpa::detail::mcs::Boundary, mmpa::detail::mcs::Boundary)"
    )
    assert not private_headers("detail::mcs::for_each_index")


def test_arrow_headers_are_gone():
    assert not list(INCLUDE_ROOT.rglob("*arrow.h"))
    assert not (INCLUDE_ROOT / "descriptor" / "arrow.h").exists()
    assert not (INCLUDE_ROOT / "descriptor" / "atom_arrow.h").exists()
