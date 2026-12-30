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
from collections.abc import Set as AbstractSet
from functools import cache
from importlib.metadata import entry_points
from pathlib import Path
from typing import NamedTuple, NoReturn

import pytest
from _openeye_headers import openeye_include_dir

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
# The committed inventory of each ported library's public API, which says
# what kind of declaration each map row's old name was.
SOURCE_INVENTORIES = {
    FINGERPRINT_MAP: REPO_ROOT / "docs" / "migration" / "oefp-inventory.tsv",
    MMPA_MAP: REPO_ROOT / "docs" / "migration" / "oemmpa-inventory.tsv",
}
# The fingerprint map writes oefp's detail names in OEFP and its kallisto names
# outside it, as tests/migration/test_oefp_inventory.py's normalize does.
SOURCE_FOLDS = {"OEFP::kallisto::": "kallisto::", "OEFP::detail::": "OEFP::"}
# A renamed or internal name keeps its kind, where these kinds count as one: a
# class may become a struct, and oemmpa's inventory calls a static constant
# member a constant where vallis's calls it a field.
KIND_CATEGORIES = {"struct": "class", "union": "class", "constant": "field"}
# A replaced name keeps only its role: oefp's free FromArrow functions became
# static methods.
KIND_ROLES = {
    "function": "callable",
    "method": "callable",
    "operator": "callable",
    "class": "type",
    "enum": "type",
    "alias": "type",
    "nested_type": "type",
}
TYPE_KINDS = frozenset({"class", "struct", "union", "enum", "alias", "nested_type"})

by_map = pytest.mark.parametrize("map_name", API_MAPS, ids=lambda name: name[11:-12])


@cache
def read_map(map_name: str) -> tuple[dict[str, str], ...]:
    """Read an API map.

    :param map_name: File name under ``docs/hyperpowers/specs``.
    :returns: One dict per row, with its line number in the file as ``line``.
    """
    with (SPECS / map_name).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        return tuple({**row, "line": str(reader.line_num)} for row in reader)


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


class Declaration(NamedTuple):
    """One declaration of a C++ name, from the inventory or a private header."""

    kind: str
    header: str
    # Return and parameter types as the header spells them, for a function,
    # method or operator (``api_inventory.py --signatures``); empty otherwise.
    signature: str = ""


Declared = Mapping[str, frozenset[Declaration]]


class DestinationError(Exception):
    """Raised when a map destination names no declaration."""


@cache
def inventory(include_root: Path, namespace: str, methods: bool = False) -> Declared:
    """Run ``api_inventory.py cpp --signatures`` and return the declarations.

    :param include_root: Header directory to inventory.
    :param namespace: Namespace the names are written relative to.
    :param methods: Also list public methods and data members as ``Class::name``.
    :returns: Each declared name with its declarations, one per overload.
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
            "--signatures",
            "-I",
            str(openeye),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    rows = csv.DictReader(result.stdout.splitlines(), delimiter="\t", quoting=csv.QUOTE_NONE)
    found: dict[str, set[Declaration]] = {}
    for row in rows:
        declaration = Declaration(row["kind"], row["header"], row["signature"])
        found.setdefault(row["name"], set()).add(declaration)
    return {name: frozenset(declarations) for name, declarations in found.items()}


def cpp_inventory() -> Declared:
    """Return the inventory of vallis.chem's public headers, with members.

    :returns: The declarations, from :func:`inventory`.
    """
    return inventory(INCLUDE_ROOT, "vallis::chem", methods=True)


@cache
def source_kinds(map_name: str) -> Mapping[str, frozenset[str]]:
    """Read what kind of declaration each old C++ name of a map was.

    :param map_name: A key of :data:`SOURCE_INVENTORIES`.
    :returns: Each old name, as the map writes it, with its kinds.
    """
    kinds: dict[str, set[str]] = {}
    with SOURCE_INVENTORIES[map_name].open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
            if row["language"] != "C++":
                continue
            name = row["name"]
            for prefix, folded in SOURCE_FOLDS.items():
                name = name.replace(prefix, folded)
            kinds.setdefault(name, set()).add(row["kind"])
    return {name: frozenset(found) for name, found in kinds.items()}


def kind_class(kind: str, disposition: str) -> str:
    """Reduce a declaration kind to what a map row of a disposition must keep.

    :param kind: An inventory kind, such as ``field`` or ``method``.
    :param disposition: The row's disposition.
    :returns: Its category, or for a ``replaced`` row its role.
    """
    category = KIND_CATEGORIES.get(kind, kind)
    return KIND_ROLES.get(category, category) if disposition == "replaced" else category


def type_names(declared: Declared) -> frozenset[str]:
    """List the names the inventory declares as types.

    :param declared: The inventory.
    :returns: Class, struct, union, enum, alias and nested type names.
    """
    return frozenset(
        name for name, found in declared.items() if any(d.kind in TYPE_KINDS for d in found)
    )


_IDENTIFIER = re.compile(r"(?<![\w:])(?:::)?[A-Za-z_]\w*(?:::[A-Za-z_]\w*)*")


def normalize_type(spelled: str, scope: str, types: AbstractSet[str]) -> str:
    """Write a type the way every check compares types.

    The inventory spells a type as its header does, relative to where it is
    used (``const FragmentationUpdate &`` in ``mmpa::Analyzer``), and the map
    spells it relative to ``vallis::chem`` (``mmpa::FragmentationUpdate``).
    Both become the name C++ lookup from the scope finds, written relative to
    ``vallis::chem``, without ``const``, ``volatile`` or references, and with
    no space around punctuation.

    :param spelled: A type as written.
    :param scope: The scope it is written in, relative to ``vallis::chem``.
    :param types: The type names the inventory declares.
    :returns: The normalized type; a name the inventory does not declare,
        such as ``std::string``, stays as written.
    """
    enclosing = scope.split("::") if scope else []

    def qualify(match: re.Match[str]) -> str:
        name = match[0].removeprefix("::").removeprefix("vallis::chem::")
        for end in range(len(enclosing), -1, -1):
            candidate = "::".join([*enclosing[:end], name])
            if candidate in types:
                return candidate
        return name

    text = re.sub(r"\b(?:const|volatile)\b|&", " ", spelled)
    text = _IDENTIFIER.sub(qualify, text)
    return " ".join(re.sub(r"\s*([<>,*()\[\]])\s*", r"\1", text).split())


def split_arguments(text: str) -> list[str]:
    """Split a parameter or argument list at its top-level commas.

    :param text: For example ``path, std::pair<int, int>``.
    :returns: ``["path", "std::pair<int, int>"]``; empty for an empty list.
    """
    parts, depth, start = [], 0, 0
    for index, char in enumerate(text):
        depth += {"(": 1, "<": 1, "[": 1, "{": 1, ")": -1, ">": -1, "]": -1, "}": -1}.get(char, 0)
        if char == "," and depth == 0:
            parts.append(text[start:index])
            start = index + 1
    parts.append(text[start:])
    return [part.strip() for part in parts if part.strip()]


def signature_parts(signature: str) -> tuple[str, list[str], int]:
    """Read an inventory signature such as ``void (const std::string &, int =)``.

    :param signature: A :attr:`Declaration.signature`.
    :returns: The return type, the parameter types, and how many trailing
        parameters have default arguments.
    """
    depth, index = 0, len(signature) - 1
    # The parameter list is the last parenthesized group.
    for index in range(len(signature) - 1, -1, -1):
        depth += {")": 1, "(": -1}.get(signature[index], 0)
        if depth == 0:
            break
    params = split_arguments(signature[index + 1 : -1])
    optional = sum(param.endswith(" =") for param in params)
    return signature[:index].strip(), [param.removesuffix(" =") for param in params], optional


# A name, whose last part may be an operator such as operator() or operator<.
_CALLEE = re.compile(r"(?:[A-Za-z_]\w*::)*(?:operator\s*(?:\(\)|\[\]|[^\w\s(]+)|~?[A-Za-z_]\w*)")
# A value the map leaves open, such as path or batch.
_PLACEHOLDER = re.compile(r"[a-z_]\w*")
FUNDAMENTAL_TYPES = frozenset(
    {"bool", "char", "double", "float", "int", "long", "short", "signed", "unsigned", "void"}
)


def split_call(text: str) -> tuple[str, list[str] | None]:
    """Split a destination into its name and, for call syntax, its arguments.

    :param text: For example ``mmpa::Analyzer::ConfigureFragmentation(mmpa::FragmentationUpdate)``.
    :returns: The name and the arguments; ``None`` arguments for a bare name,
        such as ``mmpa::detail::PairHash::operator()``.
    :raises DestinationError: When the text is neither a name nor a call.
    """
    text = text.strip()
    match = _CALLEE.match(text)
    rest = text[match.end() :].strip() if match else text
    if match is None or (rest and not (rest.startswith("(") and rest.endswith(")"))):
        raise DestinationError(f"cannot read {text!r} as a name or a call")
    return match[0], (split_arguments(rest[1:-1]) if rest else None)


def argument_types(
    argument: str, declared: Declared, types: AbstractSet[str]
) -> frozenset[str] | None:
    """Find the types a destination's argument may have.

    :param argument: A type (``mmpa::FragmentationUpdate``), a placeholder
        value (``path``), a call (``io::read_table(path)``) or a method call on
        a placeholder (``batch.ToArrow()``).
    :param declared: The inventory.
    :param types: :func:`type_names` of the inventory.
    :returns: The normalized type; for a call, its accepting overloads'
        return types; ``None`` for a placeholder, which may have any type.
    :raises DestinationError: When a call in the argument has no overload
        that takes its arguments.
    """
    target, dot, member = argument.partition(".")
    if dot and _PLACEHOLDER.fullmatch(target):
        name, args = split_call(member)
        return frozenset(
            returns for *_, returns in accepted_overloads(name, args or [], declared, types)
        )
    if _PLACEHOLDER.fullmatch(argument) and argument not in FUNDAMENTAL_TYPES:
        return None
    if argument.endswith(")"):
        name, args = split_call(argument)
        return frozenset(
            returns for *_, returns in accepted_overloads(name, args or [], declared, types)
        )
    return frozenset({normalize_type(argument, "", types)})


def accepted_overloads(
    callee: str, args: list[str], declared: Declared, types: AbstractSet[str]
) -> list[tuple[str, Declaration, str]]:
    """Find the overloads of a call that take its arguments.

    :param callee: A name relative to ``vallis::chem``, or the bare name of a
        method called on a placeholder, which may be any class's method.
    :param args: The call's arguments, as :func:`argument_types` reads them.
    :param declared: The inventory.
    :param types: :func:`type_names` of the inventory.
    :returns: Each accepting overload's name, declaration and normalized
        return type.
    :raises DestinationError: When no overload takes the arguments; the
        message names the overloads there are.
    """
    wanted = [argument_types(arg, declared, types) for arg in args]
    if "::" in callee:
        named = [(callee, d) for d in declared.get(callee, ())]
    else:
        named = [
            (n, d) for n, found in declared.items() if n.endswith(f"::{callee}") for d in found
        ]
    accepted, there = [], []
    for name, declaration in named:
        if not declaration.signature:
            continue
        returns, params, optional = signature_parts(declaration.signature)
        scope = name.rpartition("::")[0]
        params = [normalize_type(param, scope, types) for param in params]
        there.append(
            f"{name}({', '.join(params)})" + (f" with {optional} optional" if optional else "")
        )
        if not len(params) - optional <= len(args) <= len(params):
            continue
        if all(t is None or p in t for p, t in zip(params, wanted, strict=False)):
            accepted.append((name, declaration, normalize_type(returns, scope, types)))
    if not accepted:
        call = f"{callee}({', '.join(args)})"
        if not there:
            raise DestinationError(f"{call}: {callee} is not a declared function or method")
        raise DestinationError(f"no overload takes {call}; there are {'; '.join(sorted(there))}")
    return accepted


_OPERATOR = re.compile(r"^(?:(?P<scope>.*)::)?(?P<op>operator[^(]+)\((?P<args>.*)\)$")


def _operator_key(name: str, types: AbstractSet[str]) -> tuple[str, str, tuple[str, ...]] | None:
    """Reduce an operator signature to ``(namespace, operator, argument types)``.

    The inventory writes ``fingerprint::operator==(CountBatch, CountBatch)``
    with each type as spelled in its namespace, while the map writes
    ``operator==(fingerprint::CountBatch, fingerprint::CountBatch)``. Both
    reduce to the same key once :func:`normalize_type` qualifies the types,
    which keeps ``a::Batch`` and ``b::Batch`` distinct.

    :param name: An inventory name or a map ``new`` value.
    :param types: :func:`type_names` of the inventory.
    :returns: The key, or ``None`` when ``name`` is not an operator signature.
    """
    match = _OPERATOR.match(name)
    if match is None:
        return None
    args = split_arguments(match["args"])
    namespace = match["scope"]
    if namespace is None:
        # The map leaves the namespace out; the operator is found through its
        # first operand's namespace.
        namespace = normalize_type(args[0], "", types).rpartition("::")[0]
    return namespace, match["op"], tuple(normalize_type(arg, namespace, types) for arg in args)


def operator_declarations(
    key: tuple[str, str, tuple[str, ...]], declared: Declared, types: AbstractSet[str]
) -> frozenset[Declaration]:
    """Find the inventory's declarations of an operator signature.

    :param key: An :func:`_operator_key`.
    :param declared: The inventory.
    :param types: :func:`type_names` of the inventory.
    :returns: The declarations whose own key equals ``key``.
    """
    return frozenset(
        declaration
        for candidate, found in declared.items()
        if "operator" in candidate and _operator_key(candidate, types) == key
        for declaration in found
    )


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


def _declared_kinds(body: str, name: str, member: bool) -> frozenset[str]:
    """Return the kinds a block declares a name as, at its own level.

    The kinds are the inventory's: a member is a ``method``, ``field`` or
    ``nested_type``, a namespace name a ``function``, ``constant``, ``alias``
    or its type keyword.

    :param body: A block body.
    :param name: An unqualified name; an operator is written ``operator<``.
    :param member: Whether the block is a class body.
    :returns: The kinds; empty when the block does not declare the name.
    """
    level = _shallow(body)
    escaped = re.escape(name)
    if name.startswith("operator"):
        symbol = re.escape(name[len("operator") :].strip())
        if re.search(rf"\boperator\s*{symbol}\s*\(", level) is None:
            return frozenset()
        return frozenset({"method" if member else "operator"})
    kinds = set()
    # Type and alias declarations are taken out before declarators are
    # searched, so "struct Boundary {" is not also read as a variable.
    type_declaration = re.compile(rf"\b({_TYPE_KEYWORD})\s+{_MACROS}{escaped}\b")
    for match in type_declaration.finditer(level):
        kinds.add("nested_type" if member else match[1].split()[0])
    alias = re.compile(rf"\busing\s+{escaped}\s*=")
    if alias.search(level):
        kinds.add("nested_type" if member else "alias")
    level = alias.sub(" ", type_declaration.sub(" ", level))
    # A declarator: the name after its type, then a parameter list, an
    # initializer or the end of the declaration.
    for match in re.finditer(rf"[\w>*&]\s*\b{escaped}\s*([(={{;\[,])", level):
        if match[1] == "(":
            kinds.add("method" if member else "function")
        else:
            kinds.add("field" if member else "constant")
    return frozenset(kinds)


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


def private_declarations(
    name: str, types: AbstractSet[str] = frozenset()
) -> frozenset[Declaration]:
    """Find an internal name declared in a private header, by reading its text.

    :param name: A map destination relative to ``vallis::chem``, such as
        ``detail::for_each_index``, ``mmpa::detail::mcs::Boundary::label`` or
        ``operator<(mmpa::detail::mcs::StandInKey, mmpa::detail::mcs::StandInKey)``.
    :param types: :func:`type_names` of the inventory, for an operator's operands.
    :returns: Its declarations, with headers relative to the repository.
    """
    key = _operator_key(name, types)
    qualified = name if key is None else f"{key[0]}::{key[1]}"
    for namespace in sorted(PRIVATE_HEADERS, key=len, reverse=True):
        if qualified.startswith(namespace + "::"):
            break
    else:
        return frozenset()
    *owners, last = qualified[len(namespace) + 2 :].split("::")
    found = set()
    for path, code in _private_code(namespace).items():
        header = path.relative_to(REPO_ROOT).as_posix()
        if key is None:
            for body in _scope_bodies(code, namespace, owners):
                found |= {
                    Declaration(kind, header) for kind in _declared_kinds(body, last, bool(owners))
                }
        elif _declares_operator(code, namespace, key):
            found.add(Declaration("operator", header))
    return frozenset(found)


def _declares_operator(code: str, namespace: str, key: tuple[str, str, tuple[str, ...]]) -> bool:
    """Return whether code declares an operator, as a free function or a member.

    A member operator's left operand is its class, as in the inventory. The
    private headers' types are not in the inventory, so operands compare by
    unqualified name.

    :param code: Code without comments or literals.
    :param namespace: Namespace relative to ``vallis::chem``.
    :param key: An :func:`_operator_key`.
    :returns: ``True`` when a matching declaration is found.
    """
    _, operator, types = key
    wanted = [operand.rpartition("::")[2] for operand in types]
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


class Resolution(NamedTuple):
    """What a map row's C++ destination names."""

    name: str
    found: frozenset[Declaration]


def resolve_destination(
    row: dict[str, str], declared: Declared, types: AbstractSet[str]
) -> Resolution:
    """Find the declarations a C++ row's destination names.

    An operator signature matches by its qualified operand types, other call
    syntax must match an overload exactly, and a bare name matches by name.
    An ``internal`` name the inventory lacks is looked for in the private
    headers.

    :param row: A C++ map row.
    :param declared: The inventory.
    :param types: :func:`type_names` of the inventory.
    :returns: The destination's name and declarations.
    :raises DestinationError: When the destination names no declaration.
    """
    new = row["new"]
    key = _operator_key(new, types)
    if key is not None:
        name = f"{key[0]}::{key[1]}({', '.join(key[2])})"
        found = operator_declarations(key, declared, types)
    else:
        name, args = split_call(new)
        if args is None:
            found = declared.get(name, frozenset())
        else:
            found = frozenset(d for _, d, _ in accepted_overloads(name, args, declared, types))
    if not found and row["disposition"] == "internal":
        found = private_declarations(new, types)
    if not found:
        raise DestinationError(f"{name} is not declared")
    return Resolution(name, found)


def cpp_rows(map_name: str) -> list[dict[str, str]]:
    """Return a map's C++ rows whose destination must exist.

    :param map_name: File name under ``docs/hyperpowers/specs``.
    :returns: The ``renamed``, ``internal`` and ``replaced`` C++ rows.
    """
    return api_rows(map_name, language="C++", dispositions={"renamed", "internal", "replaced"})


def _where(row: dict[str, str]) -> str:
    return f"row {row['line']}: {row['old']} -> {row['new']}"


def cpp_destination_problems(
    map_name: str, rows: Iterable[dict[str, str]], declared: Declared
) -> list[str]:
    """Check that each C++ destination is declared, as the kind its row says.

    A ``renamed`` or ``internal`` name keeps the kind of the old declaration
    (:data:`KIND_CATEGORIES`); a ``replaced`` one keeps its role
    (:data:`KIND_ROLES`).

    :param map_name: The map the rows are from, for its source inventory.
    :param rows: C++ map rows.
    :param declared: The inventory.
    :returns: One message per wrong row; empty when every row is right.
    """
    types = type_names(declared)
    sources = source_kinds(map_name)
    problems = []
    for row in rows:
        try:
            resolution = resolve_destination(row, declared, types)
        except DestinationError as err:
            problems.append(f"{_where(row)}: {err}")
            continue
        expected = sources.get(row["old"])
        if not expected:
            problems.append(
                f"{_where(row)}: {SOURCE_INVENTORIES[map_name].name} lacks the old name"
            )
            continue
        disposition = row["disposition"]
        found = {declaration.kind for declaration in resolution.found}
        wanted = {kind_class(kind, disposition) for kind in expected}
        if not wanted & {kind_class(kind, disposition) for kind in found}:
            problems.append(
                f"{_where(row)}: expected a {' or '.join(sorted(expected))}, "
                f"found a {' or '.join(sorted(found))}"
            )
    return problems


def is_store_row(row: dict[str, str]) -> bool:
    """Return whether a C++ row's destination belongs in the store header.

    :param row: A C++ map row.
    :returns: ``True`` for a name from oemmpa's ``DuckDBStore.h`` and for any
        ``mmpa::DuckDBStore`` destination.
    """
    in_scope = re.match(rf"{re.escape(STORE_SCOPE)}(?:::|\(|$)", row["new"]) is not None
    return row["source_header"] == STORE_SOURCE_HEADER or in_scope


def store_problems(rows: Iterable[dict[str, str]], declared: Declared) -> list[str]:
    """Check that each store row's destination is declared in the store header.

    :param rows: C++ map rows for which :func:`is_store_row` holds.
    :param declared: The inventory.
    :returns: One message per wrong row; empty when every row is right.
    """
    types = type_names(declared)
    problems = []
    for row in rows:
        try:
            resolution = resolve_destination(row, declared, types)
        except DestinationError as err:
            problems.append(f"{_where(row)}: {err}")
            continue
        headers = sorted({declaration.header for declaration in resolution.found})
        if STORE_HEADER not in headers:
            problems.append(
                f"{_where(row)}: expected in {STORE_HEADER}, declared in {', '.join(headers)}"
            )
    return problems


@by_map
def test_python_destinations_exist(map_name: str):
    rows = api_rows(map_name, language="Python", dispositions={"renamed", "replaced", "internal"})
    destinations = [row["new"] for row in rows if not row["new"].endswith(CONSOLE_SCRIPT)]
    assert destinations
    assert [name for name in destinations if not python_destination_exists(name)] == []


@by_map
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


@pytest.mark.slow
@by_map
def test_cpp_destinations_exist(map_name: str):
    rows = cpp_rows(map_name)
    assert rows
    assert cpp_destination_problems(map_name, rows, cpp_inventory()) == []


@by_map
def test_store_destinations_are_in_the_store_header(map_name: str):
    rows = [row for row in cpp_rows(map_name) if is_store_row(row)]
    if map_name == MMPA_MAP:
        assert {row["disposition"] for row in rows} == {"renamed", "internal", "replaced"}
    assert store_problems(rows, cpp_inventory()) == []


def test_source_kinds_write_old_names_as_the_map_does():
    kinds = source_kinds(FINGERPRINT_MAP)
    old_names = {row["old"] for row in cpp_rows(FINGERPRINT_MAP)}
    assert kinds["kallisto::BOHR_RADIUS_ANGSTROM"] == {"constant"}
    assert "OEFP::BOHR_RADIUS_ANGSTROM" not in kinds
    assert kinds["OEFP::AtomStereoLabel"]
    assert [name for name in sorted(old_names) if name not in kinds] == []


def with_destination(map_name: str, old: str, new: str) -> list[dict[str, str]]:
    """Return a map's checked C++ rows with one row's destination changed.

    :param map_name: File name under ``docs/hyperpowers/specs``.
    :param old: The row's old name.
    :param new: Its wrong destination.
    :returns: The rows.
    """
    rows = cpp_rows(map_name)
    assert [row["old"] for row in rows].count(old) == 1
    return [{**row, "new": new} if row["old"] == old else row for row in rows]


# Each a wrong destination that names something declared, with the text the
# check's message must give. The checks must reject each one, or a map that
# certifies the wrong API passes.
WRONG_DESTINATIONS = {
    "field-to-method": (
        MMPA_MAP,
        "OEMMPA::SeriesNetworkRequest::top",
        "mmpa::Analyzer::Clear",
        "expected a field, found a method",
    ),
    "method-to-field": (
        MMPA_MAP,
        "OEMMPA::Analyzer::Clear",
        "mmpa::SeriesNetworkRequest::top",
        "expected a method, found a field",
    ),
    "private-field-to-method": (
        MMPA_MAP,
        "OEMMPA::mcs::Boundary::label",
        "mmpa::detail::mcs::VariableRegion::hydrogen",
        "expected a field, found a method",
    ),
    "wrong-parameter-type": (
        MMPA_MAP,
        "OEMMPA::Analyzer::ConfigureFragmentation",
        "mmpa::Analyzer::ConfigureFragmentation(mmpa::QueryOptions)",
        "there are mmpa::Analyzer::ConfigureFragmentation(mmpa::FragmentationUpdate)",
    ),
    "extra-argument": (
        MMPA_MAP,
        "OEMMPA::Analyzer::ConfigureFragmentation",
        "mmpa::Analyzer::ConfigureFragmentation(mmpa::FragmentationUpdate, int)",
        "no overload takes",
    ),
    "missing-argument": (
        FINGERPRINT_MAP,
        "OEFP::WriteDescriptorIpc",
        "io::write_table(path)",
        "no overload takes io::write_table(path)",
    ),
    # write_table returns void, which FromArrow does not take.
    "wrong-nested-return-type": (
        FINGERPRINT_MAP,
        "OEFP::ReadDescriptorIpc",
        "descriptor::Batch::FromArrow(io::write_table(path, batch.ToArrow()))",
        "no overload takes descriptor::Batch::FromArrow(",
    ),
    # Each namespace has an operator== of its own Spec, but none takes both.
    "mixed-operator-operands": (
        FINGERPRINT_MAP,
        "OEFP::operator==(DescriptorSpec, DescriptorSpec)",
        "operator==(descriptor::Spec, fingerprint::Spec)",
        "is not declared",
    ),
}


@pytest.mark.parametrize(
    ("map_name", "old", "new", "message"), WRONG_DESTINATIONS.values(), ids=WRONG_DESTINATIONS
)
def test_cpp_destination_check_rejects_a_wrong_destination(
    map_name: str, old: str, new: str, message: str
):
    rows = with_destination(map_name, old, new)
    problems = cpp_destination_problems(map_name, rows, cpp_inventory())
    assert len(problems) == 1, problems
    assert problems[0].startswith("row ")
    assert f"{old} -> {new}: " in problems[0]
    assert message in problems[0]


def test_cpp_destination_check_rejects_a_declaration_of_another_kind():
    # Here the code changes, not the map: the map's field becomes a method
    # and its method a field.
    declared = dict(cpp_inventory())
    for name, kind, signature in (
        ("mmpa::SeriesNetworkRequest::top", "method", "int ()"),
        ("mmpa::Analyzer::Clear", "field", ""),
    ):
        declared[name] = frozenset(
            d._replace(kind=kind, signature=signature) for d in declared[name]
        )
    problems = cpp_destination_problems(MMPA_MAP, cpp_rows(MMPA_MAP), declared)
    assert [problem.partition(": ")[2] for problem in problems] == [
        "OEMMPA::Analyzer::Clear -> mmpa::Analyzer::Clear: expected a method, found a field",
        "OEMMPA::SeriesNetworkRequest::top -> mmpa::SeriesNetworkRequest::top: "
        "expected a field, found a method",
    ]


def test_store_check_rejects_an_internal_store_name_in_another_header():
    declared = dict(cpp_inventory())
    moved = "mmpa::detail::PairHash"
    declared[moved] = frozenset(
        d._replace(header="vallis/chem/mmpa/analyzer.h") for d in declared[moved]
    )
    rows = [row for row in cpp_rows(MMPA_MAP) if is_store_row(row)]
    assert store_problems(rows, declared) == [
        f"row {next(r['line'] for r in rows if r['new'] == moved)}: "
        f"OEMMPA::PairHash -> {moved}: expected in {STORE_HEADER}, "
        "declared in vallis/chem/mmpa/analyzer.h"
    ]


def test_private_headers_resolve_members_operators_and_free_names():
    # The text check must find what is there, as the kind it is, and nothing
    # that is not, or the internal rows it resolves prove nothing.
    def kinds(name: str) -> set[str]:
        return {declaration.kind for declaration in private_declarations(name)}

    assert kinds("mmpa::detail::mcs::Boundary") == {"struct"}
    assert kinds("mmpa::detail::mcs::Boundary::label") == {"field"}
    assert kinds("mmpa::detail::mcs::VariableRegion::hydrogen") == {"method"}
    assert kinds("mmpa::detail::mcs::VariableRegion::Kind") == {"nested_type"}
    assert kinds("mmpa::detail::mcs::CandidateKey") == {"alias"}
    assert kinds("mmpa::detail::mcs::StandInKey::operator<") == {"method"}
    assert kinds("operator<(mmpa::detail::mcs::StandInKey, mmpa::detail::mcs::StandInKey)") == {
        "operator"
    }
    assert kinds("detail::for_each_index") == {"function"}
    assert not private_declarations("mmpa::detail::mcs::Boundary::no_such_field")
    assert not private_declarations("mmpa::detail::mcs::McsMatch::label")
    assert not private_declarations("mmpa::detail::mcs::StandInKey::operator==")
    assert not private_declarations(
        "operator<(mmpa::detail::mcs::Boundary, mmpa::detail::mcs::Boundary)"
    )
    assert not private_declarations("detail::mcs::for_each_index")


def test_arrow_headers_are_gone():
    assert not list(INCLUDE_ROOT.rglob("*arrow.h"))


def test_operator_key_keeps_argument_namespaces():
    types = frozenset({"a::Batch", "b::Batch", "fingerprint::CountBatch"})
    # Same operator namespace, argument types from different namespaces.
    assert _operator_key("ns::operator==(a::Batch, a::Batch)", types) != _operator_key(
        "ns::operator==(b::Batch, b::Batch)", types
    )
    assert _operator_key("fingerprint::operator==(CountBatch, CountBatch)", types) == _operator_key(
        "operator==(fingerprint::CountBatch, fingerprint::CountBatch)", types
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
