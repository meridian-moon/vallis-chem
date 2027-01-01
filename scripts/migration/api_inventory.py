"""Inventory a library's public API without reading its source text by pattern.

The API map of the fingerprint integration was written with regular
expressions. This script is the independent cross-check: it asks Clang what a
set of headers declares, so a symbol the expressions missed still shows up.

``cpp``
    Declarations come from the Clang JSON AST of each header (one
    ``clang++ -fsyntax-only`` run per header). Macros are absent from the AST,
    so they come from a second pass, ``clang++ -E -dD``, whose line markers say
    which file defined each macro. The AST dump is restricted with
    ``-ast-dump-filter`` to the top-level namespace, because the unfiltered
    dump of a header that pulls in the standard library and OpenEye runs to
    hundreds of megabytes.

``python``
    The names in the literal ``__all__`` of an ``__init__.py``, read with
    :func:`ast.literal_eval`; nothing is imported. Their fourth column is the
    ``--package`` label (``oefp`` by default).

``signatures``
    The parameters of every function and class constructor in a module's
    ``__all__``, as JSON. Unlike the other two commands this imports the module,
    so it runs under an interpreter that has it installed.

Rows are printed as TSV with the columns ``language kind name header``.
``cpp --signatures`` adds a fifth column, ``signature``, and one row per
overload: a function, method or operator's return and parameter types as the
header spells them, ``double (const Shape &, int =)``, where a parameter with
a default argument ends in `` =``. The column is empty for every other kind.
Standard library only, so it runs under any Python >= 3.11.
"""

from __future__ import annotations

import argparse
import ast
import importlib
import inspect
import json
import re
import subprocess
import sys
from collections.abc import Iterator
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

COLUMNS = ("language", "kind", "name", "header")
SIGNATURE_COLUMN = "signature"
HEADER_SUFFIXES = {".h", ".hh", ".hpp", ".hxx"}
COMPARISON_OPERATORS = {"==", "!=", "<", ">", "<=", ">=", "<=>"}

# Four columns, or five with ``--signatures``.
Row = tuple[str, ...]


class InventoryError(RuntimeError):
    """Raised when Clang cannot process a header."""


def find_headers(include_root: Path) -> list[Path]:
    """List the headers under an include root.

    :param include_root: Directory searched recursively.
    :returns: Header paths, sorted.
    """
    return sorted(p for p in include_root.rglob("*") if p.suffix in HEADER_SUFFIXES)


def include_base(include_root: Path) -> Path:
    """Find the directory that header names are written relative to.

    The nearest ancestor called ``include`` (so ``include/oefp/x.h`` is named
    ``oefp/x.h``), or the root's parent when there is none.

    :param include_root: The include root given on the command line.
    :returns: The base directory.
    """
    for ancestor in include_root.parents:
        if ancestor.name == "include":
            return ancestor
    return include_root.parent


def clang_command(extra: list[str], header: Path, include_dirs: list[Path]) -> list[str]:
    """Build a ``clang++`` command line for one header.

    :param extra: Mode flags placed after the language standard.
    :param header: Header to process.
    :param include_dirs: Directories for ``-I``.
    :returns: The argument vector.
    """
    cmd = ["clang++", "-std=c++20", *extra, "-x", "c++-header"]
    for directory in include_dirs:
        cmd.append(f"-I{directory}")
    cmd.append(str(header))
    return cmd


def run_clang(cmd: list[str]) -> str:
    """Run Clang and return its standard output.

    :param cmd: The argument vector.
    :returns: Standard output.
    :raises InventoryError: When Clang exits non-zero.
    """
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise InventoryError(f"{' '.join(cmd)}\n{proc.stderr.strip()}")
    return proc.stdout


def iter_json_documents(text: str) -> Iterator[Any]:
    """Yield each top-level JSON value of a concatenated stream.

    :param text: Text holding zero or more JSON documents back to back.
    :returns: An iterator of decoded documents.
    """
    decoder = json.JSONDecoder()
    pos = 0
    while True:
        while pos < len(text) and text[pos].isspace():
            pos += 1
        if pos >= len(text):
            return
        value, pos = decoder.raw_decode(text, pos)
        yield value


class FileTracker:
    """Follow Clang's delta-coded ``file`` fields through a JSON AST dump.

    Clang writes the ``file`` of a source location only when it differs from
    the previous location it wrote, so the file of a declaration is known only
    by visiting every node in dump order (``loc``, then ``range.begin``, then
    ``range.end``, then the children).
    """

    def __init__(self) -> None:
        self.current = ""

    def _location(self, loc: dict[str, Any]) -> None:
        if "spellingLoc" in loc:
            self._location(loc["spellingLoc"])
            self._location(loc["expansionLoc"])
        elif "file" in loc:
            self.current = loc["file"]

    def visit(self, node: dict[str, Any]) -> None:
        """Annotate a node and its subtree with ``_file``.

        :param node: A JSON AST node.
        """
        stack = [node]
        while stack:
            current = stack.pop()
            if "loc" in current:
                self._location(current["loc"])
            span = current.get("range")
            if span:
                self._location(span["begin"])
                self._location(span["end"])
            current["_file"] = self.current
            stack.extend(reversed(current.get("inner", ())))


def split_namespace(namespace: str) -> list[str]:
    """Split a ``::``-separated namespace.

    :param namespace: For example ``vallis::chem``; may be empty.
    :returns: The components.
    """
    return [part for part in namespace.split("::") if part]


def type_label(qual_type: str, namespace_prefixes: list[str]) -> str:
    """Reduce a parameter type to its bare class name.

    :param qual_type: Clang's ``qualType``, e.g. ``const OEFP::Foo &``.
    :param namespace_prefixes: Namespace prefixes to drop (longest first).
    :returns: ``Foo``.
    """
    label = re.sub(r"\b(const|volatile)\b", "", qual_type).replace("&", "").strip()
    for prefix in namespace_prefixes:
        if label.startswith(prefix + "::"):
            label = label[len(prefix) + 2 :]
    return label


def signature_of(node: dict[str, Any]) -> str:
    """Write a function's return and parameter types as the header spells them.

    :param node: A ``FunctionDecl`` or one of :data:`METHOD_KINDS`.
    :returns: For example ``double (const Shape &, int =)``; a parameter with
        a default argument ends in `` =``.
    """
    # Clang's function type is "<return> (<parameters>) <qualifiers>", or
    # "auto (<parameters>) -> <return>"; the parameter list is the first
    # parenthesis outside template arguments.
    function_type = node["type"]["qualType"]
    depth, opening = 0, len(function_type)
    for index, char in enumerate(function_type):
        depth += {"<": 1, ">": -1}.get(char, 0)
        if char == "(" and depth == 0:
            opening = index
            break
    returns = function_type[:opening].strip()
    if "->" in function_type:
        returns = function_type.rpartition("->")[2].strip()
    params = [
        p["type"]["qualType"] + (" =" if "init" in p else "")
        for p in node.get("inner", ())
        if p["kind"] == "ParmVarDecl"
    ]
    return f"{returns} ({', '.join(params)})"


# Clang gives constructors, destructors and conversion functions their own
# declaration kinds rather than ``CXXMethodDecl``.
METHOD_KINDS = ("CXXMethodDecl", "CXXConstructorDecl", "CXXDestructorDecl", "CXXConversionDecl")


class Collector:
    """Turn the filtered AST of one header into inventory rows."""

    def __init__(
        self, root: Path, base: Path, namespace: list[str], methods: bool, signatures: bool = False
    ) -> None:
        self.root = root
        self.base = base
        self.namespace = namespace
        self.methods = methods
        self.signatures = signatures
        self.rows: list[Row] = []

    def _header_of(self, node: dict[str, Any]) -> str | None:
        """Return the header name for a node, or ``None`` when outside the root."""
        path = Path(node["_file"]).resolve()
        if not path.is_relative_to(self.root):
            return None
        return path.relative_to(self.base).as_posix()

    def _add(self, kind: str, name: str, node: dict[str, Any], callable_: bool = False) -> None:
        header = self._header_of(node)
        if header is None:
            return
        if self.signatures:
            self.rows.append(("C++", kind, name, header, signature_of(node) if callable_ else ""))
        else:
            self.rows.append(("C++", kind, name, header))

    def collect(self, documents: Iterator[Any]) -> None:
        """Walk the dumped documents, which are namespace declarations.

        :param documents: Top-level JSON nodes from the filtered dump.
        """
        tracker = FileTracker()
        nodes = list(documents)
        for node in nodes:
            tracker.visit(node)
        for node in nodes:
            self._namespace_or_decl(node, [])

    def _namespace_or_decl(self, node: dict[str, Any], scope: list[str]) -> None:
        if node["kind"] == "NamespaceDecl":
            name = node.get("name")
            depth = len(scope)
            if not name:
                return
            if depth < len(self.namespace) and name != self.namespace[depth]:
                return
            for child in node.get("inner", ()):
                self._namespace_or_decl(child, [*scope, name])
        elif scope:
            self._declaration(node, scope)

    def _relative(self, scope: list[str], name: str) -> str:
        """Join a scope and a name, relative to the inventory namespace."""
        parts = scope[len(self.namespace) :]
        return "::".join([*parts, name])

    def _in_namespace(self, scope: list[str]) -> bool:
        return scope[: len(self.namespace)] == self.namespace and len(scope) >= len(self.namespace)

    def _prefixes(self, scope: list[str]) -> list[str]:
        return ["::".join(scope[:i]) for i in range(len(scope), 0, -1)]

    def _declaration(self, node: dict[str, Any], scope: list[str]) -> None:
        if not self._in_namespace(scope) or node.get("isImplicit"):
            return
        kind = node["kind"]
        name = node.get("name")
        if kind in ("ClassTemplateDecl", "TypeAliasTemplateDecl", "FunctionTemplateDecl"):
            for inner in node.get("inner", ()):
                if inner["kind"] in ("CXXRecordDecl", "TypeAliasDecl", "FunctionDecl"):
                    inner.setdefault("_file", node["_file"])
                    self._declaration(inner, scope)
            return
        if kind == "CXXRecordDecl" and name and node.get("completeDefinition"):
            label = "class" if node.get("tagUsed") == "class" else node.get("tagUsed", "struct")
            self._add(label, self._relative(scope, name), node)
            self._members(node, [*scope, name])
        elif kind == "EnumDecl" and name:
            self._add("enum", self._relative(scope, name), node)
        elif kind in ("TypeAliasDecl", "TypedefDecl") and name:
            self._add("alias", self._relative(scope, name), node)
        elif kind == "FunctionDecl" and name:
            self._function(node, scope)
        elif kind == "VarDecl" and name and self._is_constant(node):
            self._add("constant", self._relative(scope, name), node)

    @staticmethod
    def _is_constant(node: dict[str, Any]) -> bool:
        qual = node.get("type", {}).get("qualType", "")
        return bool(
            node.get("constexpr")
            or node.get("storageClass") == "extern"
            or qual.startswith("const ")
        )

    def _function(self, node: dict[str, Any], scope: list[str]) -> None:
        name = node["name"]
        if name.startswith("operator") and name[len("operator") :] in COMPARISON_OPERATORS:
            self._comparison(node, scope, name)
        else:
            self._add("function", self._relative(scope, name), node, callable_=True)

    def _comparison(
        self, node: dict[str, Any], scope: list[str], name: str, owner: str | None = None
    ) -> None:
        """Add ``operator==(T, T)``; a member operator's left operand is its class."""
        prefixes = self._prefixes(scope)
        params = [
            type_label(p["type"]["qualType"], prefixes)
            for p in node.get("inner", ())
            if p["kind"] == "ParmVarDecl"
        ]
        if owner is not None:
            params.insert(0, owner)
        name = self._relative(scope, f"{name}({', '.join(params)})")
        self._add("operator", name, node, callable_=True)

    def _members(self, record: dict[str, Any], scope: list[str]) -> None:
        """Walk a class body, tracking the access specifier."""
        access = "private" if record.get("tagUsed") == "class" else "public"
        owner = scope[-1]
        parent = scope[:-1]
        for member in record.get("inner", ()):
            kind = member["kind"]
            if kind == "AccessSpecDecl":
                access = member["access"]
                continue
            if kind == "FriendDecl":
                # A friend is not a member, so its access section is irrelevant.
                member.setdefault("_file", record["_file"])
                self._friend(member, parent)
                continue
            if access != "public" or member.get("isImplicit"):
                continue
            member.setdefault("_file", record["_file"])
            if kind in ("CXXRecordDecl", "EnumDecl", "TypeAliasDecl", "TypedefDecl"):
                self._nested(member, scope)
            elif kind == "ClassTemplateDecl":
                for inner in member.get("inner", ()):
                    if inner["kind"] == "CXXRecordDecl" and inner.get("name"):
                        inner.setdefault("_file", member["_file"])
                        self._nested(inner, scope)
            elif kind in METHOD_KINDS or kind == "FunctionTemplateDecl":
                self._method(member, scope, owner, parent)
            elif kind in ("FieldDecl", "VarDecl") and self.methods and member.get("name"):
                # Clang writes a static data member as a VarDecl, a
                # non-static one as a FieldDecl; both are members to the API.
                label = self._data_member_kind(member)
                self._add(label, self._relative(scope[:-1], f"{owner}::{member['name']}"), member)

    def _data_member_kind(self, member: dict[str, Any]) -> str:
        """Return the inventory kind of a public data member.

        :param member: A ``FieldDecl`` or ``VarDecl`` node.
        :returns: ``field``.
        """
        return "field"

    def _friend(self, friend: dict[str, Any], namespace_scope: list[str]) -> None:
        """Add a friend comparison operator, which belongs to the enclosing namespace."""
        for node in friend.get("inner", ()):
            if node["kind"] == "FunctionTemplateDecl":
                node = next((i for i in node.get("inner", ()) if i["kind"] == "FunctionDecl"), node)
            name = node.get("name", "")
            if node["kind"] == "FunctionDecl" and name.startswith("operator"):
                if name[len("operator") :] in COMPARISON_OPERATORS:
                    node.setdefault("_file", friend["_file"])
                    self._comparison(node, namespace_scope, name)

    def _nested(self, node: dict[str, Any], scope: list[str]) -> None:
        name = node.get("name")
        if not name or node.get("isImplicit"):
            return
        if node["kind"] == "CXXRecordDecl":
            if not node.get("completeDefinition"):
                return
            self._add("nested_type", self._relative(scope, name), node)
            self._members(node, [*scope, name])
        else:
            self._add("nested_type", self._relative(scope, name), node)

    def _method(
        self, member: dict[str, Any], scope: list[str], owner: str, parent: list[str]
    ) -> None:
        if member["kind"] == "FunctionTemplateDecl":
            inner = [i for i in member.get("inner", ()) if i["kind"] in METHOD_KINDS]
            if not inner:
                return
            node = inner[0]
            node.setdefault("_file", member["_file"])
        else:
            node = member
        name = node.get("name")
        if not name or node.get("explicitlyDeleted"):
            return
        if name.startswith("operator") and name[len("operator") :] in COMPARISON_OPERATORS:
            self._comparison(node, parent, name, owner=owner)
        if self.methods:
            self._add(
                "method", self._relative(scope[:-1], f"{owner}::{name}"), node, callable_=True
            )


def cpp_rows(
    include_root: Path,
    namespace: str,
    methods: bool,
    include_dirs: list[Path],
    ast_filter: str | None = None,
    signatures: bool = False,
) -> list[Row]:
    """Inventory every header under an include root.

    :param include_root: Directory searched recursively for headers.
    :param namespace: Namespace names are written relative to; may be empty.
    :param methods: Also emit one ``method`` row per public method and one
        ``field`` row per public data member, static or not.
    :param include_dirs: Extra ``-I`` directories (for example OpenEye's).
    :param ast_filter: Substring Clang's AST dump is restricted to; defaults to
        the namespace's first component, or (when the namespace is empty) the
        include-root's name as written and upper-cased.
    :param signatures: Add the ``signature`` column, which also gives each
        overload its own row.
    :returns: Sorted, de-duplicated rows.
    :raises InventoryError: When Clang fails on a header.
    """
    root = include_root.resolve()
    base = include_base(root)
    ns_parts = split_namespace(namespace)
    if ast_filter is not None:
        filters = [ast_filter]
    elif ns_parts:
        filters = [ns_parts[0]]
    else:
        # Without a namespace the top-level one is unknown; libraries name it
        # after the include directory, in either case.
        filters = sorted({root.name, root.name.upper()})
    # The root itself is not on the path: a header named like a system or
    # vendor header (oefp/openeye.h) would shadow it for <openeye.h>.
    dirs = [base, *include_dirs]
    headers = find_headers(root)

    def one(header: Path) -> list[Row]:
        rows = macro_rows(header, root, base, dirs)
        if signatures:
            rows = [(*row, "") for row in rows]
        for name in filters:
            ast_cmd = clang_command(
                [
                    "-Xclang",
                    "-ast-dump=json",
                    "-Xclang",
                    f"-ast-dump-filter={name}",
                    "-fsyntax-only",
                ],
                header,
                dirs,
            )
            collector = Collector(root, base, ns_parts, methods, signatures)
            collector.collect(iter_json_documents(run_clang(ast_cmd)))
            rows.extend(collector.rows)
        return rows

    with ThreadPoolExecutor() as pool:
        results = list(pool.map(one, headers))
    return sorted({row for rows in results for row in rows})


DEFINE = re.compile(r"#define\s+([A-Za-z_]\w*)")
LINE_MARKER = re.compile(r'# \d+ "(.*)"')
# Only a bare guard directive counts; a compound condition such as
# ``#if !defined(X) || X < 2`` tests more than inclusion and X stays public.
IFNDEF = re.compile(
    r"\s*#\s*(?:ifndef\s+|if\s+!\s*defined\s*(?:\(\s*|\s+))([A-Za-z_]\w*)"
    r"(?:\s*\))?\s*(?://.*|/\*.*?\*/\s*)?$"
)


def include_guard(path: Path) -> str | None:
    """Return the macro a header tests in its leading ``#ifndef`` or ``#if !defined(...)``.

    :param path: The header.
    :returns: The guard macro, or ``None`` when the header has no ``#ifndef``
        before its first ``#define``.
    """
    for line in path.read_text(errors="replace").splitlines():
        if match := IFNDEF.match(line):
            return match.group(1)
        if line.lstrip().startswith("#define"):
            return None
    return None


def macro_rows(header: Path, root: Path, base: Path, include_dirs: list[Path]) -> list[Row]:
    """Find the macros a header defines, from the preprocessor's own output.

    :param header: Header to preprocess.
    :param root: Include root; macros defined elsewhere are dropped.
    :param base: Directory header names are written relative to.
    :param include_dirs: Directories for ``-I``.
    :returns: ``macro`` rows, excluding include guards.
    :raises InventoryError: When Clang fails.
    """
    output = run_clang(clang_command(["-E", "-dD"], header, include_dirs))
    rows: list[Row] = []
    current: Path | None = None
    guards: dict[Path, str | None] = {}
    for line in output.splitlines():
        if marker := LINE_MARKER.match(line):
            candidate = Path(marker.group(1))
            current = candidate.resolve() if candidate.is_absolute() or candidate.exists() else None
            continue
        match = DEFINE.match(line)
        if not match or current is None or not current.is_relative_to(root):
            continue
        if current not in guards:
            guards[current] = include_guard(current)
        if match.group(1) != guards[current]:
            rows.append(("C++", "macro", match.group(1), current.relative_to(base).as_posix()))
    return rows


def python_rows(source: Path, package: str = "oefp") -> list[Row]:
    """Read the names in the literal ``__all__`` of a module.

    :param source: Path of an ``__init__.py``.
    :param package: Package name written in the ``header`` column.
    :returns: One ``Python`` row per name, in file order.
    :raises InventoryError: When there is no literal ``__all__`` list.
    """
    tree = ast.parse(source.read_text(), filename=str(source))
    for node in tree.body:
        targets: list[ast.expr] = []
        value: ast.expr | None = None
        if isinstance(node, ast.Assign):
            targets, value = node.targets, node.value
        elif isinstance(node, ast.AnnAssign) and node.value is not None:
            targets, value = [node.target], node.value
        if value is not None and any(
            isinstance(t, ast.Name) and t.id == "__all__" for t in targets
        ):
            names = ast.literal_eval(value)
            return [("Python", "name", str(name), package) for name in names]
    raise InventoryError(f"{source} has no literal __all__")


Signature = list[list[str | None]]


def default_label(value: Any, module: Any) -> str:
    """Write a default value so that it reads the same on every run.

    :param value: The default.
    :param module: Module searched for the name of a sentinel object.
    :returns: ``repr(value)``, or ``<NAME>`` for a bare ``object()`` sentinel.
    :raises InventoryError: When a sentinel has no name in the module.
    """
    if type(value) is not object:
        return repr(value)
    for name, candidate in vars(module).items():
        if candidate is value:
            return f"<{name}>"
    raise InventoryError(f"{module.__name__} does not name the sentinel {value!r}")


def signatures(module_name: str) -> dict[str, Signature | None]:
    """Read the parameters of every callable in a module's ``__all__``.

    :param module_name: Module to import.
    :returns: ``{module.name: [[parameter, kind, default], ...]}``, where the
        default is ``None`` for a parameter without one, and the value is
        ``None`` for a callable that has no readable signature.
    :raises InventoryError: When a sentinel default cannot be named.
    """
    module = importlib.import_module(module_name)
    found: dict[str, Signature | None] = {}
    for name in module.__all__:
        value = getattr(module, name)
        if not callable(value):
            continue
        try:
            parameters = inspect.signature(value).parameters.values()
        except (TypeError, ValueError):
            found[f"{module_name}.{name}"] = None
            continue
        found[f"{module_name}.{name}"] = [
            [
                p.name,
                p.kind.name,
                None if p.default is p.empty else default_label(p.default, module),
            ]
            for p in parameters
        ]
    return found


def write_signatures(found: dict[str, Signature | None]) -> None:
    """Print signatures as JSON with one name per line, so that diffs stay readable.

    :param found: The result of :func:`signatures`.
    """
    lines = [f"  {json.dumps(name)}: {json.dumps(value)}" for name, value in found.items()]
    print("{\n" + ",\n".join(lines) + "\n}")


def write_rows(rows: list[Row], columns: tuple[str, ...] = COLUMNS) -> None:
    """Print rows as TSV with a header line.

    :param rows: Inventory rows.
    :param columns: Column names, one per row field.
    """
    print("\t".join(columns))
    for row in rows:
        print("\t".join(row))


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser.

    :returns: The parser.
    """
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    cpp = sub.add_parser("cpp", help="inventory C++ headers")
    cpp.add_argument("--include-root", type=Path, required=True)
    cpp.add_argument("--namespace", default="", help="names are written relative to this namespace")
    cpp.add_argument(
        "--methods",
        action="store_true",
        help="also list public methods and data members as Class::name",
    )
    cpp.add_argument(
        "--signatures",
        action="store_true",
        help="add a signature column with each function's types, one row per overload",
    )
    cpp.add_argument("-I", dest="include_dirs", type=Path, action="append", default=[])
    cpp.add_argument(
        "--ast-filter", help="substring that restricts the AST dump (default: derived)"
    )
    py = sub.add_parser("python", help="inventory a Python package's __all__")
    py.add_argument("--source", type=Path, required=True)
    py.add_argument("--package", default="oefp", help="package named in the header column")
    sig = sub.add_parser("signatures", help="record the signatures of an installed module")
    sig.add_argument("--module", required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    """Run the command line.

    :param argv: Arguments; defaults to ``sys.argv``.
    :returns: Process exit status.
    """
    args = build_parser().parse_args(argv)
    columns: tuple[str, ...] = COLUMNS
    try:
        if args.command == "signatures":
            write_signatures(signatures(args.module))
            return 0
        if args.command == "cpp":
            rows = cpp_rows(
                args.include_root,
                args.namespace,
                args.methods,
                args.include_dirs,
                args.ast_filter,
                args.signatures,
            )
            if args.signatures:
                columns = (*COLUMNS, SIGNATURE_COLUMN)
        else:
            rows = python_rows(args.source, args.package)
    except InventoryError as err:
        print(err, file=sys.stderr)
        return 1
    write_rows(rows, columns)
    return 0


if __name__ == "__main__":
    sys.exit(main())
