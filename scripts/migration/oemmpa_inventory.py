"""Inventory oemmpa's public C++ and Python API for the mmpa port.

The mmpa port's API map needs a row for every public name of oemmpa 6.0.0;
this script lists those names, so ``tests/migration/test_oemmpa_inventory.py``
can catch a name the map forgot. Run on the oemmpa export, its output is the
committed ``docs/migration/oemmpa-inventory.tsv``.

C++
    The Clang pass of ``api_inventory.py`` (with methods) over
    ``include/oemmpa``, extended with the public data members of classes and
    structs: a non-static member is a ``field``, a static one is listed like a
    namespace-scope variable. The headers are parsed with oemmpa's public
    compile definitions (read from its ``CMakeLists.txt``) set, so
    ``Analyzer::SaveTo`` behind ``OEMMPA_HAS_DUCKDB`` is seen; those
    definitions are listed as macros of the umbrella header ``oemmpa/oemmpa.h``.

Python
    Read with :mod:`ast`; nothing is imported. Every name in the package's
    ``__all__``, typed by the statement that defines it (a module, class,
    function or constant), and for every class among them each public method,
    property, annotated class attribute (a dataclass field) and ``self.<name>``
    attribute. The package's console scripts come from ``pyproject.toml``.

Rows are printed as TSV with the columns ``language kind name header``: C++
rows sorted by code point, as ``api_inventory.py`` sorts them, then Python
rows sorted by kind and case-insensitive name.
"""

from __future__ import annotations

import argparse
import ast
import importlib
import re
import sys
import tomllib
from collections.abc import Iterator
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
api_inventory = importlib.import_module("api_inventory")

Row = tuple[str, str, str, str]

PACKAGE = "oemmpa"
NAMESPACE = "OEMMPA"
PUBLIC_DEFINITION = re.compile(r"target_compile_definitions\(\s*\w+\s+PUBLIC\s+(\w+)=")
CACHE_ENTRY = re.compile(r"^(\w+):\w+=(.*)$")


class MemberCollector(api_inventory.Collector):  # type: ignore[name-defined]
    """``api_inventory.Collector`` that also lists public data members."""

    def _members(self, record: dict[str, Any], scope: list[str]) -> None:
        super()._members(record, scope)
        access = "private" if record.get("tagUsed") == "class" else "public"
        for member in record.get("inner", ()):
            kind = member["kind"]
            if kind == "AccessSpecDecl":
                access = member["access"]
                continue
            name = member.get("name")
            if access != "public" or member.get("isImplicit") or not name:
                continue
            if kind == "FieldDecl":
                self._add("field", self._relative(scope, name), member)
            elif kind == "VarDecl":
                label = "constant" if self._is_constant(member) else "field"
                self._add(label, self._relative(scope, name), member)


def public_definitions(oemmpa_root: Path) -> list[str]:
    """Read the compile definitions oemmpa's library target makes public.

    :param oemmpa_root: The oemmpa source tree.
    :returns: Macro names, sorted.
    """
    text = (oemmpa_root / "CMakeLists.txt").read_text()
    return sorted(set(PUBLIC_DEFINITION.findall(text)))


def build_include_dirs(oemmpa_root: Path) -> list[Path]:
    """Find OpenEye's and the fetched dependencies' headers in a build tree.

    The headers include ``<oechem.h>`` and ``oedesalt/Desalter.h``; a
    configured build of oemmpa records where both are, so the export needs no
    machine-specific arguments.

    :param oemmpa_root: The oemmpa source tree, with a ``build*`` directory.
    :returns: Include directories that exist.
    """
    dirs: list[Path] = []
    for cache in sorted(oemmpa_root.glob("build*/CMakeCache.txt")):
        for line in cache.read_text().splitlines():
            match = CACHE_ENTRY.match(line)
            if match is None:
                continue
            key, value = match.groups()
            if key == "OPENEYE_INCLUDE_DIR":
                dirs.append(Path(value))
            elif key.endswith("_SOURCE_DIR") and "/_deps/" in value:
                dirs.append(Path(value) / "include")
    return [d for d in dict.fromkeys(dirs) if d.is_dir()]


def cpp_inventory(include_root: Path, include_dirs: list[Path], defines: list[str]) -> list[Row]:
    """Inventory the C++ headers, with data members.

    Mirrors ``api_inventory.cpp_rows`` with an empty namespace and methods on,
    but with :class:`MemberCollector` and the given definitions in the AST
    pass. The macro pass runs without them; no oemmpa macro is defined under
    one of them.

    :param include_root: ``include/oemmpa``.
    :param include_dirs: Extra ``-I`` directories.
    :param defines: Macros defined as ``1`` for the AST pass.
    :returns: Sorted, de-duplicated rows.
    :raises api_inventory.InventoryError: When Clang fails on a header.
    """
    root = include_root.resolve()
    base = api_inventory.include_base(root)
    dirs = [base, *include_dirs]
    flags = [f"-D{name}=1" for name in defines]

    def one(header: Path) -> list[Row]:
        rows: list[Row] = api_inventory.macro_rows(header, root, base, dirs)
        cmd = api_inventory.clang_command(
            [
                *flags,
                "-Xclang",
                "-ast-dump=json",
                "-Xclang",
                f"-ast-dump-filter={NAMESPACE}",
                "-fsyntax-only",
            ],
            header,
            dirs,
        )
        collector = MemberCollector(root, base, [], True)
        collector.collect(api_inventory.iter_json_documents(api_inventory.run_clang(cmd)))
        rows.extend(collector.rows)
        return rows

    with ThreadPoolExecutor() as pool:
        results = list(pool.map(one, api_inventory.find_headers(root)))
    umbrella = f"{PACKAGE}/{PACKAGE}.h"
    configuration = [("C++", "macro", name, umbrella) for name in defines]
    return sorted({row for rows in [*results, configuration] for row in rows})


def parse_module(path: Path) -> ast.Module:
    """Parse a Python source file.

    :param path: The file.
    :returns: Its syntax tree.
    """
    return ast.parse(path.read_text(), filename=str(path))


def literal_all(tree: ast.Module) -> list[str]:
    """Return the literal ``__all__`` of a module.

    :param tree: The module's syntax tree.
    :returns: The names, in file order.
    :raises api_inventory.InventoryError: When there is no literal ``__all__``.
    """
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == "__all__" for t in node.targets
        ):
            return [str(name) for name in ast.literal_eval(node.value)]
    raise api_inventory.InventoryError("the package has no literal __all__")


def module_statements(body: list[ast.stmt]) -> Iterator[ast.stmt]:
    """Yield the statements that run at module level, in source order.

    Blocks such as ``try`` and ``if`` are entered; function and class bodies
    are not, because what they bind is not a module attribute.

    :param body: A module body or block.
    :returns: An iterator of statements.
    """
    for node in body:
        yield node
        if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef):
            continue
        for field in ("body", "orelse", "finalbody"):
            yield from module_statements(getattr(node, field, []))
        for handler in getattr(node, "handlers", []):
            yield from module_statements(handler.body)


def bindings(tree: ast.Module, package: str) -> dict[str, tuple[str, str | None]]:
    """Find where each name bound by a package's ``__init__`` comes from.

    Statements are read in source order, so a later binding replaces an
    earlier one, as it does at import time.

    :param tree: The ``__init__`` syntax tree.
    :param package: The package name.
    :returns: For each name, the module it was imported from and its name
        there (``None`` for a submodule imported as a whole), or the package
        itself and the name for a name assigned in ``__init__``.
    """
    found: dict[str, tuple[str, str | None]] = {}
    for node in module_statements(tree.body):
        if isinstance(node, ast.ImportFrom) and node.level == 1:
            for alias in node.names:
                bound = alias.asname or alias.name
                if node.module is None:
                    found[bound] = (package, None)
                else:
                    found[bound] = (f"{package}.{node.module}", alias.name)
        elif isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    found[target.id] = (package, target.id)
    return found


Definition = ast.ClassDef | ast.FunctionDef | ast.AsyncFunctionDef | ast.Assign | ast.AnnAssign


def definition(tree: ast.Module, name: str) -> Definition | None:
    """Find the top-level statement that last binds a name in a module.

    An alias such as ``open = open_store`` is followed to what it names, so
    the alias is typed like its target.

    :param tree: The module's syntax tree.
    :param name: The name.
    :returns: The class, function or assignment, or ``None`` when the module
        does not bind the name at top level.
    """
    found: Definition | None = None
    for node in tree.body:
        if isinstance(node, ast.ClassDef | ast.FunctionDef | ast.AsyncFunctionDef):
            if node.name == name:
                found = node
        elif isinstance(node, ast.Assign | ast.AnnAssign):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            if any(isinstance(t, ast.Name) and t.id == name for t in targets):
                found = node
    if isinstance(found, ast.Assign | ast.AnnAssign) and isinstance(found.value, ast.Name):
        target = definition(tree, found.value.id)
        if target is not None:
            return target
    return found


def kind_of(node: Definition) -> str:
    """Name the inventory kind of a top-level definition.

    :param node: A class, function or assignment.
    :returns: ``class``, ``function`` or ``constant``.
    """
    if isinstance(node, ast.ClassDef):
        return "class"
    if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef):
        return "function"
    return "constant"


def decorator_names(node: ast.FunctionDef | ast.AsyncFunctionDef) -> list[str]:
    """Return a function's decorators as dotted text.

    :param node: The function.
    :returns: For example ``["property"]`` or ``["value.setter"]``.
    """
    return [ast.unparse(d.func if isinstance(d, ast.Call) else d) for d in node.decorator_list]


# ``builtins.property`` is how a class with an attribute called ``property``
# (oemmpa's ``Objective``) still declares properties.
PROPERTY_DECORATORS = {"property", "builtins.property", "functools.cached_property"}


def own_members(cls: ast.ClassDef) -> dict[str, str]:
    """List the public methods, properties and attributes a class body defines.

    :param cls: The class.
    :returns: Kind by member name; a name counts once, under the first kind
        found for it.
    """
    members: dict[str, str] = {}

    def add(kind: str, name: str) -> None:
        if not name.startswith("_"):
            members.setdefault(name, kind)

    for node in cls.body:
        if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef):
            decorators = decorator_names(node)
            if any(d.endswith((".setter", ".deleter")) for d in decorators):
                continue
            is_property = any(d in PROPERTY_DECORATORS for d in decorators)
            add("property" if is_property else "method", node.name)
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            add("field", node.target.id)
        elif isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == "__slots__" for t in node.targets
        ):
            # A slotted class sets its attributes with object.__setattr__,
            # which the self.<name> scan below does not see.
            for slot in ast.literal_eval(node.value):
                add("field", str(slot))
    for child in ast.walk(cls):
        targets: list[ast.expr] = []
        if isinstance(child, ast.Assign):
            targets = child.targets
        elif isinstance(child, ast.AnnAssign | ast.AugAssign):
            targets = [child.target]
        for target in targets:
            if (
                isinstance(target, ast.Attribute)
                and isinstance(target.value, ast.Name)
                and target.value.id == "self"
            ):
                add("field", target.attr)
    return members


def class_members(tree: ast.Module, cls: ast.ClassDef) -> list[tuple[str, str]]:
    """List a class's public members, with those it inherits from its module.

    oemmpa's collections share their methods through private base classes in
    the same module (``_RowCollection``); those methods are the public class's
    API. Bases from elsewhere, such as ``list``, are not oemmpa's.

    :param tree: The syntax tree of the module defining the class.
    :param cls: The class.
    :returns: Sorted ``(kind, name)`` pairs; a subclass's kind for a name
        wins over its base's.
    """
    members = own_members(cls)
    for base in cls.bases:
        if isinstance(base, ast.Name):
            parent = definition(tree, base.id)
            if isinstance(parent, ast.ClassDef):
                for kind, name in class_members(tree, parent):
                    members.setdefault(name, kind)
    return sorted((kind, name) for name, kind in members.items())


def python_inventory(oemmpa_root: Path) -> list[Row]:
    """Inventory the Python package and its console scripts.

    :param oemmpa_root: The oemmpa source tree.
    :returns: Rows sorted by kind and case-insensitive name.
    :raises api_inventory.InventoryError: When an ``__all__`` name cannot be
        traced to its definition.
    """
    source = oemmpa_root / "python" / PACKAGE
    init = parse_module(source / "__init__.py")
    origin = bindings(init, PACKAGE)
    trees: dict[str, ast.Module] = {PACKAGE: init}
    rows: list[Row] = []
    for name in literal_all(init):
        if name not in origin:
            raise api_inventory.InventoryError(f"{PACKAGE}.__all__ names unbound {name}")
        module, original = origin[name]
        qualified = f"{PACKAGE}.{name}"
        if original is None:
            rows.append(("Python", "module", qualified, module))
            continue
        if module not in trees:
            trees[module] = parse_module(source / f"{module.removeprefix(PACKAGE + '.')}.py")
        node = definition(trees[module], original)
        if node is None:
            raise api_inventory.InventoryError(f"{module} does not define {original}")
        rows.append(("Python", kind_of(node), qualified, module))
        if isinstance(node, ast.ClassDef):
            for member_kind, member in class_members(trees[module], node):
                rows.append(("Python", member_kind, f"{qualified}.{member}", module))
    project = tomllib.loads((oemmpa_root / "pyproject.toml").read_text())["project"]
    for script, target in project.get("scripts", {}).items():
        module = target.split(":", 1)[0]
        rows.append(("Python", "console_script", f"{script} (console script)", module))
    # Case-insensitive, so ``__version__`` sorts before ``KRAMER_FIELDS``, as
    # in the committed inventory.
    return sorted(set(rows), key=lambda r: (r[1], r[2].casefold(), r[3]))


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser.

    :returns: The parser.
    """
    parser = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    parser.add_argument("--oemmpa-root", type=Path, required=True, help="oemmpa source tree")
    parser.add_argument(
        "-I",
        dest="include_dirs",
        type=Path,
        action="append",
        help="extra include directory (default: read from the root's build*/CMakeCache.txt)",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    """Run the command line.

    :param argv: Arguments; defaults to ``sys.argv``.
    :returns: Process exit status.
    """
    args = build_parser().parse_args(argv)
    root: Path = args.oemmpa_root
    include_dirs = args.include_dirs or build_include_dirs(root)
    try:
        rows = cpp_inventory(root / "include" / PACKAGE, include_dirs, public_definitions(root))
        rows += python_inventory(root)
    except api_inventory.InventoryError as err:
        print(err, file=sys.stderr)
        return 1
    api_inventory.write_rows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
