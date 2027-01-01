"""vallis-chem stays usable without Orion, OpenEye's cloud platform.

Orion packages may depend on vallis-chem, never the reverse.
"""

import ast
import re
import tomllib
from collections.abc import Iterator
from pathlib import Path

import pytest
from packaging.requirements import Requirement
from packaging.utils import canonicalize_name

ROOT = Path(__file__).resolve().parents[2]

# openeye-orionplatform also installs modules whose names do not mention Orion.
ORION_MODULE = re.compile(r"orion.*|floe.*|artemis|datarecord|drconvert|snowball", re.IGNORECASE)
ORION_DISTRIBUTION = re.compile(r".*orion.*|.*floe.*|(openeye-)?snowball")


def _imported_modules(source: str) -> Iterator[tuple[int, str]]:
    """Yield the line and top-level name of each absolute import, at any depth."""
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Import):
            for alias in node.names:
                yield node.lineno, alias.name.partition(".")[0]
        elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
            yield node.lineno, node.module.partition(".")[0]


def test_no_module_imports_orion():
    """The sources are read, not imported, so an import inside a function counts too.

    The installed package is read because it includes the modules SWIG generates.
    """
    import vallis.chem

    package = Path(vallis.chem.__path__[0])
    imports = [
        (f"{path.relative_to(package)}:{line}", module)
        for path in sorted(package.rglob("*.py"))
        for line, module in _imported_modules(path.read_text(encoding="utf-8"))
    ]
    assert "openeye" in {module for _, module in imports}, "the scan found no real imports"
    assert [found for found in imports if ORION_MODULE.fullmatch(found[1])] == []


@pytest.mark.parametrize("pyproject", ["pyproject.toml", "python/pyproject.toml"])
def test_no_declared_dependency_is_an_orion_package(pyproject):
    """Build requirements and optional extras count as well as runtime dependencies."""
    config = tomllib.loads((ROOT / pyproject).read_text(encoding="utf-8"))
    project = config["project"]
    declared = [*config["build-system"]["requires"], *project["dependencies"]]
    for extra in project["optional-dependencies"].values():
        declared += extra
    names = [canonicalize_name(Requirement(line).name) for line in declared]
    assert "openeye-toolkits" in names, "the scan found no real dependencies"
    assert [name for name in names if ORION_DISTRIBUTION.fullmatch(name)] == []
