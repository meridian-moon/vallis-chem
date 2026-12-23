"""Package import behavior tests."""

import importlib
import importlib.metadata
import shutil
import sys

import pytest

# The fake _build_info.py names an OpenEye version the installed runtime does not
# match, so importing the copied package warns; the test expects that warning.
MISMATCH_WARNING = r"^vallis\.chem: OpenEye version mismatch"


@pytest.fixture
def drop_copied_modules(monkeypatch):
    """Remove the modules a test imported from its copied package.

    The test deletes the real ``vallis`` modules with ``monkeypatch``, which
    restores them afterwards, but modules first imported from the copy
    (``vallis.chem.grid`` backed by a stub ``_grid``) would otherwise stay in
    ``sys.modules`` and leak into later tests. Requesting ``monkeypatch`` first
    makes this teardown run before monkeypatch restores the real modules.
    """
    before = set(sys.modules)
    yield
    for name in set(sys.modules) - before:
        if name.split(".")[0] in ("vallis", "openeye"):
            del sys.modules[name]


def test_import_does_not_load_openeye_runtime_modules(
    monkeypatch, tmp_path, drop_copied_modules
):
    """Importing vallis.chem.grid should not import openeye.libs or openeye.oechem."""
    package = "vallis"
    source_dir = tmp_path / "vallis" / "chem"
    shutil.copytree(
        "python/vallis/chem",
        source_dir,
        ignore=shutil.ignore_patterns(
            "__pycache__",
            "_*.so",
            "_*.pyd",
            "_*.dylib",
            "lib*.so",
            "lib*.dylib",
            "lib*.a",
        ),
    )

    (source_dir / "_build_info.py").write_text(
        "OPENEYE_LIBRARY_TYPE = 'SHARED'\n"
        "OPENEYE_EXPECTED_LIBS = ['liboechem-4.3.0.1.dylib']\n"
        "OPENEYE_BUILD_VERSION = '4.3.0.1'\n"
    )
    (source_dir / "_grid.py").write_text(
        "class _Stub:\n"
        "    def __init__(self, *args, **kwargs):\n"
        "        pass\n"
        "    def __call__(self, *args, **kwargs):\n"
        "        return None\n"
        "\n"
        "def __getattr__(name):\n"
        "    return _Stub\n"
    )

    fake_openeye = tmp_path / "openeye"
    fake_libs = fake_openeye / "libs"
    fake_runtime = fake_libs / "python3-osx-universal-clang++"
    fake_runtime.mkdir(parents=True)
    (fake_openeye / "__init__.py").write_text("")
    marker = tmp_path / "openeye_imported.txt"
    (fake_libs / "__init__.py").write_text(
        f"from pathlib import Path\nPath({str(marker)!r}).write_text('libs')\n"
    )
    (fake_openeye / "oechem.py").write_text(
        f"from pathlib import Path\nPath({str(marker)!r}).write_text('oechem')\n"
    )
    (fake_runtime / "liboechem-4.3.0.1.dylib").write_text("not a real library")

    for module_name in list(sys.modules):
        if module_name == package or module_name.startswith(f"{package}."):
            monkeypatch.delitem(sys.modules, module_name, raising=False)
        if module_name == "openeye" or module_name.startswith("openeye."):
            monkeypatch.delitem(sys.modules, module_name, raising=False)

    monkeypatch.setattr(
        sys,
        "meta_path",
        [
            finder
            for finder in sys.meta_path
            if package not in type(finder).__module__
        ],
    )
    monkeypatch.syspath_prepend(str(tmp_path))
    monkeypatch.setattr(importlib.metadata, "entry_points", lambda group=None: [])
    importlib.invalidate_caches()

    with pytest.warns(RuntimeWarning, match=MISMATCH_WARNING):
        importlib.import_module("vallis.chem.grid")

    assert not marker.exists()
    assert "openeye.libs" not in sys.modules
    assert "openeye.oechem" not in sys.modules


def test_package_namespace_does_not_leak_stdlib_imports():
    """The package namespace exposes its API, not the machinery behind it.

    ``__all__`` governs ``from vallis.chem.grid import *``, but ``grid.os`` and
    ``grid.Path`` stay reachable as plain attributes unless the imports are
    bound privately. Anything reachable is something a caller can come to depend
    on. Names outside ``__all__`` are allowed only when they come from the SWIG
    extension, which generates more than the curated API exports.
    """
    from vallis.chem import grid

    module_type = type(grid)
    leaked = []
    for name in dir(grid):
        if name.startswith("_") or name in grid.__all__:
            continue
        value = getattr(grid, name)
        if isinstance(value, module_type):
            origin = value.__name__
        else:
            # SWIG's flat enum aliases are bare ints carrying no __module__.
            # They come from the extension, so an absent origin is not a leak.
            origin = getattr(value, "__module__", None)
            if not origin:
                continue
        if not origin.startswith(("vallis.chem.grid", "vallis.chem._grid")):
            leaked.append(f"{name} (from {origin})")

    assert leaked == [], "stdlib names reachable on the package: " + ", ".join(sorted(leaked))
