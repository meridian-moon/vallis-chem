"""Package import behavior tests."""

import importlib
import importlib.metadata
import shutil
import sys

import pytest

# The fake _build_info.py names an OpenEye version the installed runtime does not
# match, so importing the copied package warns; the tests expect that warning.
MISMATCH_WARNING = r"^vallis\.chem: OpenEye version mismatch"


@pytest.fixture
def drop_copied_modules(monkeypatch):
    """Remove the modules a test imported from its copied package.

    The tests that import a copy of ``vallis.chem`` delete the real modules
    with ``monkeypatch``, which restores them afterwards, but modules first
    imported from the copy (``vallis.chem.io`` backed by a stub ``_io``) would
    otherwise stay in ``sys.modules`` and leak into later tests. Requesting
    ``monkeypatch`` first makes this teardown run before monkeypatch restores
    the real modules.
    """
    before = set(sys.modules)
    yield
    for name in set(sys.modules) - before:
        if name.split(".")[0] in ("vallis", "openeye"):
            del sys.modules[name]


def test_import_does_not_load_openeye_runtime_modules(
    monkeypatch, tmp_path, drop_copied_modules
):
    """Importing vallis.chem.io should not import openeye.libs or openeye.oechem."""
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
    (source_dir / "_io.py").write_text(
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

    monkeypatch.syspath_prepend(str(tmp_path))
    monkeypatch.setattr(importlib.metadata, "entry_points", lambda group=None: [])

    with pytest.warns(RuntimeWarning, match=MISMATCH_WARNING):
        importlib.import_module("vallis.chem.io")

    assert not marker.exists()
    assert "openeye.libs" not in sys.modules
    assert "openeye.oechem" not in sys.modules


def test_import_uses_user_cache_for_broken_openeye_runtime_compat_symlink(
    monkeypatch,
    tmp_path,
    drop_copied_modules,
):
    """Broken OpenEye runtime symlinks should not mutate vallis.chem."""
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
    expected_name = "liboechem-4.3.0.1.so"
    runtime_name = "liboechem-4.3.0.3.so"

    (source_dir / "_build_info.py").write_text(
        "OPENEYE_LIBRARY_TYPE = 'SHARED'\n"
        f"OPENEYE_EXPECTED_LIBS = [{expected_name!r}]\n"
        "OPENEYE_BUILD_VERSION = '2025.2.1'\n"
    )
    (source_dir / "_io.py").write_text(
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
    fake_runtime = fake_libs / "python3-linux-x64-g++10.x"
    fake_runtime.mkdir(parents=True)
    (fake_openeye / "__init__.py").write_text("")
    marker = tmp_path / "openeye_imported.txt"
    (fake_libs / "__init__.py").write_text(
        f"from pathlib import Path\nPath({str(marker)!r}).write_text('libs')\n"
    )
    (fake_openeye / "oechem.py").write_text(
        f"from pathlib import Path\nPath({str(marker)!r}).write_text('oechem')\n"
    )
    (fake_runtime / runtime_name).write_text("not a real library")
    (fake_runtime / expected_name).symlink_to(fake_runtime / "missing-liboechem.so")
    cache_home = tmp_path / "cache"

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
    monkeypatch.setenv("XDG_CACHE_HOME", str(cache_home))
    monkeypatch.setattr(importlib.metadata, "entry_points", lambda group=None: [])


    with pytest.warns(RuntimeWarning, match=MISMATCH_WARNING):
        importlib.import_module("vallis.chem.io")

    assert not marker.exists()
    assert "openeye.libs" not in sys.modules
    assert "openeye.oechem" not in sys.modules
    assert not (source_dir / expected_name).exists()
    cached_aliases = list(
        cache_home.glob(f"{package}/openeye-libs/**/{expected_name}")
    )
    assert len(cached_aliases) == 1
    assert cached_aliases[0].is_symlink()
    assert cached_aliases[0].resolve().name == runtime_name


def test_io_package_does_not_shadow_stdlib_io():
    """``vallis.chem.io`` is a subpackage; a plain ``import io`` still gives the stdlib."""
    import io

    from vallis.chem import io as vio

    assert io.BytesIO is not None and vio.__name__ == "vallis.chem.io"
    assert "read" in dir(vio)


def test_reader_is_the_type_read_returns(sdf_file):
    """``io.read`` returns an ``io.Reader`` with the snake_case reader methods."""
    from vallis.chem import io
    with io.read(sdf_file) as reader:
        assert type(reader).__name__ == "Reader"
        assert hasattr(reader, "read_into")


@pytest.mark.parametrize("handle", ["_ReaderHandle", "_WriterHandle"])
def test_private_handles_expose_only_snake_case(handle):
    """A C++ method added without a ``%rename`` would surface in CamelCase."""
    from vallis.chem import _io

    public = [name for name in dir(getattr(_io, handle)) if not name.startswith("_")]
    assert [name for name in public if any(c.isupper() for c in name)] == []
    assert "next_oeb" in dir(_io._ReaderHandle)
    assert "append_oeb" in dir(_io._WriterHandle)


def test_oechem_configs_have_no_num_threads():
    """The OEChem handler is single-threaded, so the configs offer no thread count."""
    from vallis.chem import io

    assert not hasattr(io.ReaderConfig(), "num_threads")
    assert not hasattr(io.WriterConfig(), "num_threads")
