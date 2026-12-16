"""The Windows DLL search-path hook that makes ``_MolHealth_ext.pyd`` resolvable.

Nothing here tests Windows DLL resolution, which needs a Windows host. What it
tests is the Python-level contract the resolution depends on: that the hook
registers the openeye-toolkits library directory, that it stays inert
everywhere else and on a static build, and that it runs before anything
imports the extension.

The hook lives in :mod:`vallis.chem._openeye_runtime`, which every
``vallis.chem`` extension shares, and takes the package's ``_build_info``.
"""

import ast
import inspect
import os
import sys

import pytest

import vallis.chem
from vallis.chem import _build_info, _openeye_runtime


@pytest.mark.parametrize("platform", ["darwin", "linux"])
def test_hook_is_inert_off_windows(monkeypatch, platform):
    """Off Windows the extension resolves OpenEye through RPATH, not a DLL directory.

    The platform is patched rather than read, so this pins the hook's behaviour instead of
    the host's. Asserting ``sys.platform != "win32"`` would pass everywhere this suite
    usually runs and fail unconditionally on a Windows runner -- where the Windows wheel job
    runs it, and where wheel collection and publication depend on that job.
    """
    registered = []
    monkeypatch.setattr(sys, "platform", platform)
    monkeypatch.setattr(
        os, "add_dll_directory", lambda path: registered.append(path), raising=False
    )
    monkeypatch.setattr(_openeye_runtime, "_OPENEYE_DLL_DIRECTORIES", [])

    _openeye_runtime._add_openeye_dll_directory(_build_info)

    assert registered == []


def test_registers_the_openeye_library_directory(monkeypatch, tmp_path):
    """A Windows shared build registers the directory holding the toolkit DLLs."""
    registered = []
    handles: list = []
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(
        os,
        "add_dll_directory",
        lambda path: (registered.append(path), object())[1],
        raising=False,
    )
    monkeypatch.setattr(_openeye_runtime, "_OPENEYE_DLL_DIRECTORIES", handles)
    monkeypatch.setattr(_build_info, "OPENEYE_LIBRARY_TYPE", "SHARED")
    monkeypatch.setattr(
        _openeye_runtime, "_find_openeye_runtime_lib_dir", lambda libs: str(tmp_path)
    )

    _openeye_runtime._add_openeye_dll_directory(_build_info)

    assert registered == [str(tmp_path)]
    # The handle has to outlive the call; releasing it unregisters the directory.
    assert len(handles) == 1


def test_static_build_registers_nothing(monkeypatch, tmp_path):
    """A static build carries its own OpenEye copy and must not touch the search path."""
    registered = []
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(
        os, "add_dll_directory", lambda path: registered.append(path), raising=False
    )
    monkeypatch.setattr(_openeye_runtime, "_OPENEYE_DLL_DIRECTORIES", [])
    monkeypatch.setattr(_build_info, "OPENEYE_LIBRARY_TYPE", "STATIC")
    monkeypatch.setattr(
        _openeye_runtime, "_find_openeye_runtime_lib_dir", lambda libs: str(tmp_path)
    )

    _openeye_runtime._add_openeye_dll_directory(_build_info)

    assert registered == []


def test_hook_runs_before_the_extension_is_imported():
    """Registration after the import would be too late: the loader resolves DLLs eagerly.

    Checked against the source because on this platform the hook is a no-op, so no runtime
    observation can distinguish a correctly ordered call from one that never mattered.
    ``prepare`` must run the hook before it loads any extension, and ``vallis.chem``
    must call ``prepare`` before it imports anything of MolHealth's. Python imports
    ``vallis.chem`` before ``vallis.chem.MolHealth``, whose ``__init__`` is the
    first importer of the extension.
    """
    prepare = inspect.getsource(_openeye_runtime.prepare)
    assert prepare.index("_add_openeye_dll_directory(") < prepare.index(
        "_load_cached_extension("
    ), "_add_openeye_dll_directory() must come before _load_cached_extension()"

    body = ast.parse(inspect.getsource(vallis.chem)).body
    prepare_call = next(
        position
        for position, node in enumerate(body)
        if isinstance(node, ast.Expr)
        and isinstance(node.value, ast.Call)
        and getattr(node.value.func, "id", None) == "_prepare"
    )
    for node in body[:prepare_call]:
        if isinstance(node, ast.Import):
            names = [alias.name for alias in node.names]
        elif isinstance(node, ast.ImportFrom):
            names = [node.module or "", *(alias.name for alias in node.names)]
        else:
            continue
        assert not any("MolHealth" in name for name in names), (
            "vallis.chem must call prepare() before importing MolHealth"
        )
