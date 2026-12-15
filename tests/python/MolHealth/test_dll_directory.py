"""The Windows DLL search-path hook that makes ``_oehealth.pyd`` resolvable.

Nothing here tests Windows DLL resolution, which needs a Windows host. What it
tests is the Python-level contract the resolution depends on: that the hook
registers the openeye-toolkits library directory, that it stays inert
everywhere else and on a static build, and that it runs before anything
imports the extension.
"""

import inspect
import os
import sys

import pytest

import oehealth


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
    monkeypatch.setattr(oehealth, "_OPENEYE_DLL_DIRECTORIES", [])

    oehealth._add_openeye_dll_directory()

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
    monkeypatch.setattr(oehealth, "_OPENEYE_DLL_DIRECTORIES", handles)
    monkeypatch.setattr(oehealth._build_info, "OPENEYE_LIBRARY_TYPE", "SHARED")
    monkeypatch.setattr(
        oehealth, "_find_openeye_runtime_lib_dir", lambda libs: str(tmp_path)
    )

    oehealth._add_openeye_dll_directory()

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
    monkeypatch.setattr(oehealth, "_OPENEYE_DLL_DIRECTORIES", [])
    monkeypatch.setattr(oehealth._build_info, "OPENEYE_LIBRARY_TYPE", "STATIC")
    monkeypatch.setattr(
        oehealth, "_find_openeye_runtime_lib_dir", lambda libs: str(tmp_path)
    )

    oehealth._add_openeye_dll_directory()

    assert registered == []


def test_hook_runs_before_the_extension_is_imported():
    """Registration after the import would be too late: the loader resolves DLLs eagerly.

    Checked against the source because on this platform the hook is a no-op, so no runtime
    observation can distinguish a correctly ordered call from one that never mattered.
    """
    source = inspect.getsource(oehealth)
    hook = source.index("\n_add_openeye_dll_directory()")
    for importer in ("\n_load_cached_extension_if_needed()", "\nfrom .oehealth import"):
        assert hook < source.index(importer), (
            f"_add_openeye_dll_directory() must come before {importer.strip()}"
        )
