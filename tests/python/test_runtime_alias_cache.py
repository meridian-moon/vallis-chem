"""Load ``vallis.chem`` through the OpenEye alias cache with real binaries.

The unit tests in ``test_runtime.py`` drive the alias-cache path with stub
files. This test runs it end to end on copies of the built extensions,
``libvallis_chem`` and ``libvallis_chem_mmpa_store``, so a release cannot ship
a cache layout that the dynamic linker rejects.
"""

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

# Bind the package path, not the ``openeye`` module: pytest probes every module
# attribute during collection, and the lazy ``openeye.__getattr__`` answers by
# importing each OpenEye SWIG module, outside conftest's warnings filter.
from openeye import __path__ as OPENEYE_PATH

import vallis.chem

DATA_DIR = Path(__file__).resolve().parents[1] / "data"

# The binaries the alias cache has to cover, by stem (one each, ``.so`` or
# ``.dylib``).
EXPECTED_BINARY_STEMS = sorted(
    [
        "_annotation_ext",
        "_cluster_ext",
        "_desalt_ext",
        "_descriptor_ext",
        "_distance_ext",
        "_fingerprint_ext",
        "_geometry_ext",
        "_grid_ext",
        "_health_ext",
        "_hierarchy_ext",
        "_io_ext",
        "_mmpa_ext",
        "_select_ext",
        "_similarity_ext",
        "libvallis_chem",
        "libvallis_chem_mmpa_store",
    ]
)

# A version no openeye-toolkits release ships, so the runtime directory lacks
# the drifted file name and the runtime layer has to alias it.
DRIFTED_VERSION = "99.0.0.0"

LOAD_SCRIPT = """
import sys
from pathlib import Path

from openeye import oechem, oegrid

import vallis.chem
from vallis.chem import desalt, grid, health, io, mmpa

mol = next(iter(io.read(sys.argv[1])))
result = health.ligand_geometry_suite().run(mol)
skew_grid = oegrid.OESkewGrid()
assert skew_grid.SetDim(4, 5, 6)
assert skew_grid.SetUnitCell(2.0, 5.0, 12.0, 90.0, 90.0, 90.0, 4, 5, 6)
params = grid.get_grid_params(skew_grid)
salt = oechem.OEGraphMol()
assert oechem.OESmilesToMol(salt, "c1ccncc1C(=O)NC.Cl")
desalted = desalt.Desalter().desalt(salt)
analyzer = mmpa.Analyzer()
analyzer.add_molecule("Cc1ccccc1", "tol")
analyzer.add_molecule("Oc1ccccc1", "phenol")
analyzer.analyze()
print("package=" + str(Path(vallis.chem.__file__).resolve()))
print("status=" + str(result.status))
print("extension=" + str(Path(vallis.chem._io_ext.__file__).resolve()))
print("grid_dims=" + ",".join(str(d) for d in (params.x_dim, params.y_dim, params.z_dim)))
print("grid_extension=" + str(Path(vallis.chem._grid_ext.__file__).resolve()))
print("desalt_stripped=" + ",".join(desalted.stripped_names))
print("desalt_extension=" + str(Path(vallis.chem._desalt_ext.__file__).resolve()))
print("mmpa_pairs=" + str(len(analyzer.get_pairs())))
print("mmpa_extension=" + str(Path(vallis.chem._mmpa_ext.__file__).resolve()))
"""


def _drifted_name(lib_name: str) -> str:
    """Return ``lib_name`` with its version replaced by :data:`DRIFTED_VERSION`."""
    return re.sub(r"-[\d.]+?(?=\.(?:so|dylib))", f"-{DRIFTED_VERSION}", lib_name, count=1)


def _mach_o_dependency(binary: Path, lib_name: str) -> str | None:
    """Return the load command in ``binary`` that names ``lib_name``, if any."""
    listing = subprocess.run(
        ["otool", "-L", str(binary)], capture_output=True, text=True, check=True
    ).stdout
    for line in listing.splitlines()[1:]:
        dependency = line.strip().split(" ", 1)[0]
        if os.path.basename(dependency) == lib_name:
            return dependency
    return None


def _dependency_names(binary: Path) -> list[str]:
    """Return the file names of the shared libraries ``binary`` links directly."""
    if sys.platform == "darwin":
        listing = subprocess.run(
            ["otool", "-L", str(binary)], capture_output=True, text=True, check=True
        ).stdout
        return [
            os.path.basename(line.strip().split(" ", 1)[0]) for line in listing.splitlines()[1:]
        ]
    listing = subprocess.run(
        ["readelf", "-d", str(binary)], capture_output=True, text=True, check=True
    ).stdout
    return re.findall(r"Shared library: \[([^\]]+)\]", listing)


def _rename_dependency(binary: Path, old_name: str, new_name: str) -> None:
    """Rewrite ``binary``'s dependency on ``old_name`` to ``new_name``."""
    if sys.platform == "darwin":
        old = _mach_o_dependency(binary, old_name)
        assert old is not None, f"{binary.name} does not link {old_name}"
        new = old[: -len(old_name)] + new_name
        subprocess.run(
            ["install_name_tool", "-change", old, new, str(binary)],
            capture_output=True,
            text=True,
            check=True,
        )
        # Editing a load command invalidates the signature, and arm64 macOS
        # refuses to load an unsigned or wrongly signed binary.
        subprocess.run(
            ["codesign", "-f", "-s", "-", str(binary)],
            capture_output=True,
            text=True,
            check=True,
        )
    else:
        subprocess.run(
            ["patchelf", "--replace-needed", old_name, new_name, str(binary)],
            capture_output=True,
            text=True,
            check=True,
        )


@pytest.mark.slow
@pytest.mark.parametrize(
    ("family", "renamed_stems"),
    [
        # Every extension and both libraries link liboechem.
        ("liboechem", EXPECTED_BINARY_STEMS),
        # Only libvallis_chem links liboemolprop, and the runtime reads
        # dependencies from the extensions alone, so this drift is covered
        # only if the build recorded the library in OPENEYE_EXPECTED_LIBS.
        ("liboemolprop", ["libvallis_chem"]),
    ],
)
def test_drifted_openeye_name_loads_through_the_alias_cache(tmp_path, family, renamed_stems):
    """A drifted OpenEye library name loads through an expected-name alias.

    Simulates an openeye-toolkits upgrade that renamed one library family:
    the copied binaries that link it and ``_build_info.OPENEYE_EXPECTED_LIBS``
    name ``<family>-99.0.0.0``, which the runtime directory lacks. Because the
    family has a single candidate there, ``_ensure_library_compat`` aliases
    the drifted name to the real library in
    ``$XDG_CACHE_HOME/vallis/openeye-libs/<key>/`` and the extensions load
    from that directory.
    """
    if sys.platform == "darwin":
        tools = ["install_name_tool", "codesign", "otool"]
    elif sys.platform.startswith("linux"):
        tools = ["patchelf", "readelf"]
    else:
        pytest.skip("renaming a dependency needs macOS or Linux")
    missing = [tool for tool in tools if shutil.which(tool) is None]
    if missing:
        pytest.skip(f"not on PATH: {', '.join(missing)}")

    from vallis.chem import _build_info

    if getattr(_build_info, "OPENEYE_LIBRARY_TYPE", "STATIC") != "SHARED":
        pytest.skip("vallis.chem links the static OpenEye libraries")
    source_dir = Path(vallis.chem.__file__).resolve().parent
    # Take the name from the binary, not from _build_info, so a dependency the
    # build failed to record fails the load below instead of skipping.
    core_library = next(
        path for path in source_dir.glob("libvallis_chem.*") if path.suffix in (".so", ".dylib")
    )
    old_name = next(
        (lib for lib in _dependency_names(core_library) if lib.startswith(f"{family}-")),
        None,
    )
    if old_name is None:
        pytest.skip(f"libvallis_chem links no versioned {family}")
    new_name = _drifted_name(old_name)
    assert new_name != old_name

    package_dir = tmp_path / "pkg" / "vallis" / "chem"
    shutil.copytree(source_dir, package_dir, ignore=shutil.ignore_patterns("__pycache__"))
    binaries = [
        *sorted(package_dir.glob("_*_ext.*")),
        *sorted(package_dir.glob("libvallis_chem.*")),
        *sorted(package_dir.glob("libvallis_chem_mmpa_store.*")),
    ]
    binaries = [path for path in binaries if path.suffix in (".so", ".dylib")]
    # Extension names carry an ABI suffix (``_io_ext.abi3.so``), so compare
    # by the part before the first dot. A layout change must fail here rather
    # than skip, or the test would silently stop covering the alias cache.
    stems = sorted(path.name.split(".", 1)[0] for path in binaries)
    assert stems == EXPECTED_BINARY_STEMS, f"unexpected binaries in the copied package: {binaries}"

    for binary in binaries:
        if binary.name.split(".", 1)[0] in renamed_stems:
            _rename_dependency(binary, old_name, new_name)
    build_info_path = package_dir / "_build_info.py"
    build_info_text = build_info_path.read_text()
    recorded = f'"{old_name}"' in build_info_text
    build_info_path.write_text(build_info_text.replace(f'"{old_name}"', f'"{new_name}"'))

    cache_home = tmp_path / "cache"
    env = dict(os.environ)
    env["PYTHONPATH"] = str(tmp_path / "pkg")
    env["XDG_CACHE_HOME"] = str(cache_home)
    completed = subprocess.run(
        [sys.executable, "-c", LOAD_SCRIPT, str(DATA_DIR / "STI_ideal.sdf")],
        capture_output=True,
        text=True,
        env=env,
        cwd=tmp_path,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert recorded, f"OPENEYE_EXPECTED_LIBS does not record {old_name}"

    printed = dict(line.split("=", 1) for line in completed.stdout.splitlines() if "=" in line)
    assert Path(printed["package"]).is_relative_to(package_dir.resolve())
    assert printed["status"]
    extension = Path(printed["extension"])
    assert extension.is_relative_to(cache_home.resolve()), completed.stdout
    assert printed["grid_dims"] == "4,5,6"
    grid_extension = Path(printed["grid_extension"])
    assert grid_extension.is_relative_to(cache_home.resolve()), completed.stdout
    assert printed["desalt_stripped"] == "Halides"
    desalt_extension = Path(printed["desalt_extension"])
    assert desalt_extension.is_relative_to(cache_home.resolve()), completed.stdout
    # One matched pair, recorded in both directions.
    assert printed["mmpa_pairs"] == "2"
    mmpa_extension = Path(printed["mmpa_extension"])
    assert mmpa_extension.is_relative_to(cache_home.resolve()), completed.stdout

    alias = extension.parent / new_name
    assert alias.is_symlink()

    real_libs = [path for root in OPENEYE_PATH for path in (Path(root) / "libs").rglob(old_name)]
    assert len(real_libs) == 1, real_libs
    assert alias.resolve() == real_libs[0].resolve()
