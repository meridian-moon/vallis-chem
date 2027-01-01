"""vallis.chem - molecule I/O, health, fingerprints, descriptors, similarity and MMPA on OpenEye.

Importing the package prepares the OpenEye runtime for every extension module
built beside it (see :mod:`vallis.chem._openeye_runtime`), so the modules
``vallis.chem.io``, ``vallis.chem.health``, ``vallis.chem.select``,
``vallis.chem.annotation``, ``vallis.chem.fingerprint``,
``vallis.chem.descriptor``, ``vallis.chem.similarity``, ``vallis.chem.grid``,
``vallis.chem.desalt``, ``vallis.chem.geometry``, ``vallis.chem.hierarchy``,
``vallis.chem.distance``, ``vallis.chem.cluster`` and ``vallis.chem.mmpa`` import
their extensions directly.
"""

from pathlib import Path

from vallis.chem._build import BuildError as BuildError
from vallis.chem._openeye_runtime import prepare as _prepare

__version__ = "0.12.0"
__version_info__ = (0, 12, 0)

# Extension modules not built yet (or absent from this installation) are
# skipped by prepare.
_prepare(
    __name__,
    Path(__file__).parent,
    [
        "_io_ext",
        "_health_ext",
        "_select_ext",
        "_annotation_ext",
        "_fingerprint_ext",
        "_descriptor_ext",
        "_similarity_ext",
        "_grid_ext",
        "_desalt_ext",
        "_geometry_ext",
        "_hierarchy_ext",
        "_distance_ext",
        "_cluster_ext",
        "_mmpa_ext",
    ],
)

# The build SDK that downstream packages (vallis-bio) compile against. Read at
# call time by the helpers below, so tests can point it elsewhere.
_PACKAGE_DIR = Path(__file__).resolve().parent
_SDK_ROOT = _PACKAGE_DIR / "_sdk"


def _sdk_subdir(name: str) -> str:
    path = _SDK_ROOT / name
    if not path.is_dir():
        raise FileNotFoundError(
            f"vallis-chem SDK not found at {path}; "
            "build vallis-chem (cmake --build) before using it"
        )
    return str(path)


def get_include() -> str:
    """Return the directory holding vallis-chem's public C++ headers.

    Add it to a compiler's include path to ``#include <vallis/chem/...>``.

    :returns: Absolute path of the SDK's ``include`` directory.
    :raises FileNotFoundError: When vallis-chem has not been built.
    """
    return _sdk_subdir("include")


def get_swig_dir() -> str:
    """Return the directory holding vallis-chem's SWIG interface files.

    Pass it to SWIG with ``-I`` to ``%import "health.i"`` and friends.

    :returns: Absolute path of the SDK's ``swig`` directory.
    :raises FileNotFoundError: When vallis-chem has not been built.
    """
    return _sdk_subdir("swig")


def get_cmake_dir() -> str:
    """Return the directory holding ``VallisChemConfig.cmake``.

    Use it as ``VallisChem_DIR`` (or a ``find_package`` ``PATHS`` entry) to
    import the target ``VallisChem::vallis_chem``.

    :returns: Absolute path of the SDK's ``cmake`` directory.
    :raises FileNotFoundError: When vallis-chem has not been built.
    """
    return _sdk_subdir("cmake")


def get_library_dir() -> str:
    """Return the directory holding the shared library ``libvallis_chem``.

    :returns: Absolute path of the installed ``vallis.chem`` package.
    """
    return str(_PACKAGE_DIR)
