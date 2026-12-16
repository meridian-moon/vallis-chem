"""vallis.chem - molecule I/O and molecule health checks on the OpenEye Toolkits.

Importing the package prepares the OpenEye runtime for every extension module
built beside it (see :mod:`vallis.chem._openeye_runtime`), so the modules
``vallis.chem.MolIO`` and ``vallis.chem.MolHealth`` can import their
extensions directly.
"""

from pathlib import Path

from vallis.chem._openeye_runtime import prepare as _prepare

__version__ = "0.1.0"
__version_info__ = (0, 1, 0)

# Extension modules not built yet (or absent from this installation) are
# skipped by prepare.
_prepare(__name__, Path(__file__).parent, ["_MolIO_ext", "_MolHealth_ext"])
