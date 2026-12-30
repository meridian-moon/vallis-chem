"""Shared fixtures and configuration for io Python tests."""

import pytest

pytest.importorskip("openeye.oechem", reason="OpenEye Toolkits not installed")


def _warning_capture_class():
    """Build the OEThrow handler class that keeps every warning message."""
    from openeye import oechem

    class WarningCapture(oechem.OEErrorHandlerImplBase):
        def __init__(self):
            super().__init__()
            self.warnings = []

        def Msg(self, level, message):
            if level == oechem.OEErrorLevel_Warning:
                self.warnings.append(message)

        def CreateCopy(self):
            return WarningCapture().__disown__()

    return WarningCapture


class _StderrWarnings(list):
    """The OEChem warnings seen on stderr so far, read from ``capfd`` on demand."""

    def __init__(self, capfd):
        super().__init__()
        self._capfd = capfd

    def _drain(self):
        err = self._capfd.readouterr().err
        self.extend(line for line in err.splitlines() if line.startswith("Warning:"))

    def __iter__(self):
        self._drain()
        return super().__iter__()

    def __len__(self):
        self._drain()
        return super().__len__()


@pytest.fixture
def oe_warnings(request):
    """Capture the OEChem warnings a test provokes on purpose.

    Yields a list of the warning messages, so the test can assert on them and
    ``pytest -s`` stays quiet. A shared build routes OEThrow to a Python
    handler. A static build links its own copy of OEChem, which that handler
    cannot see, so there the warnings are read from stderr through ``capfd``.
    """
    from openeye import oechem

    from vallis.chem import _io

    if _io._STATIC_LINK:
        yield _StderrWarnings(request.getfixturevalue("capfd"))
        return
    previous = oechem.OEThrow.GetHandlerImpl().CreateCopy()
    handler = _warning_capture_class()()
    oechem.OEThrow.SetHandlerImpl(handler, False)
    try:
        yield handler.warnings
    finally:
        # OEThrow takes ownership of the copy it is given back.
        previous.thisown = False
        oechem.OEThrow.SetHandlerImpl(previous, True)


@pytest.fixture
def aspirin_mol():
    """Create an aspirin molecule (C9H8O4) for testing."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CC(=O)OC1=CC=CC=C1C(=O)O")
    return mol


@pytest.fixture
def ethanol_mol():
    """Create an ethanol molecule (C2H6O) for testing."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CCO")
    return mol


@pytest.fixture
def sdf_file(tmp_path):
    """Write a temp SDF file with 2 molecules and return the path."""
    from openeye import oechem

    path = str(tmp_path / "test.sdf")
    ofs = oechem.oemolostream()
    ofs.open(path)
    ofs.SetFormat(oechem.OEFormat_SDF)

    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CCO")
    mol.SetTitle("ethanol")
    oechem.OEWriteMolecule(ofs, mol)

    mol.Clear()
    oechem.OESmilesToMol(mol, "c1ccccc1")
    mol.SetTitle("benzene")
    oechem.OEWriteMolecule(ofs, mol)

    ofs.close()
    return path


@pytest.fixture
def smi_file(tmp_path):
    """Write a temp SMILES file with 3 molecules and return the path."""
    from openeye import oechem

    path = str(tmp_path / "test.smi")
    ofs = oechem.oemolostream()
    ofs.open(path)
    ofs.SetFormat(oechem.OEFormat_SMI)

    for smi, title in [("CCO", "ethanol"), ("c1ccccc1", "benzene"),
                        ("C", "methane")]:
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, smi)
        mol.SetTitle(title)
        oechem.OEWriteMolecule(ofs, mol)

    ofs.close()
    return path


@pytest.fixture
def cube_file():
    """Path to the single-grid CUBE test file."""
    import pathlib
    return str(pathlib.Path(__file__).parents[2] / "data" / "single_grid.cube")


@pytest.fixture
def mo_cube_file():
    """Path to the 3-orbital MO CUBE test file."""
    import pathlib
    return str(pathlib.Path(__file__).parents[2] / "data" / "mo_3grid.cube")


@pytest.fixture
def h2o_dens_cube_file():
    """Path to the real-world water electron-density CUBE file (40^3 grid)."""
    import pathlib
    return str(pathlib.Path(__file__).parents[2] / "data" / "h2o-dens.cube")


@pytest.fixture
def multiconf_oeb(tmp_path):
    """Write a temp OEB with one 3-conformer molecule; return the path."""
    from openeye import oechem

    path = str(tmp_path / "multiconf.oeb")
    mc = oechem.OEMol()
    oechem.OESmilesToMol(mc, "CCO")
    mc.SetTitle("ethanol_mc")
    oechem.OEAddExplicitHydrogens(mc)
    coords = oechem.OEFloatArray(mc.NumAtoms() * 3)
    mc.GetCoords(coords)
    mc.NewConf(coords)
    mc.NewConf(coords)
    ofs = oechem.oemolostream()
    ofs.open(path)
    oechem.OEWriteMolecule(ofs, mc)
    ofs.close()
    return path


@pytest.fixture
def fchk_file():
    """Path to the real-world Gaussian FCHK test file (HOF, 3 atoms)."""
    import pathlib
    return str(pathlib.Path(__file__).parents[2] / "data" / "example.fchk")


@pytest.fixture
def fchk_min_file():
    """Path to the minimal hand-authored FCHK test file (2 atoms)."""
    import pathlib
    return str(pathlib.Path(__file__).parents[2] / "data" / "fchk_min.fchk")


@pytest.fixture
def fchk_bad_z_file():
    """Path to a malformed FCHK file (atomic number out of range)."""
    import pathlib
    return str(pathlib.Path(__file__).parents[2] / "data" / "fchk_bad_z.fchk")
