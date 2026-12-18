"""Import behavior and public names of ``vallis.chem.select``."""

import subprocess
import sys


def test_import_does_not_load_openeye_runtime_modules():
    """Importing vallis.chem.select imports no openeye module."""
    # A fresh interpreter, because this one has imported openeye already.
    code = (
        "import sys, vallis.chem.select; "
        'print(sorted(m for m in sys.modules if m.startswith("openeye")))'
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    assert result.stdout.strip() == "[]"


def test_all_is_exact():
    """__all__ lists exactly the public names, in order."""
    from vallis.chem import select

    assert select.__all__ == [
        "Selection",
        "Select",
        "ResidueSelector",
        "HasResidueName",
        "HasAtomName",
        "Selector",
        "PredicateType",
        "select",
        "count",
        "parse",
        "selector_set",
        "parse_selector_set",
        "mol_to_selector_set",
        "str_selector_set",
        "get_selector_string",
        "atom_bond_set",
    ]


def test_predicate_type_members():
    """PredicateType has one attribute per C++ enumerator, equal to its SWIG constant."""
    from vallis.chem import _select, select

    names = [
        "AND",
        "OR",
        "NOT",
        "XOR",
        "NAME",
        "RESN",
        "RESI",
        "CHAIN",
        "ELEM",
        "INDEX",
        "ID",
        "ALT",
        "B_FACTOR",
        "FRAGMENT",
        "SECONDARY_STRUCTURE",
        "PROTEIN",
        "LIGAND",
        "WATER",
        "SOLVENT",
        "ORGANIC",
        "BACKBONE",
        "METAL",
        "CAPPING",
        "HEAVY",
        "HYDROGEN",
        "POLAR_HYDROGEN",
        "NONPOLAR_HYDROGEN",
        "BY_RES",
        "BY_CHAIN",
        "AROUND",
        "EXPAND",
        "BEYOND",
        "HELIX",
        "SHEET",
        "TURN",
        "LOOP",
        "ALL_MATCH",
        "NO_MATCH",
    ]
    assert [n for n in vars(select.PredicateType) if n.isupper()] == names
    for n in names:
        assert getattr(select.PredicateType, n) == getattr(_select, f"PredicateType_{n}")
