"""Shared fixtures for the MolHealth Python tests.

No vallis-chem check emits PARTNER atoms or RESIDUE findings, and on plain
crambin none emits a finding at all, so these fixtures supply findings in two
ways: crambin with explicit hydrogens, on which ClashAssessment reports
WARNING contacts, and a hand-built result in the shape of the protein suite's
findings, mirroring ``crambin_result`` in tests/cpp/MolHealth/test_index.cpp.
"""

import pytest


def _atom_named(mol, residue_number, name):
    """Return the atom of a residue with a trimmed name."""
    from openeye import oechem

    for atom in mol.GetAtoms():
        residue = oechem.OEAtomGetResidue(atom)
        if residue.GetResidueNumber() == residue_number and atom.GetName().strip() == name:
            return atom
    raise LookupError(f"no atom {name} in residue {residue_number}")


def _residue_char(value):
    """Return a residue's one-character code, or ``""`` when it is blank."""
    return "" if value in (" ", "\0", "") else value


def _atom_ref(mol, residue_number, name, role=None):
    """Return an AtomRef to a real atom of ``mol``, as the C++ checks build it.

    annotate_molecule and the viewer compare every field with the molecule, so
    the reference copies them from the atom exactly as ``make_atom_ref`` does.
    """
    from openeye import oechem

    from vallis.chem import MolHealth

    atom = _atom_named(mol, residue_number, name)
    residue = oechem.OEAtomGetResidue(atom)
    ref = MolHealth.AtomRef()
    ref.atom_idx = atom.GetIdx()
    ref.atom_name = atom.GetName().strip()
    ref.residue_name = residue.GetName().strip()
    ref.chain_id = residue.GetExtChainID().strip()
    ref.residue_number = residue.GetResidueNumber()
    ref.insert_code = _residue_char(residue.GetInsertCode())
    ref.alt_loc = _residue_char(residue.GetAlternateLocation())
    ref.role = MolHealth.AtomRole_SUBJECT if role is None else role
    return ref


def _finding(code, severity, atoms, kind=None):
    """Return a Finding with the given code, severity, atoms and kind."""
    from vallis.chem import MolHealth

    finding = MolHealth.Finding()
    finding.code = code
    finding.severity = severity
    finding.atoms = atoms
    finding.kind = MolHealth.FindingKind_ATOM if kind is None else kind
    return finding


def _result(name, status, findings=(), children=()):
    """Return an AssessmentResult node."""
    from vallis.chem import MolHealth

    result = MolHealth.AssessmentResult()
    result.assessment = name
    result.status = status
    result.findings = list(findings)
    result.children = list(children)
    return result


def build_crambin_result(mol, missing_atoms=False):
    """Return a hand-built result on crambin in the shape of the protein suite's findings.

    CYS 4 O is only ever a PARTNER; ALA 45 N is the subject of an angle finding
    and a buried finding; TYR 29 N has an INFO finding of its own while other
    TYR 29 atoms have a WARNING; ALA 45 C is in no finding. With
    ``missing_atoms``, a RESIDUE finding whose only atom is ARG 10 N as CONTEXT
    is added, as the missing-atom check reports a truncated ARG 10.

    :param mol: Crambin, or a copy of it with the referenced atoms intact.
    :param missing_atoms: Whether to add the ARG 10 missing-atoms finding.
    :returns: A suite-shaped result whose children are ``bond_angles``,
        optionally ``missing_atoms``, and ``buried_unsatisfied_hbonds``.
    """
    from vallis.chem import MolHealth

    warning = MolHealth.Severity_WARNING
    partner = MolHealth.AtomRole_PARTNER
    angles = _result(
        "bond_angles",
        MolHealth.Status_WARN,
        [
            _finding(
                "bond_angle_outlier",
                warning,
                [_atom_ref(mol, 29, "CA"), _atom_ref(mol, 29, "CB"), _atom_ref(mol, 29, "CG")],
                MolHealth.FindingKind_ANGLE,
            ),
            _finding(
                "bond_angle_outlier",
                warning,
                [_atom_ref(mol, 44, "C"), _atom_ref(mol, 45, "N"), _atom_ref(mol, 45, "CA")],
                MolHealth.FindingKind_ANGLE,
            ),
        ],
    )
    buried = _result(
        "buried_unsatisfied_hbonds",
        MolHealth.Status_WARN,
        [
            _finding(
                "buried_highly_unsatisfied",
                warning,
                [_atom_ref(mol, 6, "N"), _atom_ref(mol, 4, "O", partner)],
            ),
            _finding("buried_unsatisfied", MolHealth.Severity_INFO, [_atom_ref(mol, 29, "N")]),
            _finding(
                "buried_highly_unsatisfied",
                warning,
                [_atom_ref(mol, 45, "N"), _atom_ref(mol, 4, "O", partner)],
            ),
        ],
    )
    children = [angles]
    if missing_atoms:
        missing = _finding(
            "missing_atoms",
            warning,
            [_atom_ref(mol, 10, "N", MolHealth.AtomRole_CONTEXT)],
            MolHealth.FindingKind_RESIDUE,
        )
        children.append(_result("missing_atoms", MolHealth.Status_WARN, [missing]))
    children.append(buried)
    return _result("hand_built", MolHealth.Status_WARN, children=children)


@pytest.fixture
def crambin_result():
    """Return :func:`build_crambin_result`, which builds the hand-built result for a molecule."""
    return build_crambin_result


@pytest.fixture
def atom_ref():
    """Return a factory for an AtomRef to a named atom of a residue in a molecule."""
    return _atom_ref


@pytest.fixture
def crambin_with_hydrogens(crambin):
    """Crambin with explicit hydrogens, on which ClashAssessment reports 18 WARNING contacts."""
    from openeye import oechem

    oechem.OEAddExplicitHydrogens(crambin)
    return crambin
