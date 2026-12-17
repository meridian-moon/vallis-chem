"""Draw MolHealth findings in cnotebook's 3D viewer and in 2D depictions.

Install the optional dependencies with ``pip install "vallis-chem[view]"``.
"""

from __future__ import annotations

import re
import warnings
import weakref
from collections import defaultdict
from collections.abc import Iterable

try:
    from cnotebook import C3D
    from cnotebook.core.convert import convert_molecule
except ImportError as error:
    raise ImportError(
        'vallis.chem.MolHealth.view needs cnotebook; install it with: '
        'pip install "vallis-chem[view]"'
    ) from error

from openeye import oechem, oedepict

from vallis.chem import MolHealth

__all__ = ["SEVERITY_COLORS", "depict_2d", "show_3d"]

SEVERITY_COLORS: dict[int, str] = {
    MolHealth.Severity_INFO: "#4C78A8",
    MolHealth.Severity_WARNING: "#F58518",
    MolHealth.Severity_ERROR: "#E45756",
}

# Severities in drawing order, so that a later (worse) colour wins on an atom.
_SEVERITY_ORDER = (MolHealth.Severity_INFO, MolHealth.Severity_WARNING, MolHealth.Severity_ERROR)

# Five columns hold the serial of a PDB atom record.
_MAX_PDB_ATOMS = 99_999

_UNSAFE_ENTRY_CHARS = re.compile(r"[^A-Za-z0-9_.-]")

# OEChem writes a residue number wider than four columns (10000, -1000) into the
# insertion-code column and the blank column after it, so the number is read
# from columns 23-30, up to an insertion code, instead of the fixed 23-26.
_RESIDUE_NUMBER = re.compile(r"\s*(-?\d+)")

# Entry names each viewer has been given by show_3d. C3D renames a repeated entry
# without saying so, and selections would then name the wrong entry.
_ENTRIES: weakref.WeakKeyDictionary[C3D, set[str]] = weakref.WeakKeyDictionary()

# (chain, residue number, insertion code)
_ResidueKey = tuple[str, int, str]
# (atom name, residue number, alternate location) of one PDB record
_Record = tuple[str, int, str]


def _findings(result: MolHealth.AssessmentResult, min_severity: int) -> list[MolHealth.Finding]:
    """Return the findings of a result tree at or above a severity, depth first."""
    return [
        located.finding
        for located in MolHealth.FindingIndex(result).Findings()
        if located.finding.severity >= min_severity
    ]


def _entry_name(name: str | None, mol: oechem.OEMolBase) -> str:
    """Return an entry name the selection language accepts unquoted."""
    entry = _UNSAFE_ENTRY_CHARS.sub("_", name or mol.GetTitle() or "structure")
    return entry or "structure"


def _residue_key_of(atom: oechem.OEAtomBase) -> _ResidueKey:
    residue = oechem.OEAtomGetResidue(atom)
    return (
        residue.GetExtChainID().strip(),
        residue.GetResidueNumber(),
        residue.GetInsertCode().strip(),
    )


def _pdb_records(text: str) -> dict[int, _Record]:
    """Map the serial of each ATOM and HETATM record to what the record holds."""
    records: dict[int, _Record] = {}
    for line in text.splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            try:
                residue_number = _RESIDUE_NUMBER.match(line, 22, 30)
                if residue_number is None:
                    raise ValueError(line[22:30])
                records[int(line[6:11])] = (
                    line[12:16].strip(),
                    int(residue_number.group(1)),
                    line[16:17].strip(),
                )
            except ValueError as error:
                # Second check only: show_3d rejects such a structure by atom count,
                # because OEChem shifts the columns of a record past serial 99,999
                # instead of filling them, and the shifted text can still parse.
                raise ValueError(
                    "cannot locate findings in a structure of more than 99,999 atoms: "
                    f"its PDB text has an overflowing column ({line[:26]!r})"
                ) from error
    return records


def _serials(numbered: oechem.OEMolBase) -> dict[int, tuple[int, _Record | None]]:
    """Map each 0-based atom position of the molecule to its serial in cnotebook's text.

    Positions count atoms in the order of the molecule ``numbered`` was copied
    from. The copy's atoms were given serials 1 to N in that order (see
    ``_numbered_copy``), so position p has serial p + 1 without matching
    identifiers. Neither the copy's atom indices nor its current atom order are
    used, because OEChem's PDB writer reorders the copy's atoms in place. The
    PDB text is read only to confirm that a record with that serial is there and
    to learn what it holds; chains are never compared, because a PDB record keeps
    one character of an extended chain id. In SDF text, which is written without
    reordering, an atom's serial is its 0-based position, and the value holds no
    record.
    """
    data = convert_molecule(numbered, generate_3d=False)
    count = numbered.NumAtoms()
    if data.format != "pdb":
        return {position: (position, None) for position in range(count)}
    records = _pdb_records(data.data)
    return {
        serial - 1: (serial, records[serial]) for serial in range(1, count + 1) if serial in records
    }


def _numbered_copy(mol: oechem.OEMolBase) -> oechem.OEGraphMol:
    """Return a copy of mol whose atoms carry serial numbers 1 to N in atom order.

    OEChem's PDB writer writes each atom's stored serial number, which is 0 for
    atoms made in memory and repeats for copied records, and an ``index`` term
    selects every atom with that serial. Renumbering a copy makes each serial
    name one atom without changing the caller's molecule.
    """
    copy = oechem.OEGraphMol(mol)
    for serial, atom in enumerate(copy.GetAtoms(), start=1):
        residue = oechem.OEAtomGetResidue(atom)
        residue.SetSerialNumber(serial)
        oechem.OEAtomSetResidue(atom, residue)
    return copy


def _selection(entry: str, serials: Iterable[int]) -> str:
    terms = " or ".join(f"index {serial}" for serial in sorted(set(serials)))
    return f"entry {entry} and ({terms})"


def _points_molecule(points: list[MolHealth.Point], title: str) -> oechem.OEGraphMol:
    """Return a molecule with one unbonded atom at each point."""
    mol = oechem.OEGraphMol()
    mol.SetTitle(title)
    for point in points:
        atom = mol.NewAtom(oechem.OEElemNo_C)
        atom.SetName(point.name)
        mol.SetCoords(atom, oechem.OEFloatArray([point.x, point.y, point.z]))
    mol.SetDimension(3)
    return mol


def show_3d(
    mol: oechem.OEMolBase,
    result: MolHealth.AssessmentResult,
    *,
    min_severity: int = MolHealth.Severity_INFO,
    viewer: C3D | None = None,
    name: str | None = None,
) -> C3D:
    """Draw the findings of a result on its molecule in a cnotebook 3D viewer.

    The molecule is added as one entry, the residues holding any referenced atom
    are shown as sticks and the rest of a protein as cartoon, and subject atoms
    are coloured by severity (worst on top). Contacts and links are joined by a
    dashed distance, as are buried atoms and their partners. Residue findings are
    labelled, and named points (such as ``ideal_cb``) are added as a second
    entry, ``<entry>_points``, of small spheres.

    :param mol: The molecule the result was computed on.
    :param result: An assessment or suite result.
    :param min_severity: Draw only findings at or above this severity.
    :param viewer: A viewer to add to. Give a ``name`` for which neither
        ``<name>`` nor ``<name>_points`` is already an entry in it.
    :param name: Entry name; defaults to the molecule's title, then
        ``"structure"``. Characters outside ``A-Z a-z 0-9 _ . -`` become ``_``.
    :returns: The viewer, still open to further changes.
    :raises ValueError: If an earlier ``show_3d`` call on this viewer used the
        entry name or its points entry name, or if the molecule is sent as PDB
        text and has more than 99,999 atoms.
    """
    viewer = C3D() if viewer is None else viewer
    entry = _entry_name(name, mol)
    names = {entry, f"{entry}_points"}
    # cnotebook sends PDB text, which the cartoon style needs, only for more than
    # one standard amino-acid atom.
    is_protein = oechem.OECount(mol, oechem.OEIsStandardAminoAcid()) > 1
    if is_protein and mol.NumAtoms() > _MAX_PDB_ATOMS:
        raise ValueError(
            f"cannot locate findings in a structure of more than {_MAX_PDB_ATOMS:,} atoms: "
            f"the PDB text sent to the viewer has no serial for atom {_MAX_PDB_ATOMS + 1:,}"
        )
    used = _ENTRIES.setdefault(viewer, set())
    if names & used:
        raise ValueError(
            f"entry {entry!r} or {entry + '_points'!r} was already added to this viewer; "
            "pass a different name"
        )

    numbered = _numbered_copy(mol)
    viewer.add_molecule(numbered, name=entry, generate_3d=False)
    # Reserved only now, so a failed add leaves the name free for a retry.
    used |= names
    findings = _findings(result, min_severity)
    serial_of = _serials(numbered)
    position_of = {atom.GetIdx(): position for position, atom in enumerate(mol.GetAtoms())}

    unmatched = 0

    def serial(ref: MolHealth.AtomRef) -> int | None:
        nonlocal unmatched
        found = serial_of.get(position_of.get(ref.atom_idx, -1))
        record = None if found is None else found[1]
        # A record that does not hold the referenced atom (name, residue number
        # and alternate location) means the result came from another molecule.
        # 3Dmol.js reads only blank and "A" alternate locations from PDB text, so
        # an atom of any other conformer is not in the viewer. OEChem writes an
        # unnamed atom's element symbol as its PDB name, so the name of an unnamed
        # reference is not compared.
        if (
            found is None
            or (
                record is not None
                and (
                    (ref.atom_name != "" and record[0] != ref.atom_name)
                    or record[1:] != (ref.residue_number, ref.alt_loc)
                )
            )
            or (record is not None and ref.alt_loc not in ("", "A"))
        ):
            unmatched += 1
            return None
        return found[0]

    referenced: set[int] = set()
    residues: set[_ResidueKey] = set()
    colored: dict[int, set[int]] = defaultdict(set)
    distances: list[tuple[int, int]] = []
    labels: list[tuple[int, str]] = []
    points: list[MolHealth.Point] = []
    for finding in findings:
        mapped = [(ref, serial(ref)) for ref in finding.atoms]
        for ref, number in mapped:
            if number is None:
                continue
            referenced.add(number)
            residues.add((ref.chain_id, ref.residue_number, ref.insert_code))
            if ref.role == MolHealth.AtomRole_SUBJECT:
                colored[finding.severity].add(number)
        kind = finding.kind
        numbers = [number for _, number in mapped]
        if kind in (MolHealth.FindingKind_CONTACT, MolHealth.FindingKind_LINK):
            ends = [number for number in numbers if number is not None]
            if len(numbers) == 2 and len(ends) == 2:
                distances.append((ends[0], ends[1]))
        elif kind == MolHealth.FindingKind_ATOM:
            subject = next(
                (n for r, n in mapped if r.role == MolHealth.AtomRole_SUBJECT and n is not None),
                None,
            )
            partner = next(
                (n for r, n in mapped if r.role == MolHealth.AtomRole_PARTNER and n is not None),
                None,
            )
            if subject is not None and partner is not None:
                distances.append((subject, partner))
        elif kind == MolHealth.FindingKind_RESIDUE:
            anchor = next((n for r, n in mapped if r.atom_name == "CA" and n is not None), None)
            if anchor is None:
                anchor = numbers[0] if numbers else None
            if anchor is not None and finding.atoms:
                first = finding.atoms[0]
                text = f"{first.residue_name}{first.residue_number}{first.insert_code}"
                if finding.code == "missing_atoms":
                    text += " missing " + ", ".join(finding.missing_atom_names)
                elif finding.code == "ramachandran_outlier":
                    text += " Ramachandran outlier"
                labels.append((anchor, text))
        points.extend(finding.points)

    if unmatched:
        warnings.warn(
            f"{unmatched} atom reference(s) matched no atom in the viewer and are not drawn",
            stacklevel=2,
        )

    if is_protein:
        viewer.add_style("cartoon", f"entry {entry}")
        residue_serials = [
            found[0]
            for position, atom in enumerate(mol.GetAtoms())
            if _residue_key_of(atom) in residues and (found := serial_of.get(position)) is not None
        ]
        if residue_serials:
            viewer.add_style("stick", _selection(entry, residue_serials))
    else:
        viewer.add_style("stick", f"entry {entry}")
    for severity in _SEVERITY_ORDER:
        if colored[severity]:
            viewer.set_color(_selection(entry, colored[severity]), SEVERITY_COLORS[severity])
    for first_serial, second_serial in distances:
        viewer.measure_distance(
            _selection(entry, [first_serial]), _selection(entry, [second_serial])
        )
    for anchor, text in labels:
        viewer.label_residues(_selection(entry, [anchor]), text)
    if points:
        viewer.add_molecule(
            _points_molecule(points, f"{entry}_points"), name=f"{entry}_points", generate_3d=False
        )
        viewer.add_style({"sphere": {"radius": 0.3}}, f"entry {entry}_points")
    if referenced:
        viewer.zoom_to(_selection(entry, referenced))
    return viewer


def _subset(
    mol: oechem.OEMolBase, residue: tuple[str, int] | tuple[str, int, str] | None
) -> tuple[oechem.OEGraphMol, dict[int, oechem.OEAtomBase]]:
    """Return a copy of mol, or of one residue, and a map from atom index in mol
    to the copied atom.
    """
    if residue is None:
        if oechem.OECount(mol, oechem.OEIsStandardAminoAcid()) > 0:
            raise ValueError(
                "mol contains amino-acid residues; pass residue=(chain_id, residue_number) "
                "to depict one residue"
            )
        key = None
    else:
        key = (residue[0], residue[1], residue[2] if len(residue) == 3 else "")
    depicted = oechem.OEGraphMol(mol)
    atom_of: dict[int, oechem.OEAtomBase] = {}
    # A copy keeps the atom order of mol, so positions pair the atoms up.
    for atom, copied in zip(list(mol.GetAtoms()), list(depicted.GetAtoms()), strict=True):
        if key is None or _residue_key_of(atom) == key:
            atom_of[atom.GetIdx()] = copied
        else:
            depicted.DeleteAtom(copied)
    if not atom_of:
        raise ValueError(f"no residue {residue!r} in mol")
    return depicted, atom_of


def _color(severity: int) -> oechem.OEColor:
    hex_color = SEVERITY_COLORS[severity].lstrip("#")
    red, green, blue = (int(hex_color[i : i + 2], 16) for i in (0, 2, 4))
    return oechem.OEColor(red, green, blue)


def depict_2d(
    mol: oechem.OEMolBase,
    result: MolHealth.AssessmentResult,
    *,
    residue: tuple[str, int] | tuple[str, int, str] | None = None,
    min_severity: int = MolHealth.Severity_INFO,
    width: float = 400,
    height: float = 300,
) -> oedepict.OE2DMolDisplay:
    """Depict a small molecule, or one residue of a complex, with its findings.

    Bond findings highlight their bond, group findings their atoms and the bonds
    between them, and atom findings their atom, each in its severity's colour
    (worst on top). A finding is drawn when all of its subject atoms are
    depicted. The molecule is not changed.

    :param mol: The molecule the result was computed on.
    :param result: An assessment or suite result.
    :param residue: ``(chain_id, residue_number)`` or
        ``(chain_id, residue_number, insert_code)`` of the residue to depict;
        required when mol contains amino-acid residues.
    :param min_severity: Draw only findings at or above this severity.
    :param width: Image width.
    :param height: Image height.
    :returns: The display, ready for ``oedepict.OERenderMolecule``.
    :raises ValueError: If mol contains amino-acid residues and no residue is
        given, or the residue is not in mol.
    """
    depicted, atom_of = _subset(mol, residue)
    oedepict.OEPrepareDepiction(depicted)
    opts = oedepict.OE2DMolDisplayOptions(width, height, oedepict.OEScale_AutoScale)
    display = oedepict.OE2DMolDisplay(depicted, opts)
    # The display refers to the molecule rather than copying it, and rendering a
    # display whose molecule was collected hangs, so the display keeps it alive.
    display._molhealth_molecule = depicted
    findings = _findings(result, min_severity)
    for severity in _SEVERITY_ORDER:
        for finding in findings:
            if finding.severity != severity:
                continue
            subjects = [ref for ref in finding.atoms if ref.role == MolHealth.AtomRole_SUBJECT]
            if not subjects or any(ref.atom_idx not in atom_of for ref in subjects):
                continue
            atoms = [atom_of[ref.atom_idx] for ref in subjects]
            highlight = oechem.OEAtomBondSet()
            if finding.kind == MolHealth.FindingKind_BOND and len(atoms) == 2:
                bond = depicted.GetBond(atoms[0], atoms[1])
                if bond is not None:
                    highlight.AddBond(bond)
                    highlight.AddAtoms(atoms)
            elif finding.kind == MolHealth.FindingKind_GROUP:
                highlight.AddAtoms(atoms)
                for i, first in enumerate(atoms):
                    for second in atoms[i + 1 :]:
                        bond = depicted.GetBond(first, second)
                        if bond is not None:
                            highlight.AddBond(bond)
            elif finding.kind == MolHealth.FindingKind_ATOM:
                highlight.AddAtom(atoms[0])
            else:
                continue
            oedepict.OEAddHighlighting(
                display, _color(severity), oedepict.OEHighlightStyle_BallAndStick, highlight
            )
    return display
