"""Build the root suite that ``oehealth check`` runs from suite and assessment names."""

from __future__ import annotations

from collections.abc import Callable, Sequence

import oehealth

__all__ = ["ASSESSMENTS", "ROOT_DESCRIPTION", "ROOT_NAME", "SUITES", "build_root"]

ROOT_NAME = "oehealth"
ROOT_DESCRIPTION = "Assessments chosen on the oehealth command line."

# Each factory takes the completeness severity, which only the missing-atom and
# chain-break checks use; the others ignore it, so one signature serves all.
_Factory = Callable[[int], oehealth.Assessment]


def _missing_atoms(severity: int) -> oehealth.Assessment:
    options = oehealth.MissingAtomOptions()
    options.finding_severity = severity
    return oehealth.MissingAtomAssessment(options)


def _chain_breaks(severity: int) -> oehealth.Assessment:
    options = oehealth.ChainBreakOptions()
    options.finding_severity = severity
    return oehealth.ChainBreakAssessment(options)


SUITES: dict[str, _Factory] = {
    "protein_health": oehealth.make_protein_health_suite,
    "protein_geometry": lambda severity: oehealth.make_protein_geometry_suite(),
    "ligand_geometry": lambda severity: oehealth.make_ligand_geometry_suite(),
}

ASSESSMENTS: dict[str, _Factory] = {
    "atom_integrity": lambda severity: oehealth.AtomIntegrityAssessment(),
    "bond_angles": lambda severity: oehealth.BondAngleAssessment(),
    "bond_lengths": lambda severity: oehealth.BondLengthAssessment(),
    "buried_unsatisfied_hbonds": lambda severity: oehealth.BuriedUnsatisfiedHBondAssessment(),
    "ca_chirality": lambda severity: oehealth.CaChiralityAssessment(),
    "cbeta_deviation": lambda severity: oehealth.CbetaDeviationAssessment(),
    "chain_breaks": _chain_breaks,
    "clashes": lambda severity: oehealth.ClashAssessment(),
    "ligand_bond_lengths": lambda severity: oehealth.LigandBondLengthAssessment(),
    "ligand_planarity": lambda severity: oehealth.LigandPlanarityAssessment(),
    "missing_atoms": _missing_atoms,
    "peptide_omega": lambda severity: oehealth.PeptideOmegaAssessment(),
    "ramachandran": lambda severity: oehealth.RamachandranAssessment(),
    "valence": lambda severity: oehealth.ValenceAssessment(),
}


def build_root(
    suites: Sequence[str], assessments: Sequence[str], completeness_severity: int
) -> oehealth.AssessmentSuite:
    """Build the ``oehealth`` root suite for one run.

    With no names, the root holds protein_health then ligand_geometry.
    Otherwise it holds the named suites in the order given, then the named
    assessments in the order given, each name once.

    :param suites: Suite names, keys of :data:`SUITES`.
    :param assessments: Assessment names, keys of :data:`ASSESSMENTS`.
    :param completeness_severity: ``oehealth.Severity_INFO`` or
        ``oehealth.Severity_WARNING``, for the missing-atom and chain-break checks.
    :returns: The root suite.
    """
    if not suites and not assessments:
        suites = ["protein_health", "ligand_geometry"]
    children = [SUITES[name](completeness_severity) for name in dict.fromkeys(suites)]
    children += [ASSESSMENTS[name](completeness_severity) for name in dict.fromkeys(assessments)]
    return oehealth.AssessmentSuite(ROOT_NAME, ROOT_DESCRIPTION, children)
