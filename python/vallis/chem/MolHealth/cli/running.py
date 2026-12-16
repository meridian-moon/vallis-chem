"""Build the root suite that ``check`` runs from suite and assessment names.

The tables here are mol_doctor's; vallis-bio's structure_doctor passes its own
tables, holding the protein suites as well, to the same :func:`build_root`.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence

from vallis.chem import MolHealth

__all__ = ["ASSESSMENTS", "DEFAULT_SUITES", "SUITES", "Factory", "build_root"]

# Each factory takes the completeness severity, which only vallis-bio's
# missing-atom and chain-break checks use; the others ignore it, so one
# signature serves both repositories' tables.
Factory = Callable[[int], MolHealth.Assessment]

SUITES: dict[str, Factory] = {
    "ligand_geometry": lambda severity: MolHealth.make_ligand_geometry_suite(),
}

ASSESSMENTS: dict[str, Factory] = {
    "atom_integrity": lambda severity: MolHealth.AtomIntegrityAssessment(),
    "clashes": lambda severity: MolHealth.ClashAssessment(),
    "ligand_bond_lengths": lambda severity: MolHealth.LigandBondLengthAssessment(),
    "ligand_planarity": lambda severity: MolHealth.LigandPlanarityAssessment(),
    "valence": lambda severity: MolHealth.ValenceAssessment(),
}

DEFAULT_SUITES: tuple[str, ...] = ("ligand_geometry",)


def build_root(
    suite_table: Mapping[str, Factory],
    assessment_table: Mapping[str, Factory],
    default_suites: Sequence[str],
    suites: Sequence[str],
    assessments: Sequence[str],
    completeness_severity: int,
    root_name: str,
) -> MolHealth.AssessmentSuite:
    """Build the root suite for one run.

    With no names, the root holds the default suites in order. Otherwise it
    holds the named suites in the order given, then the named assessments in
    the order given, each name once.

    :param suite_table: Suite factories by name.
    :param assessment_table: Single-assessment factories by name.
    :param default_suites: Keys of ``suite_table`` to run when no names are given.
    :param suites: Suite names, keys of ``suite_table``.
    :param assessments: Assessment names, keys of ``assessment_table``.
    :param completeness_severity: ``MolHealth.Severity_INFO`` or
        ``MolHealth.Severity_WARNING``, passed to every factory.
    :param root_name: The program name, used as the root suite's name and in
        its description.
    :returns: The root suite.
    """
    if not suites and not assessments:
        suites = default_suites
    children = [suite_table[name](completeness_severity) for name in dict.fromkeys(suites)]
    children += [
        assessment_table[name](completeness_severity) for name in dict.fromkeys(assessments)
    ]
    return MolHealth.AssessmentSuite(
        root_name, f"Assessments chosen on the {root_name} command line.", children
    )
