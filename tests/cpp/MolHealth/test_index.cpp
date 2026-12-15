#include <gtest/gtest.h>

#include "oehealth/oehealth.h"
#include "test_helpers.h"

#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace OEHEALTH::test {

namespace {

AtomRef ref(unsigned int atom_idx, int residue_number, AtomRole role = AtomRole::SUBJECT,
            const std::string& insert_code = "") {
    AtomRef atom;
    atom.atom_idx = atom_idx;
    atom.atom_name = "CA";
    atom.residue_name = "ALA";
    atom.chain_id = "A";
    atom.residue_number = residue_number;
    atom.insert_code = insert_code;
    atom.role = role;
    return atom;
}

Finding finding(const std::string& code, Severity severity, std::vector<AtomRef> atoms,
                FindingKind kind = FindingKind::ATOM) {
    Finding result;
    result.code = code;
    result.severity = severity;
    result.atoms = std::move(atoms);
    result.kind = kind;
    return result;
}

std::vector<std::string> codes(const std::vector<LocatedFinding>& found) {
    std::vector<std::string> names;
    for (const LocatedFinding& located : found) {
        names.push_back(located.assessment + ":" + located.finding.code);
    }
    return names;
}

/// Crambin with ARG 10 cut back to CD and residue 25 removed: one missing_atoms
/// finding, whose only atom is ARG 10 N as CONTEXT, and one chain break.
void read_damaged_crambin(OEChem::OEGraphMol& mol) {
    read_crambin(mol);
    for (const char* name : {"CZ", "NH1", "NH2"}) {
        delete_atom(mol, 10, name);
    }
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (OEChem::OEAtomGetResidue(atom).GetResidueNumber() == 25) {
            mol.DeleteAtom(atom);
        }
    }
    OEChem::OEAssignMDLHydrogens(mol);
}

std::vector<unsigned int> atom_indices(const std::vector<AtomSeverity>& severities) {
    std::vector<unsigned int> indices;
    for (const AtomSeverity& entry : severities) {
        indices.push_back(entry.atom.atom_idx);
    }
    return indices;
}

int severity_tag_of(const OEChem::OEAtomBase* atom) {
    return atom->GetIntData(OESystem::OEGetTag("oehealth_severity"));
}

bool has_codes(const OEChem::OEAtomBase* atom) {
    return atom->HasData(OESystem::OEGetTag("oehealth_codes"));
}

std::string codes_tag_of(const OEChem::OEAtomBase* atom) {
    return atom->GetStringData(OESystem::OEGetTag("oehealth_codes"));
}

float bfactor_of(const OEChem::OEAtomBase* atom) {
    return OEChem::OEAtomGetResidue(atom).GetBFactor();
}

std::vector<int> residue_numbers(const std::vector<ResidueSeverity>& severities) {
    std::vector<int> numbers;
    for (const ResidueSeverity& entry : severities) {
        numbers.push_back(entry.residue_number);
    }
    return numbers;
}

} // namespace

TEST(FindingIndex, FindingsAreDepthFirst) {
    AssessmentResult grandchild;
    grandchild.assessment = "grandchild";
    grandchild.findings = {finding("g", Severity::INFO, {ref(4, 4)})};
    AssessmentResult first;
    first.assessment = "first";
    first.findings = {finding("f", Severity::INFO, {ref(2, 2)})};
    first.children = {grandchild};
    AssessmentResult second;
    second.assessment = "second";
    second.findings = {finding("s", Severity::INFO, {ref(3, 3)})};
    AssessmentResult root;
    root.assessment = "root";
    root.findings = {finding("r", Severity::INFO, {ref(1, 1)})};
    root.children = {first, second};

    const FindingIndex index(root);
    EXPECT_EQ(codes(index.Findings()),
              (std::vector<std::string>{"root:r", "first:f", "grandchild:g", "second:s"}));
}

TEST(FindingIndex, OutlivesTheResult) {
    std::unique_ptr<FindingIndex> index;
    {
        AssessmentResult result;
        result.assessment = "temporary";
        result.findings = {finding("t", Severity::ERROR, {ref(7, 7)})};
        index = std::make_unique<FindingIndex>(result);
    }
    ASSERT_EQ(index->Findings().size(), 1U);
    EXPECT_EQ(index->Findings()[0].finding.atoms[0].atom_idx, 7U);
}

TEST(FindingIndex, CrambinForAtomFindsAPartner) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const FindingIndex index(make_protein_health_suite()->Run(mol));
    // bond_lengths 2, bond_angles 3, buried_unsatisfied_hbonds 5.
    ASSERT_EQ(index.Findings().size(), 10U);
    EXPECT_EQ(index.Findings()[0].assessment, "bond_lengths");
    EXPECT_EQ(index.Findings()[9].assessment, "buried_unsatisfied_hbonds");
    // CYS 4 O is the PARTNER of the buried SER 6 N and ALA 45 N, and no subject.
    const std::vector<LocatedFinding> found = index.ForAtom(find_atom(mol, 4, "O")->GetIdx());
    ASSERT_EQ(found.size(), 2U);
    EXPECT_EQ(found[0].finding.atoms[0].residue_number, 6);
    EXPECT_EQ(found[1].finding.atoms[0].residue_number, 45);
    // ALA 45 N is the subject of a bond angle and a buried finding, in index
    // order.
    EXPECT_EQ(codes(index.ForAtom(find_atom(mol, 45, "N")->GetIdx())),
              (std::vector<std::string>{"bond_angles:bond_angle_outlier",
                                        "buried_unsatisfied_hbonds:buried_highly_unsatisfied"}));
    EXPECT_TRUE(index.ForAtom(find_atom(mol, 45, "C")->GetIdx()).empty());
}

TEST(FindingIndex, CrambinForResidue) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const FindingIndex index(make_protein_health_suite()->Run(mol));
    // CYS 4 holds only partner atoms, which ForResidue counts in any role.
    EXPECT_EQ(index.ForResidue("A", 4).size(), 2U);
    EXPECT_EQ(codes(index.ForResidue("A", 45)),
              (std::vector<std::string>{"bond_angles:bond_angle_outlier",
                                        "buried_unsatisfied_hbonds:buried_highly_unsatisfied"}));
    EXPECT_TRUE(index.ForResidue("B", 45).empty());
    EXPECT_TRUE(index.ForResidue("A", 1).empty());
}

TEST(FindingIndex, ForResidueComparesTheInsertionCode) {
    AssessmentResult result;
    result.assessment = "test";
    result.findings = {finding("plain", Severity::INFO, {ref(1, 52)}),
                       finding("inserted", Severity::INFO, {ref(2, 52, AtomRole::SUBJECT, "A")})};
    const FindingIndex index(result);
    EXPECT_EQ(codes(index.ForResidue("A", 52)), (std::vector<std::string>{"test:plain"}));
    EXPECT_EQ(codes(index.ForResidue("A", 52, "A")), (std::vector<std::string>{"test:inserted"}));
    EXPECT_TRUE(index.ForResidue("A", 52, "B").empty());
}

TEST(FindingIndex, SeveritiesCountSubjectsAndResidueFindings) {
    AssessmentResult result;
    result.assessment = "test";
    result.findings = {
        // Atom 1 is a subject twice; the worse severity wins. Atom 2 is context.
        finding("warn", Severity::WARNING, {ref(1, 1), ref(2, 2, AtomRole::CONTEXT)}),
        finding("err", Severity::ERROR, {ref(1, 1)}),
        // A partner's residue is not counted.
        finding("buried", Severity::INFO, {ref(3, 3), ref(9, 9, AtomRole::PARTNER)}),
        // A RESIDUE finding counts its residue even through a CONTEXT atom.
        finding("missing", Severity::WARNING, {ref(5, 5, AtomRole::CONTEXT)}, FindingKind::RESIDUE),
    };
    const FindingIndex index(result);

    const std::vector<AtomSeverity> atoms = index.AtomSeverities();
    EXPECT_EQ(atom_indices(atoms), (std::vector<unsigned int>{1, 3}));
    EXPECT_EQ(atoms[0].severity, Severity::ERROR);
    EXPECT_EQ(atoms[0].atom.role, AtomRole::SUBJECT);
    EXPECT_EQ(atoms[1].severity, Severity::INFO);

    const std::vector<ResidueSeverity> residues = index.ResidueSeverities();
    EXPECT_EQ(residue_numbers(residues), (std::vector<int>{1, 3, 5}));
    EXPECT_EQ(residues[0].severity, Severity::ERROR);
    EXPECT_EQ(residues[0].residue_name, "ALA");
    EXPECT_EQ(residues[0].chain_id, "A");
    EXPECT_EQ(residues[1].severity, Severity::INFO);
    EXPECT_EQ(residues[2].severity, Severity::WARNING);
}

TEST(FindingIndex, ResidueSeveritiesSortByChainNumberAndInsertion) {
    AtomRef b1 = ref(1, 1);
    b1.chain_id = "B";
    AssessmentResult result;
    result.assessment = "test";
    result.findings = {finding("x", Severity::INFO,
                               {b1, ref(2, 10, AtomRole::SUBJECT, "A"), ref(3, 10), ref(4, 2)})};
    const std::vector<ResidueSeverity> residues = FindingIndex(result).ResidueSeverities();
    ASSERT_EQ(residues.size(), 4U);
    EXPECT_EQ(residues[0].residue_number, 2);
    EXPECT_EQ(residues[1].residue_number, 10);
    EXPECT_EQ(residues[1].insert_code, "");
    EXPECT_EQ(residues[2].insert_code, "A");
    EXPECT_EQ(residues[3].chain_id, "B");
}

TEST(FindingIndex, CrambinSeverities) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const FindingIndex index(make_protein_health_suite()->Run(mol));
    const std::vector<AtomSeverity> atoms = index.AtomSeverities();
    // Seven bond and angle atoms (ALA 45 N counted once) and five buried atoms;
    // the partners CYS 4 O, SER 6 O and ASN 46 N are not listed.
    EXPECT_EQ(atom_indices(atoms),
              (std::vector<unsigned int>{33, 47, 66, 67, 69, 166, 167, 204, 205, 206, 260, 261, 269,
                                         304, 313, 314, 317}));
    for (const AtomSeverity& entry : atoms) {
        EXPECT_EQ(entry.severity, Severity::WARNING);
    }
    EXPECT_EQ(residue_numbers(index.ResidueSeverities()),
              (std::vector<int>{6, 8, 10, 23, 29, 37, 39, 44, 45}));
}

TEST(FindingIndex, DamagedCrambinSeveritiesIncludeTheMissingAtomsResidue) {
    OEChem::OEGraphMol mol;
    read_damaged_crambin(mol);
    const FindingIndex index(make_protein_health_suite()->Run(mol));
    const unsigned int arg10_n = find_atom(mol, 10, "N")->GetIdx();
    const std::vector<AtomSeverity> atoms = index.AtomSeverities();
    for (const AtomSeverity& entry : atoms) {
        EXPECT_NE(entry.atom.atom_idx, arg10_n) << "ARG 10 N is only context";
    }
    const std::vector<ResidueSeverity> residues = index.ResidueSeverities();
    EXPECT_EQ(residue_numbers(residues),
              (std::vector<int>{6, 8, 10, 23, 24, 26, 29, 37, 39, 44, 45}));
    std::map<int, Severity> by_number;
    for (const ResidueSeverity& entry : residues) {
        by_number[entry.residue_number] = entry.severity;
    }
    EXPECT_EQ(by_number[10], Severity::WARNING);
    // TYR 29 N is a weak buried atom (INFO), but TYR 29 also has a WARNING angle.
    EXPECT_EQ(by_number[29], Severity::WARNING);
    const unsigned int tyr29_n = find_atom(mol, 29, "N")->GetIdx();
    for (const AtomSeverity& entry : atoms) {
        if (entry.atom.atom_idx == tyr29_n) {
            EXPECT_EQ(entry.severity, Severity::INFO);
        }
    }
}

TEST(AnnotateMolecule, CrambinBfactorsAndTags) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = make_protein_health_suite()->Run(mol);
    annotate_molecule(mol, result);
    const OEChem::OEAtomBase* ala45_n = find_atom(mol, 45, "N");
    EXPECT_EQ(bfactor_of(ala45_n), 2.0F);
    EXPECT_EQ(severity_tag_of(ala45_n), 2);
    EXPECT_EQ(codes_tag_of(ala45_n), "bond_angle_outlier,buried_highly_unsatisfied");
    // A partner is not at fault.
    const OEChem::OEAtomBase* cys4_o = find_atom(mol, 4, "O");
    EXPECT_EQ(bfactor_of(cys4_o), 0.0F);
    EXPECT_EQ(severity_tag_of(cys4_o), 0);
    EXPECT_FALSE(has_codes(cys4_o));
    // Without by_residue, an atom with no finding of its own stays at 0.
    const OEChem::OEAtomBase* ala45_c = find_atom(mol, 45, "C");
    EXPECT_EQ(bfactor_of(ala45_c), 0.0F);
    EXPECT_FALSE(has_codes(ala45_c));
}

TEST(AnnotateMolecule, ByResidueSpreadsSeverityAndCodes) {
    OEChem::OEGraphMol mol;
    read_damaged_crambin(mol);
    const AssessmentResult result = make_protein_health_suite()->Run(mol);
    AnnotationOptions options;
    options.by_residue = true;
    annotate_molecule(mol, result, options);
    const OEChem::OEAtomBase* ala45_c = find_atom(mol, 45, "C");
    EXPECT_EQ(bfactor_of(ala45_c), 2.0F);
    EXPECT_EQ(codes_tag_of(ala45_c), "bond_angle_outlier,buried_highly_unsatisfied");
    // ARG 10's only finding is missing_atoms, a RESIDUE finding with a CONTEXT atom.
    const OEChem::OEAtomBase* arg10_ca = find_atom(mol, 10, "CA");
    EXPECT_EQ(severity_tag_of(arg10_ca), 2);
    EXPECT_EQ(codes_tag_of(arg10_ca), "missing_atoms");
    // TYR 29 N is INFO itself and takes TYR 29's WARNING; both codes are listed.
    const OEChem::OEAtomBase* tyr29_n = find_atom(mol, 29, "N");
    EXPECT_EQ(severity_tag_of(tyr29_n), 2);
    EXPECT_EQ(codes_tag_of(tyr29_n), "bond_angle_outlier,buried_unsatisfied");
}

TEST(AnnotateMolecule, SwitchesLimitWhatIsWritten) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = make_protein_health_suite()->Run(mol);
    const OEChem::OEAtomBase* ala45_n = find_atom(mol, 45, "N");
    const float original = bfactor_of(ala45_n);
    ASSERT_NE(original, 2.0F);

    AnnotationOptions data_only;
    data_only.write_bfactor = false;
    annotate_molecule(mol, result, data_only);
    EXPECT_EQ(bfactor_of(ala45_n), original);
    EXPECT_EQ(severity_tag_of(ala45_n), 2);

    OEChem::OEGraphMol fresh;
    read_crambin(fresh);
    AnnotationOptions bfactor_only;
    bfactor_only.write_data = false;
    annotate_molecule(fresh, result, bfactor_only);
    const OEChem::OEAtomBase* fresh_n = find_atom(fresh, 45, "N");
    EXPECT_EQ(bfactor_of(fresh_n), 2.0F);
    EXPECT_FALSE(fresh_n->HasData(OESystem::OEGetTag("oehealth_severity")));
    EXPECT_FALSE(has_codes(fresh_n));
}

TEST(AnnotateMolecule, AnnotatingAgainReplacesTags) {
    OEChem::OEGraphMol mol;
    read_damaged_crambin(mol);
    const AssessmentResult result = make_protein_health_suite()->Run(mol);
    AnnotationOptions by_residue;
    by_residue.by_residue = true;
    annotate_molecule(mol, result, by_residue);
    annotate_molecule(mol, result);
    OEChem::OEGraphMol once;
    read_damaged_crambin(once);
    annotate_molecule(once, result);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = once.GetAtoms(); atom; ++atom) {
        const OEChem::OEAtomBase* twice = mol.GetAtom(OEChem::OEHasAtomIdx(atom->GetIdx()));
        EXPECT_EQ(severity_tag_of(twice), severity_tag_of(atom)) << atom->GetIdx();
        EXPECT_EQ(bfactor_of(twice), bfactor_of(atom)) << atom->GetIdx();
        ASSERT_EQ(has_codes(twice), has_codes(atom)) << atom->GetIdx();
        if (has_codes(atom)) {
            EXPECT_EQ(codes_tag_of(twice), codes_tag_of(atom)) << atom->GetIdx();
        }
    }
    // ARG 10 CA had codes only through by_residue; they are gone.
    EXPECT_FALSE(has_codes(find_atom(mol, 10, "CA")));
}

TEST(AnnotateMolecule, ReplacesTagsHoldingTheWrongType) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = make_protein_health_suite()->Run(mol);
    OEChem::OEAtomBase* ala45_n = find_atom(mol, 45, "N");
    // OEChem refuses a write whose type differs from the tag's existing type.
    ala45_n->SetStringData(OESystem::OEGetTag("oehealth_severity"), "stale");
    ala45_n->SetIntData(OESystem::OEGetTag("oehealth_codes"), 7);
    annotate_molecule(mol, result);
    EXPECT_EQ(severity_tag_of(ala45_n), 2);
    EXPECT_EQ(codes_tag_of(ala45_n), "bond_angle_outlier,buried_highly_unsatisfied");
}

TEST(AnnotateMolecule, NoFindingsGivesZeroEverywhere) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    AssessmentResult empty;
    empty.assessment = "empty";
    annotate_molecule(mol, empty);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_EQ(bfactor_of(atom), 0.0F);
        EXPECT_EQ(severity_tag_of(atom), 0);
        EXPECT_FALSE(has_codes(atom));
    }
}

TEST(AnnotateMolecule, MismatchThrowsAndLeavesTheMoleculeUnchanged) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = make_protein_health_suite()->Run(mol);
    // The last finding is ALA 45 N's buried finding; change its partner, CYS 4 O,
    // so that the check must reach past the subject atoms.
    const std::vector<std::pair<std::string, void (*)(AtomRef&)>> edits = {
        {"atom_name", [](AtomRef& atom) { atom.atom_name = "OXT"; }},
        {"residue_name", [](AtomRef& atom) { atom.residue_name = "SER"; }},
        {"chain_id", [](AtomRef& atom) { atom.chain_id = "B"; }},
        {"residue_number", [](AtomRef& atom) { atom.residue_number += 100; }},
        {"insert_code", [](AtomRef& atom) { atom.insert_code = "A"; }},
        {"alt_loc", [](AtomRef& atom) { atom.alt_loc = "A"; }},
        {"is not in the molecule", [](AtomRef& atom) { atom.atom_idx = 100000; }},
    };
    std::vector<float> bfactors;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        bfactors.push_back(bfactor_of(atom));
    }
    for (const auto& [field, edit] : edits) {
        SCOPED_TRACE(field);
        AssessmentResult changed = result;
        AssessmentResult& buried = changed.children.back();
        ASSERT_EQ(buried.assessment, "buried_unsatisfied_hbonds");
        AtomRef& partner = buried.findings.back().atoms.at(1);
        ASSERT_EQ(partner.role, AtomRole::PARTNER);
        edit(partner);
        try {
            annotate_molecule(mol, changed);
            ADD_FAILURE() << "no exception";
        } catch (const std::invalid_argument& error) {
            EXPECT_NE(std::string(error.what()).find(field), std::string::npos) << error.what();
        }
        std::size_t i = 0;
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom, ++i) {
            EXPECT_EQ(bfactor_of(atom), bfactors[i]);
            EXPECT_FALSE(atom->HasData(OESystem::OEGetTag("oehealth_severity")));
        }
    }
}

} // namespace OEHEALTH::test
