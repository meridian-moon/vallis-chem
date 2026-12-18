#include <gtest/gtest.h>

#include "test_helpers.h"
#include "vallis/chem/health/assessments/atom_integrity.h"

#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::health::test {

namespace {

/// Return crambin PDB text with one atom line followed by a copy of itself.
///
/// The original gets alternate location original_altloc and the copy
/// copy_altloc (a space is blank); the copy's x is shifted by dx angstroms.
std::string crambin_with_copy(int residue_number, const std::string& name, char original_altloc,
                              char copy_altloc, double dx) {
    std::ifstream file(std::string(VALLIS_HEALTH_TEST_DATA_DIR) + "/1crn.pdb");
    std::string text;
    std::string line;
    while (std::getline(file, line)) {
        const bool is_target = line.compare(0, 6, "ATOM  ") == 0 && line.size() >= 54 &&
                               trimmed(line.substr(12, 4)) == name &&
                               std::stoi(line.substr(22, 4)) == residue_number;
        if (!is_target) {
            text.append(line).append("\n");
            continue;
        }
        std::string original = line;
        original[16] = original_altloc;
        std::string copy = original;
        copy[16] = copy_altloc;
        // Columns 31-38 hold x.
        std::array<char, 9> x{};
        std::snprintf(x.data(), x.size(), "%8.3f", std::stod(line.substr(30, 8)) + dx);
        copy.replace(30, 8, x.data());
        text.append(original).append("\n").append(copy).append("\n");
    }
    return text;
}

/// Read PDB text, keeping every alternate location when altloc is true.
void read_pdb_text(const std::string& text, OEChem::OEMolBase& mol, bool altloc = false) {
    OEChem::oemolistream stream;
    stream.SetFormat(OEChem::OEFormat::PDB);
    if (altloc) {
        stream.SetFlavor(OEChem::OEFormat::PDB, OEChem::OEIFlavor::Generic::Default |
                                                    OEChem::OEIFlavor::PDB::Default |
                                                    OEChem::OEIFlavor::PDB::ALTLOC);
    }
    if (!stream.openstring(text) || !OEChem::OEReadMolecule(stream, mol)) {
        throw std::runtime_error("cannot read PDB text");
    }
}

/// Return the atoms of one residue with a given trimmed name, in molecule order.
std::vector<OEChem::OEAtomBase*> atoms_named(OEChem::OEMolBase& mol, int residue_number,
                                             const std::string& name) {
    std::vector<OEChem::OEAtomBase*> found;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (OEChem::OEAtomGetResidue(atom).GetResidueNumber() == residue_number &&
            trimmed(atom->GetName()) == name) {
            found.push_back(atom);
        }
    }
    return found;
}

} // namespace

TEST(AtomIntegrityAssessment, DefaultsAndName) {
    const AtomIntegrityAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "atom_integrity");
    EXPECT_EQ(assessment.GetDescription(),
              "Reports coincident atoms, duplicated atom names within "
              "a residue, and non-finite coordinates.");
    EXPECT_DOUBLE_EQ(assessment.GetOptions().coincident_distance, 0.5);
}

TEST(AtomIntegrityAssessment, RejectsInvalidOptions) {
    for (const double value : {std::numeric_limits<double>::quiet_NaN(),
                               std::numeric_limits<double>::infinity(), 0.0, -0.1}) {
        AtomIntegrityOptions options;
        options.coincident_distance = value;
        EXPECT_THROW(AtomIntegrityAssessment{options}, std::invalid_argument) << value;
    }
}

TEST(AtomIntegrityAssessment, CrambinPasses) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
    ASSERT_EQ(result.metrics.size(), 4U);
    EXPECT_EQ(result.metrics[0].name, "n_atoms_checked");
    EXPECT_EQ(result.metrics[1].name, "n_nonfinite_atoms");
    EXPECT_EQ(result.metrics[2].name, "n_duplicate_names");
    EXPECT_EQ(result.metrics[3].name, "n_coincident_groups");
    EXPECT_EQ(metric(result, "n_atoms_checked"), 327.0);
    EXPECT_EQ(metric(result, "n_nonfinite_atoms"), 0.0);
    EXPECT_EQ(metric(result, "n_duplicate_names"), 0.0);
    EXPECT_EQ(metric(result, "n_coincident_groups"), 0.0);
}

TEST(AtomIntegrityAssessment, CopiedAtomRecordIsADuplicateName) {
    OEChem::OEGraphMol mol;
    read_pdb_text(crambin_with_copy(10, "CA", ' ', ' ', 0.0), mol);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::FAIL);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "duplicate_atom_name");
    EXPECT_EQ(finding.severity, Severity::ERROR);
    EXPECT_EQ(finding.atoms.size(), 2U);
    EXPECT_EQ(finding.kind, FindingKind::GROUP);
    EXPECT_EQ(roles_of(finding), (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::SUBJECT}));
    EXPECT_EQ(finding.observed, 0.0);
    EXPECT_EQ(finding.message, "A ARG 10 has 2 atoms named CA (largest separation 0.000 A)");
    EXPECT_EQ(metric(result, "n_atoms_checked"), 328.0);
    EXPECT_EQ(metric(result, "n_duplicate_names"), 1.0);
    EXPECT_EQ(metric(result, "n_coincident_groups"), 0.0);
}

TEST(AtomIntegrityAssessment, MovedCopyIsStillADuplicateName) {
    OEChem::OEGraphMol mol;
    read_pdb_text(crambin_with_copy(10, "CA", ' ', ' ', 1.0), mol);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "duplicate_atom_name");
    EXPECT_NEAR(result.findings[0].observed, 1.0, 1e-4);
    EXPECT_EQ(result.findings[0].message,
              "A ARG 10 has 2 atoms named CA (largest separation 1.000 A)");
}

TEST(AtomIntegrityAssessment, AtomMovedOntoAnotherIsCoincident) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    OEChem::OEAtomBase* alpha = find_atom(mol, 10, "CA");
    OEChem::OEAtomBase* beta = find_atom(mol, 10, "CB");
    set_coords(mol, beta, coords(mol, alpha));
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::FAIL);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "coincident_atoms");
    EXPECT_EQ(finding.severity, Severity::ERROR);
    ASSERT_EQ(finding.atoms.size(), 2U);
    EXPECT_EQ(finding.atoms[0].atom_idx, alpha->GetIdx());
    EXPECT_EQ(finding.atoms[1].atom_idx, beta->GetIdx());
    EXPECT_EQ(finding.kind, FindingKind::GROUP);
    EXPECT_EQ(roles_of(finding), (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::SUBJECT}));
    EXPECT_EQ(finding.observed, 0.0);
    EXPECT_EQ(finding.message, "A ARG 10 CA-CB within 0.500 A (closest 0.000 A)");
    EXPECT_EQ(metric(result, "n_coincident_groups"), 1.0);
}

TEST(AtomIntegrityAssessment, ThreeAtomsAtOnePointAreOneGroup) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const std::array<double, 3> point = coords(mol, find_atom(mol, 10, "CA"));
    set_coords(mol, find_atom(mol, 10, "CB"), point);
    set_coords(mol, find_atom(mol, 10, "CG"), point);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "coincident_atoms");
    EXPECT_EQ(result.findings[0].atoms.size(), 3U);
    EXPECT_EQ(result.findings[0].message, "A ARG 10 CA-CB-CG within 0.500 A (closest 0.000 A)");
}

TEST(AtomIntegrityAssessment, DistanceExactlyAtCutoffIsNotCoincident) {
    OEChem::OEMol under(OEChem::OEMCMolType::DoubleCartesian);
    add_atom(under, OEChem::OEElemNo::C, "CA", "ALA", 1, 0.0, 0.0, 0.0);
    add_atom(under, OEChem::OEElemNo::C, "CB", "ALA", 1, 0.499, 0.0, 0.0);
    const AssessmentResult close = AtomIntegrityAssessment().Run(under);
    ASSERT_EQ(close.findings.size(), 1U);
    EXPECT_EQ(close.findings[0].code, "coincident_atoms");
    EXPECT_DOUBLE_EQ(close.findings[0].observed, 0.499);

    OEChem::OEMol at(OEChem::OEMCMolType::DoubleCartesian);
    add_atom(at, OEChem::OEElemNo::C, "CA", "ALA", 1, 0.0, 0.0, 0.0);
    add_atom(at, OEChem::OEElemNo::C, "CB", "ALA", 1, 0.5, 0.0, 0.0);
    const AssessmentResult apart = AtomIntegrityAssessment().Run(at);
    EXPECT_EQ(apart.status, Status::PASS);
    EXPECT_TRUE(apart.findings.empty());
}

TEST(AtomIntegrityAssessment, DifferentAlternateLocationsDoNotConflict) {
    OEChem::OEGraphMol mol;
    read_pdb_text(crambin_with_copy(10, "CA", 'A', 'B', 0.0), mol, true);
    const std::vector<OEChem::OEAtomBase*> copies = atoms_named(mol, 10, "CA");
    ASSERT_EQ(copies.size(), 2U);
    EXPECT_EQ(OEChem::OEAtomGetResidue(copies[0]).GetAlternateLocation(), 'A');
    EXPECT_EQ(OEChem::OEAtomGetResidue(copies[1]).GetAlternateLocation(), 'B');
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
}

TEST(AtomIntegrityAssessment, BlankCopyBesideAnAlternateConflicts) {
    OEChem::OEGraphMol mol;
    read_pdb_text(crambin_with_copy(10, "CA", 'A', ' ', 0.0), mol, true);
    ASSERT_EQ(atoms_named(mol, 10, "CA").size(), 2U);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "duplicate_atom_name");
    EXPECT_EQ(result.findings[0].observed, 0.0);
}

TEST(AtomIntegrityAssessment, NonFiniteCoordinateIsReported) {
    for (const double bad :
         {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
        OEChem::OEGraphMol mol;
        read_crambin(mol);
        OEChem::OEAtomBase* beta = find_atom(mol, 21, "CB");
        std::array<double, 3> xyz = coords(mol, beta);
        xyz[0] = bad;
        set_coords(mol, beta, xyz);
        const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
        EXPECT_EQ(result.status, Status::FAIL) << bad;
        ASSERT_EQ(result.findings.size(), 1U) << bad;
        EXPECT_EQ(result.findings[0].code, "nonfinite_coordinates");
        EXPECT_EQ(result.findings[0].severity, Severity::ERROR);
        EXPECT_TRUE(std::isnan(result.findings[0].observed));
        EXPECT_EQ(result.findings[0].message, "A THR 21 CB has non-finite coordinates");
        EXPECT_EQ(result.findings[0].kind, FindingKind::ATOM);
        EXPECT_EQ(roles_of(result.findings[0]), (std::vector<AtomRole>{AtomRole::SUBJECT}));
        EXPECT_EQ(metric(result, "n_nonfinite_atoms"), 1.0);
    }
}

TEST(AtomIntegrityAssessment, NonFiniteAtomIsLeftOutOfCoincidentGroups) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const std::array<double, 3> point = coords(mol, find_atom(mol, 10, "CA"));
    OEChem::OEAtomBase* beta = find_atom(mol, 10, "CB");
    OEChem::OEAtomBase* gamma = find_atom(mol, 10, "CG");
    set_coords(mol, beta, point);
    set_coords(mol, gamma, point);
    set_x_nan(mol, gamma);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 2U);
    EXPECT_EQ(result.findings[0].code, "nonfinite_coordinates");
    EXPECT_TRUE(mentions_atom(result.findings[0], gamma));
    EXPECT_EQ(result.findings[1].code, "coincident_atoms");
    EXPECT_EQ(result.findings[1].atoms.size(), 2U);
    EXPECT_FALSE(mentions_atom(result.findings[1], gamma));
}

TEST(AtomIntegrityAssessment, CopyWithNonFiniteCoordinateIsStillADuplicate) {
    OEChem::OEGraphMol mol;
    read_pdb_text(crambin_with_copy(10, "CA", ' ', ' ', 0.0), mol);
    const std::vector<OEChem::OEAtomBase*> copies = atoms_named(mol, 10, "CA");
    ASSERT_EQ(copies.size(), 2U);
    set_x_nan(mol, copies[1]);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 2U);
    EXPECT_EQ(result.findings[0].code, "nonfinite_coordinates");
    EXPECT_TRUE(mentions_atom(result.findings[0], copies[1]));
    const Finding& duplicate = result.findings[1];
    EXPECT_EQ(duplicate.code, "duplicate_atom_name");
    EXPECT_EQ(duplicate.atoms.size(), 2U);
    EXPECT_TRUE(std::isnan(duplicate.observed));
    EXPECT_EQ(duplicate.message, "A ARG 10 has 2 atoms named CA (separation undefined)");
}

TEST(AtomIntegrityAssessment, FindingsAreOrderedByCodeThenFirstAtom) {
    OEChem::OEGraphMol mol;
    read_pdb_text(crambin_with_copy(10, "CA", ' ', ' ', 0.0), mol);
    // A coincident pair in residue 5 and a duplicate in residue 10 come
    // after a non-finite atom in residue 40, whatever their atom indices.
    set_coords(mol, find_atom(mol, 5, "CB"), coords(mol, find_atom(mol, 5, "CA")));
    set_coords(mol, find_atom(mol, 30, "CB"), coords(mol, find_atom(mol, 30, "CA")));
    set_x_nan(mol, find_atom(mol, 40, "CA"));
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 4U);
    EXPECT_EQ(result.findings[0].code, "nonfinite_coordinates");
    EXPECT_EQ(result.findings[1].code, "duplicate_atom_name");
    EXPECT_EQ(result.findings[2].code, "coincident_atoms");
    EXPECT_EQ(result.findings[2].atoms[0].residue_number, 5);
    EXPECT_EQ(result.findings[3].code, "coincident_atoms");
    EXPECT_EQ(result.findings[3].atoms[0].residue_number, 30);
}

TEST(AtomIntegrityAssessment, EmptyNamesAreNeverDuplicates) {
    OEChem::OEMol mol(OEChem::OEMCMolType::DoubleCartesian);
    add_atom(mol, OEChem::OEElemNo::C, "", "UNL", 1, 0.0, 0.0, 0.0);
    add_atom(mol, OEChem::OEElemNo::C, "", "UNL", 1, 1.5, 0.0, 0.0);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(metric(result, "n_atoms_checked"), 2.0);
}

TEST(AtomIntegrityAssessment, WaterOnAProteinAtomIsCoincident) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const std::array<double, 3> point = coords(mol, find_atom(mol, 10, "CA"));
    add_atom(mol, OEChem::OEElemNo::O, "O", "HOH", 100, point[0], point[1], point[2]);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "coincident_atoms");
    EXPECT_EQ(result.findings[0].message,
              "A ARG 10 CA-A HOH 100 O within 0.500 A (closest 0.000 A)");
}

TEST(AtomIntegrityAssessment, HydrogenOnItsHeavyAtomIsCoincident) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    ASSERT_TRUE(OEChem::OEAddExplicitHydrogens(mol, false, true));
    ASSERT_TRUE(AtomIntegrityAssessment().Run(mol).findings.empty());

    OEChem::OEAtomBase* alpha = find_atom(mol, 10, "CA");
    OEChem::OEAtomBase* hydrogen = nullptr;
    for (OESystem::OEIter<OEChem::OEAtomBase> nbr = alpha->GetAtoms(); nbr; ++nbr) {
        if (nbr->IsHydrogen()) {
            hydrogen = nbr;
        }
    }
    ASSERT_NE(hydrogen, nullptr);
    set_coords(mol, hydrogen, coords(mol, alpha));
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "coincident_atoms");
    EXPECT_TRUE(mentions_atom(result.findings[0], alpha));
    EXPECT_TRUE(mentions_atom(result.findings[0], hydrogen));
}

TEST(AtomIntegrityAssessment, EmptyMoleculeIsNotApplicable) {
    const OEChem::OEGraphMol empty;
    const AssessmentResult result = AtomIntegrityAssessment().Run(empty);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no atoms to check");
    EXPECT_EQ(metric(result, "n_atoms_checked"), 0.0);
    EXPECT_EQ(metric(result, "n_nonfinite_atoms"), 0.0);
    EXPECT_EQ(metric(result, "n_duplicate_names"), 0.0);
    EXPECT_EQ(metric(result, "n_coincident_groups"), 0.0);
}

} // namespace vallis::chem::health::test
