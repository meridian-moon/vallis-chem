#include <gtest/gtest.h>

#include "test_helpers.h"
#include "vallis/chem/MolHealth/assessment.h"
#include "vallis/chem/MolHealth/detail/common.h"
#include "vallis/chem/MolHealth/result.h"

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace Vallis::MolHealth::test {

namespace {

Finding finding_with(Severity severity) {
    Finding finding;
    finding.code = "test";
    finding.severity = severity;
    return finding;
}

void set_altloc(OEChem::OEAtomBase* atom, char code) {
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
    residue.SetAlternateLocation(code);
    OEChem::OEAtomSetResidue(atom, residue);
}

OEChem::OEAtomBase* add(OEChem::OEMolBase& mol, unsigned int element, const std::string& name,
                        const std::string& residue, const std::array<double, 3>& xyz,
                        int number = 1) {
    return add_atom(mol, element, name, residue, number, xyz[0], xyz[1], xyz[2]);
}

void bond(OEChem::OEMolBase& mol, OEChem::OEAtomBase* a, OEChem::OEAtomBase* b) {
    mol.NewBond(a, b, 1);
}

} // namespace

TEST(WorstStatus, FollowsDeclarationOrder) {
    EXPECT_EQ(worst_status(Status::NOT_APPLICABLE, Status::PASS), Status::PASS);
    EXPECT_EQ(worst_status(Status::PASS, Status::WARN), Status::WARN);
    EXPECT_EQ(worst_status(Status::FAIL, Status::WARN), Status::FAIL);
    EXPECT_EQ(worst_status(Status::FAIL, Status::ERROR), Status::ERROR);
    EXPECT_EQ(worst_status(Status::ERROR, Status::NOT_APPLICABLE), Status::ERROR);
    EXPECT_EQ(worst_status(Status::PASS, Status::PASS), Status::PASS);
}

TEST(StatusFromFindings, DerivesFromSeverities) {
    EXPECT_EQ(status_from_findings({}), Status::PASS);
    EXPECT_EQ(status_from_findings({finding_with(Severity::INFO)}), Status::PASS);
    EXPECT_EQ(status_from_findings({finding_with(Severity::INFO), finding_with(Severity::WARNING)}),
              Status::WARN);
    EXPECT_EQ(
        status_from_findings({finding_with(Severity::WARNING), finding_with(Severity::ERROR)}),
        Status::FAIL);
}

TEST(MeetsThreshold, IsInclusiveWithinTolerance) {
    EXPECT_TRUE(meets_threshold(0.4, 0.4));
    EXPECT_TRUE(meets_threshold(1.7 + 1.7 - 3.0, 0.4));
    EXPECT_TRUE(meets_threshold(0.4 - 0.5 * THRESHOLD_TOLERANCE, 0.4));
    EXPECT_FALSE(meets_threshold(0.4 - 2.0 * THRESHOLD_TOLERANCE, 0.4));
    EXPECT_FALSE(meets_threshold(0.39, 0.4));
}

TEST(ValidateThresholds, RejectsInvalidPairs) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    EXPECT_THROW(validate_thresholds("x", nan, 1.0), std::invalid_argument);
    EXPECT_THROW(validate_thresholds("x", 1.0, inf), std::invalid_argument);
    EXPECT_THROW(validate_thresholds("x", -1.0, 1.0), std::invalid_argument);
    EXPECT_THROW(validate_thresholds("x", 2.0, 1.0), std::invalid_argument);
    EXPECT_NO_THROW(validate_thresholds("x", 1.0, 1.0));
    EXPECT_NO_THROW(validate_thresholds("x", 0.0, 1.0));
}

TEST(ValidateSeverity, AcceptsTheThreeSeveritiesOnly) {
    EXPECT_NO_THROW(validate_severity("x", Severity::INFO));
    EXPECT_NO_THROW(validate_severity("x", Severity::WARNING));
    EXPECT_NO_THROW(validate_severity("x", Severity::ERROR));
    EXPECT_THROW(validate_severity("x", static_cast<Severity>(3)), std::invalid_argument);
    EXPECT_THROW(validate_severity("x", static_cast<Severity>(-1)), std::invalid_argument);
}

TEST(Finding, NumericFieldsDefaultToNaN) {
    const Finding finding;
    EXPECT_TRUE(std::isnan(finding.observed));
    EXPECT_TRUE(std::isnan(finding.expected));
    EXPECT_TRUE(std::isnan(finding.deviation));
}

TEST(AtomRef, CopiesCrambinIdentifiers) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AtomRef ref = make_atom_ref(find_atom(mol, 5, "CA"));
    EXPECT_EQ(ref.atom_name, "CA");
    EXPECT_EQ(ref.residue_name, "PRO");
    EXPECT_EQ(ref.residue_number, 5);
    EXPECT_EQ(ref.chain_id, "A");
    EXPECT_EQ(ref.insert_code, "");
    EXPECT_EQ(ref.atom_idx, find_atom(mol, 5, "CA")->GetIdx());
}

TEST(AtomRef, CopiesAlternateLocations) {
    OEChem::OEGraphMol mol;
    OEChem::oemolistream stream;
    ASSERT_TRUE(stream.open(std::string(VALLIS_MOLHEALTH_TEST_DATA_DIR) + "/1A6M.pdb"));
    stream.SetFlavor(OEChem::OEFormat::PDB, OEChem::OEIFlavor::Generic::Default |
                                                OEChem::OEIFlavor::PDB::Default |
                                                OEChem::OEIFlavor::PDB::ALTLOC);
    ASSERT_TRUE(OEChem::OEReadMolecule(stream, mol));
    // GLU 4 has CB in conformers A and B, and a single CA.
    std::vector<std::string> codes;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const AtomRef ref = make_atom_ref(atom);
        if (ref.residue_number == 4 && ref.atom_name == "CB") {
            codes.push_back(ref.alt_loc);
        }
    }
    EXPECT_EQ(codes, (std::vector<std::string>{"A", "B"}));
    const AtomRef alpha = make_atom_ref(find_atom(mol, 4, "CA"));
    EXPECT_EQ(alpha.alt_loc, "");
    EXPECT_EQ(alpha.role, AtomRole::SUBJECT);
}

TEST(AtomPath, RepeatsResidueLabelWhenResidueChanges) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const std::vector<AtomRef> same = {make_atom_ref(find_atom(mol, 5, "CA")),
                                       make_atom_ref(find_atom(mol, 5, "CB"))};
    EXPECT_EQ(atom_path(same), "A PRO 5 CA-CB");
    const std::vector<AtomRef> across = {make_atom_ref(find_atom(mol, 4, "C")),
                                         make_atom_ref(find_atom(mol, 5, "N"))};
    EXPECT_EQ(atom_path(across), "A CYS 4 C-A PRO 5 N");
}

TEST(CommonHelpers, AlternateLocationsAndBondDistance) {
    OEChem::OEGraphMol mol;
    // A chain a-b-c-d-e: d is three bonds from a, e is four.
    std::vector<OEChem::OEAtomBase*> chain;
    for (int i = 0; i < 5; ++i) {
        chain.push_back(
            add(mol, OEChem::OEElemNo::C, "C" + std::to_string(i), "LIG", {1.5 * i, 0.0, 0.0}));
        if (i > 0) {
            bond(mol, chain[i - 1], chain[i]);
        }
    }
    EXPECT_TRUE(within_three_bonds(chain[0], chain[0]));
    EXPECT_TRUE(within_three_bonds(chain[0], chain[1]));
    EXPECT_TRUE(within_three_bonds(chain[0], chain[2]));
    EXPECT_TRUE(within_three_bonds(chain[0], chain[3]));
    EXPECT_TRUE(within_three_bonds(chain[3], chain[0]));
    EXPECT_FALSE(within_three_bonds(chain[0], chain[4]));

    set_altloc(chain[1], 'A');
    EXPECT_EQ(alternate_location(chain[1]), 'A');
    EXPECT_TRUE(is_blank_altloc(alternate_location(chain[0])));
    EXPECT_TRUE(is_blank_altloc(' '));
    EXPECT_TRUE(is_blank_altloc('\0'));
    EXPECT_FALSE(is_blank_altloc('A'));
    EXPECT_TRUE(altlocs_compatible(' ', 'A'));
    EXPECT_TRUE(altlocs_compatible('B', '\0'));
    EXPECT_TRUE(altlocs_compatible('A', 'A'));
    EXPECT_FALSE(altlocs_compatible('A', 'B'));
}

} // namespace Vallis::MolHealth::test
