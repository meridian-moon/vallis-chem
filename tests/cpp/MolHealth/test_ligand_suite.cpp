#include <gtest/gtest.h>

#include "test_helpers.h"
#include "vallis/chem/MolHealth/MolHealth.h"

#include <string>
#include <vector>

namespace Vallis::MolHealth::test {

TEST(Version, MacrosDefined) {
    EXPECT_GE(VALLIS_CHEM_VERSION_MAJOR, 0);
    EXPECT_GE(VALLIS_CHEM_VERSION_MINOR, 0);
    EXPECT_GE(VALLIS_CHEM_VERSION_PATCH, 0);
}

TEST(LigandGeometrySuite, HasTheTwoAssessmentsInOrder) {
    const auto suite = make_ligand_geometry_suite();
    EXPECT_EQ(suite->GetName(), "ligand_geometry");
    EXPECT_EQ(suite->GetDescription(), "Small-molecule geometry: bond lengths and planarity.");
    std::vector<std::string> names;
    for (const auto& child : suite->GetChildren()) {
        names.push_back(child->GetName());
    }
    EXPECT_EQ(names, (std::vector<std::string>{"ligand_bond_lengths", "ligand_planarity"}));
}

TEST(LigandGeometrySuite, StatusIsTheWorseOfTheChildren) {
    // 6LU7: bond lengths WARN, planarity FAIL.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    const AssessmentResult result = make_ligand_geometry_suite()->Run(mol);
    ASSERT_EQ(result.children.size(), 2U);
    EXPECT_EQ(result.children[0].status, Status::WARN);
    EXPECT_EQ(result.children[1].status, Status::FAIL);
    EXPECT_EQ(result.status, Status::FAIL);

    OEChem::OEGraphMol sti;
    read_test_molecule(sti, "STI_ideal.sdf");
    EXPECT_EQ(make_ligand_geometry_suite()->Run(sti).status, Status::PASS);
}

TEST(LigandGeometrySuite, CrambinIsNotApplicable) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = make_ligand_geometry_suite()->Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    for (const AssessmentResult& child : result.children) {
        EXPECT_EQ(child.message, "no small-molecule residues");
    }
}

} // namespace Vallis::MolHealth::test
