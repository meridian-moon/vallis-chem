#include <gtest/gtest.h>

#include "ligand/planar_groups.h"
#include "ligand/working_copy.h"
#include "test_helpers.h"
#include "vallis/chem/health/assessments/ligand_planarity.h"
#include "vallis/chem/health/context.h"

#include <oechem.h>

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::health::test {

namespace {

struct FixtureCounts {
    const char* file;
    double ligands;
    double groups;
    double outliers;
};

// Measured 2026-11-24. 6LU7's error is the inhibitor's former C20=C21 double
// bond: after the reaction with Cys145 it is single, but the PDB template
// still draws it double, so its group is reported as not planar.
constexpr std::array<FixtureCounts, 5> FIXTURES{{
    {"1A6M.pdb", 4, 10, 0},
    {"1IEP.pdb", 2, 10, 0},
    {"6LU7.pdb", 3, 6, 1},
    {"1IGT.pdb", 18, 8, 0},
    {"STI_ideal.sdf", 1, 5, 0},
}};

using Vec = std::array<double, 3>;

Vec sub(const Vec& a, const Vec& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

Vec unit_normal(const Vec& a, const Vec& b, const Vec& c) {
    const Vec u = sub(b, a);
    const Vec v = sub(c, a);
    Vec n{u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
    const double length = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    return {n[0] / length, n[1] / length, n[2] / length};
}

/// Move an atom by ``distance`` along a direction.
void shift(OEChem::OEMolBase& mol, OEChem::OEAtomBase* atom, const Vec& direction,
           double distance) {
    const Vec xyz = coords(mol, atom);
    set_coords(mol, atom,
               {xyz[0] + direction[0] * distance, xyz[1] + direction[1] * distance,
                xyz[2] + direction[2] * distance});
}

/// The group of a kind whose core contains ``atom``, in a molecule as it is now.
ligand::PlanarGroup group_with_core_atom(const OEChem::OEMolBase& mol, ligand::PlanarGroupKind kind,
                                         const OEChem::OEAtomBase* atom) {
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    for (const ligand::PlanarGroup& group : ligand::find_planar_groups(copy)) {
        for (const OEChem::OEAtomBase* core : group.core) {
            if (group.kind == kind && core == atom) {
                return group;
            }
        }
    }
    throw std::runtime_error("no such group");
}

/// The finding that names every member of a group.
const Finding* finding_for(const AssessmentResult& result, const ligand::PlanarGroup& group) {
    for (const Finding& finding : result.findings) {
        bool all = finding.atoms.size() == group.members.size();
        for (const OEChem::OEAtomBase* member : group.members) {
            all = all && mentions_atom(finding, member);
        }
        if (all) {
            return &finding;
        }
    }
    return nullptr;
}

} // namespace

TEST(LigandPlanarity, NameAndDescription) {
    const LigandPlanarityAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "ligand_planarity");
    EXPECT_EQ(assessment.GetDescription(),
              "Reports aromatic rings and conjugated groups of small molecules that are not "
              "planar.");
    EXPECT_DOUBLE_EQ(assessment.GetOptions().warning_distance, 0.10);
    EXPECT_DOUBLE_EQ(assessment.GetOptions().error_distance, 0.25);
}

TEST(LigandPlanarity, InvalidOptionsThrow) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (const LigandPlanarityOptions& options :
         {LigandPlanarityOptions{nan, 0.25}, LigandPlanarityOptions{0.10, inf},
          LigandPlanarityOptions{-0.1, 0.25}, LigandPlanarityOptions{0.30, 0.25}}) {
        EXPECT_THROW(LigandPlanarityAssessment{options}, std::invalid_argument);
    }
    EXPECT_NO_THROW(LigandPlanarityAssessment(LigandPlanarityOptions{0.0, 0.0}));
}

TEST(LigandPlanarity, FixtureCounts) {
    for (const FixtureCounts& fixture : FIXTURES) {
        SCOPED_TRACE(fixture.file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, fixture.file);
        const AssessmentResult result = LigandPlanarityAssessment().Run(mol);
        EXPECT_EQ(metric(result, "n_ligands"), fixture.ligands);
        EXPECT_EQ(metric(result, "n_groups"), fixture.groups);
        EXPECT_EQ(metric(result, "n_assessed"), fixture.groups);
        EXPECT_EQ(metric(result, "n_outliers"), fixture.outliers);
        EXPECT_EQ(result.status, fixture.outliers > 0 ? Status::FAIL : Status::PASS);
    }
}

TEST(LigandPlanarity, FindingNamesTheResidueKindAndAtoms) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    const AssessmentResult result = LigandPlanarityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings.front();
    EXPECT_EQ(finding.code, "ligand_planarity_outlier");
    EXPECT_EQ(finding.severity, Severity::ERROR);
    EXPECT_EQ(finding.message,
              "C PJE 5 double_bond C20 C21 A CYS 145 SG CA C: max distance "
              "0.272 A from plane (rms 0.208)");
    EXPECT_EQ(finding.expected, 0.0);
    EXPECT_TRUE(std::isnan(finding.deviation));
    ASSERT_EQ(finding.details.size(), 2U);
    EXPECT_EQ(finding.details[0].name, "rms_distance");
    EXPECT_EQ(finding.details[1].name, "n_atoms");
    EXPECT_EQ(finding.details[1].value, 5.0);
    EXPECT_NEAR(metric(result, "max_distance"), finding.observed, 1e-12);
}

TEST(LigandPlanarity, RingAtomOutOfPlaneWarnsThenErrs) {
    // STI_ideal.sdf atom 18 is a CH of the benzene ring 13-18, so it is a
    // member of no other group. The least-squares plane tilts toward a moved
    // atom, which ends up about three quarters of the move from the refitted
    // plane: 0.15 A gives 0.117 A, 0.30 A gives 0.230 A (both warnings), and
    // 0.40 A gives 0.305 A, an error.
    for (const auto& [distance, severity] :
         {std::pair{0.15, Severity::WARNING}, std::pair{0.30, Severity::WARNING},
          std::pair{0.40, Severity::ERROR}}) {
        SCOPED_TRACE(distance);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, "STI_ideal.sdf");
        OEChem::OEAtomBase* atom = mol.GetAtom(OEChem::OEHasAtomIdx(18));
        const ligand::PlanarGroup ring =
            group_with_core_atom(mol, ligand::PlanarGroupKind::AROMATIC_RING, atom);
        shift(mol, atom,
              unit_normal(coords(mol, ring.core[0]), coords(mol, ring.core[2]),
                          coords(mol, ring.core[4])),
              distance);
        const AssessmentResult result = LigandPlanarityAssessment().Run(mol);
        ASSERT_EQ(result.findings.size(), 1U);
        const Finding* finding = finding_for(result, ring);
        ASSERT_NE(finding, nullptr);
        EXPECT_EQ(finding->severity, severity);
        EXPECT_EQ(finding->kind, FindingKind::GROUP);
        EXPECT_EQ(roles_of(*finding),
                  std::vector<AtomRole>(finding->atoms.size(), AtomRole::SUBJECT));
    }
}

TEST(LigandPlanarity, PyramidalAmideNitrogenErrs) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    const OEChem::OEAtomBase* carbonyl = mol.GetAtom(OEChem::OEHasAtomIdx(20));
    const ligand::PlanarGroup amide =
        group_with_core_atom(mol, ligand::PlanarGroupKind::AMIDE_LIKE, carbonyl);
    OEChem::OEAtomBase* nitrogen = nullptr;
    for (const OEChem::OEAtomBase* member : amide.members) {
        if (member->GetAtomicNum() == OEChem::OEElemNo::N) {
            nitrogen = mol.GetAtom(OEChem::OEHasAtomIdx(member->GetIdx()));
        }
    }
    ASSERT_NE(nitrogen, nullptr);
    shift(mol, nitrogen,
          unit_normal(coords(mol, amide.members[0]), coords(mol, amide.members[1]),
                      coords(mol, amide.members[2])),
          0.5);
    const AssessmentResult result = LigandPlanarityAssessment().Run(mol);
    const Finding* finding = finding_for(result, amide);
    ASSERT_NE(finding, nullptr);
    EXPECT_EQ(finding->severity, Severity::ERROR);
}

TEST(LigandPlanarity, CrambinHasNoSmallMolecules) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = LigandPlanarityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no small-molecule residues");
    ASSERT_EQ(result.metrics.size(), 4U);
    EXPECT_THROW(metric(result, "max_distance"), std::runtime_error);
}

TEST(LigandPlanarity, NoGroupsAndUnmeasurableGroupsAreNotApplicable) {
    OEChem::OEGraphMol cyclohexane;
    make_residue(cyclohexane, "C1CCCCC1", "CHX");
    cyclohexane.SetDimension(3);
    const AssessmentResult none = LigandPlanarityAssessment().Run(cyclohexane);
    EXPECT_EQ(none.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(none.message, "no planar groups in the small molecules");

    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    set_all_x_nan(mol);
    const AssessmentResult unmeasured = LigandPlanarityAssessment().Run(mol);
    EXPECT_EQ(unmeasured.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(unmeasured.message, "no planar groups could be measured");
    EXPECT_EQ(metric(unmeasured, "n_groups"), 5.0);
    EXPECT_EQ(metric(unmeasured, "n_assessed"), 0.0);
}

TEST(LigandPlanarity, NonFiniteCoordinateSkipsItsGroups) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    // Atom 0 is a member of the pyridine ring only.
    set_x_nan(mol, mol.GetAtom(OEChem::OEHasAtomIdx(0)));
    const AssessmentResult result = LigandPlanarityAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_groups"), 5.0);
    EXPECT_EQ(metric(result, "n_assessed"), 4.0);
}

TEST(LigandPlanarity, HemeIronIsNeverAMember) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1A6M.pdb");
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    const auto groups = ligand::find_planar_groups(copy);
    ASSERT_FALSE(groups.empty());
    for (const ligand::PlanarGroup& group : groups) {
        for (const OEChem::OEAtomBase* atom : group.members) {
            EXPECT_FALSE(atom->IsMetal());
        }
    }
}

TEST(LigandPlanarity, GroupSpanningTwoResiduesGivesOneFinding) {
    // N-methylacetamide split over two small-molecule residues, LGA (the
    // acetyl) and LGB (the N-methylamine), with the nitrogen lifted 0.5 A
    // out of the amide plane.
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CC(=O)NC"));
    const std::array<const char*, 5> names{"C1", "C2", "O1", "N1", "C3"};
    const std::array<Vec, 5> xyz{
        {{0.0, 0.0, 0.0}, {1.5, 0.0, 0.0}, {2.1, 1.05, 0.0}, {2.2, -1.15, 0.5}, {3.65, -1.2, 0.0}}};
    std::size_t i = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom, ++i) {
        atom->SetName(names.at(i));
        OEChem::OEResidue residue;
        residue.SetName(i < 3 ? "LGA" : "LGB");
        residue.SetChainID('A');
        residue.SetResidueNumber(i < 3 ? 1 : 2);
        OEChem::OEAtomSetResidue(atom, residue);
        set_coords(mol, atom, xyz.at(i));
    }
    mol.SetDimension(3);
    const AssessmentResult result = LigandPlanarityAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_ligands"), 2.0);
    EXPECT_EQ(metric(result, "n_groups"), 1.0);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings.front().message.rfind("A LGA 1 amide_like C2 O1 ", 0), 0U)
        << result.findings.front().message;
}

} // namespace vallis::chem::health::test
