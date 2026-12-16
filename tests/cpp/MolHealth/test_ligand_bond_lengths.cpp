#include <gtest/gtest.h>

#include "ligand/allen_matcher.h"
#include "ligand/working_copy.h"
#include "test_helpers.h"
#include "vallis/chem/MolHealth/assessments/ligand_bond_lengths.h"
#include "vallis/chem/MolHealth/context.h"

#include <oechem.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace Vallis::MolHealth::test {

namespace {

struct FixtureCounts {
    const char* file;
    double ligands;
    double bonds;
    double assessed;
    double unmatched;
    double outliers;
};

// Measured 2026-11-24. 6LU7's three warnings are real: the inhibitor's
// isoxazole O1-N, its amide to ALA 2 and its ester C-O are long or short
// in the deposited coordinates.
constexpr std::array<FixtureCounts, 5> FIXTURES{{
    {"1A6M.pdb", 4, 55, 32, 23, 0},
    {"1IEP.pdb", 2, 82, 38, 44, 0},
    {"6LU7.pdb", 3, 33, 22, 11, 3},
    {"1IGT.pdb", 18, 238, 142, 96, 0},
    {"STI_ideal.sdf", 1, 41, 19, 22, 0},
}};

/// Move ``moved`` along the bond from ``fixed`` so that the bond's Z is ``z``.
void set_bond_z(OEChem::OEMolBase& mol, const OEChem::OEAtomBase* fixed, OEChem::OEAtomBase* moved,
                double d, double sigma_eff, double z) {
    const auto a = coords(mol, fixed);
    const auto b = coords(mol, moved);
    std::array<double, 3> unit{b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    const double length = std::sqrt(unit[0] * unit[0] + unit[1] * unit[1] + unit[2] * unit[2]);
    const double target = d + z * sigma_eff;
    set_coords(mol, moved,
               {a[0] + unit[0] / length * target, a[1] + unit[1] / length * target,
                a[2] + unit[2] / length * target});
}

/// The findings whose two atoms are exactly ``a`` and ``b``.
std::vector<Finding> findings_for(const AssessmentResult& result, const OEChem::OEAtomBase* a,
                                  const OEChem::OEAtomBase* b) {
    std::vector<Finding> out;
    for (const Finding& finding : result.findings) {
        if (finding.atoms.size() == 2 && mentions_atom(finding, a) && mentions_atom(finding, b)) {
            out.push_back(finding);
        }
    }
    return out;
}

} // namespace

TEST(LigandBondLengths, NameAndDescription) {
    const LigandBondLengthAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "ligand_bond_lengths");
    EXPECT_EQ(assessment.GetDescription(),
              "Compares small-molecule bond lengths with the mean values of Allen et al. (1987).");
    EXPECT_DOUBLE_EQ(assessment.GetOptions().slop, 0.02);
    EXPECT_DOUBLE_EQ(assessment.GetOptions().warning_z, 4.0);
    EXPECT_DOUBLE_EQ(assessment.GetOptions().error_z, 10.0);
}

TEST(LigandBondLengths, InvalidOptionsThrow) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (const LigandBondLengthOptions& options :
         {LigandBondLengthOptions{nan, 4.0, 10.0}, LigandBondLengthOptions{inf, 4.0, 10.0},
          LigandBondLengthOptions{-0.01, 4.0, 10.0}, LigandBondLengthOptions{0.02, nan, 10.0},
          LigandBondLengthOptions{0.02, 4.0, inf}, LigandBondLengthOptions{0.02, -1.0, 10.0},
          LigandBondLengthOptions{0.02, 5.0, 4.0}}) {
        EXPECT_THROW(LigandBondLengthAssessment{options}, std::invalid_argument);
    }
    EXPECT_NO_THROW(LigandBondLengthAssessment(LigandBondLengthOptions{0.0, 4.0, 4.0}));
}

TEST(LigandBondLengths, FixtureCounts) {
    for (const FixtureCounts& fixture : FIXTURES) {
        SCOPED_TRACE(fixture.file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, fixture.file);
        const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
        EXPECT_EQ(metric(result, "n_ligands"), fixture.ligands);
        EXPECT_EQ(metric(result, "n_bonds"), fixture.bonds);
        EXPECT_EQ(metric(result, "n_assessed"), fixture.assessed);
        EXPECT_EQ(metric(result, "n_unmatched"), fixture.unmatched);
        EXPECT_EQ(metric(result, "n_outliers"), fixture.outliers);
        EXPECT_GT(metric(result, "rmsz"), 0.0);
        EXPECT_EQ(result.status, fixture.outliers > 0 ? Status::WARN : Status::PASS);
    }
}

TEST(LigandBondLengths, FindingCarriesTheRowAndTheMessageNamesIt) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 3U);
    const Finding& finding = result.findings[1];
    EXPECT_EQ(finding.code, "ligand_bond_length_outlier");
    EXPECT_EQ(finding.severity, Severity::WARNING);
    EXPECT_EQ(finding.message,
              "C 02J 1 C-C ALA 2 N 1.465 A, expected 1.334 (Allen row 323: Csp2-N(3) Csp2-Nsp2 "
              "(N planar) in: acyclic amides C*-NH-C=O), sigma_eff 0.023, Z 5.7");
    EXPECT_DOUBLE_EQ(finding.expected, 1.334);
    EXPECT_NEAR(finding.observed, 1.465, 0.0005);
    ASSERT_EQ(finding.details.size(), 4U);
    EXPECT_EQ(finding.details[0].name, "sigma");
    EXPECT_EQ(finding.details[1].name, "sigma_eff");
    EXPECT_EQ(finding.details[2].name, "n");
    EXPECT_EQ(finding.details[3].name, "allen_row");
    EXPECT_EQ(finding.details[3].value, 323.0);
    EXPECT_NEAR(finding.details[1].value,
                std::sqrt(finding.details[0].value * finding.details[0].value + 0.02 * 0.02),
                1e-12);
    EXPECT_NEAR(finding.deviation, (finding.observed - finding.expected) / finding.details[1].value,
                1e-12);
}

TEST(LigandBondLengths, StretchedBondWarnsThenErrs) {
    // STI_ideal.sdf atom 36 is the methyl carbon on ring atom 14, and its only
    // heavy neighbour, so moving it changes no other assessed bond.
    for (const auto& [z, severity] :
         {std::pair{6.0, Severity::WARNING}, std::pair{12.0, Severity::ERROR}}) {
        SCOPED_TRACE(z);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, "STI_ideal.sdf");
        const OEChem::OEAtomBase* ring = mol.GetAtom(OEChem::OEHasAtomIdx(14));
        OEChem::OEAtomBase* methyl = mol.GetAtom(OEChem::OEHasAtomIdx(36));
        ASSERT_EQ(methyl->GetHvyDegree(), 1U);
        // Row 129 (Car-CH3): d 1.506, sigma 0.011.
        const double sigma_eff = std::sqrt(0.011 * 0.011 + 0.02 * 0.02);
        set_bond_z(mol, ring, methyl, 1.506, sigma_eff, z);
        const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
        ASSERT_EQ(result.findings.size(), 1U);
        const Finding& finding = result.findings.front();
        EXPECT_EQ(finding.severity, severity);
        EXPECT_TRUE(mentions_atom(finding, ring) && mentions_atom(finding, methyl));
        EXPECT_EQ(finding.kind, FindingKind::BOND);
        EXPECT_EQ(roles_of(finding), (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::SUBJECT}));
        EXPECT_NEAR(finding.deviation, z, 1e-3); // coordinates are single precision
        EXPECT_EQ(finding.details[3].value, 129.0);
        EXPECT_EQ(result.status, severity == Severity::ERROR ? Status::FAIL : Status::WARN);
    }
}

TEST(LigandBondLengths, CrambinHasNoSmallMolecules) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no small-molecule residues");
    ASSERT_EQ(result.metrics.size(), 5U);
    EXPECT_EQ(metric(result, "n_ligands"), 0.0);
    EXPECT_EQ(metric(result, "n_bonds"), 0.0);
    EXPECT_THROW(metric(result, "rmsz"), std::runtime_error);
}

TEST(LigandBondLengths, NoMatchedBondIsNotApplicable) {
    OEChem::OEGraphMol mol;
    make_residue(mol, "BrBr", "BR2"); // no Allen row describes Br-Br
    set_coords(mol, mol.GetAtom(OEChem::OEHasAtomIdx(1)), {2.28, 0.0, 0.0});
    mol.SetDimension(3);
    const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no small-molecule bonds matched an Allen (1987) row");
    EXPECT_EQ(metric(result, "n_bonds"), 1.0);
    EXPECT_EQ(metric(result, "n_unmatched"), 1.0);
    EXPECT_EQ(metric(result, "n_assessed"), 0.0);
}

TEST(LigandBondLengths, NonFiniteCoordinatesAreSkipped) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    OEChem::OEAtomBase* ring = mol.GetAtom(OEChem::OEHasAtomIdx(14));
    // Bonds to atom 14 that a row matches: they are skipped, and stay in n_bonds.
    std::size_t touching = 0;
    {
        const StructureContext ctx(mol);
        const ligand::WorkingCopy copy(ctx);
        for (const ligand::BondMatch& match : ligand::match_allen_rows(copy)) {
            touching += match.row != nullptr &&
                                (match.bond->GetBgn() == ring || match.bond->GetEnd() == ring)
                            ? 1U
                            : 0U;
        }
    }
    ASSERT_GT(touching, 0U);
    set_x_nan(mol, ring);
    const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_bonds"), 41.0);
    EXPECT_EQ(metric(result, "n_assessed"), 19.0 - static_cast<double>(touching));
    EXPECT_TRUE(std::isfinite(metric(result, "rmsz")));

    set_all_x_nan(mol);
    const AssessmentResult none = LigandBondLengthAssessment().Run(mol);
    EXPECT_EQ(none.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(none.message, "no matched small-molecule bonds could be measured");
    EXPECT_EQ(metric(none, "n_assessed"), 0.0);
}

TEST(LigandBondLengths, ZeroLengthBondIsAnError) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    OEChem::OEAtomBase* methyl = mol.GetAtom(OEChem::OEHasAtomIdx(36));
    set_coords(mol, methyl, coords(mol, mol.GetAtom(OEChem::OEHasAtomIdx(14))));
    const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
    ASSERT_FALSE(result.findings.empty());
    EXPECT_EQ(result.status, Status::FAIL);
}

TEST(LigandBondLengths, DuplicateNamedAtomsAreNotAssessed) {
    // A second copy of an STI atom, as an alternate location the reader kept,
    // placed far out: were its bond assessed, it would be an error.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1IEP.pdb");
    const AssessmentResult before = LigandBondLengthAssessment().Run(mol);
    OEChem::OEAtomBase* original = nullptr;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (trimmed(OEChem::OEAtomGetResidue(atom).GetName()) == "STI" &&
            atom->GetHvyDegree() == 1 && atom->IsCarbon()) {
            original = atom;
            break;
        }
    }
    ASSERT_NE(original, nullptr);
    OEChem::OEAtomBase* neighbour = nullptr;
    for (OESystem::OEIter<OEChem::OEAtomBase> nbr = original->GetAtoms(); nbr; ++nbr) {
        if (!nbr->IsHydrogen()) {
            neighbour = nbr;
        }
    }
    OEChem::OEAtomBase* duplicate = mol.NewAtom(OEChem::OEElemNo::C);
    duplicate->SetName(original->GetName());
    OEChem::OEAtomSetResidue(duplicate, OEChem::OEAtomGetResidue(original));
    const auto xyz = coords(mol, neighbour);
    set_coords(mol, duplicate, {xyz[0] + 3.0, xyz[1], xyz[2]});
    mol.NewBond(neighbour, duplicate, 1);
    const AssessmentResult after = LigandBondLengthAssessment().Run(mol);
    EXPECT_EQ(metric(after, "n_bonds"), metric(before, "n_bonds"));
    EXPECT_EQ(metric(after, "n_outliers"), metric(before, "n_outliers"));
    for (const Finding& finding : after.findings) {
        EXPECT_FALSE(mentions_atom(finding, duplicate));
    }
}

TEST(LigandBondLengths, MetalBondsAreNeverAssessed) {
    // 1A6M's heme iron is bonded to the four pyrrole nitrogens.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1A6M.pdb");
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    for (const ligand::BondMatch& match : ligand::match_allen_rows(copy)) {
        EXPECT_FALSE(match.bond->GetBgn()->IsMetal() || match.bond->GetEnd()->IsMetal());
    }
    std::size_t iron_bonds = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (atom->GetAtomicNum() == OEChem::OEElemNo::Fe) {
            iron_bonds += atom->GetDegree();
        }
    }
    EXPECT_GT(iron_bonds, 0U);
}

TEST(LigandBondLengths, BondBetweenTwoSugarsGivesOneFinding) {
    // 1IGT's N-glycans: stretch a glycosidic bond between two NAG residues.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1IGT.pdb");
    OEChem::OEAtomBase* first = nullptr;
    OEChem::OEAtomBase* second = nullptr;
    for (OESystem::OEIter<OEChem::OEBondBase> bond = mol.GetBonds(); bond && first == nullptr;
         ++bond) {
        const OEChem::OEResidue& a = OEChem::OEAtomGetResidue(bond->GetBgn());
        const OEChem::OEResidue& b = OEChem::OEAtomGetResidue(bond->GetEnd());
        if (trimmed(a.GetName()) == "NAG" && trimmed(b.GetName()) == "NAG" &&
            a.GetResidueNumber() != b.GetResidueNumber()) {
            first = bond->GetBgn();
            second = bond->GetEnd();
        }
    }
    ASSERT_NE(first, nullptr);
    set_bond_z(mol, first, second, 1.43, 0.02, 30.0);
    const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
    EXPECT_EQ(findings_for(result, first, second).size(), 1U);
}

} // namespace Vallis::MolHealth::test
