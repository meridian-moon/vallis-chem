#include <gtest/gtest.h>

#include "ligand/planar_groups.h"
#include "ligand/working_copy.h"
#include "test_helpers.h"
#include "vallis/chem/health/context.h"

#include <oechem.h>

#include <cstddef>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::health::test {

namespace {

struct GroupSummary {
    std::string kind;
    std::size_t core;
    std::size_t members;

    bool operator==(const GroupSummary& other) const {
        return kind == other.kind && core == other.core && members == other.members;
    }
};

std::ostream& operator<<(std::ostream& out, const GroupSummary& group) {
    return out << group.kind << "/" << group.core << "/" << group.members;
}

/// The groups of a SMILES molecule, which is one small molecule (no residue data).
std::vector<GroupSummary> groups_of(const std::string& smiles) {
    OEChem::OEGraphMol mol;
    if (!OEChem::OESmilesToMol(mol, smiles)) {
        throw std::runtime_error("cannot parse " + smiles);
    }
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    std::vector<GroupSummary> out;
    for (const ligand::PlanarGroup& group : ligand::find_planar_groups(copy)) {
        out.push_back(
            {ligand::planar_group_kind_name(group.kind), group.core.size(), group.members.size()});
    }
    return out;
}

} // namespace

TEST(PlanarGroups, BenzeneRingWithItsSubstituent) {
    EXPECT_EQ(groups_of("Cc1ccccc1"), (std::vector<GroupSummary>{{"aromatic_ring", 6, 7}}));
}

TEST(PlanarGroups, FusedRingsGiveOneGroupPerFiveOrSixRing) {
    // Naphthalene: each ring's members are its six atoms and the two atoms of
    // the other ring bonded to the fusion atoms.
    EXPECT_EQ(groups_of("c1ccc2ccccc2c1"),
              (std::vector<GroupSummary>{{"aromatic_ring", 6, 8}, {"aromatic_ring", 6, 8}}));
    // Indole: the five- and the six-membered ring.
    EXPECT_EQ(groups_of("c1ccc2[nH]ccc2c1"),
              (std::vector<GroupSummary>{{"aromatic_ring", 6, 8}, {"aromatic_ring", 5, 7}}));
    // Azulene: the OpenEye model leaves the fusion bond non-aromatic, so no
    // cycle of five or six atoms has only aromatic bonds.
    EXPECT_TRUE(groups_of("c1ccc2cccc2cc1").empty());
}

TEST(PlanarGroups, AmideReplacesItsDoubleBondGroup) {
    // N-methylacetamide: C=O core, members C, O, CH3, N and the N-methyl.
    EXPECT_EQ(groups_of("CC(=O)NC"), (std::vector<GroupSummary>{{"amide_like", 2, 5}}));
    // Guanidinium takes in the neighbours of both single-bonded nitrogens.
    EXPECT_EQ(groups_of("CN=C(NC)NC"), (std::vector<GroupSummary>{{"amide_like", 2, 7}}));
}

TEST(PlanarGroups, KetonesAndAlkenesAreDoubleBondGroups) {
    EXPECT_EQ(groups_of("CC(=O)CC"), (std::vector<GroupSummary>{{"double_bond", 2, 4}}));
    EXPECT_EQ(groups_of("CC=CC"), (std::vector<GroupSummary>{{"double_bond", 2, 4}}));
}

TEST(PlanarGroups, SmallAndExcludedDoubleBondsGiveNoGroup) {
    EXPECT_TRUE(groups_of("CC=O").empty());        // three members
    EXPECT_TRUE(groups_of("CS(=O)C").empty());     // S with three heavy neighbours
    EXPECT_TRUE(groups_of("CC=C=CC").empty());     // allene: cumulated atom
    EXPECT_TRUE(groups_of("CCP(=O)(C)C").empty()); // double bond to P
    EXPECT_TRUE(groups_of("CN=N#N").empty());      // azide after normalization
    // Each of these has a two-connected atom with two multiple bonds, which is
    // linear, so it cannot share a plane with its neighbours.
    EXPECT_TRUE(groups_of("CC=C=O").empty());          // ketene
    EXPECT_TRUE(groups_of("CN=C=O").empty());          // isocyanate
    EXPECT_TRUE(groups_of("CC(=[N+]=[N-])C").empty()); // diazo
    // Normalization draws these with a double bond to a four-connected N.
    EXPECT_TRUE(groups_of("C[N+](C)(C)[O-]").empty());   // amine N-oxide
    EXPECT_TRUE(groups_of("C[N+](C)(C)[CH2-]").empty()); // ammonium ylide
}

TEST(PlanarGroups, NitroNitroneAndNOxideGiveDoubleBondGroups) {
    // A nitro N has three connections, so it is not cumulated. Both N=O bonds
    // give the members {N, O, O, C}, which count once.
    EXPECT_EQ(groups_of("CC[N+](=O)[O-]"), (std::vector<GroupSummary>{{"double_bond", 2, 4}}));
    EXPECT_EQ(groups_of("CCN(=O)=O"), (std::vector<GroupSummary>{{"double_bond", 2, 4}}));
    // Nitrone: the N=C group has five members (both carbons of the C=N, the
    // other methyl, N and O); the N=O group has the four atoms N, O and the
    // two carbons on N, so the sets differ and both are kept.
    EXPECT_EQ(groups_of("CC=[N+](C)[O-]"),
              (std::vector<GroupSummary>{{"double_bond", 2, 5}, {"double_bond", 2, 4}}));
    // Pyridine N-oxide: the ring, plus N=O with members N, O and the two
    // ring carbons bonded to N.
    EXPECT_EQ(groups_of("[O-][n+]1ccccc1"),
              (std::vector<GroupSummary>{{"aromatic_ring", 6, 7}, {"double_bond", 2, 4}}));
    // Azoxy: N=N has members N, N, two methyls and O (5); N=O has N, O, N, C (4).
    EXPECT_EQ(groups_of("CN=[N+](C)[O-]"),
              (std::vector<GroupSummary>{{"double_bond", 2, 5}, {"double_bond", 2, 4}}));
}

TEST(PlanarGroups, AminimideKeepsOnlyItsAcylGroup) {
    // The normalized aminimide is CC(=O)N=N(C)(C)C: the N=N bond gives no
    // group, and the acyl C=O gives the one amide-like group.
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "C[N+](C)(C)[N-]C(=O)C"));
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    const std::vector<ligand::PlanarGroup> groups = ligand::find_planar_groups(copy);
    ASSERT_EQ(groups.size(), 1U);
    EXPECT_STREQ(ligand::planar_group_kind_name(groups[0].kind), "amide_like");
    for (const OEChem::OEAtomBase* atom : groups[0].core) {
        EXPECT_FALSE(atom->IsNitrogen() && atom->GetExplicitDegree() == 4U);
    }
}

TEST(PlanarGroups, IminiumAndImineKeepTheirDoubleBondGroups) {
    EXPECT_EQ(groups_of("CC=[NH+]C"), (std::vector<GroupSummary>{{"double_bond", 2, 4}}));
    EXPECT_EQ(groups_of("CC=NC"), (std::vector<GroupSummary>{{"double_bond", 2, 4}}));
}

TEST(PlanarGroups, MetalsAreNeverMembers) {
    // A metal bonded to a ring atom is left out of the ring's members.
    for (const GroupSummary& group : groups_of("[Zn]c1ccccc1")) {
        EXPECT_EQ(group.members, 6U) << group;
    }
}

TEST(PlanarGroups, MembersMayLieOutsideTheSmallMolecules) {
    // 6LU7's inhibitor is bonded to Cys145 SG; the SG is a member of the
    // former double bond's group although it is a protein atom.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    bool protein_member = false;
    for (const ligand::PlanarGroup& group : ligand::find_planar_groups(copy)) {
        for (const OEChem::OEAtomBase* atom : group.core) {
            EXPECT_TRUE(copy.IsSmallMoleculeAtom(atom));
        }
        for (const OEChem::OEAtomBase* atom : group.members) {
            protein_member = protein_member || !copy.IsSmallMoleculeAtom(atom);
        }
    }
    EXPECT_TRUE(protein_member);
}

} // namespace vallis::chem::health::test
