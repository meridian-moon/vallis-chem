#include <gtest/gtest.h>

#include "ligand/working_copy.h"
#include "vallis/chem/health/context.h"

#include <oechem.h>

#include <array>

namespace vallis::chem::health::test {

namespace {

struct Drawing {
    const char* input;
    const char* normalized;
};

// The drawings QuacPac's OEHypervalentNormalization gave on 2026-11-24
// (decision 14), as OEMolToSmiles writes them after prepare_for_matching. A
// QuacPac release that draws any of these differently fails here, before it
// can change which Allen rows match.
// clang-format off
constexpr std::array<Drawing, 20> DRAWINGS{{
    {"CS(=O)C", "CS(=O)C"},
    {"C[S+](C)[O-]", "CS(=O)C"},
    {"CS(=O)(=O)C", "CS(=O)(=O)C"},
    {"C[S+2]([O-])([O-])C", "CS(=O)(=O)C"},
    {"C[N+](=O)[O-]", "CN(=O)=O"},
    {"CN(=O)=O", "CN(=O)=O"},
    {"[O-][n+]1ccccc1", "c1ccn(=O)cc1"},
    {"O=N1=CC=CC=C1", "c1ccn(=O)cc1"},
    {"CN=[N+]=[N-]", "CN=N#N"},
    {"CN=N#N", "CN=N#N"},
    {"CC(=O)[O-]", "CC(=O)[O-]"},
    {"C[NH3+]", "C[NH3+]"},
    {"[O-]S(=O)(=O)[O-]", "[O-]S(=O)(=O)[O-]"},
    {"CN=[S+][S-]", "CN=S=S"},
    {"C[P+](C)(C)[O-]", "CP(=O)(C)C"},
    {"[O-][Cl+3]([O-])([O-])[O-]", "[O-]Cl(=O)(=O)=O"},
    {"C=[N+]=[N-]", "C=N#N"},
    {"C[N+](C)(C)[BH3-]", "[BH3]=N(C)(C)C"},
    {"C[S+](C)[CH2-]", "CS(=C)C"},
    {"C[N+](C)(C)C", "C[N+](C)(C)C"},
}};
// clang-format on

} // namespace

TEST(Normalization, PinsTheQuacPacDrawings) {
    for (const Drawing& drawing : DRAWINGS) {
        SCOPED_TRACE(drawing.input);
        OEChem::OEGraphMol mol;
        ASSERT_TRUE(OEChem::OESmilesToMol(mol, drawing.input));
        ligand::prepare_for_matching(mol);
        EXPECT_EQ(OEChem::OEMolToSmiles(mol), drawing.normalized);
    }
}

TEST(Normalization, WorkingCopyIsNormalizedAndTheInputIsNot) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "C[S+](C)[O-]"));
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_EQ(OEChem::OEMolToSmiles(copy.GetMolecule()), "CS(=O)C");
    EXPECT_EQ(OEChem::OEMolToSmiles(mol), "C[S+](C)[O-]");
}

} // namespace vallis::chem::health::test
