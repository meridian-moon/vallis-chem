// The usable Allen et al. (1987) rows whose example is drawn hypervalent,
// each with the same molecule drawn charge-separated, for tests only.
//
// Drawn once on 2026-11-24 (decision 14): each S, P, As, Se, Te, N, B or
// halogen atom of an example with more bonds than its neutral valence had one
// double bond to a terminal neighbour made single, with charges +1 and -1,
// until the valence fit its charge. A row added to the table with a
// hypervalent example needs an entry here.

#ifndef VALLIS_MOLHEALTH_TESTS_ALLEN_1987_OTHER_DRAWINGS_H
#define VALLIS_MOLHEALTH_TESTS_ALLEN_1987_OTHER_DRAWINGS_H

#include <array>

namespace Vallis::MolHealth::test {

/// \brief A row's example molecule drawn the other way; atoms mapped 1 and 2 are the bond.
struct AllenOtherDrawing {
    int row;
    const char* smiles;
};

// clang-format off
inline constexpr std::array<AllenOtherDrawing, 76> ALLEN_CHARGE_SEPARATED_EXAMPLES{{
    {5, "C[As+:1](C)([CH3:2])[O-]"},
    {7, "c1ccc(cc1)[As+:1](c2ccccc2)([c:2]3ccccc3)[O-]"},
    {15, "C[As+:1](C)([OH:2])[O-]"},
    {17, "C[As+:1](C)(C)[O-:2]"},
    {21, "C[As+:1](C)(C)[S-:2]"},
    {446, "[CH3:1][O:2][S+2](C)([O-])[O-]"},
    {507, "C[P+:2](C)([CH3:1])[O-]"},
    {508, "CC[P+:2](CC)([CH2:1]C)[O-]"},
    {509, "CC(C)[P+:2](C(C)C)([CH:1](C)C)[O-]"},
    {510, "CC(C)(C)[P+:2](C(C)(C)C)([C:1](C)(C)C)[O-]"},
    {514, "c1ccc(cc1)[P+:2](c2ccccc2)([c:1]3ccccc3)[O-]"},
    {515, "c1ccc(cc1)[P+:2](c2ccccc2)([c:1]3ccccc3)[N-][P+](c4ccccc4)(c5ccccc5)c6ccccc6"},
    {517, "c1ccc(cc1)[P+]2([N-][P+]([N-][P+:2]([N-]2)(c3ccccc3)[c:1]4ccccc4)(c5ccccc5)c6ccccc6)c7ccccc7"},
    {518, "CC[S+2:2]([CH2:1]C)([O-])[O-]"},
    {519, "C[S+2:2]([CH3:1])([O-])[O-]"},
    {520, "CO[S+2:2]([CH3:1])([O-])[O-]"},
    {521, "[CH3:1][S+2:2](N)([O-])[O-]"},
    {522, "CC[S+:2]([CH2:1]C)[O-]"},
    {523, "C[S+:2]([CH3:1])[O-]"},
    {544, "C[S+2:2]([c:1]1ccccc1)([O-])[O-]"},
    {545, "CO[S+2:2]([c:1]1ccccc1)([O-])[O-]"},
    {546, "c1cc[c:1](cc1)[S+2:2](N)([O-])[O-]"},
    {547, "C[S+:2]([c:1]1ccccc1)[O-]"},
    {576, "[O-][Cl+3:1]([O-])([O-])[O-:2]"},
    {577, "[N-]1[P+]([N-][P+]([N-][P+:2]1(Cl)[Cl:1])(Cl)Cl)(Cl)Cl"},
    {588, "[N-]1[P+]([N-][P+]([N-][P+:2]1(F)[F:1])(F)F)(F)F"},
    {590, "c1ccc(cc1)[N-][S+2:2]([O-])(F)[F:1]"},
    {644, "CO[P+:2]([NH2:1])(OC)[S-]"},
    {645, "CN(C)[P+:2](c1ccccc1)([N:1](C)C)[S-]"},
    {646, "CN(C)[P+:2]([N:1](C)C)(OC)[S-]"},
    {647, "N[P+:2](N)([NH2:1])[O-]"},
    {643, "c1ccc(cc1)[P+:2](c2ccccc2)([NH2:1])[O-]"},
    {649, "C[N:1]1[P+:2](N([P+]1(C)[S-])C)(C)[S-]"},
    {650, "N[P+:2]1([N-][P+]([N-][P+]([N-]1)(N)N)(N)N)[NH2:1]"},
    {651, "C1CN1[P+]2([N-][P+]([N-][P+:2]([N-]2)([N:1]3CC3)N4CC4)(N5CC5)N6CC6)N7CC7"},
    {652, "c1ccc(cc1)[P+:2](c2ccccc2)(c3ccccc3)[N-:1][P+](c4ccccc4)(c5ccccc5)c6ccccc6"},
    {653, "C[N-:1][P+:2](c1ccccc1)(c2ccccc2)c3ccccc3"},
    {654, "[N-:1]1[P+]([N-][P+]([N-][P+:2]1(Cl)Cl)(Cl)Cl)(Cl)Cl"},
    {655, "[N-]1[P+:2]([N-:1][S+]([N-][P+]1(Cl)Cl)Cl)(Cl)Cl"},
    {656, "C[S+2:2]([NH2:1])([O-])[O-]"},
    {657, "C[NH:1][S+2:2](C)([O-])[O-]"},
    {658, "C[N:1](C)[S+2:2](C)([O-])[O-]"},
    {663, "c1ccc(cc1)[P+]2([N-:1][S:2][N-][S+]=N2)c3ccccc3"},
    {664, "CC(C)(C)[N-:1][S+:2]=NC(C)(C)C"},
    {684, "C[O:1][P+:2]([O-])([O-])[O-]"},
    {685, "O[P+:2]([OH:1])([O-])[O-]"},
    {686, "CO[P+:2]([O-])([O-])[O:1]C"},
    {687, "CO[P+:2]([O-])(OC)[O:1]C"},
    {688, "c1ccc(cc1)O[P+:2]([O-])(Oc2ccccc2)[O:1]c3ccccc3"},
    {689, "C[P+:2](C)([OH:1])[O-]"},
    {690, "CO[P+:2](C)([O-])[O:1]C"},
    {691, "CO[P+]1([N-][P+]([N-][P+:2]([N-]1)([O:1]C)OC)(OC)OC)OC"},
    {692, "CO[P+:2]([O-:1])([O-])[O-]"},
    {693, "O[P+:2](O)([O-:1])[O-]"},
    {694, "CO[P+:2]([O-:1])([O-])OC"},
    {695, "CO[P+:2]([O-:1])(OC)OC"},
    {696, "C[P+:2](C)(C)[O-:1]"},
    {697, "N[P+:2](N)(N)[O-:1]"},
    {698, "c1ccc(cc1)[P+:2](c2ccccc2)(N)[O-:1]"},
    {699, "C[P+:2](C)(O)[O-:1]"},
    {700, "CO[P+:2](C)([O-:1])OC"},
    {702, "C[O:1][S+2:2](C)([O-])[O-]"},
    {703, "C[O:1][S+2:2](c1ccccc1)([O-])[O-]"},
    {701, "C[O:1][S+2:2](C(F)(F)F)([O-])[O-]"},
    {704, "C[S+2:2](C)([O-])[O-:1]"},
    {706, "C[S+2:2](N)([O-])[O-:1]"},
    {705, "N[S+2:2](N)([O-])[O-:1]"},
    {707, "CO[S+2:2](C)([O-])[O-:1]"},
    {708, "[O-][S+2:2]([O-:1])([O-])[O-]"},
    {709, "C[S+:2](C)[O-:1]"},
    {718, "C[P+:1](C)([P+:2](C)(C)[S-])[S-]"},
    {723, "C[P+:1](C)(C)[S-:2]"},
    {724, "CO[P+:1](C)(OC)[S-:2]"},
    {725, "CO[P+:1](OC)(OC)[S-:2]"},
    {726, "C[P+:1](C)(C)[Se-:2]"},
    {733, "CC(C)(C)c1cc(c(c(c1)C(C)(C)C)N=[S+:1][S-:2])C(C)(C)C"},
}};
// clang-format on

} // namespace Vallis::MolHealth::test

#endif // VALLIS_MOLHEALTH_TESTS_ALLEN_1987_OTHER_DRAWINGS_H
