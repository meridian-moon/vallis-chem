#include "vallis/chem/annotation.h"

#include "annotation_test_helpers.h"
#include "construct.h"
#include "vallis/chem/io/structure/oemol_bridge.h"

#include <gtest/gtest.h>

#include <oebio.h>
#include <oechem.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::annotation {

using test::read_test_molecule;

namespace {

std::size_t count_observed(const Construct& construct) {
    return static_cast<std::size_t>(
        std::count_if(construct.residues.begin(), construct.residues.end(),
                      [](const ConstructResidue& r) { return r.observed; }));
}

/// Remove the REMARK 465 (missing residues) lines from a molecule's PDB header data, keeping
/// every other pair in order.
void remove_missing_residue_records(OEChem::OEMolBase& mol) {
    std::vector<std::pair<std::string, std::string>> kept;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> pair = OEChem::OEGetPDBDataPairs(mol); pair;
         ++pair) {
        const std::string tag = pair->GetTag();
        const std::string value = pair->GetValue();
        if (tag.starts_with("REMARK") && value.starts_with(" 465")) {
            continue;
        }
        kept.emplace_back(tag, value);
    }
    OEChem::OEClearPDBData(mol);
    for (const auto& [tag, value] : kept) {
        OEChem::OEAddPDBData(mol, tag, value);
    }
}

/// Give every atom of one residue of a chain a new residue name.
void rename_residue(OEChem::OEMolBase& mol, const std::string& chain, int number,
                    const std::string& name) {
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
        if (residue.GetExtChainID() == chain && residue.GetResidueNumber() == number) {
            residue.SetName(name.c_str());
            OEChem::OEAtomSetResidue(atom, residue);
        }
    }
}

std::vector<bool> observed_flags(const Construct& construct) {
    std::vector<bool> flags;
    flags.reserve(construct.residues.size());
    for (const ConstructResidue& r : construct.residues) {
        flags.push_back(r.observed);
    }
    return flags;
}

std::string construct_codes(const Construct& construct) {
    std::string codes;
    codes.reserve(construct.residues.size());
    for (const ConstructResidue& r : construct.residues) {
        codes.push_back(r.code);
    }
    return codes;
}

/// The PDB reader's default flavour, named so that tests whose residues share an author number
/// do not depend on what a stream defaults to.
constexpr unsigned int DEFAULT_PDB_FLAVOR =
    OEChem::OEIFlavor::Generic::Default | OEChem::OEIFlavor::PDB::Default;

void read_with_default_flavor(OEChem::OEMolBase& mol, const std::string& file_name) {
    const std::string path = std::string(VALLIS_ANNOTATION_TEST_DATA_DIR) + "/" + file_name;
    OEChem::oemolistream stream;
    ASSERT_TRUE(stream.open(path));
    stream.SetFlavor(OEChem::OEFormat::PDB, DEFAULT_PDB_FLAVOR);
    ASSERT_TRUE(OEChem::OEReadMolecule(stream, mol));
}

void read_pdb_text(OEChem::OEMolBase& mol, const std::string& text) {
    OEChem::oemolistream stream;
    stream.SetFormat(OEChem::OEFormat::PDB);
    stream.SetFlavor(OEChem::OEFormat::PDB, DEFAULT_PDB_FLAVOR);
    ASSERT_TRUE(stream.openstring(text));
    ASSERT_TRUE(OEChem::OEReadMolecule(stream, mol));
}

struct PdbResidue {
    std::string name;
    int number = 0;
    char insertion_code = ' ';
};

std::string seqres_line(const std::vector<std::string>& names) {
    std::array<char, 32> start{};
    std::snprintf(start.data(), start.size(), "SEQRES   1 A %4zu ", names.size());
    std::string line = start.data();
    for (const std::string& name : names) {
        line += " " + name;
    }
    return line;
}

std::string expression_tag_line(const std::string& name, int number, char insertion_code = ' ') {
    std::array<char, 96> line{};
    std::snprintf(line.data(), line.size(), "SEQADV XXXX %3s A %4d%c UNP  %-9s %3s %5s %-21s",
                  name.c_str(), number, insertion_code, "P00000", "", "", "EXPRESSION TAG");
    return line.data();
}

/// A PDB record of chain A: a HEADER, the given header lines, then the backbone atoms N, CA,
/// C and O of each residue, a residue without a one-letter code as HETATM.
std::string chain_a_pdb(const std::vector<std::string>& header_lines,
                        const std::vector<PdbResidue>& residues) {
    std::string text =
        "HEADER    TEST FIXTURE                            22-DEC-26   XXXX              \n";
    for (const std::string& line : header_lines) {
        text += line + "\n";
    }
    struct BackboneAtom {
        const char* name;
        double dx;
        double dy;
        const char* element;
    };
    constexpr std::array<BackboneAtom, 4> BACKBONE = {{{" N  ", 0.0, 0.0, "N"},
                                                       {" CA ", 1.46, 0.0, "C"},
                                                       {" C  ", 2.0, 1.42, "C"},
                                                       {" O  ", 1.3, 2.4, "O"}}};
    int serial = 0;
    for (std::size_t i = 0; i < residues.size(); ++i) {
        const PdbResidue& residue = residues[i];
        const bool het = residue.name == "LIG";
        for (const BackboneAtom& atom : BACKBONE) {
            std::array<char, 96> line{};
            std::snprintf(line.data(), line.size(),
                          "%-6s%5d %-4s %3s A%4d%c   %8.3f%8.3f%8.3f  1.00  0.00          %2s",
                          het ? "HETATM" : "ATOM", ++serial, atom.name, residue.name.c_str(),
                          residue.number, residue.insertion_code,
                          3.8 * static_cast<double>(i) + atom.dx, atom.dy, 0.0, atom.element);
            text += std::string(line.data()) + "\n";
        }
    }
    return text + "END\n";
}

} // namespace

TEST(Construct, EntitySequenceGivesUnobservedPositions) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "mmcif/2rh1.cif.gz");
    const Construct c = build_construct(mol, "A");
    EXPECT_TRUE(c.from_entity);
    EXPECT_EQ(c.residues.size(), 500u);
    EXPECT_GT(c.residues.size(), count_observed(c));
    // 2RH1 chain A: the seven N-terminal tag residues (author -6..0) are not observed, and the
    // first observed residue is author 29 at construct position 36.
    for (int i = 0; i < 7; ++i) {
        EXPECT_FALSE(c.residues[static_cast<std::size_t>(i)].observed);
        EXPECT_TRUE(c.residues[static_cast<std::size_t>(i)].expression_tag) << "position " << i + 1;
    }
    EXPECT_EQ(c.residues[0].code, 'D');
    EXPECT_EQ(c.residues[7].code, 'M');
    EXPECT_FALSE(c.residues[7].expression_tag);
    EXPECT_FALSE(c.residues[20].expression_tag);
    EXPECT_TRUE(c.residues[35].observed);
    EXPECT_EQ(c.residues[35].key.number, 29);
    EXPECT_EQ(c.residues[35].key.chain, "A");
    EXPECT_FALSE(c.residues[35].expression_tag);
}

// A PDB-format record's label ids are derived from its observed residues, so the observed
// residues are placed on the SEQRES entity by sequence and REMARK 465 author numbers instead.
TEST(Construct, PdbFormatPlacesObservedResiduesOnTheEntity) {
    OEChem::OEGraphMol cif_mol;
    read_test_molecule(cif_mol, "mmcif/2rh1.cif.gz");
    const Construct expected = build_construct(cif_mol, "A");
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "mmcif/2rh1.pdb.gz");
    const Construct c = build_construct(mol, "A");
    EXPECT_TRUE(c.from_entity);
    ASSERT_EQ(c.residues.size(), expected.residues.size());
    EXPECT_EQ(count_observed(c), 442u);
    for (std::size_t i = 0; i < 7; ++i) {
        EXPECT_FALSE(c.residues[i].observed);
        EXPECT_TRUE(c.residues[i].expression_tag) << "position " << i + 1;
    }
    for (std::size_t i = 0; i < c.residues.size(); ++i) {
        EXPECT_EQ(c.residues[i].code, expected.residues[i].code) << "position " << i + 1;
        EXPECT_EQ(c.residues[i].observed, expected.residues[i].observed) << "position " << i + 1;
        EXPECT_EQ(c.residues[i].expression_tag, expected.residues[i].expression_tag)
            << "position " << i + 1;
        if (c.residues[i].observed) {
            EXPECT_EQ(c.residues[i].key.number, expected.residues[i].key.number) << i + 1;
            EXPECT_EQ(c.residues[i].key.insertion_code, expected.residues[i].key.insertion_code)
                << i + 1;
            EXPECT_EQ(c.residues[i].key.name, expected.residues[i].key.name) << i + 1;
        }
    }
}

// Without REMARK 465 the gaps come from the alignment of the observed residues to SEQRES.
TEST(Construct, PdbFormatWithoutMissingResidueRecordsKeepsTheEntity) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "mmcif/2rh1.pdb.gz");
    remove_missing_residue_records(mol);
    const Construct c = build_construct(mol, "A");
    EXPECT_TRUE(c.from_entity);
    EXPECT_EQ(c.residues.size(), 500u);
    EXPECT_EQ(count_observed(c), 442u);
}

// Chain A of the fixture: SEQRES MGGGKWAAAFYD, observed 1-5 and 101-105, REMARK 465 names
// GLY 3A (an insertion code) and ALA 100 (after the numbering jump from 5). Both gaps sit in
// runs of repeated letters, so only the records say which positions are unobserved.
TEST(Construct, MissingResidueRecordsPinInsertionCodedAndRenumberedGaps) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "construct_placement.pdb");
    const Construct c = build_construct(mol, "A");
    EXPECT_TRUE(c.from_entity);
    EXPECT_EQ(construct_codes(c), "MGGGKWAAAFYD");
    const std::vector<bool> expected_observed = {true,  true, true, false, true, true,
                                                 false, true, true, true,  true, true};
    EXPECT_EQ(observed_flags(c), expected_observed);
    const std::vector<int> expected_numbers = {1, 2, 3, 0, 4, 5, 0, 101, 102, 103, 104, 105};
    for (std::size_t i = 0; i < c.residues.size(); ++i) {
        if (c.residues[i].observed) {
            EXPECT_EQ(c.residues[i].key.number, expected_numbers[i]) << "position " << i + 1;
        }
    }

    // Without the records the aligner's tie breaking decides, and it puts the GLY gap first.
    OEChem::OEGraphMol stripped;
    read_test_molecule(stripped, "construct_placement.pdb");
    remove_missing_residue_records(stripped);
    const Construct aligned = build_construct(stripped, "A");
    EXPECT_TRUE(aligned.from_entity);
    EXPECT_EQ(count_observed(aligned), 10u);
    EXPECT_NE(observed_flags(aligned), expected_observed);
}

// Chain B: SEQRES SATAS, observed SER 1, THR 3, SER 5, no REMARK 465. The aligner prefers a
// gapless mismatch with free reference end gaps, but the residues still fit on identical
// letters.
TEST(Construct, ResiduesArePlacedOnIdenticalLettersWhenTheAlignmentMismatches) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "construct_placement.pdb");
    const Construct c = build_construct(mol, "B");
    EXPECT_TRUE(c.from_entity);
    EXPECT_EQ(construct_codes(c), "SATAS");
    EXPECT_EQ(observed_flags(c), (std::vector<bool>{true, false, true, false, true}));
    EXPECT_EQ(c.residues[2].key.number, 3);
}

// Chain C: SEQRES MKL, observed MET TRP LEU.
TEST(Construct, ResiduesThatDoNotMatchTheEntityThrow) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "construct_placement.pdb");
    try {
        build_construct(mol, "C");
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "chain 'C' residues do not match its entity sequence");
    }
}

TEST(Construct, LabelledResidueThatDisagreesWithTheEntityThrows) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "mmcif/2rh1.cif.gz");
    const Construct original = build_construct(mol, "A");
    // Author 29 sits at construct position 36; give it a residue of another letter.
    const char code = original.residues[35].code;
    rename_residue(mol, "A", 29, code == 'W' ? "ALA" : "TRP");
    try {
        build_construct(mol, "A");
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "chain 'A' residues do not match its entity sequence");
    }
}

// Chain D: SEQRES ALA ZZZ GLY, with ZZZ observed as a HETATM residue with a backbone.
TEST(Construct, UnknownResidueNamedBySeqresIsPlacedAsX) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "construct_placement.pdb");
    const Construct c = build_construct(mol, "D");
    EXPECT_TRUE(c.from_entity);
    EXPECT_EQ(construct_codes(c), "AXG");
    EXPECT_EQ(count_observed(c), 3u);
    EXPECT_EQ(c.residues[1].key.name, "ZZZ");
}

TEST(Construct, UnknownPolymerResidueIsKeptAsX) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    OEChem::OEClearPDBData(mol);
    OEChem::OEClearMMCIFData(mol);
    rename_residue(mol, "A", 10, "ZZZ");
    const Construct c = build_construct(mol, "A");
    EXPECT_EQ(c.residues.size(), 46u);
    EXPECT_EQ(count_observed(c), 46u);
    EXPECT_EQ(c.residues[9].code, 'X');
    EXPECT_EQ(c.residues[9].key.number, 10);
    EXPECT_EQ(c.residues[9].key.name, "ZZZ");
}

// Chain E: SEQRES ALA GLY SER, plus a SAH ligand (HETATM 201, atoms named N, CA and C) under
// the same chain id that SEQRES does not list.
TEST(Construct, LigandWithBackboneAtomNamesIsLeftOffTheEntity) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "construct_placement.pdb");
    const Construct c = build_construct(mol, "E");
    EXPECT_TRUE(c.from_entity);
    EXPECT_EQ(construct_codes(c), "AGS");
    EXPECT_EQ(count_observed(c), 3u);
    EXPECT_EQ(c.residues.back().key.name, "SER");
}

TEST(Construct, LigandWithBackboneAtomNamesIsLeftOutWithoutHeader) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "construct_placement.pdb");
    OEChem::OEClearPDBData(mol);
    OEChem::OEClearMMCIFData(mol);
    const Construct c = build_construct(mol, "E");
    EXPECT_FALSE(c.from_entity);
    EXPECT_EQ(construct_codes(c), "AGS");
    EXPECT_EQ(c.residues.back().key.number, 3);
}

// Microheterogeneity: two residue names at one label position. The variant listed first
// disagrees with the entity; the other matches and takes the position.
TEST(Construct, LabelledVariantThatDisagreesYieldsToAMatchingVariant) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "mmcif/2rh1.cif.gz");
    const Construct original = build_construct(mol, "A");
    const ConstructResidue& expected = original.residues[35];
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
        if (residue.GetExtChainID() == std::string("A") && residue.GetResidueNumber() == 29) {
            residue.SetName(expected.code == 'W' ? "ALA" : "TRP");
            OEChem::OEAtomSetResidue(atom, residue);
            break;
        }
    }
    const Construct c = build_construct(mol, "A");
    ASSERT_EQ(c.residues.size(), original.residues.size());
    EXPECT_EQ(count_observed(c), count_observed(original));
    EXPECT_TRUE(c.residues[35].observed);
    EXPECT_EQ(c.residues[35].key.number, 29);
    EXPECT_EQ(c.residues[35].key.name, expected.key.name);
}

// Chain F: SEQRES MET SER LEU, with ALA and SER both at author number 2 and ALA listed first.
// The variants are two residues sharing a number rather than altloc records; the reader's
// flavour is named so that how it groups them does not depend on a stream default.
TEST(Construct, PdbVariantThatDisagreesYieldsToAMatchingVariant) {
    OEChem::OEGraphMol mol;
    read_with_default_flavor(mol, "construct_placement.pdb");
    const Construct c = build_construct(mol, "F");
    EXPECT_TRUE(c.from_entity);
    ASSERT_EQ(c.residues.size(), 3u);
    EXPECT_EQ(construct_codes(c), "MSL");
    EXPECT_EQ(count_observed(c), 3u);
    EXPECT_EQ(c.residues[1].key.number, 2);
    EXPECT_EQ(c.residues[1].key.name, "SER");
    EXPECT_EQ(c.residues[2].key.number, 3);
}

// Chain G: SEQRES MET SER LEU, with ALA and TRP at author number 2; neither matches SER.
TEST(Construct, PdbVariantsThatAllDisagreeThrow) {
    OEChem::OEGraphMol mol;
    read_with_default_flavor(mol, "construct_placement.pdb");
    try {
        build_construct(mol, "G");
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "chain 'G' residues do not match its entity sequence");
    }
}

// Without a header the first variant at an author number stands for it.
TEST(Construct, VariantsWithoutHeaderKeepTheFirst) {
    OEChem::OEGraphMol mol;
    read_with_default_flavor(mol, "construct_placement.pdb");
    OEChem::OEClearPDBData(mol);
    OEChem::OEClearMMCIFData(mol);
    const Construct c = build_construct(mol, "F");
    EXPECT_FALSE(c.from_entity);
    EXPECT_EQ(construct_codes(c), "MAL");
    EXPECT_EQ(c.residues[1].key.name, "ALA");
}

TEST(Construct, WithoutHeaderUsesObservedResidues) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    OEChem::OEClearPDBData(mol);
    OEChem::OEClearMMCIFData(mol);
    const Construct c = build_construct(mol, "A");
    EXPECT_FALSE(c.from_entity);
    EXPECT_EQ(c.residues.size(), 46u);
    EXPECT_EQ(count_observed(c), 46u);
    EXPECT_EQ(c.residues.front().code, 'T');
    EXPECT_EQ(c.residues.front().key.number, 1);
}

TEST(Construct, KeysCarryTheComponent) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    OEChem::OEClearPDBData(mol);
    OEChem::OEClearMMCIFData(mol);
    const Construct c = build_construct(mol, "A", "protein");
    EXPECT_EQ(c.residues.front().key.component, "protein");
}

// SEQRES ALA GLY SER THR LEU with ALA and LEU observed, and one SEQADV expression tag. A run's
// author numbers show only through the tag they match, so each number is asked for in turn:
// flanks 10 and 14 number the run 11, 12, 13, flanks 10 and 20 say nothing about it.
TEST(Construct, NonContiguousFlanksLeaveTheRunUnnumbered) {
    const std::vector<std::string> seqres = {"ALA", "GLY", "SER", "THR", "LEU"};
    for (const auto& [right_number, numbered] : {std::pair{14, true}, std::pair{20, false}}) {
        for (std::size_t tagged = 1; tagged <= 3; ++tagged) {
            SCOPED_TRACE(std::to_string(right_number) + ", position " + std::to_string(tagged + 1));
            OEChem::OEGraphMol mol;
            read_pdb_text(
                mol,
                chain_a_pdb({seqres_line(seqres),
                             expression_tag_line(seqres[tagged], 10 + static_cast<int>(tagged))},
                            {{"ALA", 10}, {"LEU", right_number}}));
            const Construct c = build_construct(mol, "A");
            ASSERT_TRUE(c.from_entity);
            ASSERT_EQ(observed_flags(c), (std::vector<bool>{true, false, false, false, true}));
            for (std::size_t i = 1; i <= 3; ++i) {
                EXPECT_EQ(c.residues[i].expression_tag, numbered && i == tagged);
            }
        }
    }
}

// SEQRES lists a code-less LIG (observed as a HETATM residue with backbone atoms) and an UNK,
// both X. In either order LIG takes the position SEQRES names LIG, never the UNK one.
TEST(Construct, CodelessResidueTakesAnXPositionOnlyByName) {
    for (const std::vector<std::string>& seqres :
         {std::vector<std::string>{"ALA", "UNK", "LIG", "GLY"},
          std::vector<std::string>{"ALA", "LIG", "UNK", "GLY"}}) {
        const auto lig = static_cast<std::size_t>(std::find(seqres.begin(), seqres.end(), "LIG") -
                                                  seqres.begin());
        const std::size_t unk = lig == 1 ? 2 : 1;
        SCOPED_TRACE(lig);
        OEChem::OEGraphMol mol;
        read_pdb_text(mol,
                      chain_a_pdb({seqres_line(seqres)},
                                  {{"ALA", 1}, {"LIG", static_cast<int>(lig) + 1}, {"GLY", 4}}));
        const Construct c = build_construct(mol, "A");
        ASSERT_TRUE(c.from_entity);
        EXPECT_EQ(construct_codes(c), "AXXG");
        EXPECT_EQ(count_observed(c), 3u);
        EXPECT_TRUE(c.residues[lig].observed);
        EXPECT_EQ(c.residues[lig].key.name, "LIG");
        EXPECT_FALSE(c.residues[unk].observed);
    }
}

// The same rule for a residue its label_seq_id places: 2RH1 chain A's residue 29 (entity position
// 36) renamed LIG, on an entity that names the position UNK and then LIG.
TEST(Construct, LabelledCodelessResidueTakesAnXPositionOnlyByName) {
    namespace structure = vallis::chem::io::structure;
    OEChem::OEGraphMol source;
    read_test_molecule(source, "mmcif/2rh1.cif.gz");
    rename_residue(source, "A", 29, "LIG");
    structure::Structure header = structure::from_oemol(source);
    const auto entity = std::find_if(
        header.entities.begin(), header.entities.end(),
        [](const structure::Entity& e) { return e.type == "polymer" && !e.sequence.empty(); });
    ASSERT_NE(entity, header.entities.end());

    entity->sequence.at(35) = "UNK";
    OEChem::OEGraphMol unknown;
    structure::to_oemol(header, 0, unknown);
    EXPECT_THROW(build_construct(unknown, "A"), std::invalid_argument);

    entity->sequence.at(35) = "LIG";
    OEChem::OEGraphMol named;
    structure::to_oemol(header, 0, named);
    const Construct c = build_construct(named, "A");
    EXPECT_TRUE(c.from_entity);
    EXPECT_EQ(c.residues.at(35).code, 'X');
    EXPECT_TRUE(c.residues.at(35).observed);
    EXPECT_EQ(c.residues.at(35).key.name, "LIG");
}

// SEQADV names the expression tag GLY 1a in lower case; the residue reads as GLY 1A.
TEST(Construct, LowerCaseExpressionTagInsertionCodeTagsItsResidue) {
    OEChem::OEGraphMol mol;
    read_pdb_text(
        mol, chain_a_pdb({seqres_line({"ALA", "GLY", "SER"}), expression_tag_line("GLY", 1, 'a')},
                         {{"ALA", 1}, {"GLY", 1, 'A'}, {"SER", 2}}));
    const std::vector<vallis::chem::io::structure::SeqAdv> seqadvs =
        vallis::chem::io::structure::from_oemol(mol).seqadvs;
    ASSERT_EQ(seqadvs.size(), 1U);
    ASSERT_EQ(seqadvs[0].res.icode, 'a');
    const Construct c = build_construct(mol, "A");
    ASSERT_EQ(count_observed(c), 3u);
    EXPECT_FALSE(c.residues[0].expression_tag);
    EXPECT_EQ(c.residues[1].key.number, 1);
    EXPECT_TRUE(c.residues[1].expression_tag);
    EXPECT_FALSE(c.residues[2].expression_tag);
}

TEST(Construct, LigandOnlyMoleculeThrows) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    try {
        build_construct(mol, "");
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_NE(std::string(e.what()).find("has no protein residues"), std::string::npos);
    }
}

} // namespace vallis::chem::annotation
