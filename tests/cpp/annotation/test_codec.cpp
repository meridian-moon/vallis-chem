#include <gtest/gtest.h>

#include "annotation_test_helpers.h"
#include "codec.h"
#include "vallis/chem/annotation/mime.h"
#include "vallis/chem/annotation/value.h"

#include <oechem.h>

#include <array>
#include <cmath>
#include <initializer_list>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace vallis::chem::annotation {

namespace {

void read_ligand(OEChem::OEMol& mol) { test::read_test_molecule(mol, "STI_ideal.sdf"); }

OEChem::OEMol round_trip(const OEChem::OEMol& in, MoleculeFormat format) {
    OEChem::OEMol out;
    decode_molecule(encode_molecule(in, format), mime_type_of(format), out);
    return out;
}

} // namespace

TEST(Base64, RoundTripsEveryByteValue) {
    std::string all;
    for (int i = 0; i < 256; ++i) all.push_back(static_cast<char>(i));
    EXPECT_EQ(base64_decode(base64_encode(all)), all);
}

TEST(Base64, KnownVector) {
    EXPECT_EQ(base64_encode("foob"), "Zm9vYg==");
    EXPECT_EQ(base64_encode("fooba"), "Zm9vYmE=");
    EXPECT_EQ(base64_encode("foobar"), "Zm9vYmFy");
    EXPECT_EQ(base64_decode("Zm9vYg=="), "foob");
}

TEST(Base64, EmptyStringRoundTrips) {
    EXPECT_EQ(base64_encode(""), "");
    EXPECT_EQ(base64_decode(""), "");
}

TEST(Base64, RejectsInvalidInput) {
    EXPECT_THROW(base64_decode("Zm9v!"), std::invalid_argument);
    EXPECT_THROW(base64_decode("Zm9vY"), std::invalid_argument);
    EXPECT_THROW(base64_decode("Z=9v"), std::invalid_argument);
    EXPECT_THROW(base64_decode("Zm9v!A=="), std::invalid_argument);
    EXPECT_THROW(base64_decode("Zm9v Zm9v"), std::invalid_argument);
    EXPECT_THROW(base64_decode("Zm9v\n"), std::invalid_argument);
    EXPECT_THROW(base64_decode("Zm9vYg=="
                               "Zm9v"),
                 std::invalid_argument); // padding before the end
    EXPECT_THROW(base64_decode("Zg="), std::invalid_argument);
    EXPECT_THROW(base64_decode("===="), std::invalid_argument);
    EXPECT_THROW(base64_decode("Zh=="), std::invalid_argument); // non-zero trailing bits
    EXPECT_THROW(base64_decode(std::string("Zm9\0", 4)), std::invalid_argument);
    EXPECT_THROW(base64_decode("Zm9\xff"), std::invalid_argument);
    EXPECT_THROW(base64_decode("Zm-_"), std::invalid_argument); // URL-safe alphabet
}

TEST(Base64, ErrorMessageIsStable) {
    try {
        base64_decode("!");
        FAIL();
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "invalid base64");
    }
}

TEST(MoleculeCodec, MimeTypesAreTheDocumentedStrings) {
    EXPECT_STREQ(mime_type_of(MoleculeFormat::OEB), "chemical/x-openeye-oeb");
    EXPECT_STREQ(mime_type_of(MoleculeFormat::SMILES), "chemical/x-daylight-smiles");
    EXPECT_STREQ(mime_type_of(MoleculeFormat::SDF), "chemical/x-mdl-sdfile");
    EXPECT_STREQ(mime_type_of(MoleculeFormat::MMCIF), "chemical/x-mmcif");
    EXPECT_STREQ(mime_type_of(MoleculeFormat::PDB), "chemical/x-pdb");
}

TEST(MoleculeCodec, OnlyOebIsBase64) {
    EXPECT_TRUE(encoding_is_base64(MoleculeFormat::OEB));
    EXPECT_FALSE(encoding_is_base64(MoleculeFormat::SMILES));
    EXPECT_FALSE(encoding_is_base64(MoleculeFormat::SDF));
    EXPECT_FALSE(encoding_is_base64(MoleculeFormat::MMCIF));
    EXPECT_FALSE(encoding_is_base64(MoleculeFormat::PDB));
}

TEST(MoleculeCodec, OebRoundTripKeepsCoordinatesAndTitle) {
    OEChem::OEMol in;
    read_ligand(in);
    OEChem::OEMol out = round_trip(in, MoleculeFormat::OEB);
    EXPECT_STREQ(out.GetTitle(), in.GetTitle());
    ASSERT_EQ(out.NumAtoms(), in.NumAtoms());
    ASSERT_EQ(out.GetMaxAtomIdx(), in.GetMaxAtomIdx());
    ASSERT_GT(in.NumAtoms(), 0u);
    std::array<double, 3> a{};
    std::array<double, 3> b{};
    for (unsigned int i = 0; i < in.GetMaxAtomIdx(); ++i) {
        const OEChem::OEAtomBase* atom_in = in.GetAtom(OEChem::OEHasAtomIdx(i));
        const OEChem::OEAtomBase* atom_out = out.GetAtom(OEChem::OEHasAtomIdx(i));
        ASSERT_NE(atom_in, nullptr);
        ASSERT_NE(atom_out, nullptr);
        in.GetCoords(atom_in, a.data());
        out.GetCoords(atom_out, b.data());
        for (int k = 0; k < 3; ++k) EXPECT_NEAR(a[k], b[k], 1e-6);
    }
}

TEST(MoleculeCodec, SmilesRoundTripKeepsGraph) {
    OEChem::OEMol in;
    read_ligand(in);
    OEChem::OEMol out = round_trip(in, MoleculeFormat::SMILES);
    std::string smiles_in;
    std::string smiles_out;
    OEChem::OECreateIsoSmiString(smiles_in, in);
    OEChem::OECreateIsoSmiString(smiles_out, out);
    EXPECT_FALSE(smiles_in.empty());
    EXPECT_EQ(smiles_out, smiles_in);
}

TEST(MoleculeCodec, SdfRoundTripKeepsAtomCount) {
    OEChem::OEMol in;
    read_ligand(in);
    EXPECT_EQ(round_trip(in, MoleculeFormat::SDF).NumAtoms(), in.NumAtoms());
}

TEST(MoleculeCodec, MmcifAndPdbRoundTripKeepAtomCount) {
    OEChem::OEMol in;
    test::read_test_molecule(in, "1crn.pdb");
    EXPECT_EQ(round_trip(in, MoleculeFormat::MMCIF).NumAtoms(), in.NumAtoms());
    EXPECT_EQ(round_trip(in, MoleculeFormat::PDB).NumAtoms(), in.NumAtoms());
}

TEST(MoleculeCodec, GarbageDataThrows) {
    OEChem::OEMol m;
    EXPECT_THROW(decode_molecule("not a molecule", MIME_SDF, m), std::invalid_argument);
    EXPECT_THROW(decode_molecule("not a molecule", MIME_PDB, m), std::invalid_argument);
    EXPECT_THROW(decode_molecule("not a molecule", MIME_MMCIF, m), std::invalid_argument);
    EXPECT_THROW(decode_molecule("not a molecule", MIME_OEB, m), std::invalid_argument);
}

TEST(MoleculeCodec, GarbageErrorNamesTheMimeType) {
    OEChem::OEMol m;
    try {
        decode_molecule("not a molecule", MIME_SDF, m);
        FAIL();
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "molecule data could not be read as chemical/x-mdl-sdfile");
    }
}

TEST(MoleculeCodec, EmptyDataThrowsForEveryMimeType) {
    for (const char* mime : {MIME_OEB, MIME_SMILES, MIME_SDF, MIME_MMCIF, MIME_PDB}) {
        OEChem::OEMol m;
        EXPECT_THROW(decode_molecule("", mime, m), std::invalid_argument) << mime;
    }
}

TEST(MoleculeCodec, RandomBytesNeverCrashAndThrowOrDecode) {
    // A fixed seed keeps a failure reproducible.
    std::mt19937 rng(12345); // NOLINT(bugprone-random-generator-seed)
    for (const char* mime : {MIME_OEB, MIME_SMILES, MIME_SDF, MIME_MMCIF, MIME_PDB}) {
        for (int round = 0; round < 20; ++round) {
            std::string bytes;
            const std::size_t length = 1 + rng() % 300;
            for (std::size_t i = 0; i < length; ++i) bytes.push_back(static_cast<char>(rng()));
            OEChem::OEMol m;
            try {
                decode_molecule(bytes, mime, m);
            } catch (const std::invalid_argument& e) {
                EXPECT_NE(std::string(e.what()).find("could not be read"), std::string::npos);
            }
        }
    }
}

TEST(Codec, MutatedEncodingsThrowOrDecode) {
    // Random bytes fail at the first record; a valid encoding with one wrong byte gets much
    // further into each reader.
    constexpr int MUTATIONS = 200;
    OEChem::OEMol in;
    test::read_test_molecule(in, "1crn.pdb");
    // A fixed seed keeps a failure reproducible. Under this one an mmCIF mutation spoils the name
    // of a required _atom_site item, which used to crash OEChem.
    std::mt19937 rng(15); // NOLINT(bugprone-random-generator-seed)
    for (const MoleculeFormat format :
         {MoleculeFormat::OEB, MoleculeFormat::MMCIF, MoleculeFormat::PDB}) {
        const std::string mime = mime_type_of(format);
        const std::string valid = encode_molecule(in, format);
        ASSERT_FALSE(valid.empty()) << mime;
        for (int round = 0; round < MUTATIONS; ++round) {
            const std::size_t position = rng() % valid.size();
            const auto mask = static_cast<unsigned char>(1 + rng() % 255);
            SCOPED_TRACE(testing::Message()
                         << mime << " byte " << position << " xor " << static_cast<unsigned>(mask));
            std::string bytes = valid;
            bytes[position] = static_cast<char>(static_cast<unsigned char>(bytes[position]) ^ mask);
            OEChem::OEMol m;
            try {
                decode_molecule(bytes, mime, m);
                EXPECT_GT(m.NumAtoms(), 0u);
            } catch (const std::invalid_argument& e) {
                EXPECT_EQ(std::string(e.what()), "molecule data could not be read as " + mime);
                EXPECT_EQ(m.NumAtoms(), 0u);
            }
        }
    }
}

TEST(Codec, MmcifWithConnectionsButNoReadableAtomsThrows) {
    // OEChem dereferences a null model for these documents, so they must never reach it.
    OEChem::OEMol in;
    test::read_test_molecule(in, "1crn.pdb");
    const std::string valid = encode_molecule(in, MoleculeFormat::MMCIF);
    ASSERT_NE(valid.find("_struct_conn."), std::string::npos);
    const auto expect_unreadable = [](const std::string& text) {
        OEChem::OEMol m;
        EXPECT_THROW(decode_molecule(text, MIME_MMCIF, m), std::invalid_argument);
        EXPECT_EQ(m.NumAtoms(), 0u);
    };
    for (const std::string item : {"id", "type_symbol", "label_asym_id", "Cartn_x", "Cartn_y",
                                   "Cartn_z", "occupancy", "B_iso_or_equiv"}) {
        SCOPED_TRACE(item);
        const std::string line = "_atom_site." + item + "\n";
        const std::size_t at = valid.find(line);
        ASSERT_NE(at, std::string::npos);
        std::string renamed = valid;
        renamed.replace(at, line.size(), "_atom_site.not_" + item + "\n");
        expect_unreadable(renamed);
        // CIF names ignore case, so the connections are found in upper case too.
        const std::string category = "_struct_conn.";
        for (std::size_t i = renamed.find(category); i != std::string::npos;
             i = renamed.find(category, i)) {
            renamed.replace(i, category.size(), "_STRUCT_CONN.");
        }
        expect_unreadable(renamed);
    }
    std::string no_rows;
    std::istringstream lines(valid);
    for (std::string line; std::getline(lines, line);) {
        if (!line.starts_with("ATOM ") && !line.starts_with("HETATM ")) {
            no_rows += line + "\n";
        }
    }
    expect_unreadable(no_rows);
}

namespace {

// Parts of small mmCIF documents: three atoms of two bonded cysteines.
constexpr std::string_view ATOM_ITEMS =
    "loop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n"
    "_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n"
    "_atom_site.label_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
    "_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n";
constexpr std::string_view ATOM_ROWS =
    "ATOM 1 N N CYS A 1 0.0 0.0 0.0 1.0 9.0\n"
    "ATOM 2 S SG CYS A 1 2.0 0.0 0.0 1.0 9.0\n"
    "ATOM 3 S SG CYS A 2 4.0 0.0 0.0 1.0 9.0\n#\n";
// Their bond, with the items OEChem needs before it looks the partners up, which is where it
// crashes.
constexpr std::string_view CONNECTION =
    "loop_\n_struct_conn.id\n_struct_conn.conn_type_id\n"
    "_struct_conn.ptnr1_label_comp_id\n_struct_conn.ptnr1_label_atom_id\n"
    "_struct_conn.ptnr1_auth_asym_id\n_struct_conn.ptnr1_auth_seq_id\n"
    "_struct_conn.ptnr2_label_comp_id\n_struct_conn.ptnr2_label_atom_id\n"
    "_struct_conn.ptnr2_auth_asym_id\n_struct_conn.ptnr2_auth_seq_id\n"
    "disulf1 disulf CYS SG A 1 CYS SG A 2\n#\n";

std::string join(std::initializer_list<std::string_view> parts) {
    std::string text;
    for (const std::string_view part : parts) {
        text += part;
    }
    return text;
}

} // namespace

TEST(Codec, MmcifWithAtomsInAnotherBlockThanTheConnectionsDecodes) {
    const std::string connections = join({"data_x\n", CONNECTION});
    const std::string atoms = join({"data_y\n", ATOM_ITEMS, ATOM_ROWS});
    const std::string unreadable = join({"data_z\n", CONNECTION, ATOM_ITEMS});
    for (const std::string& text :
         {join({connections, atoms}), join({connections, atoms, CONNECTION}),
          join({atoms, connections}), join({"data_my name\n", CONNECTION, ATOM_ITEMS, ATOM_ROWS}),
          // OEChem stops at the first block it can read, so it never sees the last one here.
          join({atoms, unreadable}), join({connections, atoms, unreadable})}) {
        SCOPED_TRACE(text);
        OEChem::OEMol m;
        EXPECT_NO_THROW(decode_molecule(text, MIME_MMCIF, m));
        EXPECT_EQ(m.NumAtoms(), 3u);
    }
}

TEST(Codec, MmcifThatCrashesOechemThrows) {
    // OEChem itself dies on each of these: a block with connections and no atom it can use, whose
    // text has "_atom_site" anywhere, unless a block before it is readable.
    const std::string atoms = join({ATOM_ITEMS, ATOM_ROWS});
    const std::string save_frame = join({"save_f\n", atoms, "save_\n"});
    std::vector<std::string> documents;
    for (const std::string_view part :
         {ATOM_ITEMS, std::string_view("_atom_site.id 1\n#\n"),
          std::string_view("_atom_sites.entry_id X\n#\n"),
          std::string_view("# no _atom_site rows\n"), std::string_view(save_frame)}) {
        documents.push_back(join({"data_x\n", part, CONNECTION}));
        documents.push_back(join({"data_x\n", CONNECTION, part}));
        documents.push_back(join({"data_x\n", CONNECTION, part, "data_y\n", atoms}));
        documents.push_back(join({"data_w\n", CONNECTION, "data_x\n", CONNECTION, part}));
    }
    // OEChem goes on to the next block when it cannot use the atoms of the one before.
    const std::string crash = join({"data_x\n", CONNECTION, ATOM_ITEMS});
    std::string bad_number = atoms;
    bad_number.replace(bad_number.find("CYS A 1"), 7, "CYS A z");
    documents.push_back(join({"data_w\n", bad_number, crash}));
    documents.push_back(join({"data_w\n", atoms, "_a.b 1\n_a.b 2\n", crash}));
    documents.push_back(join({"data_w\n", atoms, "_a.b\n", crash}));
    // How OEChem finds the blocks: a header in lower case at the start of a line, cut at its
    // first space, once control characters are gone.
    documents.push_back(join({"data__atom_site\n", CONNECTION}));
    documents.push_back(join({"data_my name\n", CONNECTION, ATOM_ITEMS}));
    documents.push_back(join({"data_x\n", CONNECTION, "DATA_y\n", atoms}));
    documents.push_back(join({"data_x\n", CONNECTION, " data_y\n", atoms}));
    documents.push_back(join({"data_x\n", CONNECTION, "# _atom\x01_site\nda\x01ta_y\n", atoms}));
    for (const std::string& text : documents) {
        SCOPED_TRACE(text);
        OEChem::OEMol m;
        EXPECT_THROW(decode_molecule(text, MIME_MMCIF, m), std::invalid_argument);
        EXPECT_EQ(m.NumAtoms(), 0u);
    }
}

namespace {

// A component table of two atoms, given the component of each.
constexpr std::string_view COMPONENT_ITEMS =
    "loop_\n_chem_comp_atom.comp_id\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\n";

std::string component_table(std::string_view first, std::string_view second = "CYS") {
    return join({COMPONENT_ITEMS, first, " N N\n", second, " SG S\n#\n"});
}

std::string with_line_endings(std::string_view text, std::string_view ending) {
    std::string out;
    for (const char c : text) {
        if (c == '\n') {
            out += ending;
        } else {
            out.push_back(c);
        }
    }
    return out;
}

} // namespace

TEST(Codec, MmcifWithANullFirstComponentThrows) {
    // OEChem dies on each of these, with or without connections.
    const std::string atoms = join({ATOM_ITEMS, ATOM_ROWS});
    std::vector<std::string> documents;
    // A run of carriage returns, with a newline after it or not, ends one line for OEChem. The
    // last field has such a run once its control character is gone.
    for (const std::string_view null :
         {".", "?", "''", "\"\"", "\n;\n;\n", "\n;\r\r;\n", "\n;\r\r\n;\n", "\n;\r\x01\r;\n"}) {
        const std::string table = component_table(null);
        documents.push_back(join({"data_x\n", table, atoms}));
        documents.push_back(join({"data_x\n", atoms, table}));
        documents.push_back(join({"data_x\n", table, CONNECTION, atoms}));
        documents.push_back(join({"data_x\n", table, "# no _atom_site rows\n"}));
        documents.push_back(join({"data_x\n", table, atoms, "data_y\n", atoms}));
        documents.push_back(join({"data_x\n", table, atoms, "DATA_y\n", atoms}));
    }
    documents.push_back(join({"data_x\n",
                              "_chem_comp_atom.comp_id ?\n_chem_comp_atom.atom_id N\n"
                              "_chem_comp_atom.type_symbol N\n#\n",
                              atoms}));
    std::string upper = component_table("?");
    upper.replace(upper.find("_chem_comp_atom.comp_id"), 23, "_CHEM_COMP_ATOM.COMP_ID");
    documents.push_back(join({"data_x\n", upper, atoms}));
    for (const std::string& text : documents) {
        for (const std::string_view ending : {"\n", "\r\n", "\r"}) {
            const std::string document = with_line_endings(text, ending);
            SCOPED_TRACE(document);
            OEChem::OEMol m;
            EXPECT_THROW(decode_molecule(document, MIME_MMCIF, m), std::invalid_argument);
            EXPECT_EQ(m.NumAtoms(), 0u);
        }
    }
    // A blank line in the field is a value, except with bare carriage returns, which are one run.
    const std::string blank_line = join({"data_x\n", component_table("\n;\n\n;\n"), atoms});
    OEChem::OEMol m;
    EXPECT_THROW(decode_molecule(with_line_endings(blank_line, "\r"), MIME_MMCIF, m),
                 std::invalid_argument);
    for (const std::string_view ending : {"\n", "\r\n"}) {
        EXPECT_NO_THROW(decode_molecule(with_line_endings(blank_line, ending), MIME_MMCIF, m));
        EXPECT_EQ(m.NumAtoms(), 3u);
    }
}

TEST(Codec, MmcifWithAnotherComponentTableStillDecodes) {
    // OEChem reads each of these: only a null first component is a problem for it.
    const std::string atoms = join({ATOM_ITEMS, ATOM_ROWS});
    const std::string null_table = component_table("?");
    for (const std::string& text :
         {join({"data_x\n", component_table("CYS"), atoms}),
          join({"data_x\n", component_table("CYS", "?"), atoms}),
          join({"data_x\n", component_table("'.'"), atoms}),
          join({"data_x\n", component_table("' '"), atoms}),
          join({"data_x\n_chem_comp_atom.comp_id ?\n_chem_comp_atom.atom_id N\n", atoms}),
          join({"data_x\n", atoms, "data_y\n", null_table, atoms}),
          join({"data_x\n", atoms, "DATA_y\n", null_table}),
          join({"data_x\n", component_table("\n;CYS\n;\n"), atoms})}) {
        for (const std::string_view ending : {"\n", "\r\n", "\r"}) {
            const std::string document = with_line_endings(text, ending);
            SCOPED_TRACE(document);
            OEChem::OEMol m;
            EXPECT_NO_THROW(decode_molecule(document, MIME_MMCIF, m));
            EXPECT_EQ(m.NumAtoms(), 3u);
        }
    }
}

TEST(Codec, MmcifWrittenWithANullResidueNameThrows) {
    // OEChem writes these names as they are, and the text then crashes its own reader.
    for (const char* name : {".", "?", "''"}) {
        SCOPED_TRACE(name);
        OEChem::OEMol in;
        test::read_test_molecule(in, "1crn.pdb");
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = in.GetAtoms(); atom; ++atom) {
            OEChem::OEResidue residue = OEChem::OEAtomGetResidue(&*atom);
            if (residue.GetResidueNumber() == 1) {
                residue.SetName(name);
                OEChem::OEAtomSetResidue(&*atom, residue);
            }
        }
        const std::string text = encode_molecule(in, MoleculeFormat::MMCIF);
        OEChem::OEMol m;
        EXPECT_THROW(decode_molecule(text, MIME_MMCIF, m), std::invalid_argument);
        EXPECT_EQ(m.NumAtoms(), 0u);
    }
}

TEST(Codec, MmcifThatOechemToleratesStillDecodes) {
    // Item names in any case and a stray control character, which OEChem skips.
    OEChem::OEMol in;
    test::read_test_molecule(in, "1crn.pdb");
    std::string text = encode_molecule(in, MoleculeFormat::MMCIF);
    const std::size_t at = text.find("_atom_site.Cartn_y");
    ASSERT_NE(at, std::string::npos);
    text.replace(at, 18, "_atom_site.CARTN_\x01Y");
    OEChem::OEMol m;
    decode_molecule(text, MIME_MMCIF, m);
    EXPECT_EQ(m.NumAtoms(), in.NumAtoms());
}

TEST(MoleculeCodec, TruncatedOebThrows) {
    OEChem::OEMol in;
    read_ligand(in);
    const std::string bytes = encode_molecule(in, MoleculeFormat::OEB);
    ASSERT_GT(bytes.size(), 16u);
    OEChem::OEMol m;
    for (std::size_t keep : {std::size_t{1}, std::size_t{4}, bytes.size() / 2, bytes.size() - 1}) {
        EXPECT_THROW(decode_molecule(bytes.substr(0, keep), MIME_OEB, m), std::invalid_argument)
            << keep;
    }
}

TEST(MoleculeCodec, FailedDecodeLeavesNoPartialMolecule) {
    OEChem::OEMol m;
    read_ligand(m);
    EXPECT_THROW(decode_molecule("not a molecule", MIME_SDF, m), std::invalid_argument);
    EXPECT_EQ(m.NumAtoms(), 0u);
}

TEST(MoleculeCodec, GarbageDoesNotWriteToStderr) {
    OEChem::OEMol m;
    testing::internal::CaptureStderr();
    for (const char* mime : {MIME_OEB, MIME_SDF, MIME_MMCIF, MIME_PDB}) {
        EXPECT_THROW(decode_molecule("not a molecule", mime, m), std::invalid_argument);
    }
    // OEChem's SMILES reader is lenient with prose, so use an unclosed branch
    // and ring.
    EXPECT_THROW(decode_molecule("C(C1CC", MIME_SMILES, m), std::invalid_argument);
    EXPECT_THROW(decode_molecule("[Xx]", MIME_SMILES, m), std::invalid_argument);
    EXPECT_EQ(testing::internal::GetCapturedStderr(), "");
}

TEST(MoleculeCodec, UnknownMimeThrows) {
    OEChem::OEMol m;
    EXPECT_THROW(decode_molecule("x", "image/png", m), std::invalid_argument);
    try {
        decode_molecule("x", "image/png", m);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "unknown molecule MIME type 'image/png'");
    }
}

TEST(MoleculeCodec, UnknownMimeClearsTheCallersMolecule) {
    OEChem::OEMol m;
    read_ligand(m);
    ASSERT_GT(m.NumAtoms(), 0u);
    EXPECT_THROW(decode_molecule("x", "image/png", m), std::invalid_argument);
    EXPECT_EQ(m.NumAtoms(), 0u);
}

TEST(MoleculeCodec, EncodeThrowsWhenTheFormatRejectsTheMolecule) {
    // A multi-conformer molecule whose conformers were all deleted has atoms but
    // no coordinates; OEWriteMolecule reports NoConformer for every format.
    OEChem::OEMol no_conformer;
    ASSERT_TRUE(OEChem::OESmilesToMol(no_conformer, "CCO"));
    no_conformer.DeleteConfs();
    ASSERT_EQ(no_conformer.NumConfs(), 0u);
    for (MoleculeFormat format : {MoleculeFormat::OEB, MoleculeFormat::SMILES, MoleculeFormat::SDF,
                                  MoleculeFormat::MMCIF, MoleculeFormat::PDB}) {
        const std::string mime = mime_type_of(format);
        try {
            encode_molecule(no_conformer, format);
            FAIL() << "expected std::invalid_argument for " << mime;
        } catch (const std::invalid_argument& e) {
            EXPECT_EQ(std::string(e.what()), "molecule could not be written as " + mime);
        }
    }
}

TEST(Value, MoleculeEqualAfterOebRoundTrip) {
    OEChem::OEMol in;
    read_ligand(in);
    OEChem::OEMol out;
    decode_molecule(encode_molecule(in, MoleculeFormat::OEB), MIME_OEB, out);
    EXPECT_EQ(Value::FromMolecule(in), Value::FromMolecule(out));
}

TEST(Value, MoleculeEqualAfterOebRoundTripOfAProtein) {
    OEChem::OEMol in;
    test::read_test_molecule(in, "1crn.pdb");
    OEChem::OEMol out;
    decode_molecule(encode_molecule(in, MoleculeFormat::OEB), MIME_OEB, out);
    EXPECT_EQ(Value::FromMolecule(in), Value::FromMolecule(out));
}

} // namespace vallis::chem::annotation
