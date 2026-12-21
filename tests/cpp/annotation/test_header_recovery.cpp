/// \file test_header_recovery.cpp
/// \brief Pins the header records `from_oemol` recovers from OEChem's mmCIF and
/// PDB readers, which annotate_from_header relies on.

#include "annotation_test_helpers.h"

#include "vallis/chem/io/structure/oemol_bridge.h"

#include <gtest/gtest.h>

#include <oechem.h>

#include <algorithm>
#include <string>
#include <vector>

using vallis::chem::io::structure::DbRef;
using vallis::chem::io::structure::Entity;
using vallis::chem::io::structure::SeqAdv;
using vallis::chem::io::structure::Structure;

namespace {

Structure read(const std::string& file_name) {
    OEChem::OEMol mol;
    vallis::chem::annotation::test::read_test_molecule(mol, file_name);
    return vallis::chem::io::structure::from_oemol(mol);
}

const Entity* find_entity_of_chain(const Structure& s, const std::string& chain) {
    for (const auto& entity : s.entities) {
        if (std::find(entity.strand_ids.begin(), entity.strand_ids.end(), chain) !=
            entity.strand_ids.end()) {
            return &entity;
        }
    }
    return nullptr;
}

std::string source_token(const Entity& entity, const std::string& key) {
    for (const auto& token : entity.source) {
        if (token.first == key) {
            return token.second;
        }
    }
    return "<absent>";
}

/// The SEQADV row of \p chain with author residue number \p number, or null.
const SeqAdv* find_seqadv(const Structure& s, const std::string& chain, int number) {
    for (const auto& adv : s.seqadvs) {
        if (adv.res.chain == chain && adv.res.seq_num == number) {
            return &adv;
        }
    }
    return nullptr;
}

} // namespace

TEST(HeaderRecovery, SixLU7HasDbrefAndCovalentLink) {
    const Structure s = read("6LU7.pdb");

    const DbRef* dbref = nullptr;
    for (const auto& d : s.dbrefs) {
        if (d.chain == "A") {
            dbref = &d;
        }
    }
    ASSERT_NE(dbref, nullptr);
    EXPECT_EQ(dbref->db_accession, "P0DTD1");
    EXPECT_EQ(dbref->db_seq_begin, 3264);
    EXPECT_EQ(dbref->db_seq_end, 3569);

    bool found = false;
    for (const auto& c : s.connections) {
        if (c.type == "covale" && c.p1.res.name == "CYS" && c.p1.res.chain == "A" &&
            c.p1.res.seq_num == 145 && c.p1.atom == "SG" && c.p2.res.name == "PJE" &&
            c.p2.res.chain == "C" && c.p2.res.seq_num == 5 && c.p2.atom == "C20") {
            found = true;
        }
    }
    EXPECT_TRUE(found);
}

TEST(HeaderRecovery, TwoRH1HasFusionTagsMissingResiduesAndTaxid) {
    // The mmCIF reader keeps the file's lower-case conflict text; the PDB
    // reader gives the upper-case SEQADV text.
    struct Case {
        const char* file;
        const char* expression_tag;
        const char* engineered_mutation;
        bool is_mmcif;
    };
    for (const Case& c :
         {Case{"mmcif/2rh1.cif.gz", "expression tag", "engineered mutation", true},
          Case{"mmcif/2rh1.pdb.gz", "EXPRESSION TAG", "ENGINEERED MUTATION", false}}) {
        SCOPED_TRACE(c.file);
        const Structure s = read(c.file);

        std::vector<std::string> accessions;
        for (const auto& d : s.dbrefs) {
            if (d.chain == "A" && std::find(accessions.begin(), accessions.end(), d.db_accession) ==
                                      accessions.end()) {
                accessions.push_back(d.db_accession);
            }
        }
        EXPECT_NE(std::find(accessions.begin(), accessions.end(), "P07550"), accessions.end());
        EXPECT_NE(std::find(accessions.begin(), accessions.end(), "P00720"), accessions.end());

        EXPECT_TRUE(std::any_of(s.seqadvs.begin(), s.seqadvs.end(), [&](const SeqAdv& adv) {
            return adv.conflict == c.expression_tag;
        }));

        // The T4 lysozyme fusion carries the C54T and C97A engineered
        // mutations, numbered 1054 and 1097 in chain A.
        const SeqAdv* c54t = find_seqadv(s, "A", 1054);
        ASSERT_NE(c54t, nullptr);
        EXPECT_EQ(c54t->db_accession, "P00720");
        EXPECT_EQ(c54t->db_res, "CYS");
        EXPECT_EQ(c54t->res.name, "THR");
        ASSERT_TRUE(c54t->db_seq.has_value());
        EXPECT_EQ(*c54t->db_seq, 54);
        EXPECT_EQ(c54t->conflict, c.engineered_mutation);

        const SeqAdv* c97a = find_seqadv(s, "A", 1097);
        ASSERT_NE(c97a, nullptr);
        EXPECT_EQ(c97a->db_accession, "P00720");
        EXPECT_EQ(c97a->db_res, "CYS");
        EXPECT_EQ(c97a->res.name, "ALA");
        ASSERT_TRUE(c97a->db_seq.has_value());
        EXPECT_EQ(*c97a->db_seq, 97);
        EXPECT_EQ(c97a->conflict, c.engineered_mutation);

        EXPECT_FALSE(s.missing_residues.empty());
        EXPECT_FALSE(s.helices.empty());

        const Entity* entity = find_entity_of_chain(s, "A");
        ASSERT_NE(entity, nullptr);
        if (c.is_mmcif) {
            EXPECT_EQ(source_token(*entity, "ORGANISM_TAXID"), "9606");
        } else {
            // DISCREPANCY: the PDB SOURCE record lists both fusion partners,
            // so the token is "9606, 10665" and not "9606".
            EXPECT_EQ(source_token(*entity, "ORGANISM_TAXID"), "9606, 10665");
        }
    }
}

TEST(HeaderRecovery, OneL63HasEngineeredMutations) {
    const Structure s = read("mmcif/1l63.cif.gz");
    ASSERT_EQ(s.seqadvs.size(), 2U);

    // DISCREPANCY: the mmCIF conflict text is "conflict" (the file's
    // _struct_ref_seq_dif.details), not "ENGINEERED MUTATION". The db_seq
    // numbering (54 and 97, against P00720) is as expected.
    const SeqAdv* c54t = find_seqadv(s, "A", 54);
    ASSERT_NE(c54t, nullptr);
    EXPECT_EQ(c54t->db_accession, "P00720");
    EXPECT_EQ(c54t->db_res, "CYS");
    EXPECT_EQ(c54t->res.name, "THR");
    ASSERT_TRUE(c54t->db_seq.has_value());
    EXPECT_EQ(*c54t->db_seq, 54);
    EXPECT_EQ(c54t->conflict, "conflict");

    const SeqAdv* c97a = find_seqadv(s, "A", 97);
    ASSERT_NE(c97a, nullptr);
    EXPECT_EQ(c97a->db_accession, "P00720");
    EXPECT_EQ(c97a->db_res, "CYS");
    EXPECT_EQ(c97a->res.name, "ALA");
    ASSERT_TRUE(c97a->db_seq.has_value());
    EXPECT_EQ(*c97a->db_seq, 97);
    EXPECT_EQ(c97a->conflict, "conflict");
}

TEST(HeaderRecovery, OtherRecordFamiliesUsedByTask23) {
    EXPECT_FALSE(read("mmcif/1aho.pdb.gz").missing_atoms.empty());

    const Structure a14 = read("mmcif/1a14.pdb.gz");
    EXPECT_EQ(a14.modres.size(), 3U);
    EXPECT_EQ(a14.cispeps.size(), 3U);

    EXPECT_FALSE(read("mmcif/3htb.pdb.gz").sites.empty());

    const Structure crambin = read("1crn.pdb");
    EXPECT_FALSE(crambin.helices.empty());
    std::size_t strands = 0;
    for (const auto& sheet : crambin.sheets) {
        strands += sheet.strands.size();
    }
    EXPECT_GT(strands, 0U);
    std::size_t disulfides = 0;
    for (const auto& c : crambin.connections) {
        disulfides += c.type == "disulf" ? 1U : 0U;
    }
    EXPECT_EQ(disulfides, 3U);
}

TEST(HeaderRecovery, CrambinMmcifHasEntitySequence) {
    const Structure s = read("mmcif/1crn.cif.gz");
    const Entity* entity = find_entity_of_chain(s, "A");
    ASSERT_NE(entity, nullptr);
    EXPECT_EQ(entity->id, "1");
    EXPECT_EQ(entity->sequence.size(), 46U);
}
