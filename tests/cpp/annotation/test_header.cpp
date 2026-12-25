/// \file test_header.cpp
/// \brief annotate_from_header on committed mmCIF and PDB fixtures.

#include "annotation_test_helpers.h"

#include "vallis/chem/io/structure/oemol_bridge.h"

#include <gtest/gtest.h>

#include <oechem.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <functional>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace vallis::chem::annotation;
using vallis::chem::annotation::test::chain_a_pdb;
using vallis::chem::annotation::test::PdbResidue;
using vallis::chem::annotation::test::read_pdb_text;
using vallis::chem::annotation::test::read_test_molecule;
using vallis::chem::annotation::test::seqres_line;
namespace structure = vallis::chem::io::structure;

namespace {

struct Annotated {
    AnnotationSet set;
    std::vector<std::string> ids;
};

Annotated annotate(const OEChem::OEMolBase& mol) {
    Annotated result;
    result.ids = annotate_from_header(mol, result.set);
    return result;
}

Annotated annotate(const std::string& file_name) {
    OEChem::OEMol mol;
    read_test_molecule(mol, file_name);
    return annotate(mol);
}

structure::Structure header_of(const std::string& file_name) {
    OEChem::OEMol mol;
    read_test_molecule(mol, file_name);
    return structure::from_oemol(mol);
}

std::vector<Target> subjects(const Annotation& a) { return a.TargetsWithRole(ROLE_SUBJECT); }

std::string text(const Annotation& a, const std::string& name) {
    return a.HasProperty(name) ? a.GetProperty(name).AsString() : "<absent>";
}

bool has_tag(const Annotation& a, const std::string& tag) {
    const auto tags = a.GetTags();
    return std::find(tags.begin(), tags.end(), tag) != tags.end();
}

/// The first REFERENCE_RANGE subject, or a default target when there is none.
Target reference_range(const Annotation& a) {
    for (const Target& t : subjects(a)) {
        if (t.form == TargetForm::REFERENCE_RANGE) {
            return t;
        }
    }
    return {};
}

bool same_residue(const ResidueKey& key, const structure::ResidueId& id) {
    return key.chain == id.chain && key.number == id.seq_num && key.insertion_code == id.icode &&
           key.name == id.name;
}

bool same_range(const Target& t, const structure::ResidueId& begin,
                const structure::ResidueId& end) {
    return t.form == TargetForm::RESIDUE_RANGE && t.chain == begin.chain &&
           t.begin_number == begin.seq_num && t.begin_insertion_code == begin.icode &&
           t.end_number == end.seq_num && t.end_insertion_code == end.icode;
}

/// DBREF-derived segments: those carrying a source reference.
std::vector<Annotation> dbref_segments(const AnnotationSet& set, const std::string& chain) {
    std::vector<Annotation> out;
    for (const Annotation& a : set.OfKind(KIND_SEGMENT)) {
        const std::vector<Target> s = subjects(a);
        if (a.HasProperty("reference_id") && s.size() == 1 && s[0].chain == chain) {
            out.push_back(a);
        }
    }
    return out;
}

std::vector<Annotation> variants_on(const AnnotationSet& set, const std::string& reference_id) {
    std::vector<Annotation> out;
    for (const Annotation& a : set.OfKind(KIND_VARIANT)) {
        if (reference_range(a).reference_id == reference_id) {
            out.push_back(a);
        }
    }
    return out;
}

} // namespace

TEST(Header, SixLU7GivesReferenceSegmentAndCovalentConnection) {
    const Annotated r = annotate("6LU7.pdb");
    EXPECT_EQ(r.ids.size(), r.set.Size());

    const std::vector<Annotation> segments = dbref_segments(r.set, "A");
    ASSERT_EQ(segments.size(), 1U);
    const SegmentAnnotation segment = SegmentAnnotation::FromAnnotation(segments[0]);
    EXPECT_EQ(segment.GetType(), SEGMENT_REFERENCE);
    EXPECT_FALSE(has_tag(segment, "fusion"));
    EXPECT_EQ(segment.GetSourceReference(), "UniProtKB:P0DTD1");
    EXPECT_EQ(segment.GetSourceBegin(), 3264);
    EXPECT_EQ(segment.GetSourceEnd(), 3569);
    const Target subject = subjects(segment).at(0);
    EXPECT_EQ(subject.form, TargetForm::RESIDUE_RANGE);
    EXPECT_EQ(subject.begin_number, 1);
    EXPECT_EQ(subject.end_number, 306);

    std::size_t matches = 0;
    for (const Annotation& a : r.set.OfKind(KIND_CONNECTION, CONNECTION_COVALENT)) {
        const std::vector<Target> s = subjects(a);
        ASSERT_EQ(s.size(), 2U);
        if (s[0].atom.residue.chain == "A" && s[0].atom.residue.number == 145 &&
            s[0].atom.atom_name == "SG" && s[1].atom.residue.chain == "C" &&
            s[1].atom.residue.number == 5 && s[1].atom.atom_name == "C20") {
            ++matches;
            EXPECT_EQ(a.GetProvenance().source, "PDB");
            EXPECT_EQ(a.GetProvenance().record_id, "6LU7");
            EXPECT_NEAR(ConnectionAnnotation::FromAnnotation(a).GetDistance(), 1.79, 1e-9);
        }
    }
    EXPECT_EQ(matches, 1U);
}

TEST(Header, TwoRH1FusionSegmentsAreTaggedForBothFormats) {
    for (const auto& [file, source] : {std::make_pair("mmcif/2rh1.cif.gz", "mmCIF"),
                                       std::make_pair("mmcif/2rh1.pdb.gz", "PDB")}) {
        SCOPED_TRACE(file);
        const Annotated r = annotate(file);

        const std::vector<Annotation> segments = dbref_segments(r.set, "A");
        ASSERT_EQ(segments.size(), 3U);
        std::set<std::string> accessions;
        for (const Annotation& a : segments) {
            EXPECT_EQ(a.GetType(), SEGMENT_FUSION_PARTNER);
            EXPECT_TRUE(has_tag(a, "fusion"));
            accessions.insert(text(a, "reference_id"));
        }
        EXPECT_EQ(accessions, (std::set<std::string>{"UniProtKB:P07550", "UniProtKB:P00720"}));

        // One segment per SEQADV expression-tag row, A -6 to A 0.
        const std::vector<Annotation> tags = r.set.OfKind(KIND_SEGMENT, SEGMENT_EXPRESSION_TAG);
        ASSERT_EQ(tags.size(), 7U);
        for (std::size_t i = 0; i < tags.size(); ++i) {
            const Target t = subjects(tags[i]).at(0);
            EXPECT_EQ(t.form, TargetForm::RESIDUE_RANGE);
            EXPECT_EQ(t.chain, "A");
            EXPECT_EQ(t.begin_number, static_cast<int>(i) - 6);
            EXPECT_EQ(t.end_number, static_cast<int>(i) - 6);
        }

        const std::vector<Annotation> missing = r.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
        ASSERT_EQ(missing.size(), 2U);
        for (const Annotation& a : missing) {
            EXPECT_EQ(reference_range(a).reference_id, "entity:1");
        }

        for (const Annotation& a : r.set.Annotations()) {
            EXPECT_EQ(a.GetProvenance().source, source) << a.GetId();
            EXPECT_EQ(a.GetProvenance().record_id, "2RH1") << a.GetId();
        }
    }
}

TEST(Header, TwoRH1EngineeredMutationsCarryReferenceRanges) {
    for (const char* file : {"mmcif/2rh1.cif.gz", "mmcif/2rh1.pdb.gz"}) {
        SCOPED_TRACE(file);
        const Annotated r = annotate(file);
        const std::vector<Annotation> variants = variants_on(r.set, "UniProtKB:P00720");
        ASSERT_EQ(variants.size(), 2U);
        const std::array<int, 2> positions = {54, 97};
        const std::array<int, 2> numbers = {1054, 1097};
        const std::array<const char*, 2> observed = {"T", "A"};
        const std::array<const char*, 2> names = {"THR", "ALA"};
        for (std::size_t i = 0; i < 2; ++i) {
            const VariantAnnotation v = VariantAnnotation::FromAnnotation(variants[i]);
            EXPECT_EQ(v.GetType(), VARIANT_SUBSTITUTION);
            EXPECT_EQ(v.GetOrigin(), ORIGIN_ENGINEERED);
            EXPECT_EQ(v.GetReferenceResidues(), "C");
            EXPECT_EQ(v.GetObservedResidues(), observed[i]);
            Target range;
            ASSERT_TRUE(v.GetReferenceRange(range));
            EXPECT_EQ(range.begin, positions[i]);
            EXPECT_EQ(range.end, positions[i]);
            const std::vector<ResidueKey> residues = v.ObservedResidueKeys();
            ASSERT_EQ(residues.size(), 1U);
            EXPECT_EQ(residues[0].chain, "A");
            EXPECT_EQ(residues[0].number, numbers[i]);
            EXPECT_EQ(residues[0].name, names[i]);
            EXPECT_FALSE(v.HasProperty("conflict"));
        }

        Query q;
        q.reference_id = "UniProtKB:P00720";
        q.reference_begin = 54;
        q.reference_end = 54;
        EXPECT_EQ(r.set.Find(q).size(), 1U);
    }
}

TEST(Header, OneL63ConflictRowsGetOriginConflict) {
    const Annotated r = annotate("mmcif/1l63.cif.gz");
    const std::vector<Annotation> variants = variants_on(r.set, "UniProtKB:P00720");
    ASSERT_EQ(variants.size(), 2U);
    const std::array<int, 2> positions = {54, 97};
    for (std::size_t i = 0; i < 2; ++i) {
        const VariantAnnotation v = VariantAnnotation::FromAnnotation(variants[i]);
        EXPECT_EQ(v.GetOrigin(), ORIGIN_CONFLICT);
        Target range;
        ASSERT_TRUE(v.GetReferenceRange(range));
        EXPECT_EQ(range.begin, positions[i]);
        EXPECT_EQ(range.end, positions[i]);
        EXPECT_EQ(range.chain, "A");
    }
}

TEST(Header, SeqadvTextsMapToOriginsAndKinds) {
    // Crambin has no SEQADV rows; add one of each family and write them back to a molecule.
    structure::Structure s = header_of("1crn.pdb");
    const auto add = [&s](int number, const std::string& name, const std::string& db_res,
                          std::optional<long> db_seq, const std::string& conflict) {
        structure::SeqAdv adv;
        adv.id_code = "1CRN";
        adv.res = {"A", number, ' ', name};
        adv.db_name = "UNP";
        adv.db_accession = "P01542";
        adv.db_res = db_res;
        adv.db_seq = db_seq;
        adv.conflict = conflict;
        s.seqadvs.push_back(adv);
    };
    add(1, "THR", "", std::nullopt, "CLONING ARTIFACT");
    add(2, "THR", "", std::nullopt, "LINKER");
    add(3, "CYS", "ALA", 3L, "VARIANT");
    add(4, "CYS", "", std::nullopt, "INSERTION");
    add(0, "", "GLY", 47L, "DELETION");
    add(5, "PRO", "SER", 5L, "ENGINEERED");
    OEChem::OEMol mol;
    structure::to_oemol(s, 0, mol);
    ASSERT_EQ(structure::from_oemol(mol).seqadvs.size(), 6U);

    const Annotated r = annotate(mol);
    const auto residue_number = [](const Annotation& a) {
        for (const Target& t : a.TargetsWithRole(ROLE_SUBJECT)) {
            if (t.form == TargetForm::RESIDUE) {
                return t.residue.number;
            }
            if (t.form == TargetForm::RESIDUE_RANGE) {
                return t.begin_number;
            }
        }
        return -1;
    };

    const std::vector<Annotation> variants = r.set.OfKind(KIND_VARIANT);
    ASSERT_EQ(variants.size(), 5U);
    // CLONING ARTIFACT: unclassified, text kept as read, no reference position.
    EXPECT_EQ(residue_number(variants[0]), 1);
    EXPECT_EQ(text(variants[0], "origin"), ORIGIN_UNCLASSIFIED);
    EXPECT_EQ(text(variants[0], "conflict"), "CLONING ARTIFACT");
    EXPECT_EQ(reference_range(variants[0]).reference_id, "");
    // VARIANT: a natural substitution at reference position 3.
    EXPECT_EQ(residue_number(variants[1]), 3);
    EXPECT_EQ(variants[1].GetType(), VARIANT_SUBSTITUTION);
    EXPECT_EQ(text(variants[1], "origin"), ORIGIN_NATURAL);
    EXPECT_EQ(reference_range(variants[1]).begin, 3);
    EXPECT_EQ(text(variants[1], "reference_residues"), "A");
    EXPECT_EQ(text(variants[1], "observed_residues"), "C");
    // INSERTION: an insertion variant of the observed residue.
    EXPECT_EQ(residue_number(variants[2]), 4);
    EXPECT_EQ(variants[2].GetType(), VARIANT_INSERTION);
    EXPECT_EQ(text(variants[2], "observed_residues"), "C");
    // DELETION: no residue, the deleted reference position only.
    EXPECT_EQ(variants[3].GetType(), VARIANT_DELETION);
    EXPECT_EQ(subjects(variants[3]).size(), 1U);
    EXPECT_EQ(reference_range(variants[3]).begin, 47);
    EXPECT_EQ(reference_range(variants[3]).end, 47);
    EXPECT_EQ(text(variants[3], "reference_residues"), "G");
    EXPECT_EQ(text(variants[3], "observed_residues"), "");
    // ENGINEERED alone maps like ENGINEERED MUTATION.
    EXPECT_EQ(residue_number(variants[4]), 5);
    EXPECT_EQ(text(variants[4], "origin"), ORIGIN_ENGINEERED);
    for (const Annotation& a : variants) {
        EXPECT_EQ(a.HasProperty("conflict"), a.GetId() == variants[0].GetId()) << a.GetId();
    }

    const std::vector<Annotation> linkers = r.set.OfKind(KIND_SEGMENT, SEGMENT_LINKER);
    ASSERT_EQ(linkers.size(), 1U);
    EXPECT_EQ(residue_number(linkers[0]), 2);
}

TEST(Header, EntityMapsResolveMissingLoopsToReferenceRanges) {
    for (const char* file : {"mmcif/2rh1.cif.gz", "mmcif/2rh1.pdb.gz"}) {
        SCOPED_TRACE(file);
        const Annotated r = annotate(file);
        ASSERT_TRUE(r.set.HasReference("entity:1"));
        EXPECT_EQ(r.set.GetReference("entity:1").sequence.size(), 500U);
        ASSERT_TRUE(r.set.HasSequenceMap("entity:1", "A"));
        const SequenceMap map = r.set.GetSequenceMap("entity:1", "A");
        ResidueKey first;
        ASSERT_TRUE(map.ReferenceToResidue(36, first));
        EXPECT_EQ(first.number, 29);

        const std::vector<Annotation> missing = r.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
        ASSERT_EQ(missing.size(), 2U);

        const MissingAnnotation head = MissingAnnotation::FromAnnotation(missing[0]);
        EXPECT_EQ(head.GetSegmentPosition(), SEGMENT_N_TERMINAL);
        EXPECT_EQ(head.GetLength(), 35);
        EXPECT_EQ(reference_range(head).begin, 1);
        EXPECT_EQ(reference_range(head).end, 35);
        ASSERT_EQ(head.Anchors().size(), 1U);
        EXPECT_EQ(head.Anchors()[0].atom.atom_name, "N");
        EXPECT_EQ(head.Anchors()[0].atom.residue.number, 29);

        const MissingAnnotation tail = MissingAnnotation::FromAnnotation(missing[1]);
        EXPECT_EQ(tail.GetSegmentPosition(), SEGMENT_C_TERMINAL);
        EXPECT_EQ(tail.GetLength(), 23);
        EXPECT_EQ(reference_range(tail).begin, 478);
        EXPECT_EQ(reference_range(tail).end, 500);
        ASSERT_EQ(tail.Anchors().size(), 1U);
        EXPECT_EQ(tail.Anchors()[0].atom.atom_name, "C");
        EXPECT_EQ(tail.Anchors()[0].atom.residue.number, 342);
    }
}

TEST(Header, MissingResiduesWithoutAnEntityMapUseResidueOrder) {
    // Without an entity sequence the chain has no map, so the run is placed by author
    // numbering and gets no reference range.
    structure::Structure s = header_of("mmcif/1l63.cif.gz");
    ASSERT_EQ(s.missing_residues.size(), 2U);
    for (structure::Entity& entity : s.entities) {
        entity.sequence.clear();
    }
    OEChem::OEMol mol;
    structure::to_oemol(s, 0, mol);

    const Annotated r = annotate(mol);
    EXPECT_FALSE(r.set.HasSequenceMap("entity:1", "A"));
    const std::vector<Annotation> missing = r.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(missing.size(), 1U);
    const MissingAnnotation tail = MissingAnnotation::FromAnnotation(missing[0]);
    EXPECT_EQ(tail.GetSegmentPosition(), SEGMENT_C_TERMINAL);
    EXPECT_EQ(tail.GetLength(), 2);
    EXPECT_EQ(reference_range(tail).reference_id, "");
    ASSERT_EQ(tail.Anchors().size(), 1U);
    EXPECT_EQ(tail.Anchors()[0].atom.atom_name, "C");
    EXPECT_EQ(tail.Anchors()[0].atom.residue.number, 162);
}

TEST(Header, MissingAtomsBecomeAtomsAnnotations) {
    const structure::Structure s = header_of("mmcif/1aho.pdb.gz");
    const Annotated r = annotate("mmcif/1aho.pdb.gz");
    const std::vector<Annotation> missing = r.set.OfKind(KIND_MISSING, MISSING_ATOMS);
    ASSERT_EQ(missing.size(), s.missing_atoms.size());
    ASSERT_EQ(missing.size(), 3U);
    for (std::size_t i = 0; i < missing.size(); ++i) {
        const MissingAnnotation m = MissingAnnotation::FromAnnotation(missing[i]);
        const Target subject = subjects(m).at(0);
        EXPECT_EQ(subject.form, TargetForm::RESIDUE);
        EXPECT_TRUE(same_residue(subject.residue, s.missing_atoms[i].res));
        EXPECT_EQ(m.GetAtomNames(), s.missing_atoms[i].atoms);
    }
}

TEST(Header, HelicesAndSheetStrandsBecomeRegions) {
    const structure::Structure s = header_of("1crn.pdb");
    const Annotated r = annotate("1crn.pdb");

    const std::vector<Annotation> helices = r.set.OfKind(KIND_REGION, REGION_HELIX);
    ASSERT_EQ(helices.size(), s.helices.size());
    ASSERT_EQ(helices.size(), 2U);
    for (std::size_t i = 0; i < helices.size(); ++i) {
        EXPECT_TRUE(same_range(subjects(helices[i]).at(0), s.helices[i].begin, s.helices[i].end));
    }

    std::vector<structure::Strand> strands;
    for (const structure::Sheet& sheet : s.sheets) {
        strands.insert(strands.end(), sheet.strands.begin(), sheet.strands.end());
    }
    const std::vector<Annotation> regions = r.set.OfKind(KIND_REGION, REGION_STRAND);
    ASSERT_EQ(regions.size(), strands.size());
    ASSERT_EQ(regions.size(), 2U);
    for (std::size_t i = 0; i < regions.size(); ++i) {
        EXPECT_TRUE(same_range(subjects(regions[i]).at(0), strands[i].begin, strands[i].end));
    }
}

TEST(Header, ModresBecomesModifiedResidueSites) {
    const structure::Structure s = header_of("mmcif/1a14.pdb.gz");
    const Annotated r = annotate("mmcif/1a14.pdb.gz");
    const std::vector<Annotation> sites = r.set.OfKind(KIND_SITE, SITE_MODIFIED_RESIDUE);
    ASSERT_EQ(sites.size(), 3U);
    for (std::size_t i = 0; i < sites.size(); ++i) {
        EXPECT_EQ(text(sites[i], "standard_residue"), s.modres[i].std_res);
        const std::vector<Target> t = subjects(sites[i]);
        ASSERT_EQ(t.size(), 1U);
        EXPECT_EQ(t[0].form, TargetForm::RESIDUE);
        EXPECT_TRUE(same_residue(t[0].residue, s.modres[i].res));
    }
}

TEST(Header, SiteRecordsBecomeSites) {
    const structure::Structure s = header_of("mmcif/3htb.pdb.gz");
    const Annotated r = annotate("mmcif/3htb.pdb.gz");
    const std::vector<Annotation> sites = r.set.OfKind(KIND_SITE);
    ASSERT_EQ(sites.size(), s.sites.size());
    ASSERT_EQ(sites.size(), 3U);
    for (std::size_t i = 0; i < sites.size(); ++i) {
        // 3HTB's SITE records carry no description, so none names a binding site.
        EXPECT_EQ(sites[i].GetType(), SITE_SITE);
        EXPECT_EQ(sites[i].GetLabel(), s.sites[i].id);
        const std::vector<Target> t = subjects(sites[i]);
        ASSERT_EQ(t.size(), s.sites[i].residues.size());
        for (std::size_t k = 0; k < t.size(); ++k) {
            EXPECT_EQ(t[k].form, TargetForm::RESIDUE);
            EXPECT_TRUE(same_residue(t[k].residue, s.sites[i].residues[k]));
        }
    }

    const Annotated binding = annotate("mmcif/1l63.cif.gz");
    const std::vector<Annotation> described = binding.set.OfKind(KIND_SITE);
    ASSERT_EQ(described.size(), 4U);
    for (const Annotation& a : described) {
        EXPECT_EQ(a.GetType(), SITE_BINDING);
        EXPECT_EQ(text(a, "evidence"), "Software");
        EXPECT_EQ(text(a, "description").rfind("BINDING SITE FOR RESIDUE", 0), 0U);
    }
}

TEST(Header, CispepBecomesCisPeptide) {
    const structure::Structure s = header_of("mmcif/1a14.pdb.gz");
    const Annotated r = annotate("mmcif/1a14.pdb.gz");
    const std::vector<Annotation> cis = r.set.OfKind(KIND_CIS_PEPTIDE);
    ASSERT_EQ(cis.size(), 3U);
    for (std::size_t i = 0; i < cis.size(); ++i) {
        const std::vector<Target> t = subjects(cis[i]);
        ASSERT_EQ(t.size(), 2U);
        EXPECT_TRUE(same_residue(t[0].residue, s.cispeps[i].pep1));
        EXPECT_TRUE(same_residue(t[1].residue, s.cispeps[i].pep2));
        EXPECT_DOUBLE_EQ(cis[i].GetProperty("angle").AsReal(), s.cispeps[i].angle);
    }
}

TEST(Header, DisulfidesBecomeConnections) {
    const Annotated r = annotate("1crn.pdb");
    const std::vector<Annotation> connections = r.set.OfKind(KIND_CONNECTION, CONNECTION_DISULFIDE);
    ASSERT_EQ(connections.size(), 3U);
    for (const Annotation& a : connections) {
        const std::vector<Target> t = subjects(a);
        ASSERT_EQ(t.size(), 2U);
        EXPECT_EQ(t[0].atom.atom_name, "SG");
        EXPECT_EQ(t[1].atom.atom_name, "SG");
        EXPECT_GT(ConnectionAnnotation::FromAnnotation(a).GetDistance(), 1.9);
    }
}

TEST(Header, MetalLinksBecomeMetalCoordination) {
    const Annotated r = annotate("mmcif/1a14.pdb.gz");
    EXPECT_EQ(r.set.OfKind(KIND_CONNECTION, CONNECTION_METAL_COORDINATION).size(), 4U);
}

namespace {

/// Redirects OEThrow to a string for the lifetime of the object.
class ScopedOEThrowCapture {
public:
    ScopedOEThrowCapture() { OESystem::OEThrow.SetOutputStream(stream_); }
    ~ScopedOEThrowCapture() { OESystem::OEThrow.SetOutputStream(OEPlatform::oeerr); }
    ScopedOEThrowCapture(const ScopedOEThrowCapture&) = delete;
    ScopedOEThrowCapture& operator=(const ScopedOEThrowCapture&) = delete;

    std::string Text() { return stream_.str(); }

private:
    OEPlatform::oeosstream stream_;
};

} // namespace

TEST(Header, HeaderlessMoleculeReturnsEarly) {
    // No title and no header data at all: from_oemol calls it headerless.
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "c1ccccc1O"));
    ASSERT_TRUE(structure::from_oemol(mol).meta.headerless);
    ScopedOEThrowCapture warnings;
    const Annotated r = annotate(mol);
    EXPECT_TRUE(r.ids.empty());
    EXPECT_EQ(r.set.Size(), 0U);
    EXPECT_TRUE(r.set.References().empty());
    EXPECT_EQ(warnings.Text(), "");
}

TEST(Header, TitledLigandWithoutHeaderRecordsAddsNothing) {
    // An SDF ligand's title makes it not headerless, so the header is read and holds nothing.
    ASSERT_FALSE(header_of("STI_ideal.sdf").meta.headerless);
    const Annotated r = annotate("STI_ideal.sdf");
    EXPECT_TRUE(r.ids.empty());
    EXPECT_EQ(r.set.Size(), 0U);
    EXPECT_TRUE(r.set.References().empty());
}

TEST(Header, AConflictingEntityReferenceLeavesTheSetUnchanged) {
    AnnotationSet set;
    ReferenceSequence other;
    other.id = "entity:1";
    other.sequence = "ACDE";
    set.AddReference(other);

    OEChem::OEMol mol;
    read_test_molecule(mol, "mmcif/1crn.cif.gz");
    EXPECT_THROW(annotate_from_header(mol, set), std::invalid_argument);
    EXPECT_EQ(set.Size(), 0U);
    ASSERT_EQ(set.References().size(), 1U);
    EXPECT_EQ(set.References()[0], other);
    EXPECT_TRUE(set.GetSequenceMaps("entity:1").empty());
}

TEST(Header, EveryAddedAnnotationValidatesAndRoundTripsJson) {
    const Annotated r = annotate("mmcif/2rh1.cif.gz");
    ASSERT_FALSE(r.ids.empty());
    for (const std::string& id : r.ids) {
        EXPECT_NO_THROW(KindRegistry::Instance().Validate(r.set.Get(id))) << id;
    }
    const AnnotationSet back = from_json(to_json(r.set));
    ASSERT_EQ(back.Size(), r.set.Size());
    for (const Annotation& a : r.set.Annotations()) {
        EXPECT_EQ(back.Get(a.GetId()), a) << a.GetId();
    }
    EXPECT_EQ(back.References(), r.set.References());
    ASSERT_EQ(back.GetSequenceMaps("entity:1").size(), 1U);
    EXPECT_TRUE(
        back.GetSequenceMaps("entity:1")[0].SameContent(r.set.GetSequenceMaps("entity:1")[0]));
    EXPECT_EQ(to_json(back), to_json(r.set));
}

namespace {

structure::MissingResidue missing_record(int model, int number, const std::string& name) {
    structure::MissingResidue record;
    record.model = model;
    record.res = {"A", number, ' ', name};
    return record;
}

/// 1L63 (observed A 1-162; entity positions 163 ASN and 164 LEU unobserved) with its REMARK 465
/// records replaced.
Annotated annotate_1l63_with_missing(const std::vector<structure::MissingResidue>& records) {
    structure::Structure s = header_of("mmcif/1l63.cif.gz");
    s.missing_residues = records;
    OEChem::OEMol mol;
    structure::to_oemol(s, 0, mol);
    const std::vector<structure::MissingResidue> back = structure::from_oemol(mol).missing_residues;
    EXPECT_EQ(back.size(), records.size());
    for (std::size_t i = 0; i < back.size() && i < records.size(); ++i) {
        EXPECT_EQ(back[i].model, records[i].model) << i;
        EXPECT_EQ(back[i].res.seq_num, records[i].res.seq_num) << i;
    }
    return annotate(mol);
}

/// A residues MissingAnnotation placed from the records, before residue A 1.
void expect_n_terminal_from_records(const Annotation& a) {
    const MissingAnnotation m = MissingAnnotation::FromAnnotation(a);
    EXPECT_EQ(m.GetSegmentPosition(), SEGMENT_N_TERMINAL);
    EXPECT_EQ(m.GetLength(), 2);
    EXPECT_EQ(reference_range(m).reference_id, "");
    ASSERT_EQ(m.Anchors().size(), 1U);
    EXPECT_EQ(m.Anchors()[0].atom.atom_name, "N");
    EXPECT_EQ(m.Anchors()[0].atom.residue.number, 1);
}

/// The C-terminal 1L63 run placed by the entity map, at entity positions 163-164.
void expect_c_terminal_from_map(const Annotation& a) {
    const MissingAnnotation m = MissingAnnotation::FromAnnotation(a);
    EXPECT_EQ(m.GetSegmentPosition(), SEGMENT_C_TERMINAL);
    EXPECT_EQ(m.GetLength(), 2);
    EXPECT_EQ(reference_range(m).reference_id, "entity:1");
    EXPECT_EQ(reference_range(m).begin, 163);
    EXPECT_EQ(reference_range(m).end, 164);
}

/// The annotations of a PDB-format record of chain A (see chain_a_pdb).
Annotated annotate_pdb_text(const std::string& pdb) {
    OEChem::OEGraphMol mol;
    read_pdb_text(mol, pdb);
    return annotate(mol);
}

/// A SEQRES line for chain A and the REMARK 465 rows of the records.
std::vector<std::string> seqres_and_missing_lines(
    const std::vector<std::string>& sequence,
    const std::vector<structure::MissingResidue>& records) {
    // io reads the rows only below the exact wwPDB preamble.
    std::vector<std::string> lines = {
        seqres_line(sequence),
        "REMARK 465",
        "REMARK 465 MISSING RESIDUES",
        "REMARK 465 THE FOLLOWING RESIDUES WERE NOT LOCATED IN THE",
        "REMARK 465 EXPERIMENT. (M=MODEL NUMBER; RES=RESIDUE NAME; C=CHAIN",
        "REMARK 465 IDENTIFIER; SSSEQ=SEQUENCE NUMBER; I=INSERTION CODE.)",
        "REMARK 465",
        "REMARK 465   M RES C SSSEQI"};
    for (const structure::MissingResidue& record : records) {
        const std::string model = record.model == 0 ? "" : std::to_string(record.model);
        std::array<char, 48> line{};
        std::snprintf(line.data(), line.size(), "REMARK 465 %3s %3s A %5d%c", model.c_str(),
                      record.res.name.c_str(), record.res.seq_num, record.res.icode);
        lines.emplace_back(line.data());
    }
    return lines;
}

/// The (begin, end) entity positions of each residues MissingAnnotation, in order; (0, 0) for one
/// placed by numbering.
std::vector<std::pair<int, int>> missing_ranges(const AnnotationSet& set) {
    std::vector<std::pair<int, int>> ranges;
    for (const Annotation& a : set.OfKind(KIND_MISSING, MISSING_RESIDUES)) {
        const Target range = reference_range(a);
        ranges.emplace_back(range.begin, range.end);
    }
    return ranges;
}

/// The lengths of the residues MissingAnnotations, in order.
std::vector<int> missing_lengths(const AnnotationSet& set) {
    std::vector<int> lengths;
    for (const Annotation& a : set.OfKind(KIND_MISSING, MISSING_RESIDUES)) {
        lengths.push_back(MissingAnnotation::FromAnnotation(a).GetLength());
    }
    return lengths;
}

} // namespace

TEST(Header, MissingRecordsMatchingTheMapUseIt) {
    const Annotated r =
        annotate_1l63_with_missing({missing_record(0, 163, "ASN"), missing_record(0, 164, "LEU")});
    const std::vector<Annotation> missing = r.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(missing.size(), 1U);
    expect_c_terminal_from_map(missing[0]);
}

TEST(Header, MissingRecordsAtOtherPositionsThanTheMapsUseTheRecords) {
    // As many records as the map has unobserved positions, but N-terminal, before A 1.
    const Annotated before =
        annotate_1l63_with_missing({missing_record(0, -1, "GLY"), missing_record(0, 0, "SER")});
    const std::vector<Annotation> leading = before.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(leading.size(), 1U);
    expect_n_terminal_from_records(leading[0]);

    // The map's letters (N, L), but author numbers the flanking residue A 162 rules out.
    const Annotated numbered =
        annotate_1l63_with_missing({missing_record(0, 10, "ASN"), missing_record(0, 11, "LEU")});
    const std::vector<Annotation> inside = numbered.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(inside.size(), 1U);
    const MissingAnnotation m = MissingAnnotation::FromAnnotation(inside[0]);
    EXPECT_EQ(m.GetLength(), 2);
    EXPECT_EQ(reference_range(m).reference_id, "");
}

TEST(Header, MissingRecordsOfAnotherModelFollowThatModel) {
    // The map comes from model 1; model 2's records name a different gap.
    const Annotated r =
        annotate_1l63_with_missing({missing_record(1, 163, "ASN"), missing_record(1, 164, "LEU"),
                                    missing_record(2, -1, "GLY"), missing_record(2, 0, "SER")});
    const std::vector<Annotation> missing = r.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(missing.size(), 2U);
    expect_c_terminal_from_map(missing[0]);
    expect_n_terminal_from_records(missing[1]);
}

TEST(Header, RepeatedGapsOfLaterModelsAreNotDuplicated) {
    // Models 2 and 3 repeat model 1's missing residues and missing atoms. Model 1's gap is
    // placed by the map; the repeats, which numbering would place without a reference range,
    // add nothing.
    structure::Structure s = header_of("mmcif/1l63.cif.gz");
    s.missing_residues.clear();
    s.missing_atoms.clear();
    for (const int model : {1, 2, 3}) {
        s.missing_residues.push_back(missing_record(model, 163, "ASN"));
        s.missing_residues.push_back(missing_record(model, 164, "LEU"));
        structure::MissingAtoms atoms;
        atoms.model = model;
        atoms.res = {"A", 16, ' ', "LYS"};
        atoms.atoms = {"CD", "CE", "NZ"};
        s.missing_atoms.push_back(atoms);
    }
    OEChem::OEMol mol;
    structure::to_oemol(s, 0, mol);
    const structure::Structure back = structure::from_oemol(mol);
    ASSERT_EQ(back.missing_residues.size(), 6U);
    ASSERT_EQ(back.missing_atoms.size(), 3U);
    EXPECT_EQ(back.missing_atoms[2].model, 3);

    const Annotated r = annotate(mol);
    const std::vector<Annotation> missing = r.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(missing.size(), 1U);
    expect_c_terminal_from_map(missing[0]);
    const std::vector<Annotation> atoms = r.set.OfKind(KIND_MISSING, MISSING_ATOMS);
    ASSERT_EQ(atoms.size(), 1U);
    const MissingAnnotation m = MissingAnnotation::FromAnnotation(atoms[0]);
    EXPECT_EQ(subjects(m).at(0).residue.number, 16);
    EXPECT_EQ(m.GetAtomNames(), (std::vector<std::string>{"CD", "CE", "NZ"}));
}

TEST(Header, GapsSharedWithAPartlyDifferentModelAreNotDuplicated) {
    // 1L63 without residues 50 and 51, so the map has two gaps: 50-51 and 163-164. Model 1 lists
    // both, model 2 only the second, and model 3 the first beside a gap of its own before A 1.
    OEChem::OEMol source;
    read_test_molecule(source, "mmcif/1l63.cif.gz");
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = source.GetAtoms(); atom; ++atom) {
        const int number = OEChem::OEAtomGetResidue(&*atom).GetResidueNumber();
        if (number == 50 || number == 51) {
            source.DeleteAtom(&*atom);
        }
    }
    structure::Structure s = structure::from_oemol(source);
    const std::string name_50 = s.entities.at(0).sequence.at(49);
    const std::string name_51 = s.entities.at(0).sequence.at(50);
    s.missing_residues = {missing_record(1, 50, name_50), missing_record(1, 51, name_51),
                          missing_record(1, 163, "ASN"),  missing_record(1, 164, "LEU"),
                          missing_record(2, 163, "ASN"),  missing_record(2, 164, "LEU"),
                          missing_record(3, -1, "GLY"),   missing_record(3, 0, "SER"),
                          missing_record(3, 50, name_50), missing_record(3, 51, name_51)};
    OEChem::OEMol mol;
    structure::to_oemol(s, 0, mol);
    ASSERT_EQ(structure::from_oemol(mol).missing_residues.size(), 10U);

    const Annotated r = annotate(mol);
    const std::vector<Annotation> missing = r.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(missing.size(), 3U);
    const MissingAnnotation internal = MissingAnnotation::FromAnnotation(missing[0]);
    EXPECT_EQ(internal.GetSegmentPosition(), SEGMENT_INTERNAL);
    EXPECT_EQ(reference_range(internal).begin, 50);
    EXPECT_EQ(reference_range(internal).end, 51);
    EXPECT_EQ(internal.Anchors().size(), 2U);
    expect_c_terminal_from_map(missing[1]);
    expect_n_terminal_from_records(missing[2]);
}

TEST(Header, ALongerGapOfALaterModelIsItsOwnGap) {
    // Model 2's run holds one residue more than model 1's, so it is a different gap.
    const Annotated r =
        annotate_1l63_with_missing({missing_record(1, 163, "ASN"), missing_record(1, 164, "LEU"),
                                    missing_record(2, 163, "ASN"), missing_record(2, 164, "LEU"),
                                    missing_record(2, 165, "GLY")});
    const std::vector<Annotation> missing = r.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(missing.size(), 2U);
    expect_c_terminal_from_map(missing[0]);
    EXPECT_EQ(MissingAnnotation::FromAnnotation(missing[1]).GetLength(), 3);
}

TEST(Header, EqualLengthGapsBetweenTheSameFlanksAreBothKept) {
    // A nucleic-acid chain in PDB format has no map, so numbering places 11-12 and 15-16. Both
    // are two residues between A 10 and A 20 and differ only in their numbers.
    const Annotated r = annotate_pdb_text(chain_a_pdb(
        seqres_and_missing_lines({"DA", "DC", "DG", "DT", "DA", "DC"},
                                 {missing_record(0, 11, "DC"), missing_record(0, 12, "DG"),
                                  missing_record(0, 15, "DT"), missing_record(0, 16, "DA")}),
        {{"DA", 10}, {"DC", 20}}));
    const std::vector<Annotation> missing = r.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(missing.size(), 2U);
    for (const Annotation& a : missing) {
        const MissingAnnotation m = MissingAnnotation::FromAnnotation(a);
        EXPECT_EQ(m.GetSegmentPosition(), SEGMENT_INTERNAL);
        EXPECT_EQ(m.GetLength(), 2);
        ASSERT_EQ(m.Anchors().size(), 2U);
        EXPECT_EQ(m.Anchors()[0].atom.residue.number, 10);
        EXPECT_EQ(m.Anchors()[1].atom.residue.number, 20);
    }
}

TEST(Header, EqualLengthGapsOfDifferentModelsAreBothKept) {
    // Three models read as one molecule: model 1 observes every residue, so the gaps of models 2
    // (2-3) and 3 (6-7) enclose no residue of the molecule and get no anchors.
    const std::vector<std::string> sequence = {"ALA", "GLY", "SER", "THR",
                                               "LEU", "VAL", "ALA", "GLY"};
    std::vector<PdbResidue> observed;
    observed.reserve(sequence.size());
    for (std::size_t i = 0; i < sequence.size(); ++i) {
        observed.push_back({sequence[i], static_cast<int>(i) + 1});
    }
    const Annotated r = annotate_pdb_text(
        chain_a_pdb(seqres_and_missing_lines(
                        sequence, {missing_record(2, 2, "GLY"), missing_record(2, 3, "SER"),
                                   missing_record(3, 6, "VAL"), missing_record(3, 7, "ALA")}),
                    observed, 3));
    const std::vector<Annotation> missing = r.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(missing.size(), 2U);
    for (const Annotation& a : missing) {
        const MissingAnnotation m = MissingAnnotation::FromAnnotation(a);
        EXPECT_EQ(m.GetLength(), 2);
        EXPECT_TRUE(m.Anchors().empty());
    }
}

TEST(Header, AGapTheMapPlacesIsAddedOnceWhateverTheRecordOrder) {
    // Model 2's records come before model 1's; numbering alone would place them first.
    const Annotated later =
        annotate_1l63_with_missing({missing_record(2, 163, "ASN"), missing_record(2, 164, "LEU"),
                                    missing_record(1, 163, "ASN"), missing_record(1, 164, "LEU")});
    const std::vector<Annotation> missing = later.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(missing.size(), 1U);
    expect_c_terminal_from_map(missing[0]);

    // Records without a model number and records of model 1 both match the map.
    const Annotated both =
        annotate_1l63_with_missing({missing_record(0, 163, "ASN"), missing_record(0, 164, "LEU"),
                                    missing_record(1, 163, "ASN"), missing_record(1, 164, "LEU")});
    const std::vector<Annotation> once = both.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(once.size(), 1U);
    expect_c_terminal_from_map(once[0]);
}

TEST(Header, PartialUnnumberedRecordsDoNotRepeatTheMapsGaps) {
    // The map has the gaps 2-3 and 6-7. Model 1's records list both and match it; the records
    // without a model number list only some of them, so numbering alone would place those.
    const std::vector<std::string> sequence = {"ALA", "GLY", "SER", "THR",
                                               "LEU", "VAL", "ALA", "GLY"};
    const std::vector<PdbResidue> observed = {{"ALA", 1}, {"THR", 4}, {"LEU", 5}, {"GLY", 8}};
    const auto records_of = [&](int model, const std::vector<int>& numbers) {
        std::vector<structure::MissingResidue> records;
        records.reserve(numbers.size());
        for (const int number : numbers) {
            records.push_back(
                missing_record(model, number, sequence.at(static_cast<std::size_t>(number) - 1)));
        }
        return records;
    };
    // The last list holds one residue of a gap: with no model number it is still model 1's gap.
    for (const std::vector<int>& numbers : std::vector<std::vector<int>>{{2, 3}, {6, 7}, {3}}) {
        for (const bool partial_first : {true, false}) {
            SCOPED_TRACE(std::to_string(numbers.front()) + (partial_first ? " first" : " last"));
            const std::vector<structure::MissingResidue> partial = records_of(0, numbers);
            const std::vector<structure::MissingResidue> complete = records_of(1, {2, 3, 6, 7});
            std::vector<structure::MissingResidue> records = partial_first ? partial : complete;
            const auto& rest = partial_first ? complete : partial;
            records.insert(records.end(), rest.begin(), rest.end());
            const Annotated r = annotate_pdb_text(
                chain_a_pdb(seqres_and_missing_lines(sequence, records), observed));
            EXPECT_EQ(missing_ranges(r.set), (std::vector<std::pair<int, int>>{{2, 3}, {6, 7}}));
            EXPECT_EQ(missing_lengths(r.set), (std::vector<int>{2, 2}));
        }
    }
}

TEST(Header, MapGapsThatNumberingJoinsOrSplitsAreNotRepeated) {
    // THR A 1001 sits between two gaps numbered 2-3 and 4-5, which numbering alone reads as one
    // run; the gap after TRP A 8 is numbered 9 and 20, which numbering reads as two.
    const std::vector<std::string> sequence = {"ALA", "GLY", "SER", "THR", "LEU",
                                               "VAL", "TRP", "PHE", "TYR"};
    const std::vector<PdbResidue> observed = {{"ALA", 1}, {"THR", 1001}, {"TRP", 8}};
    const std::vector<structure::MissingResidue> complete = {
        missing_record(1, 2, "GLY"), missing_record(1, 3, "SER"), missing_record(1, 4, "LEU"),
        missing_record(1, 5, "VAL"), missing_record(1, 9, "PHE"), missing_record(1, 20, "TYR")};
    const std::vector<std::pair<int, int>> gaps = {{2, 3}, {5, 6}, {8, 9}};
    // Records without a model number and records of model 2 (which has its own copy of the
    // coordinates) each list the first and last gap only.
    for (const int model : {0, 2}) {
        for (const bool partial_first : {true, false}) {
            SCOPED_TRACE(std::to_string(model) + (partial_first ? " first" : " last"));
            const std::vector<structure::MissingResidue> partial = {
                missing_record(model, 2, "GLY"), missing_record(model, 3, "SER"),
                missing_record(model, 9, "PHE"), missing_record(model, 20, "TYR")};
            std::vector<structure::MissingResidue> records = partial_first ? partial : complete;
            const auto& rest = partial_first ? complete : partial;
            records.insert(records.end(), rest.begin(), rest.end());
            const Annotated r = annotate_pdb_text(
                chain_a_pdb(seqres_and_missing_lines(sequence, records), observed, 2));
            EXPECT_EQ(missing_ranges(r.set), gaps);
        }
    }
}

TEST(Header, AMissingPositionListedUnderTwoNamesCountsOnce) {
    // Microheterogeneity: residue 3 is listed as SER and as THR, inside the one gap 2-4.
    const std::vector<std::string> sequence = {"ALA", "GLY", "SER", "THR", "LEU"};
    const std::vector<PdbResidue> observed = {{"ALA", 1}, {"LEU", 5}};
    const Annotated variants = annotate_pdb_text(
        chain_a_pdb(seqres_and_missing_lines(
                        sequence, {missing_record(0, 2, "GLY"), missing_record(0, 3, "SER"),
                                   missing_record(0, 3, "THR"), missing_record(0, 4, "THR")}),
                    observed));
    EXPECT_EQ(missing_lengths(variants.set), (std::vector<int>{3}));

    // Residues 3 and 3A share a number but not an insertion code, so they are two residues.
    structure::MissingResidue inserted = missing_record(0, 3, "THR");
    inserted.res.icode = 'A';
    const Annotated insertion = annotate_pdb_text(
        chain_a_pdb(seqres_and_missing_lines(
                        sequence, {missing_record(0, 2, "GLY"), missing_record(0, 3, "SER"),
                                   inserted, missing_record(0, 4, "THR")}),
                    observed));
    EXPECT_EQ(missing_lengths(insertion.set), (std::vector<int>{4}));
}

TEST(Header, MissingAtomsOfTwoNamesAtOnePositionAreBothKept) {
    // Microheterogeneity: ASP 16 and ASN 16 lack the same atom, and model 2 repeats ASP 16.
    structure::Structure s = header_of("mmcif/1l63.cif.gz");
    s.missing_atoms.clear();
    const std::vector<std::pair<int, std::string>> records = {{1, "ASP"}, {1, "ASN"}, {2, "ASP"}};
    for (const auto& [model, name] : records) {
        structure::MissingAtoms atoms;
        atoms.model = model;
        atoms.res = {"A", 16, ' ', name};
        atoms.atoms = {"CG"};
        s.missing_atoms.push_back(atoms);
    }
    OEChem::OEMol mol;
    structure::to_oemol(s, 0, mol);
    ASSERT_EQ(structure::from_oemol(mol).missing_atoms.size(), 3U);

    const Annotated r = annotate(mol);
    const std::vector<Annotation> atoms = r.set.OfKind(KIND_MISSING, MISSING_ATOMS);
    ASSERT_EQ(atoms.size(), 2U);
    EXPECT_EQ(subjects(atoms[0]).at(0).residue.name, "ASP");
    EXPECT_EQ(subjects(atoms[1]).at(0).residue.name, "ASN");
}

TEST(Header, IncompleteMissingRecordsUseTheRecords) {
    // One record for the map's two unobserved positions.
    const Annotated r = annotate_1l63_with_missing({missing_record(0, 164, "LEU")});
    const std::vector<Annotation> missing = r.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(missing.size(), 1U);
    const MissingAnnotation m = MissingAnnotation::FromAnnotation(missing[0]);
    EXPECT_EQ(m.GetSegmentPosition(), SEGMENT_C_TERMINAL);
    EXPECT_EQ(m.GetLength(), 1);
    EXPECT_EQ(reference_range(m).reference_id, "");
    ASSERT_EQ(m.Anchors().size(), 1U);
    EXPECT_EQ(m.Anchors()[0].atom.atom_name, "C");
    EXPECT_EQ(m.Anchors()[0].atom.residue.number, 162);
}

TEST(Header, NucleicAcidEntitiesGetReferencesForBothFormats) {
    for (const char* file : {"mmcif/1bna.cif.gz", "mmcif/1bna.pdb.gz"}) {
        SCOPED_TRACE(file);
        // from_oemol's entity 1: DC DG DC DG DA DA DT DT DC DG DC DG, strands A and B.
        const structure::Structure s = header_of(file);
        ASSERT_EQ(s.entities.at(0).sequence.size(), 12U);
        const Annotated r = annotate(file);
        ASSERT_TRUE(r.set.HasReference("entity:1"));
        EXPECT_EQ(r.set.GetReference("entity:1").sequence, "CGCGAATTCGCG");
    }

    // mmCIF label_seq_id places every residue of both strands.
    const Annotated cif = annotate("mmcif/1bna.cif.gz");
    ASSERT_TRUE(cif.set.HasSequenceMap("entity:1", "A"));
    ASSERT_TRUE(cif.set.HasSequenceMap("entity:1", "B"));
    ResidueKey key;
    ASSERT_TRUE(cif.set.GetSequenceMap("entity:1", "A").ReferenceToResidue(12, key));
    EXPECT_EQ(key.chain, "A");
    EXPECT_EQ(key.number, 12);
    EXPECT_EQ(key.name, "DG");
    ASSERT_TRUE(cif.set.GetSequenceMap("entity:1", "B").ReferenceToResidue(1, key));
    EXPECT_EQ(key.chain, "B");
    EXPECT_EQ(key.number, 13);
    EXPECT_EQ(key.name, "DC");

    // PDB input has derived label ids only, which place nothing: no map.
    const Annotated pdb = annotate("mmcif/1bna.pdb.gz");
    EXPECT_TRUE(pdb.set.GetSequenceMaps("entity:1").empty());
}

namespace {

/// 1BNA (entity 1: DC DG DC DG DA DA DT DT DC DG DC DG, strands A and B) with no polymer type,
/// as PDB-format records give, and each residue name of the entity and its strands replaced by
/// ``rename(entity position, name)``.
Annotated annotate_untyped_1bna(const std::function<std::string(int, const std::string&)>& rename) {
    structure::Structure s = header_of("mmcif/1bna.cif.gz");
    structure::Entity& entity = s.entities.at(0);
    entity.polymer_type.clear();
    for (std::size_t i = 0; i < entity.sequence.size(); ++i) {
        entity.sequence[i] = rename(static_cast<int>(i) + 1, entity.sequence[i]);
    }
    for (structure::Model& model : s.models) {
        for (structure::Chain& chain : model.chains) {
            for (structure::Residue& residue : chain.residues) {
                if (residue.entity_id == entity.id && residue.label_seq_id) {
                    residue.name = rename(*residue.label_seq_id, residue.name);
                }
            }
        }
    }
    OEChem::OEMol mol;
    structure::to_oemol(s, 0, mol);
    const structure::Structure back = structure::from_oemol(mol);
    EXPECT_TRUE(back.entities.at(0).polymer_type.empty());
    EXPECT_TRUE(back.meta.labels_derived.empty());
    EXPECT_TRUE(back.modres.empty());
    return annotate(mol);
}

/// The one-letter codes of a sequence map's construct.
std::string map_codes(const SequenceMap& map) {
    std::string codes;
    for (const ConstructResidue& residue : map.GetResidues()) {
        codes.push_back(residue.code);
    }
    return codes;
}

} // namespace

TEST(Header, DnaEntityWithModifiedBaseWithoutModresIsNucleic) {
    // 5CM (a methylated DC) at entity position 1 has no MODRES and no nucleotide code, so not
    // every residue is a nucleotide; most are, and the entity stays nucleic.
    const Annotated r = annotate_untyped_1bna([](int position, const std::string& name) {
        return position == 1 ? std::string("5CM") : name;
    });
    ASSERT_TRUE(r.set.HasReference("entity:1"));
    EXPECT_EQ(r.set.GetReference("entity:1").sequence, "XGCGAATTCGCG");
    ASSERT_TRUE(r.set.HasSequenceMap("entity:1", "A"));
    const SequenceMap map = r.set.GetSequenceMap("entity:1", "A");
    EXPECT_EQ(map_codes(map), "XGCGAATTCGCG");
    ResidueKey key;
    ASSERT_TRUE(map.ReferenceToResidue(1, key));
    EXPECT_EQ(key.name, "5CM");
}

TEST(Header, RnaNamesAreNucleic) {
    // The RNA names A, C, G and U, with no polymer type to say so.
    const Annotated r = annotate_untyped_1bna([](int, const std::string& name) {
        return name == "DT" ? std::string("U") : name.substr(1);
    });
    ASSERT_TRUE(r.set.HasReference("entity:1"));
    EXPECT_EQ(r.set.GetReference("entity:1").sequence, "CGCGAAUUCGCG");
    ASSERT_TRUE(r.set.HasSequenceMap("entity:1", "B"));
    EXPECT_EQ(map_codes(r.set.GetSequenceMap("entity:1", "B")), "CGCGAAUUCGCG");
}

TEST(Header, SymmetryRelatedConnectionsAreSkipped) {
    // 1L63 has one covalent link in the asymmetric unit; add copies whose partner is a symmetry
    // mate, which no atom target can express.
    structure::Structure s = header_of("mmcif/1l63.cif.gz");
    ASSERT_EQ(s.connections.size(), 1U);
    structure::Connection mate = s.connections[0];
    mate.p2.symmetry = "2655";
    s.connections.push_back(mate);
    mate = s.connections[0];
    mate.p1.symmetry = "4565";
    s.connections.push_back(mate);
    OEChem::OEMol mol;
    structure::to_oemol(s, 0, mol);
    const std::vector<structure::Connection> back = structure::from_oemol(mol).connections;
    ASSERT_EQ(back.size(), 3U);
    EXPECT_EQ(back[1].p2.symmetry, "2655");
    EXPECT_EQ(back[2].p1.symmetry, "4565");

    const Annotated r = annotate(mol);
    const std::vector<Annotation> connections = r.set.OfKind(KIND_CONNECTION);
    ASSERT_EQ(connections.size(), 1U);
    EXPECT_EQ(connections[0].GetType(), CONNECTION_COVALENT);
}

TEST(Header, AnnotationsResolveAgainstTheSameMolecule) {
    // Every committed fixture OEChem reads, except 1aon_trim.pdb.gz, whose coordinates were cut
    // down without its header. What stays unresolved is listed: variants on references the set
    // does not hold.
    struct Case {
        const char* file;
        std::vector<std::string> unresolved;
    };
    const std::vector<std::string> none;
    const std::vector<Case> cases{
        {"mmcif/1a14.cif.gz", none},
        {"mmcif/1a14.pdb.gz", none},
        {"mmcif/1aho.cif.gz", none},
        {"mmcif/1aho.pdb.gz", none},
        {"mmcif/1bna.cif.gz", none},
        {"mmcif/1bna.pdb.gz", none},
        {"mmcif/1crn.cif.gz", none},
        {"mmcif/1crn.pdb.gz", none},
        {"mmcif/1l2y.cif.gz", none},
        {"mmcif/1l2y.pdb.gz", none},
        {"mmcif/1l63.cif.gz",
         {"a2 t0: no sequence map for UniProtKB:P00720",
          "a3 t0: no sequence map for UniProtKB:P00720"}},
        {"mmcif/2buk.cif.gz", none},
        {"mmcif/2buk.pdb.gz", none},
        {"mmcif/2rh1.cif.gz",
         {"a11 t0: no sequence map for UniProtKB:P07550",
          "a12 t0: no sequence map for UniProtKB:P00720",
          "a13 t0: no sequence map for UniProtKB:P00720"}},
        {"mmcif/2rh1.pdb.gz",
         {"a11 t0: no sequence map for UniProtKB:P07550",
          "a12 t0: no sequence map for UniProtKB:P00720",
          "a13 t0: no sequence map for UniProtKB:P00720"}},
        {"mmcif/3htb.cif.gz",
         {"a2 t0: no sequence map for UniProtKB:P00720",
          "a3 t0: no sequence map for UniProtKB:P00720",
          "a4 t0: no sequence map for UniProtKB:P00720",
          "a5 t0: no sequence map for UniProtKB:P00720"}},
        {"mmcif/3htb.pdb.gz",
         {"a2 t0: no sequence map for UniProtKB:P00720",
          "a3 t0: no sequence map for UniProtKB:P00720",
          "a4 t0: no sequence map for UniProtKB:P00720",
          "a5 t0: no sequence map for UniProtKB:P00720"}},
        {"mmcif/interleaved_model1.pdb", none},
        {"1A6M.pdb", none},
        {"1IEP.pdb", none},
        {"1IGT.pdb", none},
        {"1crn.pdb", none},
        {"6LU7.pdb", none},
        {"construct_placement.pdb", none},
    };
    for (const Case& c : cases) {
        OEChem::OEMol mol;
        read_test_molecule(mol, c.file);
        const Annotated r = annotate(mol);
        const Resolution resolution = resolve(r.set, mol);
        std::vector<std::string> unresolved;
        for (const UnresolvedTarget& target : resolution.Unresolved()) {
            unresolved.push_back(target.annotation_id + " t" + std::to_string(target.target_index) +
                                 ": " + target.reason);
        }
        EXPECT_EQ(unresolved, c.unresolved) << c.file;
    }
}

TEST(Header, DisulfideOnAnAbsentAltLocIsSkipped) {
    // 1AHO's mmCIF header has a disulfide between the B locations of 12 and 63; the default
    // reader keeps only location A, so the record has no atoms to resolve to.
    OEChem::OEMol mol;
    read_test_molecule(mol, "mmcif/1aho.cif.gz");
    const Annotated r = annotate(mol);
    for (const Annotation& connection : r.set.OfKind(KIND_CONNECTION)) {
        for (const Target& t : connection.GetTargets()) {
            EXPECT_NE(t.atom.alt_loc, 'B') << connection.GetId();
        }
    }
    // The record on the A locations is real and stays.
    bool found_a_a = false;
    for (const Annotation& connection : r.set.OfKind(KIND_CONNECTION)) {
        const std::vector<Target> targets = connection.GetTargets();
        found_a_a = found_a_a ||
                    (targets.size() == 2 && targets[0].atom.alt_loc == 'A' &&
                     targets[1].atom.alt_loc == 'A' && targets[0].atom.atom_name == "SG" &&
                     targets[1].atom.atom_name == "SG" && targets[0].atom.residue.number == 12 &&
                     targets[1].atom.residue.number == 63);
    }
    EXPECT_TRUE(found_a_a);
    ResolveOptions strict;
    strict.strict = true;
    EXPECT_NO_THROW(resolve(r.set, mol, strict));
}

TEST(Header, ConnectionOnALowerCaseAltLocIsKeptAsRead) {
    // Alternate locations are not case-folded: the molecule keeps 'a' as read, so a header
    // connection on 'a' must keep it too or it would be taken for an absent location.
    structure::Structure s = header_of("mmcif/1l63.cif.gz");
    ASSERT_EQ(s.connections.size(), 1U);
    structure::Connection& link = s.connections[0];
    for (structure::ConnPartner* partner : {&link.p1, &link.p2}) {
        partner->alt_loc = 'a';
        bool changed = false;
        for (structure::Chain& chain : s.models[0].chains) {
            for (structure::Residue& residue : chain.residues) {
                if (chain.auth_id != partner->res.chain ||
                    residue.seq_num != partner->res.seq_num) {
                    continue;
                }
                for (structure::Atom& atom : residue.atoms) {
                    if (atom.name == partner->atom) {
                        atom.alt_loc = 'a';
                        changed = true;
                    }
                }
            }
        }
        ASSERT_TRUE(changed) << partner->res.chain << partner->res.seq_num << partner->atom;
    }
    OEChem::OEMol mol;
    structure::to_oemol(s, 0, mol, OEChem::OEIFlavor::MMCIF::ALTLOC);

    const Annotated r = annotate(mol);
    const std::vector<Annotation> connections = r.set.OfKind(KIND_CONNECTION);
    ASSERT_EQ(connections.size(), 1U);
    for (const Target& t : connections[0].GetTargets()) {
        EXPECT_EQ(t.atom.alt_loc, 'a');
    }
    // Only the connection is checked: 1L63's reference-range annotations have no sequence map.
    for (const UnresolvedTarget& target : resolve(r.set, mol).Unresolved()) {
        EXPECT_NE(target.annotation_id, connections[0].GetId()) << target.reason;
    }
}

namespace {

/// 1CRN with residues 11 and 12 renumbered ``10A`` and ``10a``, two codes that make equal keys.
std::string crambin_with_codes_differing_in_case() {
    std::ifstream file(std::string(VALLIS_ANNOTATION_TEST_DATA_DIR) + "/1crn.pdb");
    std::string pdb;
    int changed = 0;
    for (std::string line; std::getline(file, line);) {
        const std::string number = line.starts_with("ATOM") ? line.substr(22, 5) : "";
        if (number == "  11 " || number == "  12 ") {
            line.replace(22, 5, number == "  11 " ? "  10A" : "  10a");
            ++changed;
        }
        pdb += line + "\n";
    }
    EXPECT_GT(changed, 2);
    return pdb;
}

/// Give residue ``number + 1`` of a chain of the first model the number of residue ``number``,
/// and the two residues the insertion codes ``A`` and ``a``.
void share_residue_key(structure::Structure& s, const std::string& chain_id, int number) {
    int changed = 0;
    for (structure::Chain& chain : s.models.at(0).chains) {
        for (structure::Residue& residue : chain.residues) {
            if (chain.auth_id != chain_id || !residue.label_seq_id) {
                continue;
            }
            if (residue.seq_num == number) {
                residue.icode = 'A';
                ++changed;
            } else if (residue.seq_num == number + 1) {
                residue.seq_num = number;
                residue.icode = 'a';
                ++changed;
            }
        }
    }
    ASSERT_EQ(changed, 2);
}

/// The kind and type of each annotation, in order.
std::vector<std::string> kinds_and_types(const AnnotationSet& set) {
    std::vector<std::string> names;
    for (const Annotation& a : set.Annotations()) {
        names.push_back(a.GetKind() + "/" + a.GetType());
    }
    return names;
}

} // namespace

TEST(Header, AStrandWhoseInsertionCodesDifferOnlyInCaseGetsNoMap) {
    const Annotated plain = annotate("1crn.pdb");
    ASSERT_TRUE(plain.set.HasSequenceMap("entity:1", "A"));
    ASSERT_EQ(plain.ids.size(), 8U);

    const Annotated r = annotate_pdb_text(crambin_with_codes_differing_in_case());
    EXPECT_TRUE(r.set.HasReference("entity:1"));
    EXPECT_TRUE(r.set.GetSequenceMaps("entity:1").empty());
    EXPECT_EQ(r.ids.size(), 8U);
    EXPECT_EQ(kinds_and_types(r.set), kinds_and_types(plain.set));
}

TEST(Header, AStrandWithoutAMapForASharedKeyStillGetsItsMissingResidues) {
    const std::vector<std::string> header = seqres_and_missing_lines(
        {"ALA", "GLY", "SER", "THR", "VAL"}, {missing_record(0, 11, "THR")});
    const Annotated r = annotate_pdb_text(
        chain_a_pdb(header, {{"ALA", 9}, {"GLY", 10, 'A'}, {"SER", 10, 'a'}, {"VAL", 12}}));
    EXPECT_TRUE(r.set.HasReference("entity:1"));
    EXPECT_TRUE(r.set.GetSequenceMaps("entity:1").empty());
    const std::vector<Annotation> missing = r.set.OfKind(KIND_MISSING, MISSING_RESIDUES);
    ASSERT_EQ(missing.size(), 1U);
    const MissingAnnotation gap = MissingAnnotation::FromAnnotation(missing[0]);
    EXPECT_EQ(gap.GetLength(), 1);
    EXPECT_EQ(gap.GetSegmentPosition(), SEGMENT_INTERNAL);
    // Placed by author numbers, since there is no map to give an entity position.
    EXPECT_EQ(reference_range(gap).reference_id, "");
    ASSERT_EQ(gap.Anchors().size(), 2U);
    EXPECT_EQ(gap.Anchors()[0].atom.residue.name, "SER");
    EXPECT_EQ(gap.Anchors()[1].atom.residue.name, "VAL");
}

TEST(Header, AMmcifStrandWithASharedKeyGetsNoMapAndTheOthersKeepTheirs) {
    // Residues placed by label_seq_id: a polypeptide strand and a nucleic-acid one.
    structure::Structure protein = header_of("mmcif/1l63.cif.gz");
    share_residue_key(protein, "A", 100);
    OEChem::OEMol protein_mol;
    structure::to_oemol(protein, 0, protein_mol);
    const Annotated plain = annotate("mmcif/1l63.cif.gz");
    ASSERT_TRUE(plain.set.HasSequenceMap("entity:1", "A"));
    const Annotated r = annotate(protein_mol);
    EXPECT_TRUE(r.set.GetSequenceMaps("entity:1").empty());
    EXPECT_EQ(kinds_and_types(r.set), kinds_and_types(plain.set));

    structure::Structure dna = header_of("mmcif/1bna.cif.gz");
    share_residue_key(dna, "A", 5);
    OEChem::OEMol dna_mol;
    structure::to_oemol(dna, 0, dna_mol);
    const Annotated nucleic = annotate(dna_mol);
    EXPECT_TRUE(nucleic.set.HasReference("entity:1"));
    EXPECT_FALSE(nucleic.set.HasSequenceMap("entity:1", "A"));
    EXPECT_TRUE(nucleic.set.HasSequenceMap("entity:1", "B"));
}

TEST(Header, AlignToReferenceRefusesAChainWithASharedKey) {
    OEChem::OEGraphMol mol;
    read_pdb_text(mol, crambin_with_codes_differing_in_case());
    Annotated r = annotate(mol);
    ASSERT_TRUE(r.set.HasReference("entity:1"));
    EXPECT_THROW(align_to_reference(r.set, "entity:1", mol, "A"), std::invalid_argument);
    EXPECT_TRUE(r.set.GetSequenceMaps("entity:1").empty());
}
