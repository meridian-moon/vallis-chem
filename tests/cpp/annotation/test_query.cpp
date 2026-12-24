#include "annotation_test_helpers.h"
#include "interval_index.h"
#include "vallis/chem/annotation.h"

#include <gtest/gtest.h>

#include <oechem.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <random>
#include <set>
#include <string>
#include <thread>
#include <utility>
#include <vector>

using namespace vallis::chem::annotation;
using vallis::chem::annotation::test::read_test_molecule;

namespace {

ResidueKey rkey(const std::string& chain, int number, char code = ' ',
                const std::string& name = "") {
    return ResidueKey{chain, number, code, name, ""};
}

std::vector<std::string> ids_of(const std::vector<Annotation>& found) {
    std::vector<std::string> ids;
    ids.reserve(found.size());
    for (const Annotation& a : found) {
        ids.push_back(a.GetId());
    }
    return ids;
}

} // namespace

TEST(Query, KindAndTypeTogether) {
    AnnotationSet s;
    s.Add(RegionAnnotation::Domain("UniProtKB:P1", 1, 50, "d"));
    s.Add(RegionAnnotation::OfResidues("helix", "A", 10, ' ', 20, ' '));
    s.Add(SiteAnnotation::Catalytic(rkey("A", 145), AtomKey{rkey("A", 145), "SG", ' '}));
    EXPECT_EQ(s.OfKind(KIND_REGION).size(), 2u);
    EXPECT_EQ(s.OfKind(KIND_REGION, REGION_HELIX).size(), 1u);
    EXPECT_EQ(s.OfKind(KIND_REGION, REGION_DOMAIN).size(), 1u);
    EXPECT_EQ(s.OfKind(KIND_SITE).size(), 1u);
    EXPECT_EQ(s.OfKind(KIND_SITE, REGION_HELIX).size(), 0u);
    EXPECT_EQ(s.OfKind("nothing").size(), 0u);
}

TEST(Query, TagsAndSource) {
    AnnotationSet s;
    Annotation a("note");
    a.AddTag("x");
    a.AddTag("y");
    Provenance p;
    p.source = "UniProtKB";
    a.SetProvenance(p);
    s.Add(a);
    Annotation b("note");
    b.AddTag("y");
    s.Add(b);
    EXPECT_EQ(s.WithTag("y").size(), 2u);
    EXPECT_EQ(s.WithTag("x").size(), 1u);
    Query q;
    q.tags_all = {"x", "y"};
    EXPECT_EQ(s.Find(q).size(), 1u);
    q = Query();
    q.tags_any = {"x", "zzz"};
    EXPECT_EQ(s.Find(q).size(), 1u);
    q = Query();
    q.source = "UniProtKB";
    EXPECT_EQ(s.Find(q).size(), 1u);
    q.source = "other";
    EXPECT_EQ(s.Find(q).size(), 0u);
}

TEST(Query, ResidueFindsAtomLevelAnnotations) {
    AnnotationSet s;
    s.Add(SiteAnnotation::Catalytic(rkey("A", 145), AtomKey{rkey("A", 145), "SG", ' '}));
    EXPECT_EQ(s.ForResidue(rkey("A", 145)).size(), 1u);
    EXPECT_EQ(s.ForAtom(AtomKey{rkey("A", 145), "SG", ' '}).size(), 1u);
    EXPECT_EQ(s.ForAtom(AtomKey{rkey("A", 145), "CB", ' '}).size(), 0u);
    EXPECT_EQ(s.ForResidue(rkey("A", 146)).size(), 0u);
}

TEST(Query, ResidueRangeContainsInsertionCodes) {
    AnnotationSet s;
    s.Add(RegionAnnotation::OfResidues("helix", "A", 52, ' ', 53, ' '));
    EXPECT_EQ(s.ForResidue(rkey("A", 52, 'A')).size(), 1u);
    EXPECT_EQ(s.ForResidue(rkey("A", 52, 'B')).size(), 1u);
    EXPECT_EQ(s.ForResidue(rkey("A", 52)).size(), 1u);
    EXPECT_EQ(s.ForResidue(rkey("A", 53)).size(), 1u);
    EXPECT_EQ(s.ForResidue(rkey("A", 51, 'A')).size(), 0u);
    EXPECT_EQ(s.ForResidue(rkey("A", 53, 'A')).size(), 0u);
    EXPECT_EQ(s.ForResidue(rkey("B", 52)).size(), 0u);
}

TEST(Query, ResidueRangeWorksForNegativeNumbersAndMultiCharacterChains) {
    AnnotationSet s;
    s.Add(RegionAnnotation::OfResidues("helix", "AA", -5, ' ', -3, 'B'));
    EXPECT_EQ(s.ForResidue(rkey("AA", -4)).size(), 1u);
    EXPECT_EQ(s.ForResidue(rkey("AA", -3, 'A')).size(), 1u);
    EXPECT_EQ(s.ForResidue(rkey("AA", -3, 'C')).size(), 0u);
    EXPECT_EQ(s.ForResidue(rkey("AA", -6, 'Z')).size(), 0u);
    EXPECT_EQ(s.ForResidue(rkey("AB", -4)).size(), 0u);
    EXPECT_EQ(s.ForResidue(rkey("A", -4)).size(), 0u);
}

TEST(Query, ReferenceOverlapFindsADeletionByPosition) {
    AnnotationSet s;
    s.Add(VariantAnnotation::Deletion("UniProtKB:P1", 100, 104, "ABCDE", ORIGIN_CONFLICT));
    Query q;
    q.reference_id = "UniProtKB:P1";
    q.reference_begin = 103;
    q.reference_end = 110;
    EXPECT_EQ(s.Find(q).size(), 1u);
    q.reference_begin = 105;
    EXPECT_EQ(s.Find(q).size(), 0u);
    q.reference_begin = 90;
    q.reference_end = 100;
    EXPECT_EQ(s.Find(q).size(), 1u);
    q.reference_id = "UniProtKB:P2";
    EXPECT_EQ(s.Find(q).size(), 0u);
}

TEST(Query, InsertionPointOverlapsItsFlankingPositions) {
    AnnotationSet s;
    s.Add(VariantAnnotation::Insertion("UniProtKB:P1", 230, "GG", ORIGIN_NATURAL));
    Query q;
    q.reference_id = "UniProtKB:P1";
    q.reference_begin = q.reference_end = 230;
    EXPECT_EQ(s.Find(q).size(), 1u);
    q.reference_begin = q.reference_end = 231;
    EXPECT_EQ(s.Find(q).size(), 1u);
    q.reference_begin = q.reference_end = 229;
    EXPECT_EQ(s.Find(q).size(), 0u);
    q.reference_begin = q.reference_end = 232;
    EXPECT_EQ(s.Find(q).size(), 0u);
}

TEST(Query, ChainFilterMatchesAnyTargetOnTheChain) {
    AnnotationSet s;
    s.Add(SiteAnnotation::Catalytic(rkey("A", 145), AtomKey{rkey("A", 145), "SG", ' '}));
    s.Add(RegionAnnotation::OfResidues("helix", "B", 10, ' ', 20, ' '));
    Query q;
    q.chain = "B";
    const auto found = s.Find(q);
    ASSERT_EQ(found.size(), 1u);
    EXPECT_EQ(found[0].GetKind(), KIND_REGION);
    q.chain = "A";
    EXPECT_EQ(s.Find(q).size(), 1u);
    q.chain = "C";
    EXPECT_EQ(s.Find(q).size(), 0u);
}

TEST(Query, NameFilterAppliesOnlyWhenGiven) {
    AnnotationSet s;
    Annotation a("note");
    a.AddTarget(Target::Residue(rkey("A", 7, ' ', "ALA")));
    s.Add(a);
    EXPECT_EQ(s.ForResidue(rkey("A", 7, ' ', "GLY")).size(), 0u);
    EXPECT_EQ(s.ForResidue(rkey("A", 7, ' ', "ALA")).size(), 1u);
    EXPECT_EQ(s.ForResidue(rkey("A", 7)).size(), 1u);
}

TEST(Query, LabelContainsIsCaseSensitive) {
    AnnotationSet s;
    Annotation a("note");
    a.SetLabel("Protein kinase");
    s.Add(a);
    Query q;
    q.label_contains = "kinase";
    EXPECT_EQ(s.Find(q).size(), 1u);
    q.label_contains = "Kinase";
    EXPECT_EQ(s.Find(q).size(), 0u);
}

TEST(Query, ForAtomFromAnOEAtom) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    const OEChem::OEAtomBase* atom = mol.GetAtom(OEChem::OEHasAtomIdx(0));
    AnnotationSet s;
    Annotation a("note");
    a.AddTarget(Target::Atom(atom_key_of(*atom)));
    s.Add(a);
    EXPECT_EQ(s.ForAtom(*atom).size(), 1u);
    EXPECT_EQ(s.ForResidue(*atom).size(), 1u);
    EXPECT_EQ(s.ForAtom(*mol.GetAtom(OEChem::OEHasAtomIdx(1))).size(), 0u);
    // The same atom under another component tag is a different key.
    EXPECT_EQ(s.ForAtom(*atom, "other").size(), 0u);
}

TEST(Query, IndexesFollowRemoveAndReplace) {
    AnnotationSet s;
    const std::string a = s.Add(RegionAnnotation::OfResidues("helix", "A", 1, ' ', 10, ' '));
    const std::string b = s.Add(RegionAnnotation::OfResidues("helix", "A", 5, ' ', 6, ' '));
    const std::string c = s.Add(RegionAnnotation::OfResidues("strand", "A", 5, ' ', 6, ' '));
    s.Remove(a);
    EXPECT_EQ(ids_of(s.ForResidue(rkey("A", 5))), (std::vector<std::string>{b, c}));
    EXPECT_EQ(s.ForResidue(rkey("A", 2)).size(), 0u);
    Annotation moved = RegionAnnotation::OfResidues("helix", "B", 5, ' ', 6, ' ');
    moved.SetId(b);
    s.Replace(moved);
    EXPECT_EQ(ids_of(s.ForResidue(rkey("A", 5))), (std::vector<std::string>{c}));
    EXPECT_EQ(ids_of(s.ForResidue(rkey("B", 5))), (std::vector<std::string>{b}));
    EXPECT_EQ(s.OfKind(KIND_REGION, REGION_HELIX).size(), 1u);
    // A restored set keeps its indexes through a copy.
    AnnotationSet copy = s;
    s.Remove(b);
    EXPECT_EQ(copy.ForResidue(rkey("B", 5)).size(), 1u);
    EXPECT_EQ(s.ForResidue(rkey("B", 5)).size(), 0u);
}

TEST(Query, RestoredAnnotationsAreIndexed) {
    AnnotationSet s;
    Annotation a = RegionAnnotation::OfResidues("helix", "A", 1, ' ', 10, ' ');
    a.SetId("a5");
    detail::AnnotationSetAccess::AddRestoring(s, a);
    EXPECT_EQ(s.ForResidue(rkey("A", 3)).size(), 1u);
    EXPECT_EQ(s.OfKind(KIND_REGION).size(), 1u);
}

namespace {

constexpr int GENERATED = 3000;
const std::array<const char*, 3> KINDS = {"alpha", "beta", "gamma"};
const std::array<const char*, 4> TYPES = {"t1", "t2", "t3", "t4"};
const std::array<const char*, 5> TAGS = {"red", "green", "blue", "gold", "teal"};
const std::array<const char*, 4> SOURCES = {"", "UniProtKB", "PDB", "manual"};
const std::array<const char*, 5> CHAINS = {"A", "B", "AA", "AB", ""};
const std::array<const char*, 3> REFS = {"R1", "R2", "R3"};
const std::array<char, 6> INSERTION_CODES = {' ', ' ', ' ', 'A', 'B', 'C'};

std::size_t index_of(int value) { return static_cast<std::size_t>(value); }

template <class Rng>
int pick(Rng& rng, int count) {
    return static_cast<int>(rng() % static_cast<unsigned>(count));
}

template <class Rng>
ResidueKey random_residue(Rng& rng) {
    return rkey(CHAINS[index_of(pick(rng, 5))], pick(rng, 70) - 10,
                INSERTION_CODES[index_of(pick(rng, 6))]);
}

template <class Rng>
Annotation random_annotation(Rng& rng) {
    Annotation a(KINDS[index_of(pick(rng, 3))]);
    a.SetType(TYPES[index_of(pick(rng, 4))]);
    a.SetLabel(std::string("label ") + std::to_string(pick(rng, 30)));
    for (int t = pick(rng, 4); t > 0; --t) {
        a.AddTag(TAGS[index_of(pick(rng, 5))]);
    }
    Provenance p;
    p.source = SOURCES[index_of(pick(rng, 4))];
    a.SetProvenance(p);
    for (int t = 1 + pick(rng, 3); t > 0; --t) {
        switch (pick(rng, 6)) {
            case 0:
                a.AddTarget(Target::Residue(random_residue(rng)));
                break;
            case 1: {
                ResidueKey r = random_residue(rng);
                a.AddTarget(Target::Atom(AtomKey{r, pick(rng, 2) ? "CA" : "CB", ' '}));
                break;
            }
            case 2: {
                const int begin = pick(rng, 60) - 10;
                const int length = pick(rng, 4) == 0 ? pick(rng, 50) : pick(rng, 5);
                const char begin_code = INSERTION_CODES[index_of(pick(rng, 6))];
                const char end_code =
                    length == 0 ? begin_code : INSERTION_CODES[index_of(pick(rng, 6))];
                const std::string chain = CHAINS[index_of(pick(rng, 5))];
                Target range = Target::ResidueRange(
                    chain, begin, begin_code, begin + length,
                    length == 0 && end_code < begin_code ? begin_code : end_code);
                bool valid = true;
                try {
                    range.Check();
                } catch (const std::invalid_argument&) {
                    // The random range is malformed (for example an empty range with the
                    // end code before the begin code); skip it, as the generator allows.
                    valid = false;
                }
                if (valid) {
                    a.AddTarget(range);
                }
                break;
            }
            case 3: {
                const int begin = 1 + pick(rng, 100);
                const int length = pick(rng, 5) == 0 ? pick(rng, 60) : pick(rng, 6);
                a.AddTarget(Target::ReferenceRange(REFS[index_of(pick(rng, 3))], begin,
                                                   begin + length - 1));
                break;
            }
            case 4: {
                std::vector<ResidueKey> members;
                for (int m = 1 + pick(rng, 3); m > 0; --m) {
                    members.push_back(random_residue(rng));
                }
                a.AddTarget(Target::FragmentOfResidues(members));
                break;
            }
            default: {
                std::vector<AtomKey> members;
                for (int m = 1 + pick(rng, 3); m > 0; --m) {
                    members.push_back(AtomKey{random_residue(rng), "N", ' '});
                }
                a.AddTarget(Target::FragmentOfAtoms(members));
                break;
            }
        }
    }
    return a;
}

// The rules of Find written out directly from the Query documentation, with no
// shared code with the indexes, so a wrong index cannot hide behind the same bug.
bool residue_in_range(const Target& t, const ResidueKey& k) {
    if (t.component != k.component || t.chain != k.chain) {
        return false;
    }
    const auto at =
        std::make_pair(k.number, k.insertion_code == ' ' ? 0 : 1 + (k.insertion_code - 'A'));
    const auto lo = std::make_pair(
        t.begin_number, t.begin_insertion_code == ' ' ? 0 : 1 + (t.begin_insertion_code - 'A'));
    const auto hi = std::make_pair(
        t.end_number, t.end_insertion_code == ' ' ? 0 : 1 + (t.end_insertion_code - 'A'));
    return lo <= at && at <= hi;
}

bool same_residue(const ResidueKey& a, const ResidueKey& b) {
    return a.chain == b.chain && a.number == b.number && a.insertion_code == b.insertion_code &&
           a.component == b.component;
}

bool name_ok(const ResidueKey& want, const ResidueKey& have) {
    return want.name.empty() || have.name.empty() || want.name == have.name;
}

bool residue_matches(const Annotation& a, const ResidueKey& k) {
    for (const Target& t : a.GetTargets()) {
        switch (t.form) {
            case TargetForm::RESIDUE:
                if (same_residue(t.residue, k) && name_ok(k, t.residue)) {
                    return true;
                }
                break;
            case TargetForm::ATOM:
                if (same_residue(t.atom.residue, k) && name_ok(k, t.atom.residue)) {
                    return true;
                }
                break;
            case TargetForm::FRAGMENT:
                for (const ResidueKey& r : t.residues) {
                    if (same_residue(r, k) && name_ok(k, r)) {
                        return true;
                    }
                }
                for (const AtomKey& atom : t.atoms) {
                    if (same_residue(atom.residue, k) && name_ok(k, atom.residue)) {
                        return true;
                    }
                }
                break;
            case TargetForm::RESIDUE_RANGE:
                if (residue_in_range(t, k)) {
                    return true;
                }
                break;
            default:
                break;
        }
    }
    return false;
}

bool atom_matches(const Annotation& a, const AtomKey& k) {
    for (const Target& t : a.GetTargets()) {
        if (t.form == TargetForm::ATOM && t.atom == k) {
            return true;
        }
        if (t.form == TargetForm::FRAGMENT &&
            std::find(t.atoms.begin(), t.atoms.end(), k) != t.atoms.end()) {
            return true;
        }
    }
    return false;
}

bool chain_matches(const Annotation& a, const std::string& chain) {
    for (const Target& t : a.GetTargets()) {
        switch (t.form) {
            case TargetForm::ATOM:
                if (t.atom.residue.chain == chain) {
                    return true;
                }
                break;
            case TargetForm::RESIDUE:
                if (t.residue.chain == chain) {
                    return true;
                }
                break;
            case TargetForm::RESIDUE_RANGE:
            case TargetForm::REFERENCE_RANGE:
                if (t.chain == chain) {
                    return true;
                }
                break;
            case TargetForm::FRAGMENT:
                for (const ResidueKey& r : t.residues) {
                    if (r.chain == chain) {
                        return true;
                    }
                }
                for (const AtomKey& atom : t.atoms) {
                    if (atom.residue.chain == chain) {
                        return true;
                    }
                }
                break;
            default:
                break;
        }
    }
    return false;
}

bool reference_matches(const Annotation& a, const Query& q) {
    for (const Target& t : a.GetTargets()) {
        if (t.form != TargetForm::REFERENCE_RANGE || t.reference_id != q.reference_id) {
            continue;
        }
        // An empty range stands for the two positions it sits between.
        const int lo = t.begin > t.end ? t.end : t.begin;
        const int hi = t.begin > t.end ? t.begin : t.end;
        if (lo <= q.reference_end && hi >= q.reference_begin) {
            return true;
        }
    }
    return false;
}

bool brute_force_matches(const Annotation& a, const Query& q) {
    if (!q.kind.empty() && a.GetKind() != q.kind) {
        return false;
    }
    if (!q.type.empty() && a.GetType() != q.type) {
        return false;
    }
    for (const std::string& tag : q.tags_all) {
        if (!a.HasTag(tag)) {
            return false;
        }
    }
    if (!q.tags_any.empty() &&
        std::none_of(q.tags_any.begin(), q.tags_any.end(),
                     [&a](const std::string& tag) { return a.HasTag(tag); })) {
        return false;
    }
    if (!q.source.empty() && a.GetProvenance().source != q.source) {
        return false;
    }
    if (q.use_residue && !residue_matches(a, q.residue)) {
        return false;
    }
    if (q.use_atom && !atom_matches(a, q.atom)) {
        return false;
    }
    if (!q.chain.empty() && !chain_matches(a, q.chain)) {
        return false;
    }
    if (!q.reference_id.empty() && !reference_matches(a, q)) {
        return false;
    }
    if (!q.label_contains.empty() && a.GetLabel().find(q.label_contains) == std::string::npos) {
        return false;
    }
    return true;
}

template <class Rng>
Query random_query(Rng& rng) {
    Query q;
    // Each criterion is switched on at random so single and combined filters all occur.
    if (pick(rng, 3) == 0) {
        q.kind = KINDS[index_of(pick(rng, 3))];
    }
    if (pick(rng, 4) == 0) {
        q.type = TYPES[index_of(pick(rng, 4))];
    }
    if (pick(rng, 5) == 0) {
        q.tags_all.push_back(TAGS[index_of(pick(rng, 5))]);
        if (pick(rng, 2)) {
            q.tags_all.push_back(TAGS[index_of(pick(rng, 5))]);
        }
    }
    if (pick(rng, 6) == 0) {
        q.tags_any = {TAGS[index_of(pick(rng, 5))], TAGS[index_of(pick(rng, 5))]};
    }
    if (pick(rng, 8) == 0) {
        q.source = SOURCES[index_of(1 + pick(rng, 3))];
    }
    if (pick(rng, 3) == 0) {
        q.use_residue = true;
        q.residue = random_residue(rng);
    }
    if (pick(rng, 8) == 0) {
        q.use_atom = true;
        q.atom = AtomKey{random_residue(rng), pick(rng, 2) ? "CA" : "N", ' '};
    }
    if (pick(rng, 8) == 0) {
        q.chain = CHAINS[index_of(pick(rng, 5))];
    }
    if (pick(rng, 3) == 0) {
        q.reference_id = REFS[index_of(pick(rng, 3))];
        q.reference_begin = 1 + pick(rng, 100);
        q.reference_end = q.reference_begin + pick(rng, 20);
    }
    if (pick(rng, 10) == 0) {
        q.label_contains = "label " + std::to_string(pick(rng, 3));
    }
    return q;
}

AnnotationSet build_edited_set(std::mt19937& rng, std::vector<Annotation>& mirror) {
    AnnotationSet s;
    for (int i = 0; i < GENERATED; ++i) {
        mirror.push_back(random_annotation(rng));
        mirror.back().SetId(s.Add(mirror.back()));
    }
    // Remove every 7th annotation (by original index), then replace every 11th of the rest.
    std::vector<Annotation> kept;
    kept.reserve(mirror.size());
    for (int i = 0; i < GENERATED; ++i) {
        if (i % 7 == 6) {
            s.Remove(mirror[static_cast<std::size_t>(i)].GetId());
        } else {
            kept.push_back(mirror[static_cast<std::size_t>(i)]);
        }
    }
    for (std::size_t i = 0; i < kept.size(); ++i) {
        if (i % 11 == 10) {
            Annotation replacement = random_annotation(rng);
            replacement.SetId(kept[i].GetId());
            s.Replace(replacement);
            kept[i] = replacement;
        }
    }
    mirror = std::move(kept);
    return s;
}

} // namespace

TEST(Query, IndexesMatchABruteForceScanAfterEdits) {
    // A fixed seed keeps the run reproducible.
    // NOLINTNEXTLINE(bugprone-random-generator-seed)
    std::mt19937 rng(20261217);
    std::vector<Annotation> mirror;
    AnnotationSet s = build_edited_set(rng, mirror);
    ASSERT_EQ(s.Size(), mirror.size());
    std::size_t non_empty = 0;
    for (int n = 0; n < 500; ++n) {
        const Query q = random_query(rng);
        std::vector<std::string> expected;
        expected.reserve(mirror.size());
        for (const Annotation& a : mirror) {
            if (brute_force_matches(a, q)) {
                expected.push_back(a.GetId());
            }
        }
        non_empty += expected.empty() ? 0 : 1;
        ASSERT_EQ(ids_of(s.Find(q)), expected) << "query " << n;
    }
    // The random queries must find things often enough to be a real comparison.
    EXPECT_GT(non_empty, 100u);
    // Adding after the edits still lands in the right place.
    Annotation late = RegionAnnotation::OfResidues("helix", "A", 1, ' ', 5, ' ');
    const std::string late_id = s.Add(late);
    const auto found = s.ForResidue(rkey("A", 3));
    ASSERT_FALSE(found.empty());
    EXPECT_EQ(found.back().GetId(), late_id);
}

TEST(Query, ConcurrentConstQueriesAgree) {
    // A fixed seed keeps the run reproducible.
    // NOLINTNEXTLINE(bugprone-random-generator-seed)
    std::mt19937 rng(20261217);
    std::vector<Annotation> mirror;
    const AnnotationSet s = build_edited_set(rng, mirror);
    std::vector<Query> queries;
    queries.reserve(500);
    for (int n = 0; n < 500; ++n) {
        queries.push_back(random_query(rng));
    }
    std::vector<std::vector<std::string>> expected;
    expected.reserve(queries.size());
    for (const Query& q : queries) {
        expected.push_back(ids_of(s.Find(q)));
    }
    std::vector<int> mismatches(8, 0);
    std::vector<std::thread> threads;
    threads.reserve(8);
    for (int t = 0; t < 8; ++t) {
        threads.emplace_back([&, t]() {
            for (std::size_t i = 0; i < queries.size(); ++i) {
                if (ids_of(s.Find(queries[i])) != expected[i]) {
                    ++mismatches[static_cast<std::size_t>(t)];
                }
            }
        });
    }
    for (std::thread& thread : threads) {
        thread.join();
    }
    for (int count : mismatches) {
        EXPECT_EQ(count, 0);
    }
}

TEST(Query, FailedIndexingLeavesTheSetUsable) {
    // A rejected annotation must not leave index entries behind.
    AnnotationSet s;
    Annotation bad = RegionAnnotation::OfResidues("helix", "A", 1, ' ', 5, ' ');
    bad.SetId("dup");
    s.Add(bad);
    EXPECT_THROW(s.Add(bad), std::invalid_argument);
    EXPECT_EQ(s.ForResidue(rkey("A", 3)).size(), 1u);
    EXPECT_EQ(s.OfKind(KIND_REGION).size(), 1u);
}

TEST(Query, SeveralRangesOnOneChainAreAllIndexed) {
    AnnotationSet s;
    Annotation a("multi");
    a.AddTarget(Target::ResidueRange("A", 1, ' ', 5, ' '));
    a.AddTarget(Target::ResidueRange("A", 20, ' ', 25, ' '));
    a.AddTarget(Target::ResidueRange("A", 40, ' ', 45, ' '));
    const std::string id = s.Add(a);
    const std::string other = s.Add(RegionAnnotation::OfResidues("helix", "A", 22, ' ', 23, ' '));
    EXPECT_EQ(ids_of(s.ForResidue(rkey("A", 3))), (std::vector<std::string>{id}));
    EXPECT_EQ(ids_of(s.ForResidue(rkey("A", 22))), (std::vector<std::string>{id, other}));
    EXPECT_EQ(ids_of(s.ForResidue(rkey("A", 44))), (std::vector<std::string>{id}));
    EXPECT_EQ(s.ForResidue(rkey("A", 10)).size(), 0u);

    // Replace with a different set of ranges under the same chain key.
    Annotation b("multi");
    b.SetId(id);
    b.AddTarget(Target::ResidueRange("A", 10, ' ', 12, ' '));
    b.AddTarget(Target::ResidueRange("A", 30, ' ', 32, ' '));
    s.Replace(b);
    EXPECT_EQ(s.ForResidue(rkey("A", 3)).size(), 0u);
    EXPECT_EQ(ids_of(s.ForResidue(rkey("A", 11))), (std::vector<std::string>{id}));
    EXPECT_EQ(ids_of(s.ForResidue(rkey("A", 31))), (std::vector<std::string>{id}));
    EXPECT_EQ(ids_of(s.ForResidue(rkey("A", 22))), (std::vector<std::string>{other}));

    s.Remove(id);
    EXPECT_EQ(s.ForResidue(rkey("A", 11)).size(), 0u);
    EXPECT_EQ(s.ForResidue(rkey("A", 31)).size(), 0u);
    EXPECT_EQ(ids_of(s.ForResidue(rkey("A", 22))), (std::vector<std::string>{other}));
}

TEST(Query, SeveralReferenceRangesOnOneReferenceAreAllIndexed) {
    AnnotationSet s;
    Annotation a("multi");
    a.AddTarget(Target::ReferenceRange("UniProtKB:P1", 10, 20));
    a.AddTarget(Target::ReferenceRange("UniProtKB:P1", 100, 110));
    a.AddTarget(Target::ReferenceRange("UniProtKB:P1", 200, 210));
    const std::string id = s.Add(a);
    const auto count_at = [&s](int begin, int end) {
        Query q;
        q.reference_id = "UniProtKB:P1";
        q.reference_begin = begin;
        q.reference_end = end;
        return s.Find(q).size();
    };
    EXPECT_EQ(count_at(15, 15), 1u);
    EXPECT_EQ(count_at(105, 105), 1u);
    EXPECT_EQ(count_at(209, 300), 1u);
    EXPECT_EQ(count_at(50, 60), 0u);

    Annotation b("multi");
    b.SetId(id);
    b.AddTarget(Target::ReferenceRange("UniProtKB:P1", 300, 310));
    b.AddTarget(Target::ReferenceRange("UniProtKB:P1", 400, 410));
    s.Replace(b);
    EXPECT_EQ(count_at(15, 15), 0u);
    EXPECT_EQ(count_at(305, 305), 1u);
    EXPECT_EQ(count_at(405, 405), 1u);

    s.Remove(id);
    EXPECT_EQ(count_at(305, 305), 0u);
    EXPECT_EQ(count_at(405, 405), 0u);
}

TEST(Query, AtomKeyWithAltLocAlsoFindsBlankAltLocAnnotations) {
    AnnotationSet s;
    s.Add(SiteAnnotation::Catalytic(rkey("A", 12), AtomKey{rkey("A", 12), "SG", ' '}));
    const AtomKey with_alt_loc{rkey("A", 12), "SG", 'A'};
    Query q;
    q.use_atom = true;
    q.atom = with_alt_loc;
    EXPECT_EQ(ids_of(s.Find(q)), ids_of(s.ForAtom(with_alt_loc)));
    EXPECT_EQ(s.Find(q).size(), 1u);
    // The blank key does not reach an annotation on one explicit location.
    AnnotationSet t;
    t.Add(SiteAnnotation::Catalytic(rkey("A", 12), with_alt_loc));
    q.atom = AtomKey{rkey("A", 12), "SG", ' '};
    EXPECT_TRUE(t.Find(q).empty());
}

TEST(Query, NullAltLocAnnotationIsFoundByBlankAndExplicitAltLocKeys) {
    AnnotationSet s;
    const AtomKey null_alt_loc{rkey("A", 12), "SG", '\0'};
    s.Add(SiteAnnotation::Catalytic(rkey("A", 12), null_alt_loc));
    const AtomKey blank{rkey("A", 12), "SG", ' '};
    const AtomKey with_alt_loc{rkey("A", 12), "SG", 'A'};
    for (const AtomKey& key : {null_alt_loc, blank, with_alt_loc}) {
        Query q;
        q.use_atom = true;
        q.atom = key;
        EXPECT_EQ(s.Find(q).size(), 1u) << "Find alt_loc " << static_cast<int>(key.alt_loc);
        EXPECT_EQ(s.ForAtom(key).size(), 1u) << "ForAtom alt_loc " << static_cast<int>(key.alt_loc);
    }
}

namespace {

/// A range length between 1 and 5,000, spread evenly over its powers of two so every
/// length class of the interval index holds entries.
template <class Rng>
int mixed_length(Rng& rng) {
    const auto length_class = static_cast<unsigned>(pick(rng, 13));
    const auto low = static_cast<int>(1U << length_class);
    return std::min(5000, low + pick(rng, low));
}

template <class Rng>
Annotation mixed_length_annotation(Rng& rng) {
    Annotation a(KINDS[index_of(pick(rng, 3))]);
    a.SetLabel(std::string("label ") + std::to_string(pick(rng, 30)));
    for (int t = 1 + pick(rng, 2); t > 0; --t) {
        const int begin = 1 + pick(rng, 10000);
        const int end = begin + mixed_length(rng) - 1;
        if (pick(rng, 2) == 0) {
            a.AddTarget(Target::ResidueRange(CHAINS[index_of(pick(rng, 2))], begin, ' ', end, ' '));
        } else {
            a.AddTarget(Target::ReferenceRange(REFS[index_of(pick(rng, 2))], begin, end));
        }
    }
    return a;
}

template <class Rng>
Query mixed_length_query(Rng& rng) {
    Query q;
    if (pick(rng, 2) == 0) {
        q.use_residue = true;
        q.residue = rkey(CHAINS[index_of(pick(rng, 2))], 1 + pick(rng, 15000));
    } else {
        q.reference_id = REFS[index_of(pick(rng, 2))];
        q.reference_begin = 1 + pick(rng, 15000);
        q.reference_end = q.reference_begin + pick(rng, 50);
    }
    if (pick(rng, 5) == 0) {
        q.kind = KINDS[index_of(pick(rng, 3))];
    }
    return q;
}

} // namespace

TEST(Query, MixedLengthRangesMatchABruteForceScan) {
    for (const unsigned seed : {1U, 2U, 3U, 4U, 5U}) {
        std::mt19937 rng(seed);
        AnnotationSet s;
        std::vector<Annotation> mirror;
        for (int i = 0; i < 2000; ++i) {
            mirror.push_back(mixed_length_annotation(rng));
            mirror.back().SetId(s.Add(mirror.back()));
        }
        // Removing and replacing moves ranges between length classes and empties some.
        std::vector<Annotation> kept;
        for (std::size_t i = 0; i < mirror.size(); ++i) {
            if (i % 7 == 6) {
                s.Remove(mirror[i].GetId());
            } else {
                kept.push_back(mirror[i]);
            }
        }
        for (std::size_t i = 0; i < kept.size(); ++i) {
            if (i % 11 == 10) {
                Annotation replacement = mixed_length_annotation(rng);
                replacement.SetId(kept[i].GetId());
                s.Replace(replacement);
                kept[i] = replacement;
            }
        }
        std::size_t non_empty = 0;
        for (int n = 0; n < 300; ++n) {
            const Query q = mixed_length_query(rng);
            std::vector<std::string> expected;
            for (const Annotation& a : kept) {
                if (brute_force_matches(a, q)) {
                    expected.push_back(a.GetId());
                }
            }
            non_empty += expected.empty() ? 0 : 1;
            ASSERT_EQ(ids_of(s.Find(q)), expected) << "seed " << seed << " query " << n;
        }
        EXPECT_GT(non_empty, 100U) << "seed " << seed;
    }
}

TEST(Query, TagsAnyOnlyQueryUsesTheTagIndex) {
    AnnotationSet s;
    std::vector<Annotation> mirror;
    for (int i = 0; i < 10000; ++i) {
        Annotation a("note");
        if (i == 17 || i == 4242) {
            a.AddTag("rare");
        } else if (i == 9001) {
            a.AddTag("scarce");
        }
        a.AddTarget(Target::Residue(rkey("A", i)));
        mirror.push_back(a);
        mirror.back().SetId(s.Add(a));
    }
    Query q;
    q.tags_any = {"rare", "scarce", "absent"};
    std::vector<std::string> expected;
    for (const Annotation& a : mirror) {
        if (brute_force_matches(a, q)) {
            expected.push_back(a.GetId());
        }
    }
    ASSERT_EQ(expected.size(), 3U);
    EXPECT_EQ(ids_of(s.Find(q)), expected);
    EXPECT_LE(detail::AnnotationSetAccess::CandidatesVisited(s, q), 3U);
    // A tag no annotation carries leaves nothing to visit.
    q.tags_any = {"absent"};
    EXPECT_TRUE(s.Find(q).empty());
    EXPECT_EQ(detail::AnnotationSetAccess::CandidatesVisited(s, q), 0U);
}

TEST(IntervalIndex, OneLongRangeDoesNotWidenShortQueries) {
    IntervalIndex index;
    index.Reserve("A", {{1, 10000}});
    index.Insert("A", 1, 10000, 0);
    for (std::int64_t residue = 1; residue <= 10000; ++residue) {
        index.Reserve("A", {{residue, residue}});
        index.Insert("A", residue, residue, static_cast<std::size_t>(residue));
    }
    std::size_t visited = 0;
    EXPECT_EQ(index.Overlapping("A", 5000, 5000, &visited), (std::vector<std::size_t>{0, 5000}));
    EXPECT_LE(visited, 40U);
    // Once the long range is gone, only its own length class empties.
    index.Erase("A", 1, 10000, 0);
    index.Prune("A");
    EXPECT_EQ(index.Overlapping("A", 5000, 5001), (std::vector<std::size_t>{5000, 5001}));
}
