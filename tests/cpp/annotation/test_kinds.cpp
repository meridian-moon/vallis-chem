#include "vallis/chem/annotation.h"

#include <gtest/gtest.h>

#include <cmath>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace vallis::chem::annotation;

namespace {

ResidueKey residue(int number) {
    ResidueKey key;
    key.chain = "A";
    key.number = number;
    return key;
}

AtomKey atom(int number) {
    AtomKey key;
    key.residue = residue(number);
    key.atom_name = "CA";
    return key;
}

SegmentAnnotation valid_reference_segment() {
    SegmentAnnotation s = SegmentAnnotation::OfResidues("reference", "A", 1, ' ', 306, ' ');
    s.SetSourceReference("UniProtKB:P0DTD1");
    s.SetSourceRange(3264, 3569);
    return s;
}

struct BrokenCase {
    std::string name;
    std::function<std::shared_ptr<Annotation>()> make;
};

std::vector<BrokenCase> broken_cases() {
    std::vector<BrokenCase> cases;
    cases.push_back({"RegionSubjectOnlyAnchor", [] {
                         RegionAnnotation r;
                         r.SetRegionType("domain");
                         r.AddTarget(Target::ReferenceRange("UniProtKB:P1", 1, 5, ROLE_ANCHOR));
                         return std::make_shared<RegionAnnotation>(r);
                     }});
    cases.push_back({"RegionSubjectIsAtom", [] {
                         RegionAnnotation r;
                         r.AddTarget(Target::Atom(atom(1)));
                         return std::make_shared<RegionAnnotation>(r);
                     }});
    cases.push_back({"RegionSubjectIsFragmentOfResiduesAndAtoms", [] {
                         RegionAnnotation r;
                         Target fragment = Target::FragmentOfResidues({residue(1), residue(2)});
                         fragment.atoms = {atom(1)};
                         r.AddTarget(fragment);
                         return std::make_shared<RegionAnnotation>(r);
                     }});
    cases.push_back({"RegionSubjectIsFragmentOfAtoms", [] {
                         RegionAnnotation r;
                         r.AddTarget(Target::FragmentOfAtoms({atom(1), atom(2)}));
                         return std::make_shared<RegionAnnotation>(r);
                     }});
    cases.push_back({"SegmentNoSubject", [] {
                         SegmentAnnotation s;
                         s.SetSegmentType("linker");
                         return std::make_shared<SegmentAnnotation>(s);
                     }});
    cases.push_back({"SegmentTwoSubjects", [] {
                         SegmentAnnotation s = valid_reference_segment();
                         s.AddTarget(Target::ResidueRange("A", 10, ' ', 12, ' '));
                         return std::make_shared<SegmentAnnotation>(s);
                     }});
    cases.push_back({"SegmentSubjectIsResidue", [] {
                         SegmentAnnotation s;
                         s.SetSegmentType("linker");
                         s.AddTarget(Target::Residue(residue(3)));
                         return std::make_shared<SegmentAnnotation>(s);
                     }});
    cases.push_back({"SegmentReferenceRangeNotEntity", [] {
                         SegmentAnnotation s;
                         s.SetSegmentType("linker");
                         s.AddTarget(Target::ReferenceRange("UniProtKB:P1", 1, 5));
                         return std::make_shared<SegmentAnnotation>(s);
                     }});
    cases.push_back({"ReferenceTypeMissingReferenceId", [] {
                         SegmentAnnotation s = valid_reference_segment();
                         s.RemoveProperty("reference_id");
                         return std::make_shared<SegmentAnnotation>(s);
                     }});
    cases.push_back({"ReferenceTypeMissingSourceBegin", [] {
                         SegmentAnnotation s = valid_reference_segment();
                         s.RemoveProperty("source_begin");
                         return std::make_shared<SegmentAnnotation>(s);
                     }});
    cases.push_back({"ReferenceTypeMissingSourceEnd", [] {
                         SegmentAnnotation s = valid_reference_segment();
                         s.RemoveProperty("source_end");
                         return std::make_shared<SegmentAnnotation>(s);
                     }});
    cases.push_back({"FusionPartnerMissingReferenceId", [] {
                         SegmentAnnotation s = valid_reference_segment();
                         s.SetSegmentType("fusion_partner");
                         s.RemoveProperty("reference_id");
                         return std::make_shared<SegmentAnnotation>(s);
                     }});
    return cases;
}

} // namespace

class RegionSegmentValidation : public ::testing::TestWithParam<BrokenCase> {};

TEST_P(RegionSegmentValidation, RejectsEachBrokenRule) {
    const std::shared_ptr<Annotation> broken = GetParam().make();
    try {
        // Called through the base class to prove Validate is virtual.
        broken->Validate();
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_EQ(std::string(e.what()).rfind("annotation ", 0), 0U) << e.what();
    }
}

INSTANTIATE_TEST_SUITE_P(Rules, RegionSegmentValidation, ::testing::ValuesIn(broken_cases()),
                         [](const ::testing::TestParamInfo<BrokenCase>& info) {
                             return info.param.name;
                         });

TEST(RegionAnnotation, DomainConstructorIsValid) {
    RegionAnnotation r = RegionAnnotation::Domain("UniProtKB:P00533", 712, 979, "Protein kinase");
    EXPECT_NO_THROW(r.Validate());
    EXPECT_EQ(r.GetRegionType(), "domain");
    EXPECT_EQ(r.GetKind(), "region");
    EXPECT_EQ(r.GetLabel(), "Protein kinase");
}

TEST(RegionAnnotation, WithoutASubjectIsInvalid) {
    RegionAnnotation r;
    EXPECT_THROW(r.Validate(), std::invalid_argument);
}

TEST(RegionAnnotation, ResidueFragmentIsAValidSubject) {
    RegionAnnotation r;
    r.AddTarget(Target::FragmentOfResidues({residue(1), residue(5)}));
    EXPECT_NO_THROW(r.Validate());
}

TEST(RegionAnnotation, MessageNamesTheAnnotation) {
    RegionAnnotation r;
    r.SetId("r1");
    try {
        r.Validate();
        FAIL();
    } catch (const std::invalid_argument& e) {
        EXPECT_EQ(std::string(e.what()).rfind("annotation r1: ", 0), 0U);
    }
    RegionAnnotation anonymous;
    try {
        anonymous.Validate();
        FAIL();
    } catch (const std::invalid_argument& e) {
        EXPECT_EQ(std::string(e.what()).rfind("annotation (no id): ", 0), 0U);
    }
}

TEST(RegionAnnotation, PatternRoundTripsThroughTheProperty) {
    RegionAnnotation r;
    EXPECT_EQ(r.GetPattern(), "");
    r.SetPattern("G-x-G-x-x-G");
    EXPECT_EQ(r.GetProperty("pattern").AsString(), "G-x-G-x-x-G");
    EXPECT_EQ(r.GetPattern(), "G-x-G-x-x-G");
}

TEST(RegionAnnotation, FromAnnotationRefusesAnotherKind) {
    EXPECT_THROW(RegionAnnotation::FromAnnotation(Annotation("site")), std::invalid_argument);
}

TEST(RegionAnnotation, FromAnnotationValidates) {
    EXPECT_THROW(RegionAnnotation::FromAnnotation(Annotation("region")), std::invalid_argument);
    Annotation valid("region");
    valid.AddTarget(Target::ResidueRange("A", 1, ' ', 5, ' '));
    EXPECT_NO_THROW(RegionAnnotation::FromAnnotation(valid));
}

TEST(RegionAnnotation, FromAnnotationKeepsTheContent) {
    Annotation plain("region");
    plain.SetId("r2");
    plain.SetType("helix");
    plain.AddTarget(Target::ResidueRange("A", 1, ' ', 5, ' '));
    const RegionAnnotation r = RegionAnnotation::FromAnnotation(plain);
    EXPECT_EQ(r.GetId(), "r2");
    EXPECT_EQ(r.GetRegionType(), "helix");
}

TEST(SegmentAnnotation, ReferenceTypeNeedsSourceRange) {
    SegmentAnnotation s = SegmentAnnotation::OfResidues("reference", "A", 1, ' ', 306, ' ');
    EXPECT_THROW(s.Validate(), std::invalid_argument);
    s.SetSourceReference("UniProtKB:P0DTD1");
    s.SetSourceRange(3264, 3569);
    EXPECT_NO_THROW(s.Validate());
    EXPECT_EQ(s.GetSourceReference(), "UniProtKB:P0DTD1");
    EXPECT_EQ(s.GetSourceBegin(), 3264);
    EXPECT_EQ(s.GetSourceEnd(), 3569);
}

TEST(SegmentAnnotation, ExpressionTagNeedsNoSource) {
    EXPECT_NO_THROW(
        SegmentAnnotation::OfResidues("expression_tag", "A", -5, ' ', 0, ' ').Validate());
}

TEST(SegmentAnnotation, EntityReferenceRangeIsAValidSubject) {
    SegmentAnnotation s;
    s.SetSegmentType("linker");
    s.AddTarget(Target::ReferenceRange("entity:1", 1, 4));
    EXPECT_NO_THROW(s.Validate());
}

TEST(SegmentAnnotation, OrganismAndTaxonIdAreProperties) {
    SegmentAnnotation s;
    s.SetOrganism("Homo sapiens");
    s.SetTaxonId(9606);
    EXPECT_EQ(s.GetOrganism(), "Homo sapiens");
    EXPECT_EQ(s.GetTaxonId(), 9606);
    EXPECT_EQ(s.GetProperty("taxon_id").AsInt(), 9606);
}

TEST(SegmentAnnotation, FromAnnotationValidates) {
    EXPECT_THROW(SegmentAnnotation::FromAnnotation(Annotation("segment")), std::invalid_argument);
    const SegmentAnnotation valid = valid_reference_segment();
    EXPECT_NO_THROW(SegmentAnnotation::FromAnnotation(valid));
}

TEST(SegmentAnnotation, FromAnnotationRefusesAnotherKind) {
    EXPECT_THROW(SegmentAnnotation::FromAnnotation(Annotation("region")), std::invalid_argument);
}

namespace {

std::vector<BrokenCase> broken_site_connection_interaction_cases() {
    std::vector<BrokenCase> cases;
    cases.push_back({"SiteNoSubject", [] {
                         SiteAnnotation s;
                         s.SetSiteType("binding");
                         return std::make_shared<SiteAnnotation>(s);
                     }});
    cases.push_back({"SiteReactiveAtomOnly", [] {
                         SiteAnnotation s;
                         s.AddTarget(Target::Atom(atom(1), ROLE_REACTIVE_ATOM));
                         return std::make_shared<SiteAnnotation>(s);
                     }});
    cases.push_back({"SiteSubjectIsFragment", [] {
                         SiteAnnotation s;
                         s.AddTarget(Target::FragmentOfResidues({residue(1), residue(2)}));
                         return std::make_shared<SiteAnnotation>(s);
                     }});
    cases.push_back({"SiteSubjectIsPoint", [] {
                         SiteAnnotation s;
                         s.AddTarget(Target::Point(Point3{1.0, 2.0, 3.0}));
                         return std::make_shared<SiteAnnotation>(s);
                     }});
    cases.push_back({"ConnectionNoSubject", [] {
                         ConnectionAnnotation c;
                         c.SetConnectionType("disulfide");
                         return std::make_shared<ConnectionAnnotation>(c);
                     }});
    cases.push_back({"ConnectionOneSubject", [] {
                         ConnectionAnnotation c;
                         c.AddTarget(Target::Atom(atom(1)));
                         return std::make_shared<ConnectionAnnotation>(c);
                     }});
    cases.push_back({"ConnectionThreeSubjects", [] {
                         ConnectionAnnotation c =
                             ConnectionAnnotation::Between("disulfide", atom(1), atom(2));
                         c.AddTarget(Target::Atom(atom(3)));
                         return std::make_shared<ConnectionAnnotation>(c);
                     }});
    cases.push_back({"ConnectionSubjectIsResidue", [] {
                         ConnectionAnnotation c;
                         c.AddTarget(Target::Atom(atom(1)));
                         c.AddTarget(Target::Residue(residue(2)));
                         return std::make_shared<ConnectionAnnotation>(c);
                     }});
    cases.push_back({"ConnectionSubjectIsRangeOfSeveralPositions", [] {
                         ConnectionAnnotation c;
                         c.AddTarget(Target::Atom(atom(1)));
                         c.AddTarget(Target::ReferenceRange("UniProtKB:P1", 3, 5));
                         return std::make_shared<ConnectionAnnotation>(c);
                     }});
    cases.push_back({"InteractionNoSubject", [] {
                         InteractionAnnotation i;
                         i.SetType("hbond");
                         return std::make_shared<InteractionAnnotation>(i);
                     }});
    cases.push_back({"InteractionTwoSubjects", [] {
                         const Target t = Target::Interaction("hbond", {atom(1)}, {atom(2)});
                         InteractionAnnotation i = InteractionAnnotation::For(t);
                         i.AddTarget(t);
                         return std::make_shared<InteractionAnnotation>(i);
                     }});
    cases.push_back({"InteractionSubjectIsResidue", [] {
                         InteractionAnnotation i;
                         i.AddTarget(Target::Residue(residue(1)));
                         return std::make_shared<InteractionAnnotation>(i);
                     }});
    return cases;
}

} // namespace

class SiteConnectionInteractionValidation : public ::testing::TestWithParam<BrokenCase> {};

TEST_P(SiteConnectionInteractionValidation, RejectsEachBrokenRule) {
    try {
        // The named constructors validate, so a broken case may already throw while it is built.
        const std::shared_ptr<Annotation> broken = GetParam().make();
        broken->Validate();
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_EQ(std::string(e.what()).rfind("annotation ", 0), 0U) << e.what();
    }
}

INSTANTIATE_TEST_SUITE_P(Rules, SiteConnectionInteractionValidation,
                         ::testing::ValuesIn(broken_site_connection_interaction_cases()),
                         [](const ::testing::TestParamInfo<BrokenCase>& info) {
                             return info.param.name;
                         });

TEST(SiteAnnotation, CatalyticHasSubjectResidueAndReactiveAtom) {
    ResidueKey cys{"A", 145, ' ', "CYS", ""};
    SiteAnnotation s = SiteAnnotation::Catalytic(cys, AtomKey{cys, "SG", ' '});
    EXPECT_NO_THROW(s.Validate());
    EXPECT_EQ(s.GetKind(), "site");
    EXPECT_EQ(s.GetSiteType(), SITE_CATALYTIC);
    ASSERT_EQ(s.ReactiveAtoms().size(), 1u);
    EXPECT_EQ(s.ReactiveAtoms()[0].atom.atom_name, "SG");
    EXPECT_TRUE(s.Partners().empty());
    EXPECT_EQ(s.TargetsWithRole(ROLE_SUBJECT)[0].form, TargetForm::RESIDUE);
}

TEST(SiteAnnotation, CovalentHasReactiveAtomAndPartner) {
    ResidueKey cys{"A", 145, ' ', "CYS", ""};
    SiteAnnotation s =
        SiteAnnotation::Covalent(cys, AtomKey{cys, "SG", ' '}, AtomKey{residue(400), "C1", ' '});
    EXPECT_NO_THROW(s.Validate());
    EXPECT_EQ(s.GetSiteType(), SITE_COVALENT);
    EXPECT_EQ(s.ReactiveAtoms().size(), 1u);
    ASSERT_EQ(s.Partners().size(), 1u);
    EXPECT_EQ(s.Partners()[0].atom.atom_name, "C1");
}

TEST(SiteAnnotation, BindingHasOneSubjectPerResidueAndLigandName) {
    SiteAnnotation s = SiteAnnotation::Binding({residue(1), residue(2)}, "ATP");
    EXPECT_NO_THROW(s.Validate());
    EXPECT_EQ(s.GetSiteType(), SITE_BINDING);
    EXPECT_EQ(s.GetLigandName(), "ATP");
    EXPECT_EQ(s.TargetsWithRole(ROLE_SUBJECT).size(), 2u);
}

TEST(SiteAnnotation, ReferenceRangeAndAtomSubjectsAreValid) {
    SiteAnnotation a;
    a.AddTarget(Target::ReferenceRange("UniProtKB:P1", 10, 12));
    EXPECT_NO_THROW(a.Validate());
    SiteAnnotation b;
    b.AddTarget(Target::Atom(atom(1)));
    EXPECT_NO_THROW(b.Validate());
}

TEST(SiteAnnotation, TextPropertiesAreEmptyWhenUnset) {
    SiteAnnotation s;
    EXPECT_EQ(s.GetMechanism(), "");
    EXPECT_EQ(s.GetLigandName(), "");
    EXPECT_EQ(s.GetLigandId(), "");
    s.SetMechanism("nucleophile");
    s.SetLigandId("ATP");
    EXPECT_EQ(s.GetMechanism(), "nucleophile");
    EXPECT_EQ(s.GetProperty("mechanism").AsString(), "nucleophile");
    EXPECT_EQ(s.GetLigandId(), "ATP");
}

TEST(SiteAnnotation, FromAnnotationValidatesAndChecksKind) {
    EXPECT_THROW(SiteAnnotation::FromAnnotation(Annotation("site")), std::invalid_argument);
    EXPECT_THROW(SiteAnnotation::FromAnnotation(Annotation("region")), std::invalid_argument);
    const SiteAnnotation s = SiteAnnotation::Binding({residue(1)}, "ATP");
    EXPECT_EQ(SiteAnnotation::FromAnnotation(s).GetLigandName(), "ATP");
}

TEST(ConnectionAnnotation, BetweenAtomsValidates) {
    ConnectionAnnotation c = ConnectionAnnotation::Between("disulfide", atom(1), atom(2));
    EXPECT_NO_THROW(c.Validate());
    EXPECT_EQ(c.GetKind(), "connection");
    EXPECT_EQ(c.GetConnectionType(), CONNECTION_DISULFIDE);
}

TEST(ConnectionAnnotation, NeedsExactlyTwoSubjects) {
    ConnectionAnnotation c;
    c.AddTarget(Target::Atom(atom(1)));
    EXPECT_THROW(c.Validate(), std::invalid_argument);
    c.AddTarget(Target::Atom(atom(2)));
    EXPECT_NO_THROW(c.Validate());
}

TEST(ConnectionAnnotation, PositionsWithAtomNamesAreValid) {
    ConnectionAnnotation c =
        ConnectionAnnotation::BetweenPositions("disulfide", "UniProtKB:P1", 31, "SG", 85, "SG");
    EXPECT_NO_THROW(c.Validate());
    ASSERT_EQ(c.TargetsWithRole(ROLE_SUBJECT).size(), 2u);
    EXPECT_EQ(c.TargetsWithRole(ROLE_SUBJECT)[1].atom_name, "SG");
    EXPECT_NO_THROW(
        ConnectionAnnotation::BetweenPositions("cross_link", "UniProtKB:P1", 3, "", 9, "")
            .Validate());
}

TEST(ConnectionAnnotation, DistanceIsNaNUntilSet) {
    ConnectionAnnotation c = ConnectionAnnotation::Between("disulfide", atom(1), atom(2));
    EXPECT_TRUE(std::isnan(c.GetDistance()));
    c.SetDistance(2.05);
    EXPECT_DOUBLE_EQ(c.GetDistance(), 2.05);
    EXPECT_DOUBLE_EQ(c.GetProperty("distance").AsReal(), 2.05);
}

TEST(ConnectionAnnotation, FromAnnotationValidatesAndChecksKind) {
    EXPECT_THROW(ConnectionAnnotation::FromAnnotation(Annotation("connection")),
                 std::invalid_argument);
    EXPECT_THROW(ConnectionAnnotation::FromAnnotation(Annotation("site")), std::invalid_argument);
    const ConnectionAnnotation c = ConnectionAnnotation::Between("disulfide", atom(1), atom(2));
    EXPECT_NO_THROW(ConnectionAnnotation::FromAnnotation(c));
}

TEST(InteractionAnnotation, TypeComesFromTheTarget) {
    const Target t = Target::Interaction("hbond", {atom(1)}, {atom(2)}, ROLE_SUBJECT);
    InteractionAnnotation i = InteractionAnnotation::For(t);
    EXPECT_EQ(i.GetInteractionType(), "hbond");
    EXPECT_EQ(i.GetKind(), "interaction");
    EXPECT_NO_THROW(i.Validate());
}

TEST(InteractionAnnotation, NoteIsAProperty) {
    InteractionAnnotation i =
        InteractionAnnotation::For(Target::Interaction("hbond", {atom(1)}, {atom(2)}));
    EXPECT_EQ(i.GetNote(), "");
    i.SetNote("weak");
    EXPECT_EQ(i.GetNote(), "weak");
    EXPECT_EQ(i.GetProperty("note").AsString(), "weak");
}

TEST(InteractionAnnotation, FromAnnotationValidatesAndChecksKind) {
    EXPECT_THROW(InteractionAnnotation::FromAnnotation(Annotation("interaction")),
                 std::invalid_argument);
    EXPECT_THROW(InteractionAnnotation::FromAnnotation(Annotation("site")), std::invalid_argument);
    const InteractionAnnotation i =
        InteractionAnnotation::For(Target::Interaction("hbond", {atom(1)}, {atom(2)}));
    EXPECT_NO_THROW(InteractionAnnotation::FromAnnotation(i));
}

TEST(KindRegistry, ValidatesSiteConnectionAndInteractionKinds) {
    EXPECT_THROW(KindRegistry::Instance().Validate(Annotation("site")), std::invalid_argument);
    EXPECT_THROW(KindRegistry::Instance().Validate(Annotation("connection")),
                 std::invalid_argument);
    EXPECT_THROW(KindRegistry::Instance().Validate(Annotation("interaction")),
                 std::invalid_argument);
}

namespace {

const char* const LYSOZYME =
    "NIFEMLRIDEGLRLKIYKDTEGYYTIGIGHLLTKSPSLNAAKSELDKAIGRNTNGVITKDEAEKLFNQDVDAAVRGILRNAKLKPVYDSLDAV"
    "RRAAINMVFQMGETGVAGFTNSLRMLQQKRWDEAAVNLAKSRWYNQTPNRAKRVITTFRTGTWDAYKNL";

ResidueKey named_residue(int number, const std::string& name) {
    ResidueKey key = residue(number);
    key.name = name;
    return key;
}

std::vector<BrokenCase> broken_variant_missing_cases() {
    std::vector<BrokenCase> cases;
    cases.push_back({"VariantNoSubject", [] {
                         VariantAnnotation v;
                         v.SetVariantType(VARIANT_SUBSTITUTION);
                         v.SetOrigin(ORIGIN_NATURAL);
                         v.SetReferenceResidues("C");
                         v.SetObservedResidues("T");
                         return std::make_shared<VariantAnnotation>(v);
                     }});
    cases.push_back({"VariantSubjectIsFragment", [] {
                         VariantAnnotation v;
                         v.SetVariantType(VARIANT_SUBSTITUTION);
                         v.SetOrigin(ORIGIN_NATURAL);
                         v.SetReferenceResidues("C");
                         v.SetObservedResidues("T");
                         v.AddTarget(Target::FragmentOfResidues({residue(1), residue(2)}));
                         return std::make_shared<VariantAnnotation>(v);
                     }});
    cases.push_back({"VariantNoOrigin", [] {
                         VariantAnnotation v = VariantAnnotation::Substitution(
                             "UniProtKB:P1", 5, "C", "T", ORIGIN_NATURAL);
                         v.RemoveProperty("origin");
                         return std::make_shared<VariantAnnotation>(v);
                     }});
    cases.push_back({"VariantNoReferenceResidues", [] {
                         VariantAnnotation v = VariantAnnotation::Substitution(
                             "UniProtKB:P1", 5, "C", "T", ORIGIN_NATURAL);
                         v.RemoveProperty("reference_residues");
                         return std::make_shared<VariantAnnotation>(v);
                     }});
    cases.push_back({"VariantNoObservedResidues", [] {
                         VariantAnnotation v = VariantAnnotation::Substitution(
                             "UniProtKB:P1", 5, "C", "T", ORIGIN_NATURAL);
                         v.RemoveProperty("observed_residues");
                         return std::make_shared<VariantAnnotation>(v);
                     }});
    cases.push_back({"VariantSubstitutionOverARange", [] {
                         VariantAnnotation v;
                         v.SetVariantType(VARIANT_SUBSTITUTION);
                         v.SetOrigin(ORIGIN_NATURAL);
                         v.SetReferenceResidues("C");
                         v.SetObservedResidues("T");
                         v.AddTarget(Target::ReferenceRange("UniProtKB:P1", 5, 6));
                         return std::make_shared<VariantAnnotation>(v);
                     }});
    cases.push_back({"VariantSubstitutionTwoLetterReference", [] {
                         return std::make_shared<VariantAnnotation>(VariantAnnotation::Substitution(
                             "UniProtKB:P1", 5, "CA", "T", ORIGIN_NATURAL));
                     }});
    cases.push_back({"VariantInsertionBeginEqualsEnd", [] {
                         VariantAnnotation v;
                         v.SetVariantType(VARIANT_INSERTION);
                         v.SetOrigin(ORIGIN_NATURAL);
                         v.SetReferenceResidues("");
                         v.SetObservedResidues("GG");
                         v.AddTarget(Target::ReferenceRange("UniProtKB:P1", 5, 5));
                         return std::make_shared<VariantAnnotation>(v);
                     }});
    cases.push_back({"VariantInsertionWithReferenceResidues", [] {
                         VariantAnnotation v =
                             VariantAnnotation::Insertion("UniProtKB:P1", 5, "GG", ORIGIN_NATURAL);
                         v.SetReferenceResidues("A");
                         return std::make_shared<VariantAnnotation>(v);
                     }});
    cases.push_back({"VariantDeletionWithObservedResidues", [] {
                         VariantAnnotation v = VariantAnnotation::Deletion("UniProtKB:P1", 5, 6,
                                                                           "AB", ORIGIN_NATURAL);
                         v.SetObservedResidues("A");
                         return std::make_shared<VariantAnnotation>(v);
                     }});
    cases.push_back({"VariantDeletionWrongCount", [] {
                         return std::make_shared<VariantAnnotation>(VariantAnnotation::Deletion(
                             "UniProtKB:P1", 5, 7, "AB", ORIGIN_NATURAL));
                     }});
    cases.push_back(
        {"MissingResiduesBadSegmentPosition", [] {
             return std::make_shared<MissingAnnotation>(
                 MissingAnnotation::ResiduesBetween("middle", 4, residue(1), residue(6)));
         }});
    cases.push_back({"MissingInternalOneAnchor", [] {
                         return std::make_shared<MissingAnnotation>(
                             MissingAnnotation::ResiduesAfter(SEGMENT_INTERNAL, 4, residue(1)));
                     }});
    cases.push_back(
        {"MissingNTerminalTwoAnchors", [] {
             return std::make_shared<MissingAnnotation>(
                 MissingAnnotation::ResiduesBetween(SEGMENT_N_TERMINAL, 4, residue(1), residue(6)));
         }});
    cases.push_back({"MissingAtomsNoSubject", [] {
                         MissingAnnotation m;
                         m.SetMissingType(MISSING_ATOMS);
                         m.SetAtomNames({"CG"});
                         return std::make_shared<MissingAnnotation>(m);
                     }});
    cases.push_back({"MissingAtomsTwoResidueSubjects", [] {
                         MissingAnnotation m = MissingAnnotation::Atoms(residue(1), {"CG"});
                         m.AddTarget(Target::Residue(residue(2)));
                         return std::make_shared<MissingAnnotation>(m);
                     }});
    cases.push_back({"MissingAtomsEmptyNames", [] {
                         return std::make_shared<MissingAnnotation>(
                             MissingAnnotation::Atoms(residue(1), {}));
                     }});
    cases.push_back({"MissingInternalResidueFormAnchor", [] {
                         MissingAnnotation m;
                         m.SetMissingType(MISSING_RESIDUES);
                         m.SetSegmentPosition(SEGMENT_INTERNAL);
                         m.AddTarget(Target::Residue(residue(1), ROLE_ANCHOR));
                         m.AddTarget(Target::Atom(AtomKey{residue(6), "N", ' '}, ROLE_ANCHOR));
                         return std::make_shared<MissingAnnotation>(m);
                     }});
    cases.push_back({"MissingInternalTwoCAnchors", [] {
                         MissingAnnotation m;
                         m.SetMissingType(MISSING_RESIDUES);
                         m.SetSegmentPosition(SEGMENT_INTERNAL);
                         m.AddTarget(Target::Atom(AtomKey{residue(1), "C", ' '}, ROLE_ANCHOR));
                         m.AddTarget(Target::Atom(AtomKey{residue(6), "C", ' '}, ROLE_ANCHOR));
                         return std::make_shared<MissingAnnotation>(m);
                     }});
    cases.push_back({"MissingNTerminalCAnchor", [] {
                         return std::make_shared<MissingAnnotation>(
                             MissingAnnotation::ResiduesAfter(SEGMENT_N_TERMINAL, 4, residue(1)));
                     }});
    cases.push_back({"MissingCTerminalNAnchor", [] {
                         return std::make_shared<MissingAnnotation>(
                             MissingAnnotation::ResiduesBefore(SEGMENT_C_TERMINAL, 4, residue(6)));
                     }});
    cases.push_back({"MissingLengthString", [] {
                         MissingAnnotation m = MissingAnnotation::ResiduesBetween(
                             SEGMENT_INTERNAL, 4, residue(1), residue(6));
                         m.SetProperty("length", Value::FromString("four"));
                         return std::make_shared<MissingAnnotation>(m);
                     }});
    cases.push_back({"MissingLengthNegative", [] {
                         MissingAnnotation m = MissingAnnotation::ResiduesBetween(
                             SEGMENT_INTERNAL, 4, residue(1), residue(6));
                         m.SetProperty("length", Value::FromInt(-2));
                         return std::make_shared<MissingAnnotation>(m);
                     }});
    cases.push_back({"MissingLengthTooLargeForInt", [] {
                         MissingAnnotation m = MissingAnnotation::ResiduesBetween(
                             SEGMENT_INTERNAL, 4, residue(1), residue(6));
                         m.SetProperty("length", Value::FromInt(std::int64_t{1099511627776}));
                         return std::make_shared<MissingAnnotation>(m);
                     }});
    cases.push_back({"MissingAtomsResidueAndPointSubjects", [] {
                         MissingAnnotation m = MissingAnnotation::Atoms(residue(1), {"CG"});
                         m.AddTarget(Target::Point(Point3{}));
                         return std::make_shared<MissingAnnotation>(m);
                     }});
    return cases;
}

} // namespace

class VariantMissingValidation : public ::testing::TestWithParam<BrokenCase> {};

TEST_P(VariantMissingValidation, RejectsEachBrokenRule) {
    try {
        // The named constructors validate, so a broken case may already throw while it is built.
        const std::shared_ptr<Annotation> broken = GetParam().make();
        broken->Validate();
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_EQ(std::string(e.what()).rfind("annotation ", 0), 0U) << e.what();
    }
}

INSTANTIATE_TEST_SUITE_P(Rules, VariantMissingValidation,
                         ::testing::ValuesIn(broken_variant_missing_cases()),
                         [](const ::testing::TestParamInfo<BrokenCase>& info) {
                             return info.param.name;
                         });

TEST(VariantAnnotation, SubstitutionIsIndexedByItsReferenceRange) {
    VariantAnnotation v =
        VariantAnnotation::Substitution("UniProtKB:P00720", 54, "C", "T", ORIGIN_ENGINEERED);
    EXPECT_NO_THROW(v.Validate());
    EXPECT_EQ(v.GetKind(), "variant");
    EXPECT_EQ(v.GetVariantType(), VARIANT_SUBSTITUTION);
    EXPECT_EQ(v.GetOrigin(), "engineered");
    EXPECT_EQ(v.GetReferenceResidues(), "C");
    EXPECT_EQ(v.GetObservedResidues(), "T");
    Target r;
    ASSERT_TRUE(v.GetReferenceRange(r));
    EXPECT_EQ(r.begin, 54);
    EXPECT_EQ(r.end, 54);
}

TEST(VariantAnnotation, InsertionUsesAnEmptyRange) {
    VariantAnnotation v =
        VariantAnnotation::Insertion("UniProtKB:P07550", 230, LYSOZYME, ORIGIN_UNCLASSIFIED);
    Target r;
    ASSERT_TRUE(v.GetReferenceRange(r));
    EXPECT_EQ(r.begin, 231);
    EXPECT_EQ(r.end, 230);
    EXPECT_NO_THROW(v.Validate());
}

TEST(VariantAnnotation, DeletionNeedsMatchingResidueCount) {
    EXPECT_THROW(VariantAnnotation::Deletion("r", 10, 12, "AB", ORIGIN_CONFLICT).Validate(),
                 std::invalid_argument);
    EXPECT_NO_THROW(VariantAnnotation::Deletion("r", 10, 12, "ABC", ORIGIN_CONFLICT).Validate());
}

TEST(VariantAnnotation, DeletionLengthBoundaryForASinglePosition) {
    EXPECT_NO_THROW(VariantAnnotation::Deletion("r", 10, 10, "A", ORIGIN_CONFLICT).Validate());
    EXPECT_THROW(VariantAnnotation::Deletion("r", 10, 10, "", ORIGIN_CONFLICT).Validate(),
                 std::invalid_argument);
}

TEST(MissingAnnotation, EachFactoryValidatesForItsSegmentPosition) {
    EXPECT_NO_THROW(
        MissingAnnotation::ResiduesBetween(SEGMENT_INTERNAL, 4, residue(1), residue(6)).Validate());
    EXPECT_NO_THROW(
        MissingAnnotation::ResiduesAfter(SEGMENT_C_TERMINAL, 3, residue(10)).Validate());
    EXPECT_NO_THROW(
        MissingAnnotation::ResiduesBefore(SEGMENT_N_TERMINAL, 2, residue(3)).Validate());
    const ResidueKey before = residue(1);
    const ResidueKey after = residue(6);
    EXPECT_NO_THROW(MissingAnnotation::Residues(SEGMENT_INTERNAL, 4, &before, &after).Validate());
    EXPECT_NO_THROW(
        MissingAnnotation::Residues(SEGMENT_C_TERMINAL, -1, &before, nullptr).Validate());
    EXPECT_NO_THROW(
        MissingAnnotation::Residues(SEGMENT_N_TERMINAL, -1, nullptr, &after).Validate());
}

TEST(MissingAnnotation, ResiduesWithNoAnchorAreValid) {
    // A construct with no observed residue has no flanking residue to anchor on.
    for (const char* position : {SEGMENT_N_TERMINAL, SEGMENT_INTERNAL, SEGMENT_C_TERMINAL}) {
        const MissingAnnotation m = MissingAnnotation::Residues(position, 12, nullptr, nullptr);
        EXPECT_TRUE(m.Anchors().empty());
        EXPECT_NO_THROW(m.Validate()) << position;
    }
    // Anchors that are present still follow the C-before and N-after rules.
    MissingAnnotation residue_anchor =
        MissingAnnotation::Residues(SEGMENT_N_TERMINAL, 2, nullptr, nullptr);
    residue_anchor.AddTarget(Target::Residue(residue(3), ROLE_ANCHOR));
    EXPECT_THROW(residue_anchor.Validate(), std::invalid_argument);
    const ResidueKey before = residue(1);
    EXPECT_THROW(MissingAnnotation::Residues(SEGMENT_N_TERMINAL, 2, &before, nullptr).Validate(),
                 std::invalid_argument);
    EXPECT_THROW(MissingAnnotation::Residues(SEGMENT_INTERNAL, 2, &before, nullptr).Validate(),
                 std::invalid_argument);
}

TEST(VariantAnnotation, MissingOriginIsInvalid) {
    EXPECT_THROW(VariantAnnotation::Substitution("r", 1, "C", "T", ""), std::invalid_argument);
    VariantAnnotation v = VariantAnnotation::Substitution("r", 1, "C", "T", ORIGIN_MUTAGENESIS);
    v.SetOrigin("");
    EXPECT_THROW(v.Validate(), std::invalid_argument);
    v.SetOrigin(ORIGIN_MUTAGENESIS);
    EXPECT_NO_THROW(v.Validate());
}

TEST(VariantAnnotation, ObservedResiduesAndAnchorsComeFromTheirRoles) {
    VariantAnnotation v = VariantAnnotation::Substitution("r", 1, "C", "T", ORIGIN_NATURAL);
    EXPECT_TRUE(v.ObservedResidueKeys().empty());
    EXPECT_TRUE(v.Anchors().empty());
    v.AddTarget(Target::Residue(residue(7)));
    v.AddTarget(Target::Residue(residue(8)));
    v.AddTarget(Target::Residue(residue(9), ROLE_ANCHOR));
    ASSERT_EQ(v.ObservedResidueKeys().size(), 2u);
    EXPECT_EQ(v.ObservedResidueKeys()[1].number, 8);
    ASSERT_EQ(v.Anchors().size(), 1u);
    EXPECT_EQ(v.Anchors()[0].residue.number, 9);
}

TEST(VariantAnnotation, ObservedResidueAloneIsASubject) {
    VariantAnnotation v;
    v.SetVariantType(VARIANT_DELINS);
    v.SetOrigin(ORIGIN_ISOFORM);
    v.SetReferenceResidues("");
    v.SetObservedResidues("AA");
    v.AddTarget(Target::Residue(residue(3)));
    EXPECT_NO_THROW(v.Validate());
    Target r;
    EXPECT_FALSE(v.GetReferenceRange(r));
}

TEST(VariantAnnotation, FromAnnotationValidatesAndChecksKind) {
    EXPECT_THROW(VariantAnnotation::FromAnnotation(Annotation("variant")), std::invalid_argument);
    EXPECT_THROW(VariantAnnotation::FromAnnotation(Annotation("site")), std::invalid_argument);
    const VariantAnnotation v = VariantAnnotation::Substitution("r", 1, "C", "T", ORIGIN_NATURAL);
    EXPECT_EQ(VariantAnnotation::FromAnnotation(v).GetOrigin(), "natural");
}

TEST(MissingAnnotation, InternalLoopHasTwoAttachmentAnchors) {
    const ResidueKey before = named_residue(47, "GLU");
    const ResidueKey after = named_residue(52, "ASN");
    MissingAnnotation m = MissingAnnotation::ResiduesBetween(SEGMENT_INTERNAL, 4, before, after);
    EXPECT_NO_THROW(m.Validate());
    ASSERT_EQ(m.Anchors().size(), 2u);
    EXPECT_EQ(m.Anchors()[0].atom.atom_name, "C");
    EXPECT_EQ(m.Anchors()[0].atom.residue.number, 47);
    EXPECT_EQ(m.Anchors()[1].atom.atom_name, "N");
    EXPECT_EQ(m.Anchors()[1].atom.residue.number, 52);
    EXPECT_EQ(m.GetLength(), 4);
    EXPECT_EQ(m.GetMissingType(), MISSING_RESIDUES);
    EXPECT_EQ(m.GetSegmentPosition(), SEGMENT_INTERNAL);
}

TEST(MissingAnnotation, TerminalSegmentsHaveOneAnchor) {
    MissingAnnotation c = MissingAnnotation::ResiduesAfter(SEGMENT_C_TERMINAL, 3, residue(10));
    EXPECT_NO_THROW(c.Validate());
    ASSERT_EQ(c.Anchors().size(), 1u);
    EXPECT_EQ(c.Anchors()[0].atom.atom_name, "C");
    MissingAnnotation n = MissingAnnotation::ResiduesBefore(SEGMENT_N_TERMINAL, 2, residue(3));
    EXPECT_NO_THROW(n.Validate());
    ASSERT_EQ(n.Anchors().size(), 1u);
    EXPECT_EQ(n.Anchors()[0].atom.atom_name, "N");
}

TEST(MissingAnnotation, PointerOverloadAcceptsNullAnchors) {
    const ResidueKey before = residue(1);
    MissingAnnotation m = MissingAnnotation::Residues(SEGMENT_C_TERMINAL, 5, &before, nullptr);
    EXPECT_NO_THROW(m.Validate());
    EXPECT_EQ(m.Anchors().size(), 1u);
}

TEST(MissingAnnotation, UnknownLengthIsMinusOne) {
    MissingAnnotation m =
        MissingAnnotation::ResiduesBetween(SEGMENT_INTERNAL, -1, residue(1), residue(5));
    EXPECT_EQ(m.GetLength(), -1);
    EXPECT_FALSE(m.HasProperty("length"));
    m.SetLength(6);
    EXPECT_EQ(m.GetLength(), 6);
    EXPECT_EQ(m.GetProperty("length").AsInt(), 6);
    m.SetLength(-1);
    EXPECT_FALSE(m.HasProperty("length"));
}

TEST(MissingAnnotation, AtomsNeedNames) {
    EXPECT_THROW(MissingAnnotation::Atoms(residue(1), {}).Validate(), std::invalid_argument);
    MissingAnnotation m = MissingAnnotation::Atoms(residue(1), {"CG", "CD"});
    EXPECT_NO_THROW(m.Validate());
    EXPECT_EQ(m.GetMissingType(), MISSING_ATOMS);
    const std::vector<std::string> names = m.GetAtomNames();
    ASSERT_EQ(names.size(), 2u);
    EXPECT_EQ(names[1], "CD");
    EXPECT_EQ(m.GetProperty("atom_names").Kind(), ValueKind::LIST);
}

TEST(MissingAnnotation, FromAnnotationValidatesAndChecksKind) {
    EXPECT_THROW(MissingAnnotation::FromAnnotation(Annotation("missing")), std::invalid_argument);
    EXPECT_THROW(MissingAnnotation::FromAnnotation(Annotation("site")), std::invalid_argument);
    const MissingAnnotation m = MissingAnnotation::Atoms(residue(1), {"CG"});
    EXPECT_EQ(MissingAnnotation::FromAnnotation(m).GetAtomNames().size(), 1u);
}

TEST(KindRegistry, ValidatesVariantAndMissingKinds) {
    EXPECT_THROW(KindRegistry::Instance().Validate(Annotation("variant")), std::invalid_argument);
    EXPECT_THROW(KindRegistry::Instance().Validate(Annotation("missing")), std::invalid_argument);
    EXPECT_NO_THROW(KindRegistry::Instance().Validate(
        VariantAnnotation::Substitution("r", 1, "C", "T", ORIGIN_NATURAL)));
}

namespace {

template <typename Make>
void expect_invalid_argument(Make make) {
    EXPECT_THROW(make(), std::invalid_argument);
}

} // namespace

TEST(Kinds, NamedConstructorsRejectInvalidAnnotations) {
    expect_invalid_argument([] { return SiteAnnotation::Binding({}, "ATP"); });
    expect_invalid_argument(
        [] { return InteractionAnnotation::For(Target::Residue(residue(1), ROLE_SUBJECT)); });
    expect_invalid_argument([] {
        return InteractionAnnotation::For(
            Target::Interaction("hbond", {atom(1)}, {atom(2)}, ROLE_ANCHOR));
    });
    expect_invalid_argument([] { return MissingAnnotation::Residues("", 3, nullptr, nullptr); });
}

TEST(Kinds, MissingAcceptsOtherTypeStrings) {
    MissingAnnotation other;
    other.SetMissingType("foo");
    other.AddTarget(Target::Residue(residue(1)));
    EXPECT_NO_THROW(other.Validate());

    MissingAnnotation atoms_shape;
    atoms_shape.SetMissingType(MISSING_RESIDUES);
    atoms_shape.AddTarget(Target::Atom(atom(1), ROLE_ANCHOR));
    EXPECT_THROW(atoms_shape.Validate(), std::invalid_argument);
}

TEST(Kinds, IntegerDistanceReadsAsReal) {
    ConnectionAnnotation c = ConnectionAnnotation::Between("disulfide", atom(1), atom(2));
    c.SetProperty("distance", Value::FromInt(2));
    EXPECT_DOUBLE_EQ(c.GetDistance(), 2.0);
}

TEST(Kinds, SegmentTaxonKeepsSixtyFourBits) {
    SegmentAnnotation s = SegmentAnnotation::OfResidues("linker", "A", 1, ' ', 2, ' ');
    s.SetProperty("taxon_id", Value::FromInt(std::int64_t{5000000000}));
    s.SetProperty("source_begin", Value::FromInt(std::int64_t{5000000001}));
    s.SetProperty("source_end", Value::FromInt(std::int64_t{5000000002}));
    EXPECT_EQ(s.GetTaxonId(), std::int64_t{5000000000});
    EXPECT_EQ(s.GetSourceBegin(), std::int64_t{5000000001});
    EXPECT_EQ(s.GetSourceEnd(), std::int64_t{5000000002});
}
