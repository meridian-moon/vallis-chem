#include "vallis/chem/MolAnnotation/MolAnnotation.h"

#include <gtest/gtest.h>

#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace Vallis::MolAnnotation;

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
