#include <gtest/gtest.h>

#include "vallis/chem/fingerprint/openeye.h"
#include "vallis/chem/similarity/compare.h"
#include "vallis/chem/similarity/metric.h"

#include <oechem.h>
#include <oegraphsim.h>

#include <stdexcept>

namespace vallis::chem::fingerprint::test {

TEST(OpenEyeInteropTest, ImportsGeneratedFingerprintAndMatchesOpenEyeTanimoto) {
    OEChem::OEGraphMol mol_a;
    OEChem::OEGraphMol mol_b;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol_a, "c1ccccc1"));
    ASSERT_TRUE(OEChem::OESmilesToMol(mol_b, "c1ccc(O)cc1"));

    OEGraphSim::OEFingerPrint oe_a;
    OEGraphSim::OEFingerPrint oe_b;
    ASSERT_TRUE(OEGraphSim::OEMakeCircularFP(oe_a, mol_a));
    ASSERT_TRUE(OEGraphSim::OEMakeCircularFP(oe_b, mol_b));

    const auto fp_a = from_openeye(oe_a);
    const auto fp_b = from_openeye(oe_b);

    EXPECT_EQ(fp_a.SizeBits(), oe_a.GetSize());
    EXPECT_EQ(fp_b.SizeBits(), oe_b.GetSize());
    EXPECT_NEAR(similarity::compare(fp_a, fp_b, similarity::Metric::Tanimoto()),
                OEGraphSim::OETanimoto(oe_a, oe_b), 1.0e-7);
}

TEST(OpenEyeInteropTest, ImportsNumericFingerprintTypeMetadata) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));

    OEGraphSim::OEFingerPrint original;
    ASSERT_TRUE(OEGraphSim::OEMakeCircularFP(original, mol));
    ASSERT_NE(original.GetFPTypeBase(), nullptr);

    const auto imported = from_openeye(original);

    EXPECT_TRUE(imported.Spec().has_source_type_id);
    EXPECT_EQ(imported.Spec().source_type_id, original.GetFPTypeBase()->GetFPType());
}

TEST(OpenEyeInteropTest, ExportCanResolveTypeFromNumericMetadataFallback) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));

    OEGraphSim::OEFingerPrint original;
    ASSERT_TRUE(OEGraphSim::OEMakeCircularFP(original, mol));
    const auto imported = from_openeye(original);

    auto spec = imported.Spec();
    spec.source_type.clear();
    const fingerprint::Fingerprint fallback(spec, imported.Words());
    const auto exported = to_openeye(fallback);

    EXPECT_TRUE(OEGraphSim::OEIsSameFPType(original, exported));
    EXPECT_NEAR(OEGraphSim::OETanimoto(original, exported), 1.0, 1.0e-7);
}

TEST(OpenEyeInteropTest, ExportRejectsInvalidStringTypeBeforeNumericFallback) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));

    OEGraphSim::OEFingerPrint original;
    ASSERT_TRUE(OEGraphSim::OEMakeCircularFP(original, mol));
    const auto imported = from_openeye(original);

    auto spec = imported.Spec();
    spec.source_type = "not-a-valid-openeye-fingerprint-type";
    const fingerprint::Fingerprint fallback(spec, imported.Words());

    EXPECT_THROW(to_openeye(fallback), std::invalid_argument);
}

TEST(OpenEyeInteropTest, ExportRoundTripsGeneratedFingerprintBits) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));

    OEGraphSim::OEFingerPrint original;
    ASSERT_TRUE(OEGraphSim::OEMakeCircularFP(original, mol));

    const auto imported = from_openeye(original);
    const auto exported = to_openeye(imported);

    EXPECT_EQ(exported.GetSize(), original.GetSize());
    EXPECT_EQ(exported.CountBits(), original.CountBits());
    EXPECT_TRUE(OEGraphSim::OEIsSameFPType(original, exported));
    EXPECT_NEAR(OEGraphSim::OETanimoto(original, exported), 1.0, 1.0e-7);
}

TEST(OpenEyeInteropTest, ExportRejectsNonOpenEyeSpec) {
    fingerprint::Spec spec;
    spec.size_bits = 64;
    spec.value_type = ValueType::Binary;
    spec.source_name = "unit-test";
    spec.source_type = "manual";

    EXPECT_THROW(to_openeye(fingerprint::Fingerprint(spec)), std::invalid_argument);
}

} // namespace vallis::chem::fingerprint::test
