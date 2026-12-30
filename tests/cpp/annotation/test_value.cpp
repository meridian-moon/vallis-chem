#include <gtest/gtest.h>

#include "vallis/chem/annotation/value.h"

#include <oechem.h>

#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::annotation {

TEST(Point3, DefaultsToOriginAndCompares) {
    EXPECT_EQ(Point3{}, (Point3{0.0, 0.0, 0.0}));
    EXPECT_FALSE((Point3{1.0, 2.0, 3.0}) == (Point3{1.0, 2.0, 3.5}));
}

TEST(Blob, KeepsBinaryBytesAndMimeType) {
    Blob b{std::string("\x00\xff\x10", 3), "image/png"};
    EXPECT_EQ(b.bytes.size(), 3u);
    EXPECT_EQ(b, (Blob{std::string("\x00\xff\x10", 3), "image/png"}));
}

TEST(Blob, OmittedParticipatesInEquality) {
    Blob a{"", "image/png", true};
    Blob b{"", "image/png", false};
    EXPECT_FALSE(a == b);
}

TEST(Value, EachAlternativeReportsItsKind) {
    EXPECT_EQ(Value::FromBool(true).Kind(), ValueKind::BOOL);
    EXPECT_EQ(Value::FromInt(3).AsInt(), 3);
    EXPECT_DOUBLE_EQ(Value::FromReal(8.3).AsReal(), 8.3);
    EXPECT_EQ(Value::FromList({Value::FromInt(1), Value::FromString("a")}).AsList().size(), 2u);
    EXPECT_EQ(Value::FromPoint({1, 2, 3}).AsPoint(), (Point3{1, 2, 3}));
    EXPECT_EQ(Value().Kind(), ValueKind::BOOL);
}

TEST(Value, WrongKindAccessorThrowsNamingBothKinds) {
    try {
        (void)Value::FromInt(3).AsString();
        FAIL();
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "value is integer, not string");
    }
}

TEST(Value, IntegerAndRealAreDifferentValues) {
    EXPECT_FALSE(Value::FromInt(3) == Value::FromReal(3.0));
}

TEST(Value, NaNRealsAreEqual) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_EQ(Value::FromReal(nan), Value::FromReal(nan));
}

TEST(Value, MoleculeIsACopyIndependentOfTheCaller) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CCO");
    Value v = Value::FromMolecule(mol);
    mol.Clear();
    OEChem::OEGraphMol out;
    ASSERT_TRUE(v.GetMolecule(out));
    EXPECT_EQ(out.NumAtoms(), 3u);
}

TEST(Value, TwoConformerMoleculeKeepsBothConformers) {
    OEChem::OEMol mol;
    OEChem::OESmilesToMol(mol, "CCO");
    std::vector<float> coords(static_cast<std::size_t>(mol.GetMaxAtomIdx()) * 3, 0.0F);
    ASSERT_NE(mol.NewConf(coords.data()), nullptr);
    ASSERT_EQ(mol.NumConfs(), 2u);
    const Value v = Value::FromMolecule(mol);
    OEChem::OEMol out;
    ASSERT_TRUE(v.GetMolecule(out));
    EXPECT_EQ(out.NumConfs(), 2u);
}

TEST(Value, QueryMoleculeIsRejected) {
    OEChem::OEQMol qmol;
    ASSERT_TRUE(OEChem::OEParseSmarts(qmol, "[#6]~[#8]"));
    EXPECT_THROW(Value::FromMolecule(qmol), std::invalid_argument);
}

TEST(Value, EmptyMoleculeIsRejected) {
    OEChem::OEGraphMol empty;
    EXPECT_THROW(Value::FromMolecule(empty), std::invalid_argument);
    OEChem::OEMol empty_multi;
    EXPECT_THROW(Value::FromMolecule(empty_multi), std::invalid_argument);
    try {
        Value::FromMolecule(empty);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "empty molecules are not supported as values");
    }
}

TEST(Value, CopyingAValueSharesTheMolecule) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CCO");
    Value a = Value::FromMolecule(mol);
    // NOLINTNEXTLINE(performance-unnecessary-copy-initialization): the copy is under test.
    Value b = a;
    EXPECT_EQ(a.MoleculePtr().get(), b.MoleculePtr().get());
}

TEST(Value, MoleculesCompareByOebBytes) {
    OEChem::OEGraphMol m1, m2;
    OEChem::OESmilesToMol(m1, "CCO");
    OEChem::OESmilesToMol(m2, "CCN");
    EXPECT_EQ(Value::FromMolecule(m1), Value::FromMolecule(m1));
    EXPECT_FALSE(Value::FromMolecule(m1) == Value::FromMolecule(m2));
}

TEST(Value, KindNamesAreLowerCase) {
    EXPECT_EQ(KindName(ValueKind::BOOL), "bool");
    EXPECT_EQ(KindName(ValueKind::MOLECULE), "molecule");
    EXPECT_EQ(KindName(ValueKind::BLOB), "blob");
}

} // namespace vallis::chem::annotation
