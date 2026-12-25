#include <gtest/gtest.h>

#include <string>

#include <oechem.h>

#include "vallis/chem/io/exceptions.h"
#include "vallis/chem/io/maestro_reader.h"
#include "vallis/chem/io/read_status.h"

namespace vallis::chem::io::maestro::test {

namespace {

std::string data_path(const std::string& name) {
    return std::string(VALLIS_IO_TEST_DATA_DIR) + "/maestro/" + name;
}

} // namespace

TEST(ReadStatus, DefaultResultIsEndOfStreamAndFalsey) {
    const ReadResult result;
    EXPECT_FALSE(static_cast<bool>(result));
    EXPECT_EQ(ReadStatus::END_OF_STREAM, result.status);
}

TEST(ReadStatus, MaestroDeclaresItselfUnableToResynchronize) {
    MaestroReader reader(data_path("multi.mae"));
    EXPECT_FALSE(reader.CanResynchronize());
}

TEST(ReadStatus, CleanFileReportsOkThenEndOfStream) {
    MaestroReader reader(data_path("multi.mae"));
    OEChem::OEMol mol;
    EXPECT_EQ(ReadStatus::OK, reader.TryRead(mol).status);
    EXPECT_EQ(ReadStatus::OK, reader.TryRead(mol).status);
    EXPECT_EQ(ReadStatus::END_OF_STREAM, reader.TryRead(mol).status);
}

TEST(ReadStatus, CorruptBlockIsReportedAsARecordErrorNotAsEndOfStream) {
    MaestroReader reader(data_path("corrupt_second_ct.mae"));

    OEChem::OEMol mol;
    const ReadResult first = reader.TryRead(mol);
    EXPECT_EQ(ReadStatus::OK, first.status);
    EXPECT_STREQ("Ethanol", mol.GetTitle());

    const ReadResult second = reader.TryRead(mol);
    ASSERT_EQ(ReadStatus::RECORD_ERROR, second.status);
    EXPECT_FALSE(second.message.empty());

    // The honest part: the caller is told the stream cannot be continued, so a
    // truncated import is reported as truncated rather than as a clean partial.
    EXPECT_FALSE(second.resynchronized);
}

TEST(ReadStatus, TryReadDoesNotThrowWhereReadWould) {
    MaestroReader throwing(data_path("corrupt_second_ct.mae"));
    OEChem::OEMol mol;
    ASSERT_TRUE(throwing.Read(mol));
    EXPECT_THROW(throwing.Read(mol), io::FormatError);

    MaestroReader quiet(data_path("corrupt_second_ct.mae"));
    ASSERT_EQ(ReadStatus::OK, quiet.TryRead(mol).status);
    EXPECT_NO_THROW((void)quiet.TryRead(mol));
}

TEST(ReadStatus, MolBaseOverloadBehavesTheSame) {
    MaestroReader reader(data_path("corrupt_second_ct.mae"));
    OEChem::OEGraphMol mol;
    EXPECT_EQ(ReadStatus::OK, reader.TryRead(mol).status);
    EXPECT_EQ(ReadStatus::RECORD_ERROR, reader.TryRead(mol).status);
}

TEST(ReadStatus, AfterRecordErrorStreamBecomesTerminal) {
    // Terminal-state contract: after RECORD_ERROR with resynchronized=false,
    // the stream transitions to terminal. Subsequent calls return END_OF_STREAM,
    // preventing retry loops on an unrecoverable error.
    //
    // The terminal state is enforced by an explicit failed_ latch (set on
    // RECORD_ERROR, checked at entry), making the contract maeparser-independent.
    MaestroReader reader(data_path("corrupt_second_ct.mae"));
    OEChem::OEMol mol;

    ASSERT_EQ(ReadStatus::OK, reader.TryRead(mol).status);

    const auto second = reader.TryRead(mol);
    ASSERT_EQ(ReadStatus::RECORD_ERROR, second.status);
    EXPECT_FALSE(second.resynchronized);

    // After RECORD_ERROR, the stream becomes terminal and returns END_OF_STREAM.
    // The latch ensures this holds regardless of maeparser's internal behavior.
    EXPECT_EQ(ReadStatus::END_OF_STREAM, reader.TryRead(mol).status);
}

TEST(ReadStatus, RecordErrorLeavesMolUntouched) {
    // Contract: on RECORD_ERROR, the OEMol is left untouched (still contains
    // the previous successful read). The caller can inspect it to see what
    // was last successfully parsed.
    MaestroReader reader(data_path("corrupt_second_ct.mae"));
    OEChem::OEMol mol;

    const auto first = reader.TryRead(mol);
    ASSERT_EQ(ReadStatus::OK, first.status);
    EXPECT_STREQ("Ethanol", mol.GetTitle());
    const auto first_atoms = mol.NumAtoms();
    EXPECT_EQ(3U, first_atoms);

    const auto second = reader.TryRead(mol);
    ASSERT_EQ(ReadStatus::RECORD_ERROR, second.status);

    // Mol should still contain "Ethanol" from the first read.
    EXPECT_STREQ("Ethanol", mol.GetTitle());
    EXPECT_EQ(first_atoms, mol.NumAtoms());
}

TEST(ReadStatus, InvalidBondIndexFixtureThrowsWithRead) {
    // Verify the fixture: Read() should throw io::FormatError on the
    // second CT (bond referencing atom index 5 when only 2 atoms exist).
    // Also documents that Read() DOES contaminate the mol (unlike TryRead).
    MaestroReader reader(data_path("invalid_bond_index.mae"));
    OEChem::OEGraphMol mol;

    ASSERT_TRUE(reader.Read(static_cast<OEChem::OEMolBase&>(mol)));
    EXPECT_STREQ("Ethanol", mol.GetTitle());
    EXPECT_EQ(3U, mol.NumAtoms());

    // The throwing Read() path contaminates the mol (ConvertToOE clears and
    // partially populates before throwing).
    EXPECT_THROW(reader.Read(static_cast<OEChem::OEMolBase&>(mol)), io::FormatError);
}

TEST(ReadStatus, ConversionErrorLeavesMolUntouched) {
    // Contract: when the converter throws (e.g. invalid bond index), the mol
    // is left untouched by TryRead. The fixture has a second CT that parses
    // successfully but declares a bond referencing atom index 5 when only 2
    // atoms exist, triggering io::FormatError after atoms are added.
    // With staging, TryRead catches the exception and leaves the caller's mol
    // untouched (still contains "Ethanol" from the first read).
    MaestroReader reader(data_path("invalid_bond_index.mae"));
    OEChem::OEMol mol;

    const auto first = reader.TryRead(mol);
    ASSERT_EQ(ReadStatus::OK, first.status);
    EXPECT_STREQ("Ethanol", mol.GetTitle());
    EXPECT_EQ(3U, mol.NumAtoms());

    const auto second = reader.TryRead(mol);
    ASSERT_EQ(ReadStatus::RECORD_ERROR, second.status);
    EXPECT_FALSE(second.message.empty());

    // Mol should still contain "Ethanol" from the first read (untouched by TryRead).
    EXPECT_STREQ("Ethanol", mol.GetTitle());
    EXPECT_EQ(3U, mol.NumAtoms());
}

TEST(ReadStatus, ConversionErrorLeavesMolBaseUntouched) {
    // Contract: when the converter throws, the OEMolBase is left untouched.
    // This test uses ONLY TryRead(OEMolBase&) which calls Read(OEMolBase&) that
    // converts directly into the caller's mol WITHOUT staging (see
    // MaestroReader::Read(OEMolBase&)). Without explicit staging in TryRead, this test
    // FAILS with partial state contamination (title="InvalidBond", 2 atoms).
    //
    // Use TWO SEPARATE readers to avoid the failed_ latch preventing the
    // second read entirely.
    {
        MaestroReader reader1(data_path("invalid_bond_index.mae"));
        OEChem::OEGraphMol mol;
        const auto first = reader1.TryRead(static_cast<OEChem::OEMolBase&>(mol));
        ASSERT_EQ(ReadStatus::OK, first.status);
        EXPECT_STREQ("Ethanol", mol.GetTitle());
        EXPECT_EQ(3U, mol.NumAtoms());
    }

    {
        MaestroReader reader2(data_path("invalid_bond_index.mae"));
        OEChem::OEGraphMol mol;

        // Read first CT (Ethanol) successfully
        auto first = reader2.TryRead(static_cast<OEChem::OEMolBase&>(mol));
        ASSERT_EQ(ReadStatus::OK, first.status);
        EXPECT_STREQ("Ethanol", mol.GetTitle());
        EXPECT_EQ(3U, mol.NumAtoms());

        // Try to read second CT (InvalidBond) - should fail with conversion error
        const auto second = reader2.TryRead(static_cast<OEChem::OEMolBase&>(mol));
        ASSERT_EQ(ReadStatus::RECORD_ERROR, second.status);
        EXPECT_FALSE(second.message.empty());

        // With staging: mol still contains "Ethanol" from the first read (untouched).
        EXPECT_STREQ("Ethanol", mol.GetTitle());
        EXPECT_EQ(3U, mol.NumAtoms());
    }
}

} // namespace vallis::chem::io::maestro::test
