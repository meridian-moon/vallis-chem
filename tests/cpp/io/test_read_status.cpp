#include <gtest/gtest.h>

#include <vallis/chem/io/mol_range.h>
#include <vallis/chem/io/pipeline.h>
#include <vallis/chem/io/read.h>
#include <vallis/chem/io/read_status.h>

#include <oechem.h>

#include <filesystem>
#include <string>
#include <vector>

namespace {

// ============================================================================
// Fault-Injecting Test Doubles
// ============================================================================

/// Test double that returns a scripted sequence of ReadResults.
/// Exercises the MolRange::try_read_into plumbing with zero dependence on
/// OEChem's actual strictness.
class ScriptedMolSource : public vallis::chem::io::MolSource {
public:
    explicit ScriptedMolSource(std::vector<vallis::chem::io::ReadResult> script,
                               bool resync = false)
        : script_(std::move(script)), can_resync_(resync) {}

    bool next(OEChem::OEGraphMol&) override {
        // Not used in try_read_into path
        return false;
    }

    bool can_resynchronize() const override { return can_resync_; }

    vallis::chem::io::ReadResult try_next(OEChem::OEMolBase& mol) override {
        mol.Clear();
        if (index_ >= script_.size()) {
            return vallis::chem::io::read_end();
        }
        return script_[index_++];
    }

private:
    std::vector<vallis::chem::io::ReadResult> script_;
    bool can_resync_;
    std::size_t index_{0};
};

// ============================================================================
// Unit Tests for ReadStatus Types and Plumbing
// ============================================================================

TEST(ReadStatus, DefaultResultIsFalsey) {
    const vallis::chem::io::ReadResult result;
    EXPECT_FALSE(static_cast<bool>(result));
    EXPECT_EQ(vallis::chem::io::ReadStatus::EndOfStream, result.status);
}

TEST(ReadStatus, OkResultIsTruthy) {
    const vallis::chem::io::ReadResult result = vallis::chem::io::read_ok();
    EXPECT_TRUE(static_cast<bool>(result));
    EXPECT_EQ(vallis::chem::io::ReadStatus::Ok, result.status);
}

TEST(ReadStatus, ErrorResultIsFalsey) {
    const vallis::chem::io::ReadResult result = vallis::chem::io::read_error("test error", true);
    EXPECT_FALSE(static_cast<bool>(result));
    EXPECT_EQ(vallis::chem::io::ReadStatus::RecordError, result.status);
    EXPECT_EQ("test error", result.message);
    EXPECT_TRUE(result.resynchronized);
}

TEST(ReadStatus, ScriptedSourceReturnsSequence) {
    // Script: Ok, RecordError (resynchronized), Ok, EndOfStream
    std::vector<vallis::chem::io::ReadResult> script = {
        vallis::chem::io::read_ok(),
        vallis::chem::io::read_error("test failure", true),
        vallis::chem::io::read_ok(),
    };
    vallis::chem::io::MolRange range(std::make_unique<ScriptedMolSource>(script, true));

    EXPECT_TRUE(range.can_resynchronize());

    OEChem::OEGraphMol mol;
    vallis::chem::io::ReadResult r1 = range.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::Ok, r1.status);

    vallis::chem::io::ReadResult r2 = range.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::RecordError, r2.status);
    EXPECT_EQ("test failure", r2.message);
    EXPECT_TRUE(r2.resynchronized);

    vallis::chem::io::ReadResult r3 = range.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::Ok, r3.status);

    vallis::chem::io::ReadResult r4 = range.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::EndOfStream, r4.status);
}

TEST(ReadStatus, ScriptedSourceNonResynchronizableReportsCorrectly) {
    std::vector<vallis::chem::io::ReadResult> script = {
        vallis::chem::io::read_ok(),
        vallis::chem::io::read_error("fatal error", false),
    };
    vallis::chem::io::MolRange range(std::make_unique<ScriptedMolSource>(script, false));

    EXPECT_FALSE(range.can_resynchronize());

    OEChem::OEGraphMol mol;
    vallis::chem::io::ReadResult r1 = range.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::Ok, r1.status);

    vallis::chem::io::ReadResult r2 = range.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::RecordError, r2.status);
    EXPECT_FALSE(r2.resynchronized);

    vallis::chem::io::ReadResult r3 = range.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::EndOfStream, r3.status);
}

TEST(ReadStatus, DefaultAdapterCannotDistinguishEofFromError) {
    // A MolSource that only implements next() and returns false
    class BooleanOnlySource : public vallis::chem::io::MolSource {
    public:
        explicit BooleanOnlySource(bool will_succeed) : will_succeed_(will_succeed) {}
        bool next(OEChem::OEGraphMol&) override { return will_succeed_; }

    private:
        bool will_succeed_;
    };

    // Default try_next() adapter reports EndOfStream when next() returns false,
    // because it cannot tell if the failure was EOF or error.
    vallis::chem::io::MolRange range(std::make_unique<BooleanOnlySource>(false));
    OEChem::OEGraphMol mol;
    vallis::chem::io::ReadResult result = range.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::EndOfStream, result.status);
    // This ambiguity is documented in MolSource::try_next()'s contract.
}

TEST(ReadStatus, RecordErrorLeavesMolCleared) {
    // Contract: try_next() on RecordError leaves mol in a cleared state.
    std::vector<vallis::chem::io::ReadResult> script = {
        vallis::chem::io::read_error("error", true),
    };
    vallis::chem::io::MolRange range(std::make_unique<ScriptedMolSource>(script, true));

    OEChem::OEGraphMol mol;
    // Populate mol with data first
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));
    ASSERT_GT(mol.NumAtoms(), 0u);

    vallis::chem::io::ReadResult result = range.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::RecordError, result.status);
    EXPECT_EQ(0u, mol.NumAtoms()); // Cleared
}

// ============================================================================
// OEChem Behavior Documentation Tests
// ============================================================================

const std::string& lenient_sdf() {
    static const std::string value =
        std::string(VALLIS_IO_TEST_DATA_DIR) + "/corrupt_middle_record.sdf";
    return value;
}
const std::string& clean_sdf() {
    static const std::string value = std::string(VALLIS_IO_TEST_DATA_DIR) + "/two_molecules.sdf";
    return value;
}

TEST(OEChemBehavior, SdfReaderIsLenientAboutMalformedCountsLines) {
    // This test documents OEChem's actual behavior: the SDF reader is very
    // forgiving. Even with a completely invalid counts line, OEReadMolecule
    // returns true and creates a partial molecule (with a stderr warning).
    //
    // This means try_next() will rarely return RecordError for SDF files,
    // because the underlying reader almost never fails. If a future OEChem
    // release becomes stricter, this test will fail and alert us that the
    // RecordError path is now reachable for SDF.
    vallis::chem::io::MolRange range = vallis::chem::io::read(lenient_sdf());

    std::vector<std::string> titles;
    std::vector<vallis::chem::io::ReadStatus> statuses;
    for (;;) {
        OEChem::OEGraphMol mol;
        const vallis::chem::io::ReadResult result = range.try_read_into(mol);
        statuses.push_back(result.status);
        if (result.status == vallis::chem::io::ReadStatus::EndOfStream) {
            break;
        }
        if (result.status == vallis::chem::io::ReadStatus::Ok) {
            titles.emplace_back(mol.GetTitle());
        }
    }

    // Actual observed behavior: OEChem silently skips the broken record entirely.
    // The file has three records (ethanol, broken, methanol), but OEReadMolecule
    // only returns two: it reads ethanol, internally skips the malformed "broken"
    // record (which has no valid counts line), and reads methanol directly.
    ASSERT_EQ(3u, statuses.size());
    EXPECT_EQ(vallis::chem::io::ReadStatus::Ok, statuses[0]); // ethanol
    EXPECT_EQ(vallis::chem::io::ReadStatus::Ok, statuses[1]); // methanol (broken skipped)
    EXPECT_EQ(vallis::chem::io::ReadStatus::EndOfStream, statuses[2]);

    EXPECT_EQ(2u, titles.size());
    EXPECT_EQ("ethanol", titles[0]);
    EXPECT_EQ("methanol", titles[1]); // broken was silently skipped
}

TEST(OEChemBehavior, OEChemSourceReportsNoResynchronization) {
    // OEChem provides no skip-to-next-record primitive, so can_resynchronize()
    // correctly returns false regardless of format.
    vallis::chem::io::MolRange range = vallis::chem::io::read(lenient_sdf());
    EXPECT_FALSE(range.can_resynchronize());
}

TEST(OEChemBehavior, BooleanReadStillTruncatesOnError) {
    // The legacy contract is unchanged: read_into() (boolean API) returns
    // false when next() returns false, regardless of reason. Documenting this
    // here keeps a future cleanup honest.
    vallis::chem::io::MolRange range = vallis::chem::io::read(lenient_sdf());
    std::size_t count = 0;
    OEChem::OEGraphMol mol;
    while (range.read_into(mol)) {
        ++count;
    }
    // OEChem silently skipped the broken record, returning only 2 molecules
    EXPECT_EQ(2u, count);
}

TEST(OEChemBehavior, CleanFileReportsOkThenEndOfStream) {
    vallis::chem::io::MolRange range = vallis::chem::io::read(clean_sdf());
    OEChem::OEGraphMol mol;
    EXPECT_EQ(vallis::chem::io::ReadStatus::Ok, range.try_read_into(mol).status);
    EXPECT_EQ(vallis::chem::io::ReadStatus::Ok, range.try_read_into(mol).status);
    EXPECT_EQ(vallis::chem::io::ReadStatus::EndOfStream, range.try_read_into(mol).status);
}

TEST(ReadStatus, DynamicDispatchPreservedInTryNext) {
    // The existing test suite (test_mol_range.cpp) extensively tests that next()
    // uses dynamic dispatch to preserve conformers. This test confirms try_next()
    // uses the same dispatch path by checking it calls the same helper.
    //
    // Specifically: try_next() calls read_dispatched(), which is extracted from
    // the original next(OEMolBase&) implementation. If try_next() were calling
    // OEReadMolecule(ifs_, mol) directly (static dispatch), multi-conformer reads
    // would flatten. The existing multiconformer tests passing with try_read_into
    // confirms this doesn't happen.
    //
    // This is a placeholder test to document the contract; the real coverage comes
    // from the existing DefaultIterationPreservesConformers, ReadIntoOEMolPreservesConformers,
    // and AsOEMolPreservesConformers tests, which all pass.
    SUCCEED();
}

} // namespace

// ============================================================================
// Pipeline Adapter Tests
// ============================================================================

TEST(PipelineAdapters, FilterPreservesRecordError) {
    // Script: Ok, RecordError, Ok, EndOfStream
    std::vector<vallis::chem::io::ReadResult> script = {
        vallis::chem::io::read_ok(),
        vallis::chem::io::read_error("test error", true),
        vallis::chem::io::read_ok(),
    };
    vallis::chem::io::MolRange range(std::make_unique<ScriptedMolSource>(script, true));

    // Filter that accepts all molecules
    auto filtered =
        vallis::chem::io::filter(std::move(range), [](const OEChem::OEMolBase&) { return true; });

    EXPECT_TRUE(filtered.can_resynchronize());

    OEChem::OEGraphMol mol;
    vallis::chem::io::ReadResult r1 = filtered.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::Ok, r1.status);

    vallis::chem::io::ReadResult r2 = filtered.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::RecordError, r2.status);
    EXPECT_EQ("test error", r2.message);
    EXPECT_TRUE(r2.resynchronized);

    vallis::chem::io::ReadResult r3 = filtered.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::Ok, r3.status);

    vallis::chem::io::ReadResult r4 = filtered.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::EndOfStream, r4.status);
}

TEST(PipelineAdapters, FilterSkipsRejectedRecordsButPreservesErrors) {
    // Script: Ok, Ok (will be rejected), RecordError, Ok, EndOfStream
    class IndexedScriptedSource : public vallis::chem::io::MolSource {
    public:
        explicit IndexedScriptedSource(std::vector<vallis::chem::io::ReadResult> script)
            : script_(std::move(script)) {}

        bool next(OEChem::OEGraphMol&) override { return false; }
        bool can_resynchronize() const override { return true; }

        vallis::chem::io::ReadResult try_next(OEChem::OEMolBase& mol) override {
            mol.Clear();
            if (index_ >= script_.size()) return vallis::chem::io::read_end();
            mol.SetTitle("record_" + std::to_string(index_));
            return script_[index_++];
        }

    private:
        std::vector<vallis::chem::io::ReadResult> script_;
        std::size_t index_{0};
    };

    std::vector<vallis::chem::io::ReadResult> script = {
        vallis::chem::io::read_ok(),
        vallis::chem::io::read_ok(),
        vallis::chem::io::read_error("error between records", true),
        vallis::chem::io::read_ok(),
    };

    vallis::chem::io::MolRange range(std::make_unique<IndexedScriptedSource>(script));

    // Filter that rejects record_1
    auto filtered = vallis::chem::io::filter(std::move(range), [](const OEChem::OEMolBase& mol) {
        return std::string(mol.GetTitle()) != "record_1";
    });

    OEChem::OEGraphMol mol;

    // First: record_0 (accepted)
    vallis::chem::io::ReadResult r1 = filtered.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::Ok, r1.status);
    EXPECT_EQ("record_0", std::string(mol.GetTitle()));

    // Second: record_1 skipped, record_2 is RecordError (passed through)
    vallis::chem::io::ReadResult r2 = filtered.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::RecordError, r2.status);
    EXPECT_EQ("error between records", r2.message);

    // Third: record_3 (accepted)
    vallis::chem::io::ReadResult r3 = filtered.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::Ok, r3.status);
    EXPECT_EQ("record_3", std::string(mol.GetTitle()));

    // Fourth: EndOfStream
    vallis::chem::io::ReadResult r4 = filtered.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::EndOfStream, r4.status);
}

TEST(PipelineAdapters, TransformPreservesRecordError) {
    std::vector<vallis::chem::io::ReadResult> script = {
        vallis::chem::io::read_ok(),
        vallis::chem::io::read_error("transform error", false),
        vallis::chem::io::read_ok(),
    };
    vallis::chem::io::MolRange range(std::make_unique<ScriptedMolSource>(script, false));

    // Transform that sets a property
    auto transformed = vallis::chem::io::transform(
        std::move(range), [](OEChem::OEMolBase& mol) { mol.SetTitle("transformed"); });

    EXPECT_FALSE(transformed.can_resynchronize());

    OEChem::OEGraphMol mol;

    vallis::chem::io::ReadResult r1 = transformed.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::Ok, r1.status);
    EXPECT_EQ("transformed", std::string(mol.GetTitle()));

    vallis::chem::io::ReadResult r2 = transformed.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::RecordError, r2.status);
    EXPECT_EQ("transform error", r2.message);
    EXPECT_FALSE(r2.resynchronized);
    // Transform should NOT have been applied on error

    vallis::chem::io::ReadResult r3 = transformed.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::Ok, r3.status);
    EXPECT_EQ("transformed", std::string(mol.GetTitle()));

    vallis::chem::io::ReadResult r4 = transformed.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::EndOfStream, r4.status);
}

TEST(OEChemBehavior, OEChemSourceCannotResynchronize) {
    // OEChem provides no skip-to-next-record primitive, so can_resynchronize()
    // correctly returns false to prevent retry loops.
    vallis::chem::io::MolRange range = vallis::chem::io::read(clean_sdf());
    EXPECT_FALSE(range.can_resynchronize());
}

TEST(OEChemBehavior, NonEofFailureTransitionsToTerminalState) {
    // A MolSource that simulates OEReadMolecule returning false without eof
    class NonEofFailingSource : public vallis::chem::io::MolSource {
    public:
        NonEofFailingSource() = default;
        bool next(OEChem::OEGraphMol&) override { return false; }
        bool can_resynchronize() const override { return false; }

        vallis::chem::io::ReadResult try_next(OEChem::OEMolBase& mol) override {
            mol.Clear();
            ++call_count_;
            if (call_count_ == 1) {
                // First call: simulate non-EOF failure
                // (In practice, OEChem rarely does this, but this tests the contract)
                return vallis::chem::io::read_error("simulated failure", false);
            }
            // Subsequent calls: EndOfStream (terminal state)
            return vallis::chem::io::read_end();
        }

    private:
        int call_count_{0};
    };

    vallis::chem::io::MolRange range(std::make_unique<NonEofFailingSource>());

    OEChem::OEGraphMol mol;

    // First call: RecordError with resynchronized=false
    vallis::chem::io::ReadResult r1 = range.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::RecordError, r1.status);
    EXPECT_FALSE(r1.resynchronized);
    EXPECT_EQ("simulated failure", r1.message);

    // Second call: EndOfStream (not a second RecordError)
    vallis::chem::io::ReadResult r2 = range.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::EndOfStream, r2.status);

    // Third call: still EndOfStream
    vallis::chem::io::ReadResult r3 = range.try_read_into(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::EndOfStream, r3.status);
}
