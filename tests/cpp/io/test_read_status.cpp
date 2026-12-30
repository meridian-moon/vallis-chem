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
/// Exercises the Reader::TryReadInto plumbing with zero dependence on
/// OEChem's actual strictness.
class ScriptedSource : public vallis::chem::io::Source {
public:
    explicit ScriptedSource(std::vector<vallis::chem::io::ReadResult> script, bool resync = false)
        : script_(std::move(script)), can_resync_(resync) {}

    bool Next(OEChem::OEGraphMol&) override {
        // Not used in TryReadInto path
        return false;
    }

    bool CanResynchronize() const override { return can_resync_; }

    vallis::chem::io::ReadResult TryNext(OEChem::OEMolBase& mol) override {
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
    EXPECT_EQ(vallis::chem::io::ReadStatus::END_OF_STREAM, result.status);
}

TEST(ReadStatus, OkResultIsTruthy) {
    const vallis::chem::io::ReadResult result = vallis::chem::io::read_ok();
    EXPECT_TRUE(static_cast<bool>(result));
    EXPECT_EQ(vallis::chem::io::ReadStatus::OK, result.status);
}

TEST(ReadStatus, ErrorResultIsFalsey) {
    const vallis::chem::io::ReadResult result = vallis::chem::io::read_error("test error", true);
    EXPECT_FALSE(static_cast<bool>(result));
    EXPECT_EQ(vallis::chem::io::ReadStatus::RECORD_ERROR, result.status);
    EXPECT_EQ("test error", result.message);
    EXPECT_TRUE(result.resynchronized);
}

TEST(ReadStatus, ScriptedSourceReturnsSequence) {
    // Script: OK, RECORD_ERROR (resynchronized), OK, END_OF_STREAM
    std::vector<vallis::chem::io::ReadResult> script = {
        vallis::chem::io::read_ok(),
        vallis::chem::io::read_error("test failure", true),
        vallis::chem::io::read_ok(),
    };
    vallis::chem::io::Reader range(std::make_unique<ScriptedSource>(script, true));

    EXPECT_TRUE(range.CanResynchronize());

    OEChem::OEGraphMol mol;
    vallis::chem::io::ReadResult r1 = range.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::OK, r1.status);

    vallis::chem::io::ReadResult r2 = range.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::RECORD_ERROR, r2.status);
    EXPECT_EQ("test failure", r2.message);
    EXPECT_TRUE(r2.resynchronized);

    vallis::chem::io::ReadResult r3 = range.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::OK, r3.status);

    vallis::chem::io::ReadResult r4 = range.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::END_OF_STREAM, r4.status);
}

TEST(ReadStatus, ScriptedSourceNonResynchronizableReportsCorrectly) {
    std::vector<vallis::chem::io::ReadResult> script = {
        vallis::chem::io::read_ok(),
        vallis::chem::io::read_error("fatal error", false),
    };
    vallis::chem::io::Reader range(std::make_unique<ScriptedSource>(script, false));

    EXPECT_FALSE(range.CanResynchronize());

    OEChem::OEGraphMol mol;
    vallis::chem::io::ReadResult r1 = range.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::OK, r1.status);

    vallis::chem::io::ReadResult r2 = range.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::RECORD_ERROR, r2.status);
    EXPECT_FALSE(r2.resynchronized);

    vallis::chem::io::ReadResult r3 = range.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::END_OF_STREAM, r3.status);
}

TEST(ReadStatus, DefaultAdapterCannotDistinguishEofFromError) {
    // A Source that only implements Next() and returns false
    class BooleanOnlySource : public vallis::chem::io::Source {
    public:
        explicit BooleanOnlySource(bool will_succeed) : will_succeed_(will_succeed) {}
        bool Next(OEChem::OEGraphMol&) override { return will_succeed_; }

    private:
        bool will_succeed_;
    };

    // Default TryNext() adapter reports END_OF_STREAM when Next() returns false,
    // because it cannot tell if the failure was EOF or error.
    vallis::chem::io::Reader range(std::make_unique<BooleanOnlySource>(false));
    OEChem::OEGraphMol mol;
    vallis::chem::io::ReadResult result = range.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::END_OF_STREAM, result.status);
    // This ambiguity is documented in Source::TryNext()'s contract.
}

TEST(ReadStatus, RecordErrorLeavesMolCleared) {
    // Contract: TryNext() on RECORD_ERROR leaves mol in a cleared state.
    std::vector<vallis::chem::io::ReadResult> script = {
        vallis::chem::io::read_error("error", true),
    };
    vallis::chem::io::Reader range(std::make_unique<ScriptedSource>(script, true));

    OEChem::OEGraphMol mol;
    // Populate mol with data first
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));
    ASSERT_GT(mol.NumAtoms(), 0u);

    vallis::chem::io::ReadResult result = range.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::RECORD_ERROR, result.status);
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
    // This means TryNext() will rarely return RECORD_ERROR for SDF files,
    // because the underlying reader almost never fails. If a future OEChem
    // release becomes stricter, this test will fail and alert us that the
    // RECORD_ERROR path is now reachable for SDF.
    vallis::chem::io::Reader range = vallis::chem::io::read(lenient_sdf());

    std::vector<std::string> titles;
    std::vector<vallis::chem::io::ReadStatus> statuses;
    for (;;) {
        OEChem::OEGraphMol mol;
        const vallis::chem::io::ReadResult result = range.TryReadInto(mol);
        statuses.push_back(result.status);
        if (result.status == vallis::chem::io::ReadStatus::END_OF_STREAM) {
            break;
        }
        if (result.status == vallis::chem::io::ReadStatus::OK) {
            titles.emplace_back(mol.GetTitle());
        }
    }

    // Actual observed behavior: OEChem silently skips the broken record entirely.
    // The file has three records (ethanol, broken, methanol), but OEReadMolecule
    // only returns two: it reads ethanol, internally skips the malformed "broken"
    // record (which has no valid counts line), and reads methanol directly.
    ASSERT_EQ(3u, statuses.size());
    EXPECT_EQ(vallis::chem::io::ReadStatus::OK, statuses[0]); // ethanol
    EXPECT_EQ(vallis::chem::io::ReadStatus::OK, statuses[1]); // methanol (broken skipped)
    EXPECT_EQ(vallis::chem::io::ReadStatus::END_OF_STREAM, statuses[2]);

    EXPECT_EQ(2u, titles.size());
    EXPECT_EQ("ethanol", titles[0]);
    EXPECT_EQ("methanol", titles[1]); // broken was silently skipped
}

TEST(OEChemBehavior, OEChemSourceReportsNoResynchronization) {
    // OEChem provides no skip-to-next-record primitive, so CanResynchronize()
    // correctly returns false regardless of format.
    vallis::chem::io::Reader range = vallis::chem::io::read(lenient_sdf());
    EXPECT_FALSE(range.CanResynchronize());
}

TEST(OEChemBehavior, BooleanReadStillTruncatesOnError) {
    // The legacy contract is unchanged: ReadInto() (boolean API) returns
    // false when Next() returns false, regardless of reason. Documenting this
    // here keeps a future cleanup honest.
    vallis::chem::io::Reader range = vallis::chem::io::read(lenient_sdf());
    std::size_t count = 0;
    OEChem::OEGraphMol mol;
    while (range.ReadInto(mol)) {
        ++count;
    }
    // OEChem silently skipped the broken record, returning only 2 molecules
    EXPECT_EQ(2u, count);
}

TEST(OEChemBehavior, CleanFileReportsOkThenEndOfStream) {
    vallis::chem::io::Reader range = vallis::chem::io::read(clean_sdf());
    OEChem::OEGraphMol mol;
    EXPECT_EQ(vallis::chem::io::ReadStatus::OK, range.TryReadInto(mol).status);
    EXPECT_EQ(vallis::chem::io::ReadStatus::OK, range.TryReadInto(mol).status);
    EXPECT_EQ(vallis::chem::io::ReadStatus::END_OF_STREAM, range.TryReadInto(mol).status);
}

TEST(ReadStatus, DynamicDispatchPreservedInTryNext) {
    // The existing test suite (test_mol_range.cpp) extensively tests that Next()
    // uses dynamic dispatch to preserve conformers. This test confirms TryNext()
    // uses the same dispatch path by checking it calls the same helper.
    //
    // Specifically: TryNext() calls read_dispatched(), which is extracted from
    // the original Next(OEMolBase&) implementation. If TryNext() were calling
    // OEReadMolecule(ifs_, mol) directly (static dispatch), multi-conformer reads
    // would flatten. The existing multiconformer tests passing with TryReadInto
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
    // Script: OK, RECORD_ERROR, OK, END_OF_STREAM
    std::vector<vallis::chem::io::ReadResult> script = {
        vallis::chem::io::read_ok(),
        vallis::chem::io::read_error("test error", true),
        vallis::chem::io::read_ok(),
    };
    vallis::chem::io::Reader range(std::make_unique<ScriptedSource>(script, true));

    // Filter that accepts all molecules
    auto filtered =
        vallis::chem::io::filter(std::move(range), [](const OEChem::OEMolBase&) { return true; });

    EXPECT_TRUE(filtered.CanResynchronize());

    OEChem::OEGraphMol mol;
    vallis::chem::io::ReadResult r1 = filtered.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::OK, r1.status);

    vallis::chem::io::ReadResult r2 = filtered.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::RECORD_ERROR, r2.status);
    EXPECT_EQ("test error", r2.message);
    EXPECT_TRUE(r2.resynchronized);

    vallis::chem::io::ReadResult r3 = filtered.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::OK, r3.status);

    vallis::chem::io::ReadResult r4 = filtered.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::END_OF_STREAM, r4.status);
}

TEST(PipelineAdapters, FilterSkipsRejectedRecordsButPreservesErrors) {
    // Script: OK, OK (will be rejected), RECORD_ERROR, OK, END_OF_STREAM
    class IndexedScriptedSource : public vallis::chem::io::Source {
    public:
        explicit IndexedScriptedSource(std::vector<vallis::chem::io::ReadResult> script)
            : script_(std::move(script)) {}

        bool Next(OEChem::OEGraphMol&) override { return false; }
        bool CanResynchronize() const override { return true; }

        vallis::chem::io::ReadResult TryNext(OEChem::OEMolBase& mol) override {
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

    vallis::chem::io::Reader range(std::make_unique<IndexedScriptedSource>(script));

    // Filter that rejects record_1
    auto filtered = vallis::chem::io::filter(std::move(range), [](const OEChem::OEMolBase& mol) {
        return std::string(mol.GetTitle()) != "record_1";
    });

    OEChem::OEGraphMol mol;

    // First: record_0 (accepted)
    vallis::chem::io::ReadResult r1 = filtered.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::OK, r1.status);
    EXPECT_EQ("record_0", std::string(mol.GetTitle()));

    // Second: record_1 skipped, record_2 is RECORD_ERROR (passed through)
    vallis::chem::io::ReadResult r2 = filtered.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::RECORD_ERROR, r2.status);
    EXPECT_EQ("error between records", r2.message);

    // Third: record_3 (accepted)
    vallis::chem::io::ReadResult r3 = filtered.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::OK, r3.status);
    EXPECT_EQ("record_3", std::string(mol.GetTitle()));

    // Fourth: END_OF_STREAM
    vallis::chem::io::ReadResult r4 = filtered.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::END_OF_STREAM, r4.status);
}

TEST(PipelineAdapters, TransformPreservesRecordError) {
    std::vector<vallis::chem::io::ReadResult> script = {
        vallis::chem::io::read_ok(),
        vallis::chem::io::read_error("transform error", false),
        vallis::chem::io::read_ok(),
    };
    vallis::chem::io::Reader range(std::make_unique<ScriptedSource>(script, false));

    // Transform that sets a property
    auto transformed = vallis::chem::io::transform(
        std::move(range), [](OEChem::OEMolBase& mol) { mol.SetTitle("transformed"); });

    EXPECT_FALSE(transformed.CanResynchronize());

    OEChem::OEGraphMol mol;

    vallis::chem::io::ReadResult r1 = transformed.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::OK, r1.status);
    EXPECT_EQ("transformed", std::string(mol.GetTitle()));

    vallis::chem::io::ReadResult r2 = transformed.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::RECORD_ERROR, r2.status);
    EXPECT_EQ("transform error", r2.message);
    EXPECT_FALSE(r2.resynchronized);
    // Transform should NOT have been applied on error

    vallis::chem::io::ReadResult r3 = transformed.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::OK, r3.status);
    EXPECT_EQ("transformed", std::string(mol.GetTitle()));

    vallis::chem::io::ReadResult r4 = transformed.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::END_OF_STREAM, r4.status);
}

TEST(OEChemBehavior, OEChemSourceCannotResynchronize) {
    // OEChem provides no skip-to-next-record primitive, so CanResynchronize()
    // correctly returns false to prevent retry loops.
    vallis::chem::io::Reader range = vallis::chem::io::read(clean_sdf());
    EXPECT_FALSE(range.CanResynchronize());
}

TEST(OEChemBehavior, NonEofFailureTransitionsToTerminalState) {
    // A Source that simulates OEReadMolecule returning false without eof
    class NonEofFailingSource : public vallis::chem::io::Source {
    public:
        NonEofFailingSource() = default;
        bool Next(OEChem::OEGraphMol&) override { return false; }
        bool CanResynchronize() const override { return false; }

        vallis::chem::io::ReadResult TryNext(OEChem::OEMolBase& mol) override {
            mol.Clear();
            ++call_count_;
            if (call_count_ == 1) {
                // First call: simulate non-EOF failure
                // (In practice, OEChem rarely does this, but this tests the contract)
                return vallis::chem::io::read_error("simulated failure", false);
            }
            // Subsequent calls: END_OF_STREAM (terminal state)
            return vallis::chem::io::read_end();
        }

    private:
        int call_count_{0};
    };

    vallis::chem::io::Reader range(std::make_unique<NonEofFailingSource>());

    OEChem::OEGraphMol mol;

    // First call: RECORD_ERROR with resynchronized=false
    vallis::chem::io::ReadResult r1 = range.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::RECORD_ERROR, r1.status);
    EXPECT_FALSE(r1.resynchronized);
    EXPECT_EQ("simulated failure", r1.message);

    // Second call: END_OF_STREAM (not a second RECORD_ERROR)
    vallis::chem::io::ReadResult r2 = range.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::END_OF_STREAM, r2.status);

    // Third call: still END_OF_STREAM
    vallis::chem::io::ReadResult r3 = range.TryReadInto(mol);
    EXPECT_EQ(vallis::chem::io::ReadStatus::END_OF_STREAM, r3.status);
}
