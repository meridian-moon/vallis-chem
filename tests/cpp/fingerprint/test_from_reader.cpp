#include <gtest/gtest.h>

#include "build_pipeline.h"
#include "vallis/chem/build.h"
#include "vallis/chem/detail/record_producer.h"
#include "vallis/chem/fingerprint/atom_pair.h"
#include "vallis/chem/fingerprint/batch.h"
#include "vallis/chem/fingerprint/count_batch.h"
#include "vallis/chem/fingerprint/count_batch64.h"
#include "vallis/chem/fingerprint/detail/build.h"
#include "vallis/chem/fingerprint/generator.h"
#include "vallis/chem/fingerprint/morgan.h"
#include "vallis/chem/fingerprint/sparse_batch.h"
#include "vallis/chem/fingerprint/topological_torsion.h"
#include "vallis/chem/io/format_handler.h"
#include "vallis/chem/io/mol_range.h"
#include "vallis/chem/io/read.h"
#include "vallis/chem/io/read_status.h"

#include <oechem.h>
#include <oesystem.h>

#include <array>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <typeinfo>
#include <utility>
#include <vector>

namespace vallis::chem::fingerprint::test {
namespace {

constexpr std::array<const char*, 12> SMILES{"CCO",
                                             "c1ccccc1O",
                                             "CC(=O)Nc1ccc(O)cc1",
                                             "C1CCNCC1",
                                             "OC(=O)CCC(N)C(=O)O",
                                             "c1ccc2ccccc2c1",
                                             "CN1CCC[C@H]1c1cccnc1",
                                             "FC(F)(F)c1ccccc1",
                                             "CCN(CC)CC",
                                             "O=C1CCCCC1",
                                             "c1ccncc1",
                                             "CC(C)Cc1ccc(cc1)C(C)C(=O)O"};

/// One SMILES record: its SMILES and its title.
struct Record {
    std::string smiles;
    std::string title;
};

std::vector<Record> numbered_records(std::size_t count) {
    std::vector<Record> records;
    records.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        records.push_back({SMILES[i % SMILES.size()], "mol" + std::to_string(i)});
    }
    return records;
}

/// Write records to a SMILES file in the test's temporary directory.
std::string write_smiles(const std::string& name, const std::vector<Record>& records) {
    const std::string path = ::testing::TempDir() + "vallis_from_reader_" + name + ".smi";
    std::ofstream out(path);
    for (const auto& record : records) {
        out << record.smiles << ' ' << record.title << '\n';
    }
    return path;
}

BuildOptions options(std::size_t threads, std::size_t chunk_size, OnError on_error) {
    BuildOptions result;
    result.threads = threads;
    result.chunk_size = chunk_size;
    result.on_error = on_error;
    return result;
}

/// Replays a fixed list of read results, so parse failures are reachable without
/// depending on how strict OEChem happens to be. OK records parse as ethanol,
/// titled by their position in the script.
class ScriptedSource : public io::Source {
public:
    explicit ScriptedSource(std::vector<io::ReadResult> script) : script_(std::move(script)) {}

    bool Next(OEChem::OEGraphMol& /*mol*/) override { return false; }

    bool CanResynchronize() const override { return true; }

    io::ReadResult TryNext(OEChem::OEMolBase& mol) override {
        mol.Clear();
        if (next_ >= script_.size()) {
            return io::read_end();
        }
        const std::size_t position = next_++;
        const io::ReadResult& result = script_[position];
        if (result.status == io::ReadStatus::OK) {
            OEChem::OESmilesToMol(mol, "CCO");
            mol.SetTitle("scripted" + std::to_string(position));
        }
        return result;
    }

private:
    std::vector<io::ReadResult> script_;
    std::size_t next_ = 0;
};

io::Reader scripted_reader(std::vector<io::ReadResult> script) {
    return io::Reader(std::make_unique<ScriptedSource>(std::move(script)));
}

/// Wraps a Morgan generator, throwing for chosen titles and sleeping on one, so the
/// tests decide which records fail and in what order workers finish them.
class ThrowingGenerator final : public Generator {
public:
    explicit ThrowingGenerator(std::set<std::string> bad_titles, std::string slow_title = {})
        : bad_titles_(std::move(bad_titles)), slow_title_(std::move(slow_title)) {}

    fingerprint::Fingerprint Fingerprint(const OEChem::OEMolBase& mol) const override {
        Check(mol);
        return inner_.Fingerprint(mol);
    }
    SparseFingerprint Sparse(const OEChem::OEMolBase& mol) const override {
        Check(mol);
        return inner_.Sparse(mol);
    }
    CountFingerprint Count(const OEChem::OEMolBase& mol) const override {
        Check(mol);
        return inner_.Count(mol);
    }
    fingerprint::Spec BinarySpec() const override { return inner_.BinarySpec(); }
    fingerprint::Spec SparseSpec() const override { return inner_.SparseSpec(); }
    fingerprint::Spec CountSpec() const override { return inner_.CountSpec(); }

private:
    void Check(const OEChem::OEMolBase& mol) const {
        const std::string title = mol.GetTitle();
        if (!slow_title_.empty() && title == slow_title_) {
            std::this_thread::sleep_for(std::chrono::milliseconds(200));
        }
        if (bad_titles_.count(title) != 0) {
            throw std::runtime_error("bad molecule " + title);
        }
    }

    MorganGenerator inner_;
    std::set<std::string> bad_titles_;
    std::string slow_title_;
};

/// A generator whose specs name no method, and which has neither unfolded count form.
class UnnamedGenerator final : public Generator {
public:
    fingerprint::Fingerprint Fingerprint(const OEChem::OEMolBase& mol) const override {
        return inner_.Fingerprint(mol);
    }
    SparseFingerprint Sparse(const OEChem::OEMolBase& mol) const override {
        return inner_.Sparse(mol);
    }
    CountFingerprint Count(const OEChem::OEMolBase& mol) const override {
        return inner_.Count(mol);
    }
    fingerprint::Spec BinarySpec() const override { return {}; }
    fingerprint::Spec SparseSpec() const override { return inner_.SparseSpec(); }
    fingerprint::Spec CountSpec() const override { return inner_.CountSpec(); }

private:
    MorganGenerator inner_;
};

/// Records which threads compute fingerprints. It has every form.
class ThreadRecordingGenerator final : public Generator {
public:
    fingerprint::Fingerprint Fingerprint(const OEChem::OEMolBase& mol) const override {
        Record();
        return inner_.Fingerprint(mol);
    }
    SparseFingerprint Sparse(const OEChem::OEMolBase& mol) const override {
        Record();
        return inner_.Sparse(mol);
    }
    CountFingerprint Count(const OEChem::OEMolBase& mol) const override {
        Record();
        return inner_.Count(mol);
    }
    CountFingerprint SparseCount(const OEChem::OEMolBase& mol) const override {
        Record();
        return inner_.SparseCount(mol);
    }
    CountFingerprint64 SparseCount64(const OEChem::OEMolBase& mol) const override {
        Record();
        return torsions_.SparseCount64(mol);
    }
    fingerprint::Spec BinarySpec() const override { return inner_.BinarySpec(); }
    fingerprint::Spec SparseSpec() const override { return inner_.SparseSpec(); }
    fingerprint::Spec CountSpec() const override { return inner_.CountSpec(); }
    fingerprint::Spec SparseCountSpec() const override { return inner_.SparseCountSpec(); }
    fingerprint::Spec SparseCount64Spec() const override { return torsions_.SparseCount64Spec(); }

    std::set<std::thread::id> Threads() const {
        const std::scoped_lock lock(mutex_);
        return threads_;
    }

private:
    void Record() const {
        const std::scoped_lock lock(mutex_);
        threads_.insert(std::this_thread::get_id());
    }

    MorganGenerator inner_;
    TopologicalTorsionGenerator torsions_;
    mutable std::mutex mutex_;
    mutable std::set<std::thread::id> threads_;
};

/// Throws from Next at a chosen record, as a misbehaving caller-side producer would, and
/// can return one unreadable record before that. Each molecule is titled with its record
/// index.
class ThrowingProducer final : public chem::detail::RecordProducer {
public:
    explicit ThrowingProducer(std::uint64_t throw_at,
                              std::optional<std::uint64_t> unreadable_at = std::nullopt)
        : throw_at_(throw_at), unreadable_at_(unreadable_at) {}

    bool Next(chem::detail::ProducedRecord& out) override {
        if (next_ == throw_at_) {
            throw std::invalid_argument("producer failed");
        }
        if (next_ == unreadable_at_) {
            out.title.clear();
            out.record_index = next_++;
            out.mol.reset();
            out.error = "unreadable record";
            out.ends_input = false;
            return true;
        }
        std::unique_ptr<OEChem::OEMolBase> mol(OEChem::OENewMolBase());
        OEChem::OESmilesToMol(*mol, "CCO");
        mol->SetTitle(std::to_string(next_));
        out.title = mol->GetTitle();
        out.record_index = next_++;
        out.mol = std::move(mol);
        out.error.clear();
        out.ends_input = false;
        return true;
    }

private:
    std::uint64_t throw_at_;
    std::optional<std::uint64_t> unreadable_at_;
    std::uint64_t next_ = 0;
};

/// Collects the warnings OEThrow reports.
class WarningCollector final : public OESystem::OEErrorHandlerImplBase {
public:
    void Msg(unsigned int level, const std::string& message) override {
        if (level == OESystem::OEErrorLevel::Warning) {
            const std::scoped_lock lock(mutex_);
            warnings_.push_back(message);
        }
    }

    OESystem::OEErrorHandlerImplBase* CreateCopy() const override { return new WarningCollector; }

    std::vector<std::string> Warnings() const {
        const std::scoped_lock lock(mutex_);
        return warnings_;
    }

private:
    mutable std::mutex mutex_;
    std::vector<std::string> warnings_;
};

/// Routes OEThrow to a WarningCollector for one scope, then puts back a copy of the
/// handler it replaced. A copy, because OEThrow deletes the handler it owned when it
/// is given a new one.
class ScopedWarningCapture {
public:
    ScopedWarningCapture() : previous_(OESystem::OEThrow.GetHandlerImpl()->CreateCopy()) {
        OESystem::OEThrow.SetHandlerImpl(&collector_, false);
    }
    ~ScopedWarningCapture() { OESystem::OEThrow.SetHandlerImpl(previous_.release(), true); }

    ScopedWarningCapture(const ScopedWarningCapture&) = delete;
    ScopedWarningCapture& operator=(const ScopedWarningCapture&) = delete;
    ScopedWarningCapture(ScopedWarningCapture&&) = delete;
    ScopedWarningCapture& operator=(ScopedWarningCapture&&) = delete;

    std::vector<std::string> Warnings() const { return collector_.Warnings(); }

private:
    std::unique_ptr<OESystem::OEErrorHandlerImplBase> previous_;
    WarningCollector collector_;
};

/// Makes the pipeline see a chosen hardware concurrency for one scope.
class ScopedHardwareConcurrency {
public:
    explicit ScopedHardwareConcurrency(chem::detail::HardwareConcurrencyFunction function)
        : previous_(chem::detail::set_hardware_concurrency_function(function)) {}
    ~ScopedHardwareConcurrency() { chem::detail::set_hardware_concurrency_function(previous_); }

    ScopedHardwareConcurrency(const ScopedHardwareConcurrency&) = delete;
    ScopedHardwareConcurrency& operator=(const ScopedHardwareConcurrency&) = delete;
    ScopedHardwareConcurrency(ScopedHardwareConcurrency&&) = delete;
    ScopedHardwareConcurrency& operator=(ScopedHardwareConcurrency&&) = delete;

private:
    chem::detail::HardwareConcurrencyFunction previous_;
};

void expect_same_dense(const Batch& lhs, const Batch& rhs) {
    EXPECT_EQ(lhs.Spec(), rhs.Spec());
    EXPECT_EQ(lhs.Size(), rhs.Size());
    EXPECT_EQ(lhs.Words(), rhs.Words());
    EXPECT_EQ(lhs.PopCounts(), rhs.PopCounts());
    EXPECT_EQ(lhs.Identity(), rhs.Identity());
}

std::vector<std::uint64_t> iota_indices(std::uint64_t first, std::uint64_t count) {
    std::vector<std::uint64_t> indices;
    indices.reserve(count);
    for (std::uint64_t i = 0; i < count; ++i) {
        indices.push_back(first + i);
    }
    return indices;
}

/// Check an unfolded build of the file at \p path against \p compute, the generator's
/// free function, one molecule at a time.
void expect_unfolded_rows(
    const std::string& path, const Generator& generator,
    const std::function<CountFingerprint(const OEChem::OEMolBase&)>& compute) {
    CountBatch expected(generator.SparseCountSpec());
    std::uint64_t index = 0;
    for (auto& mol : io::read(path)) {
        const CountFingerprint fp = compute(mol);
        EXPECT_EQ(fp.Spec(), generator.SparseCountSpec());
        EXPECT_EQ(generator.SparseCount(mol), fp);
        expected.Append(fp, mol.GetTitle(), index);
        ++index;
    }
    ASSERT_EQ(index, 30u);

    const auto build = options(4, 7, OnError::SKIP);
    EXPECT_EQ(CountBatch::FromReader(io::read(path), generator, build, CountForm::UNFOLDED),
              expected);
    EXPECT_EQ(CountBatch::FromReader(io::read(path), generator, build, CountForm::FOLDED),
              CountBatch::FromReader(io::read(path), generator, build));

    const CountBatch empty =
        CountBatch::FromReader(scripted_reader({}), generator, {}, CountForm::UNFOLDED);
    EXPECT_EQ(empty.Size(), 0u);
    EXPECT_EQ(empty.Spec(), generator.SparseCountSpec());
}

/// Run \p build on a reader, which must throw an \p Error exactly, with \p message, and
/// leave the reader unread.
template <typename Error, typename Build>
void expect_fails_before_reading(const Build& build, const std::string& message) {
    io::Reader reader = scripted_reader({io::read_ok(), io::read_ok()});
    try {
        build(std::move(reader));
        FAIL() << "expected an exception: " << message;
    } catch (const std::logic_error& error) {
        EXPECT_EQ(typeid(error), typeid(Error));
        EXPECT_EQ(std::string(error.what()), message);
    }
    // FromReader reads through the reference it is given and never moves the reader.
    // NOLINTNEXTLINE(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
    EXPECT_EQ(reader.RecordsReported(), 0u);
}

/// Ask \p generator for an unfolded \c CountBatch, which must fail before reading.
template <typename Error>
void expect_unfolded_fails_before_reading(const Generator& generator, const std::string& message) {
    expect_fails_before_reading<Error>(
        [&generator](io::Reader&& reader) {
            (void)CountBatch::FromReader(std::move(reader), generator, {}, CountForm::UNFOLDED);
        },
        message);
}

/// Ask \p generator for a \c CountBatch64, which must fail before reading.
void expect_no_64_bit_form(const Generator& generator, const std::string& message) {
    expect_fails_before_reading<std::logic_error>(
        [&generator](io::Reader&& reader) {
            (void)CountBatch64::FromReader(std::move(reader), generator);
        },
        message);
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));
    EXPECT_THROW(static_cast<void>(generator.SparseCount64(mol)), std::logic_error);
}

} // namespace

TEST(FromReader, MatchesFromMoleculesOnTheSameFile) {
    const std::string path = write_smiles("matches", numbered_records(30));
    const MorganGenerator generator;

    Batch expected_dense(generator.BinarySpec());
    SparseBatch expected_sparse(generator.SparseSpec());
    CountBatch expected_count(generator.CountSpec());
    std::uint64_t index = 0;
    for (auto& mol : io::read(path)) {
        expected_dense.Append(generator.Fingerprint(mol), mol.GetTitle(), index);
        expected_sparse.Append(generator.Sparse(mol), mol.GetTitle(), index);
        expected_count.Append(generator.Count(mol), mol.GetTitle(), index);
        ++index;
    }
    ASSERT_EQ(index, 30u);

    const auto build = options(4, 7, OnError::SKIP);
    const Batch dense = Batch::FromReader(io::read(path), generator, build);
    expect_same_dense(dense, expected_dense);
    EXPECT_EQ(dense.Titles(), expected_dense.Titles());
    EXPECT_EQ(dense.RecordIndices(), iota_indices(0, 30));
    EXPECT_EQ(SparseBatch::FromReader(io::read(path), generator, build), expected_sparse);
    EXPECT_EQ(CountBatch::FromReader(io::read(path), generator, build), expected_count);
}

TEST(CountBatchFromReader, UnfoldedMorganRowsMatchTheFreeFunction) {
    const std::string path = write_smiles("unfolded_morgan", numbered_records(30));
    expect_unfolded_rows(path, MorganGenerator{},
                         [](const auto& mol) { return morgan_sparse_count(mol); });

    MorganOptions chiral;
    chiral.radius = 3;
    chiral.use_chirality = true;
    expect_unfolded_rows(path, MorganGenerator{chiral},
                         [&chiral](const auto& mol) { return morgan_sparse_count(mol, chiral); });
}

TEST(CountBatchFromReader, UnfoldedAtomPairRowsMatchTheFreeFunction) {
    const std::string path = write_smiles("unfolded_atom_pair", numbered_records(30));
    // Unfolded atom-pair counts ignore count simulation, which is on by default.
    ASSERT_TRUE(AtomPairOptions{}.count_simulation);
    expect_unfolded_rows(path, AtomPairGenerator{},
                         [](const auto& mol) { return atom_pair_sparse_count(mol); });

    AtomPairOptions chiral;
    chiral.max_distance = 5;
    chiral.use_chirality = true;
    expect_unfolded_rows(path, AtomPairGenerator{chiral}, [&chiral](const auto& mol) {
        return atom_pair_sparse_count(mol, chiral);
    });
}

TEST(CountBatchFromReader, GeneratorWithoutUnfoldedFormFailsBeforeReading) {
    const TopologicalTorsionGenerator generator;
    expect_unfolded_fails_before_reading<std::logic_error>(
        generator, "TopologicalTorsions has no 32-bit unfolded count form");

    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));
    EXPECT_THROW(static_cast<void>(generator.SparseCount(mol)), std::logic_error);
}

TEST(CountBatchFromReader, UnfoldedMorganCountSimulationFailsBeforeReading) {
    MorganOptions simulated;
    simulated.count_simulation = true;
    expect_unfolded_fails_before_reading<std::invalid_argument>(
        MorganGenerator{simulated},
        "Morgan count simulation is only supported for binary fingerprints.");
}

TEST(CountBatchFromReader, GeneratorWithoutTheOverridesStillBuildsFoldedRows) {
    const std::string path = write_smiles("no_overrides", numbered_records(12));
    const UnnamedGenerator unnamed;
    EXPECT_EQ(CountBatch::FromReader(io::read(path), unnamed),
              CountBatch::FromReader(io::read(path), MorganGenerator{}));
    expect_unfolded_fails_before_reading<std::logic_error>(
        unnamed, "generator has no 32-bit unfolded count form");
    expect_no_64_bit_form(unnamed, "generator has no 64-bit unfolded count form");
}

TEST(CountBatch64FromReader, GeneratorWithoutTheFormFailsBeforeReading) {
    expect_no_64_bit_form(MorganGenerator{}, "Morgan has no 64-bit unfolded count form");
    expect_no_64_bit_form(AtomPairGenerator{},
                          "TopologicalAtomPair has no 64-bit unfolded count form");
    // The missing form is reported whatever the options.
    MorganOptions simulated;
    simulated.count_simulation = true;
    expect_no_64_bit_form(MorganGenerator{simulated}, "Morgan has no 64-bit unfolded count form");
}

TEST(CountBatch64FromReader, EmptyInputKeepsTheSpec) {
    const TopologicalTorsionGenerator generator;
    const auto batch = CountBatch64::FromReader(scripted_reader({}), generator);
    EXPECT_EQ(batch, CountBatch64(generator.SparseCount64Spec()));
}

TEST(CountBatch64FromReader, SkippedRecordsLeaveGapsInTheRecordIndices) {
    const TopologicalTorsionGenerator generator;
    const std::vector<io::ReadResult> script{io::read_ok(), io::read_error("broken", true),
                                             io::read_ok()};
    const ScopedWarningCapture capture;
    const auto batch = CountBatch64::FromReader(scripted_reader(script), generator);
    EXPECT_EQ(batch.RecordIndices(), std::vector<std::uint64_t>({0u, 2u}));
    EXPECT_EQ(batch.Titles(), std::vector<std::string>({"scripted0", "scripted2"}));
    EXPECT_THROW(
        CountBatch64::FromReader(scripted_reader(script), generator, options(1, 1, OnError::RAISE)),
        BuildError);
}

TEST(FromReader, IdenticalAtOneAndEightThreads) {
    const std::string path = write_smiles("identical", numbered_records(101));
    const MorganGenerator generator;
    const ThrowingGenerator throwing({"mol5", "mol50", "mol99"});

    for (const std::size_t chunk_size : {1U, 3U, 256U}) {
        const auto one = options(1, chunk_size, OnError::SKIP);
        const auto eight = options(8, chunk_size, OnError::SKIP);
        expect_same_dense(Batch::FromReader(io::read(path), generator, one),
                          Batch::FromReader(io::read(path), generator, eight));
        EXPECT_EQ(SparseBatch::FromReader(io::read(path), generator, one),
                  SparseBatch::FromReader(io::read(path), generator, eight));
        EXPECT_EQ(CountBatch::FromReader(io::read(path), generator, one),
                  CountBatch::FromReader(io::read(path), generator, eight));

        const ScopedWarningCapture capture;
        expect_same_dense(Batch::FromReader(io::read(path), throwing, one),
                          Batch::FromReader(io::read(path), throwing, eight));
    }
}

TEST(FromReader, ThrowingGeneratorLeavesAGapUnderSkip) {
    const std::string path =
        write_smiles("gap", {{"CCO", "first"}, {"CCC", "bad"}, {"CCN", "third"}});
    const ThrowingGenerator generator({"bad"});

    const ScopedWarningCapture capture;
    const Batch batch = Batch::FromReader(io::read(path), generator, options(2, 1, OnError::SKIP));

    EXPECT_EQ(batch.RecordIndices(), (std::vector<std::uint64_t>{0, 2}));
    EXPECT_EQ(batch.Titles(), (std::vector<std::string>{"first", "third"}));
    EXPECT_EQ(
        capture.Warnings(),
        (std::vector<std::string>{
            "fingerprint: 1 of 3 records were skipped (first: bad molecule bad at record 1)"}));
}

TEST(FromReader, ThrowingGeneratorRaisesWithItsIndex) {
    const std::string path =
        write_smiles("raise", {{"CCO", "first"}, {"CCC", "bad"}, {"CCN", "third"}});
    const ThrowingGenerator generator({"bad"});

    try {
        (void)Batch::FromReader(io::read(path), generator, options(2, 1, OnError::RAISE));
        FAIL() << "expected BuildError";
    } catch (const BuildError& error) {
        EXPECT_EQ(error.RecordIndex(), 1u);
        EXPECT_NE(std::string(error.what()).find("bad molecule bad"), std::string::npos)
            << error.what();
    }
}

TEST(FromReader, LowestFailingIndexWinsAtAnyThreadCount) {
    const std::string path = write_smiles("lowest", numbered_records(12));
    // Record 3 is slow, so at eight threads record 7's chunk finishes first.
    const ThrowingGenerator generator({"mol3", "mol7"}, "mol3");

    for (const std::size_t threads : {1U, 8U}) {
        try {
            (void)Batch::FromReader(io::read(path), generator, options(threads, 2, OnError::RAISE));
            FAIL() << "expected BuildError at " << threads << " threads";
        } catch (const BuildError& error) {
            EXPECT_EQ(error.RecordIndex(), 3u) << threads << " threads";
        }
    }
}

TEST(FromReader, NonResynchronizingParseErrorEndsTheInput) {
    const MorganGenerator generator;
    const auto script = [] {
        return std::vector<io::ReadResult>{io::read_ok(), io::read_ok(),
                                           io::read_error("truncated block", false), io::read_ok()};
    };

    {
        const ScopedWarningCapture capture;
        const Batch batch =
            Batch::FromReader(scripted_reader(script()), generator, options(2, 1, OnError::SKIP));
        EXPECT_EQ(batch.RecordIndices(), (std::vector<std::uint64_t>{0, 1}));
        EXPECT_EQ(capture.Warnings(),
                  (std::vector<std::string>{
                      "fingerprint: 1 of 3 records were skipped (first: truncated block at record "
                      "2); input ended at record 2: truncated block"}));
    }

    try {
        (void)Batch::FromReader(scripted_reader(script()), generator,
                                options(2, 1, OnError::RAISE));
        FAIL() << "expected BuildError";
    } catch (const BuildError& error) {
        EXPECT_EQ(error.RecordIndex(), 2u);
    }
}

TEST(FromReader, ResynchronizingParseErrorLeavesAGap) {
    const MorganGenerator generator;
    const ScopedWarningCapture capture;
    const Batch batch = Batch::FromReader(
        scripted_reader({io::read_ok(), io::read_error("bad atom line", true), io::read_ok()}),
        generator, options(2, 1, OnError::SKIP));

    EXPECT_EQ(batch.RecordIndices(), (std::vector<std::uint64_t>{0, 2}));
    EXPECT_EQ(batch.Titles(), (std::vector<std::string>{"scripted0", "scripted2"}));
    EXPECT_EQ(capture.Warnings(),
              (std::vector<std::string>{
                  "fingerprint: 1 of 3 records were skipped (first: bad atom line at record 1)"}));
}

TEST(FromReader, EmptyInputGivesAnEmptyBatchWithItsSpec) {
    const MorganGenerator generator;
    const ScopedWarningCapture capture;

    const Batch dense = Batch::FromReader(scripted_reader({}), generator);
    EXPECT_EQ(dense.Size(), 0u);
    EXPECT_EQ(dense.Spec(), generator.BinarySpec());

    const SparseBatch sparse = SparseBatch::FromReader(scripted_reader({}), generator);
    EXPECT_EQ(sparse.Size(), 0u);
    EXPECT_EQ(sparse.Spec(), generator.SparseSpec());

    const CountBatch count = CountBatch::FromReader(scripted_reader({}), generator);
    EXPECT_EQ(count.Size(), 0u);
    EXPECT_EQ(count.Spec(), generator.CountSpec());

    EXPECT_TRUE(capture.Warnings().empty());
}

TEST(FromReader, CheckpointExceptionCancelsAndJoins) {
    const std::string path = write_smiles("checkpoint", numbered_records(10000));
    const MorganGenerator generator;
    io::Reader reader = io::read(path);
    chem::detail::ReaderProducer producer(reader);
    int calls = 0;
    const chem::detail::Checkpoint checkpoint = [&calls] {
        if (++calls == 2) {
            throw std::domain_error("cancelled");
        }
    };

    const auto start = std::chrono::steady_clock::now();
    EXPECT_THROW((void)detail::dense_batch_from_producer(
                     producer, generator, options(8, 256, OnError::SKIP), checkpoint),
                 std::domain_error);
    EXPECT_LT(std::chrono::steady_clock::now() - start, std::chrono::seconds(5));
    EXPECT_EQ(calls, 2);
}

TEST(FromReader, ProducerExceptionIsRethrownUnderSkip) {
    const MorganGenerator generator;
    ThrowingProducer producer(3);
    try {
        (void)detail::dense_batch_from_producer(producer, generator, options(4, 1, OnError::SKIP),
                                                {});
        ADD_FAILURE() << "the producer's exception was swallowed under SKIP";
    } catch (const std::invalid_argument& error) {
        EXPECT_STREQ(error.what(), "producer failed");
    }
}

TEST(FromReader, RaiseReportsAnUnreadableRecordReadJustBeforeAProducerError) {
    // Records 0 to 2 fill part of the first four-record chunk when the producer throws, so
    // the failed record 1 is reported only if that partial chunk is still collected.
    constexpr std::uint64_t UNREADABLE_RECORD = 1;
    constexpr std::uint64_t PRODUCER_FAILS_AT = 3;
    const MorganGenerator generator;

    ThrowingProducer raising(PRODUCER_FAILS_AT, UNREADABLE_RECORD);
    try {
        (void)detail::dense_batch_from_producer(raising, generator, options(2, 4, OnError::RAISE),
                                                {});
        ADD_FAILURE() << "expected BuildError";
    } catch (const BuildError& error) {
        EXPECT_EQ(error.RecordIndex(), UNREADABLE_RECORD);
    } catch (const std::invalid_argument& error) {
        ADD_FAILURE() << "the producer's error surfaced: " << error.what();
    }

    ThrowingProducer skipping(PRODUCER_FAILS_AT, UNREADABLE_RECORD);
    try {
        (void)detail::dense_batch_from_producer(skipping, generator, options(2, 4, OnError::SKIP),
                                                {});
        ADD_FAILURE() << "the producer's exception was swallowed under SKIP";
    } catch (const std::invalid_argument& error) {
        EXPECT_STREQ(error.what(), "producer failed");
    }
}

TEST(FromReader, RaiseReportsTheLowestFailingRecordBeforeAProducerError) {
    // With 4 threads and two-record chunks the reader may read 12 chunks before the first
    // append (CHUNKS_AHEAD_PER_THREAD in build_pipeline.cpp, times the threads), so it
    // reaches the producer's failure at record 20 while record 3 is still computing.
    // Record 3 fails only once the producer has thrown, so the producer's error is always
    // stored first.
    constexpr std::uint64_t FAILING_RECORD = 3;
    constexpr std::uint64_t PRODUCER_FAILS_AT = 20;
    constexpr int RUNS = 50;

    for (int run = 0; run < RUNS; ++run) {
        ThrowingProducer producer(PRODUCER_FAILS_AT);
        const chem::detail::RecordSource produced = chem::detail::producer_source(producer);
        std::mutex mutex;
        std::condition_variable thrown_cv;
        bool thrown = false;
        bool timed_out = false;
        const chem::detail::RecordSource source = [&](chem::detail::PipelineRecord& record) {
            try {
                return produced(record);
            } catch (...) {
                {
                    const std::scoped_lock lock(mutex);
                    thrown = true;
                }
                thrown_cv.notify_all();
                throw;
            }
        };
        const std::function<std::uint64_t(const OEChem::OEMolBase&)> compute =
            [&](const OEChem::OEMolBase& mol) -> std::uint64_t {
            const std::uint64_t index = std::stoull(mol.GetTitle());
            if (index == FAILING_RECORD) {
                std::unique_lock lock(mutex);
                // A timeout means the producer never threw, so the record failure that
                // follows would not test the ordering; the test checks for it below.
                timed_out =
                    !thrown_cv.wait_for(lock, std::chrono::seconds(10), [&] { return thrown; });
                throw std::runtime_error("bad molecule");
            }
            return index;
        };
        const std::function<void(std::vector<std::uint64_t>&&,
                                 const chem::detail::IdentityColumns&)>
            append = [](std::vector<std::uint64_t>&& /*rows*/,
                        const chem::detail::IdentityColumns& /*identity*/) {};

        chem::detail::TypedChunkProcessor<std::uint64_t> processor(compute, append);
        try {
            chem::detail::run_chunks(source, processor, options(4, 2, OnError::RAISE), {}, "test");
            ADD_FAILURE() << "run " << run << ": expected BuildError";
        } catch (const BuildError& error) {
            EXPECT_EQ(error.RecordIndex(), FAILING_RECORD) << "run " << run;
        } catch (const std::invalid_argument& error) {
            ADD_FAILURE() << "run " << run << ": the producer's error surfaced: " << error.what();
            break;
        }
        if (timed_out) {
            ADD_FAILURE() << "run " << run << ": the producer never threw before record "
                          << FAILING_RECORD << " failed";
            break;
        }
    }
}

TEST(FromReader, RaiseReportsTheLowestFailingRecordBeforeAWorkerError) {
    // A worker throws outside any record's compute while it holds chunk 5, and record 3
    // in chunk 1 fails only after that, so the worker's error is always stored first.
    constexpr std::uint64_t FAILING_RECORD = 3;
    constexpr std::uint64_t FAILING_CHUNK = 5;
    constexpr std::size_t RECORDS = 24;
    constexpr int RUNS = 50;

    std::vector<std::unique_ptr<OEChem::OEMolBase>> owned;
    std::vector<const OEChem::OEMolBase*> mols;
    for (std::size_t i = 0; i < RECORDS; ++i) {
        std::unique_ptr<OEChem::OEMolBase> mol(OEChem::OENewMolBase());
        OEChem::OESmilesToMol(*mol, "CCO");
        mol->SetTitle(std::to_string(i));
        mols.push_back(mol.get());
        owned.push_back(std::move(mol));
    }

    struct Signal {
        std::mutex mutex;
        std::condition_variable cv;
        bool raised = false;
        bool timed_out = false;
    };
    // Throws for one chunk as a failing worker would, and computes the others as usual.
    class FailingProcessor final : public chem::detail::ChunkProcessor {
    public:
        FailingProcessor(const chem::detail::ChunkProcessor& inner, Signal& signal)
            : inner_(inner), signal_(signal) {}
        void Compute(chem::detail::Chunk& chunk, bool stop_at_first_failure) const override {
            if (chunk.number == FAILING_CHUNK) {
                {
                    const std::scoped_lock lock(signal_.mutex);
                    signal_.raised = true;
                }
                signal_.cv.notify_all();
                throw std::logic_error("worker failed");
            }
            inner_.Compute(chunk, stop_at_first_failure);
        }
        void Append(chem::detail::Chunk& /*chunk*/) override {}

    private:
        const chem::detail::ChunkProcessor& inner_;
        Signal& signal_;
    };

    for (int run = 0; run < RUNS; ++run) {
        Signal signal;
        const std::function<std::uint64_t(const OEChem::OEMolBase&)> compute =
            [&signal](const OEChem::OEMolBase& mol) -> std::uint64_t {
            const std::uint64_t index = std::stoull(mol.GetTitle());
            if (index == FAILING_RECORD) {
                std::unique_lock lock(signal.mutex);
                // A timeout means the worker never threw, so the record failure that
                // follows would not test the ordering; the test checks for it below.
                signal.timed_out = !signal.cv.wait_for(lock, std::chrono::seconds(10),
                                                       [&] { return signal.raised; });
                throw std::runtime_error("bad molecule");
            }
            return index;
        };
        const std::function<void(std::vector<std::uint64_t>&&,
                                 const chem::detail::IdentityColumns&)>
            append = [](std::vector<std::uint64_t>&& /*rows*/,
                        const chem::detail::IdentityColumns& /*identity*/) {};
        const chem::detail::TypedChunkProcessor<std::uint64_t> inner(compute, append);
        FailingProcessor processor(inner, signal);

        try {
            chem::detail::run_chunks(chem::detail::molecule_list_source(mols), processor,
                                     options(4, 2, OnError::RAISE), {}, "test");
            ADD_FAILURE() << "run " << run << ": expected BuildError";
        } catch (const BuildError& error) {
            EXPECT_EQ(error.RecordIndex(), FAILING_RECORD) << "run " << run;
        } catch (const std::logic_error& error) {
            ADD_FAILURE() << "run " << run << ": the worker's error surfaced: " << error.what();
            break;
        }
        if (signal.timed_out) {
            ADD_FAILURE() << "run " << run << ": the worker never threw before record "
                          << FAILING_RECORD << " failed";
            break;
        }
    }
}

TEST(FromReader, PartlyConsumedReaderContinuesItsIndices) {
    const std::string path = write_smiles("partly", numbered_records(6));
    const MorganGenerator generator;
    io::Reader reader = io::read(path);
    OEChem::OEGraphMol first;
    ASSERT_TRUE(reader.ReadInto(first));

    const Batch batch =
        Batch::FromReader(std::move(reader), generator, options(2, 2, OnError::SKIP));

    EXPECT_EQ(batch.RecordIndices(), iota_indices(1, 5));
    EXPECT_EQ(batch.Titles(), (std::vector<std::string>{"mol1", "mol2", "mol3", "mol4", "mol5"}));
}

TEST(FromReader, LaterChunksRunWhileAnEarlyChunkIsSlow) {
    // With 2 threads and one-record chunks the reader may run WINDOW chunks ahead of the
    // appends (CHUNKS_AHEAD_PER_THREAD in build_pipeline.cpp, times the threads). Record
    // 0 holds its worker until the other worker has computed the rest of that window,
    // which a narrower window would never let the reader queue.
    constexpr std::size_t THREADS = 2;
    constexpr std::size_t WINDOW = 6;
    constexpr std::size_t RECORDS = WINDOW + 4;

    std::vector<std::unique_ptr<OEChem::OEMolBase>> owned;
    std::vector<const OEChem::OEMolBase*> mols;
    for (std::size_t i = 0; i < RECORDS; ++i) {
        std::unique_ptr<OEChem::OEMolBase> mol(OEChem::OENewMolBase());
        OEChem::OESmilesToMol(*mol, "CCO");
        mol->SetTitle(std::to_string(i));
        mols.push_back(mol.get());
        owned.push_back(std::move(mol));
    }
    const chem::detail::RecordSource list = chem::detail::molecule_list_source(mols);
    std::atomic<std::size_t> reads{0};
    const chem::detail::RecordSource counted = [&list,
                                                &reads](chem::detail::PipelineRecord& record) {
        const bool more = list(record);
        if (more) {
            ++reads;
        }
        return more;
    };

    std::mutex mutex;
    std::condition_variable computed_cv;
    std::size_t computed = 0;
    bool window_computed = false;
    std::size_t reads_while_pending = 0;
    const std::function<std::uint64_t(const OEChem::OEMolBase&)> compute =
        [&](const OEChem::OEMolBase& mol) -> std::uint64_t {
        const std::uint64_t index = std::stoull(mol.GetTitle());
        std::unique_lock lock(mutex);
        if (index == 0) {
            // The timeout only ends the test when the window is too narrow.
            window_computed = computed_cv.wait_for(lock, std::chrono::seconds(10),
                                                   [&] { return computed >= WINDOW - 1; });
            reads_while_pending = reads.load();
        } else {
            ++computed;
            computed_cv.notify_all();
        }
        return index;
    };
    std::vector<std::uint64_t> appended;
    const std::function<void(std::vector<std::uint64_t>&&, const chem::detail::IdentityColumns&)>
        append = [&appended](std::vector<std::uint64_t>&& rows,
                             const chem::detail::IdentityColumns& /*identity*/) {
            appended.insert(appended.end(), rows.begin(), rows.end());
        };

    chem::detail::TypedChunkProcessor<std::uint64_t> processor(compute, append);
    chem::detail::run_chunks(counted, processor, options(THREADS, 1, OnError::RAISE), {}, "test");

    EXPECT_TRUE(window_computed);
    // Chunk WINDOW - 1 was computed, so it was read; the window kept chunk WINDOW out.
    EXPECT_EQ(reads_while_pending, WINDOW);
    EXPECT_EQ(appended, iota_indices(0, RECORDS));
}

TEST(FromReader, TimedCheckpointRunsWhileTheCollectorWaits) {
    // Record 0 holds its worker until the checkpoint has run three times. The collector
    // needs record 0 first, so each call is a timed wake-up of its wait, not a call made
    // between chunks.
    constexpr int REQUIRED_CALLS = 3;
    constexpr std::size_t RECORDS = 2;

    std::vector<std::unique_ptr<OEChem::OEMolBase>> owned;
    std::vector<const OEChem::OEMolBase*> mols;
    for (std::size_t i = 0; i < RECORDS; ++i) {
        std::unique_ptr<OEChem::OEMolBase> mol(OEChem::OENewMolBase());
        OEChem::OESmilesToMol(*mol, "CCO");
        mol->SetTitle(std::to_string(i));
        mols.push_back(mol.get());
        owned.push_back(std::move(mol));
    }
    const chem::detail::RecordSource list = chem::detail::molecule_list_source(mols);

    std::mutex mutex;
    std::condition_variable calls_cv;
    int calls = 0;
    bool reached = false;
    int calls_when_released = 0;
    const chem::detail::Checkpoint checkpoint = [&] {
        const std::scoped_lock lock(mutex);
        ++calls;
        calls_cv.notify_all();
    };
    const std::function<std::uint64_t(const OEChem::OEMolBase&)> compute =
        [&](const OEChem::OEMolBase& mol) -> std::uint64_t {
        const std::uint64_t index = std::stoull(mol.GetTitle());
        if (index == 0) {
            std::unique_lock lock(mutex);
            // The timeout only ends the test when the checkpoint never fires.
            reached = calls_cv.wait_for(lock, std::chrono::seconds(10),
                                        [&] { return calls >= REQUIRED_CALLS; });
            calls_when_released = calls;
        }
        return index;
    };
    std::vector<std::uint64_t> appended;
    const std::function<void(std::vector<std::uint64_t>&&, const chem::detail::IdentityColumns&)>
        append = [&appended](std::vector<std::uint64_t>&& rows,
                             const chem::detail::IdentityColumns& /*identity*/) {
            appended.insert(appended.end(), rows.begin(), rows.end());
        };

    chem::detail::TypedChunkProcessor<std::uint64_t> processor(compute, append);
    chem::detail::run_chunks(list, processor, options(2, 1, OnError::RAISE), checkpoint, "test");

    EXPECT_TRUE(reached);
    EXPECT_GE(calls_when_released, REQUIRED_CALLS);
    EXPECT_EQ(appended, iota_indices(0, RECORDS));
}

/// Collects the values a pipeline appends, with their record indices.
struct CollectedValues {
    std::vector<std::uint64_t> values;
    std::vector<std::uint64_t> record_indices;
};

/// Run the pipeline as under an unsafe pool mode over \p producer, whose molecules are titled
/// with their record index. The row of a molecule is that index, and record \p bad_record
/// fails. Checks that nothing runs on another thread.
void run_titles_on_calling_thread(chem::detail::RecordProducer& producer, OnError on_error,
                                  std::uint64_t bad_record,
                                  const chem::detail::Checkpoint& checkpoint,
                                  CollectedValues& collected) {
    const std::thread::id caller = std::this_thread::get_id();
    const std::function<std::uint64_t(const OEChem::OEMolBase&)> compute =
        [&](const OEChem::OEMolBase& mol) {
            EXPECT_EQ(std::this_thread::get_id(), caller);
            const std::uint64_t index = std::stoull(mol.GetTitle());
            if (index == bad_record) {
                throw std::runtime_error("bad molecule");
            }
            return index;
        };
    const std::function<void(std::vector<std::uint64_t>&&, const chem::detail::IdentityColumns&)>
        append =
            [&](std::vector<std::uint64_t>&& rows, const chem::detail::IdentityColumns& identity) {
                collected.values.insert(collected.values.end(), rows.begin(), rows.end());
                collected.record_indices.insert(collected.record_indices.end(),
                                                identity.record_indices.begin(),
                                                identity.record_indices.end());
            };
    chem::detail::TypedChunkProcessor<std::uint64_t> processor(compute, append);
    chem::detail::run_chunks_in_pool_mode(OESystem::OEMemPoolMode::UnboundedCache,
                                          chem::detail::producer_source(producer), processor,
                                          options(4, 2, on_error), checkpoint, "test");
}

constexpr std::uint64_t NO_RECORD = 1000;

TEST(FromReaderOnCallingThread, SkipLeavesAGapAndRethrowsTheProducersError) {
    ThrowingProducer producer(9, 5);
    int checkpoints = 0;
    CollectedValues collected;
    EXPECT_THROW(run_titles_on_calling_thread(
                     producer, OnError::SKIP, 3, [&checkpoints] { ++checkpoints; }, collected),
                 std::invalid_argument);

    const std::vector<std::uint64_t> expected{0, 1, 2, 4, 6, 7, 8};
    EXPECT_EQ(collected.values, expected);
    EXPECT_EQ(collected.record_indices, expected);
    EXPECT_EQ(checkpoints, 9);
}

TEST(FromReaderOnCallingThread, RaiseReportsAFailedRecordBeforeAProducerError) {
    ThrowingProducer producer(4);
    CollectedValues collected;
    try {
        run_titles_on_calling_thread(producer, OnError::RAISE, 3, {}, collected);
        ADD_FAILURE() << "expected BuildError";
    } catch (const BuildError& error) {
        EXPECT_EQ(error.RecordIndex(), 3u);
        EXPECT_STREQ(error.what(), "test: record 3 failed: bad molecule");
    }
    EXPECT_EQ(collected.values, iota_indices(0, 3));
}

TEST(FromReaderOnCallingThread, CheckpointExceptionStopsTheBuild) {
    ThrowingProducer producer(NO_RECORD);
    CollectedValues collected;
    int calls = 0;
    EXPECT_THROW(run_titles_on_calling_thread(
                     producer, OnError::SKIP, NO_RECORD,
                     [&calls] {
                         if (++calls == 2) {
                             throw std::runtime_error("stop");
                         }
                     },
                     collected),
                 std::runtime_error);
    EXPECT_EQ(collected.values, iota_indices(0, 2));
}

TEST(FromReaderPoolMode, OnlyASafePoolUsesWorkers) {
    const std::thread::id caller = std::this_thread::get_id();
    const OEChem::OEGraphMol empty;
    const OEChem::OEMolBase& mol = empty;
    const std::vector<const OEChem::OEMolBase*> mols{&mol, &mol, &mol};
    // Every combination of the bits OEMemPoolMode names.
    for (unsigned int mode = 0; mode < 64; ++mode) {
        const bool safe = (mode & OESystem::OEMemPoolMode::Mutexed) != 0u ||
                          (mode & OESystem::OEMemPoolMode::ThreadLocal) != 0u;
        // The build has at most one worker, so the compute function needs no lock.
        std::set<std::thread::id> computed_on;
        const std::function<std::uint64_t(const OEChem::OEMolBase&)> compute =
            [&computed_on](const OEChem::OEMolBase&) {
                computed_on.insert(std::this_thread::get_id());
                return std::uint64_t{0};
            };
        std::size_t rows = 0;
        const std::function<void(std::vector<std::uint64_t>&&,
                                 const chem::detail::IdentityColumns&)>
            append = [&rows](std::vector<std::uint64_t>&& added,
                             const chem::detail::IdentityColumns& /*identity*/) {
                rows += added.size();
            };
        chem::detail::TypedChunkProcessor<std::uint64_t> processor(compute, append);
        chem::detail::run_chunks_in_pool_mode(mode, chem::detail::molecule_list_source(mols),
                                              processor, options(1, 1, OnError::RAISE), {}, "test");
        EXPECT_EQ(rows, mols.size()) << mode;
        ASSERT_EQ(computed_on.size(), 1u) << mode;
        EXPECT_EQ(*computed_on.begin() != caller, safe) << mode;
    }
}

/// Build every kind of batch from the file at \p path. \returns The threads that computed
/// the rows.
std::set<std::thread::id> threads_of_every_build(const std::string& path) {
    const ThreadRecordingGenerator generator;
    const auto build = options(4, 1, OnError::RAISE);
    std::size_t rows = 0;
    rows += Batch::FromReader(io::read(path), generator, build).Size();
    rows += SparseBatch::FromReader(io::read(path), generator, build).Size();
    rows += CountBatch::FromReader(io::read(path), generator, build).Size();
    rows += CountBatch::FromReader(io::read(path), generator, build, CountForm::UNFOLDED).Size();
    rows += CountBatch64::FromReader(io::read(path), generator, build).Size();
    EXPECT_EQ(rows, 5u * 200u);
    return generator.Threads();
}

TEST(FromReaderPoolMode, BuildsRunOnWorkersUnderTheDefaultPool) {
    const std::string path = write_smiles("default_pool", numbered_records(200));
    const auto threads = threads_of_every_build(path);
    EXPECT_EQ(threads.count(std::this_thread::get_id()), 0u);
    EXPECT_FALSE(threads.empty());
}

// A process may set the pool mode once, so this runs in a child, which the threadsafe style
// starts anew at this test.
TEST(FromReaderPoolModeDeathTest, BuildsStayOnTheCallingThreadUnderAnUnsafePool) {
    GTEST_FLAG_SET(death_test_style, "threadsafe");
    const std::string path = write_smiles("unsafe_pool", numbered_records(200));
    EXPECT_EXIT(
        {
            OESystem::OESetMemPoolMode(OESystem::OEMemPoolMode::UnboundedCache);
            const std::set<std::thread::id> caller{std::this_thread::get_id()};
            std::exit(threads_of_every_build(path) == caller ? 0 : 1);
        },
        ::testing::ExitedWithCode(0), "");
}

TEST(FromReader, ZeroHardwareConcurrencyUsesOneThread) {
    const ScopedHardwareConcurrency zero([]() -> unsigned { return 0; });
    EXPECT_EQ(chem::detail::resolve_thread_count(0), 1u);
    EXPECT_EQ(chem::detail::resolve_thread_count(3), 3u);

    const std::string path = write_smiles("zero_concurrency", numbered_records(40));
    const ThreadRecordingGenerator generator;
    const Batch batch = Batch::FromReader(io::read(path), generator, options(0, 4, OnError::SKIP));

    EXPECT_EQ(batch.Size(), 40u);
    EXPECT_EQ(generator.Threads().size(), 1u);
}

} // namespace vallis::chem::fingerprint::test
