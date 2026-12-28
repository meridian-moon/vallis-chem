#include <gtest/gtest.h>

#include "vallis/chem/build.h"
#include "vallis/chem/descriptor/atom_batch.h"
#include "vallis/chem/descriptor/batch.h"
#include "vallis/chem/descriptor/calculator.h"
#include "vallis/chem/descriptor/kallisto.h"
#include "vallis/chem/descriptor/row.h"
#include "vallis/chem/descriptor/schema.h"
#include "vallis/chem/descriptor/source.h"
#include "vallis/chem/io/format_handler.h"
#include "vallis/chem/io/mol_range.h"
#include "vallis/chem/io/read.h"
#include "vallis/chem/io/read_status.h"

#include <oechem.h>
#include <oesystem.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace vallis::chem::descriptor::test {
namespace {

/// A source with no records at all.
class EmptySource : public io::Source {
public:
    bool Next(OEChem::OEGraphMol& /*mol*/) override { return false; }
    io::ReadResult TryNext(OEChem::OEMolBase& mol) override {
        mol.Clear();
        return io::read_end();
    }
};

io::Reader empty_reader() { return io::Reader(std::make_unique<EmptySource>()); }

BuildOptions options(std::size_t threads, std::size_t chunk_size) {
    BuildOptions result;
    result.threads = threads;
    result.chunk_size = chunk_size;
    return result;
}

/// Read every molecule of a file into owned molecules, for the vector overloads.
std::vector<OEChem::OEGraphMol> read_all(const std::string& path) {
    std::vector<OEChem::OEGraphMol> mols;
    for (auto& mol : io::read(path)) {
        mols.emplace_back(mol);
    }
    return mols;
}

// OEGraphMol is a handle, not an OEMolBase; its conversion gives the molecule it holds.
std::vector<const OEChem::OEMolBase*> pointers(std::vector<OEChem::OEGraphMol>& mols) {
    std::vector<const OEChem::OEMolBase*> result;
    result.reserve(mols.size());
    for (auto& mol : mols) {
        const OEChem::OEMolBase& base = mol;
        result.push_back(&base);
    }
    return result;
}

/// A three-carbon chain with 3D coordinates, which kallisto describes.
OEChem::OEGraphMol chain_3d(const std::string& title) {
    OEChem::OEGraphMol mol;
    std::array<OEChem::OEAtomBase*, 3> atoms{mol.NewAtom(6), mol.NewAtom(6), mol.NewAtom(6)};
    mol.NewBond(atoms[0], atoms[1], 1);
    mol.NewBond(atoms[1], atoms[2], 1);
    for (std::size_t i = 0; i < atoms.size(); ++i) {
        const std::array<double, 3> xyz{1.5 * static_cast<double>(i), 0.0, 0.0};
        mol.SetCoords(atoms[i], xyz.data());
    }
    mol.SetDimension(3);
    mol.SetTitle(title);
    return mol;
}

/// A molecule without 3D coordinates, which kallisto leaves with an empty segment.
OEChem::OEGraphMol flat(const std::string& smiles, const std::string& title) {
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, smiles);
    mol.SetTitle(title);
    return mol;
}

std::string write_sdf(const std::string& name, const std::vector<OEChem::OEGraphMol>& mols) {
    const std::string path = ::testing::TempDir() + "vallis_calculate_from_reader_" + name + ".sdf";
    OEChem::oemolostream out(path);
    for (auto mol : mols) {
        OEChem::OEWriteMolecule(out, mol);
    }
    out.close();
    return path;
}

/// A one-column source that throws for any molecule with a nitrogen atom.
class NitrogenRejectingSource : public Source {
public:
    NitrogenRejectingSource() {
        SchemaBuilder builder;
        builder.Add(descriptor::Definition{"Constant", ValueKind::FLOAT});
        schema_ = builder.Build();
    }
    std::shared_ptr<const descriptor::Schema> Schema() const override { return schema_; }
    Row Compute(const OEChem::OEMolBase& mol) const override {
        for (OESystem::OEIter<const OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            if (atom->GetAtomicNum() == 7) {
                throw std::runtime_error("nitrogen rejected");
            }
        }
        return RowBuilder(schema_).Build();
    }

private:
    std::shared_ptr<const descriptor::Schema> schema_;
};

/// A one-column source that records which threads compute rows.
class ThreadRecordingSource : public Source {
public:
    ThreadRecordingSource() {
        SchemaBuilder builder;
        builder.Add(descriptor::Definition{"Constant", ValueKind::FLOAT});
        schema_ = builder.Build();
    }
    std::shared_ptr<const descriptor::Schema> Schema() const override { return schema_; }
    Row Compute(const OEChem::OEMolBase& /*mol*/) const override {
        {
            const std::scoped_lock lock(mutex_);
            threads_.insert(std::this_thread::get_id());
        }
        return RowBuilder(schema_).Build();
    }

    std::set<std::thread::id> Threads() const {
        const std::scoped_lock lock(mutex_);
        return threads_;
    }

private:
    std::shared_ptr<const descriptor::Schema> schema_;
    mutable std::mutex mutex_;
    mutable std::set<std::thread::id> threads_;
};

/// Build a batch from the file at \p path and one from its molecules. \returns The threads
/// that computed the rows.
std::set<std::thread::id> threads_of_both_builds(const std::string& path) {
    const auto source = std::make_shared<ThreadRecordingSource>();
    const Calculator calculator({SourceEntry(source)});
    auto mols = read_all(path);
    EXPECT_EQ(calculator.CalculateBatch(io::read(path), options(4, 1)).Size(), mols.size());
    EXPECT_EQ(calculator.CalculateBatch(pointers(mols), options(4, 1)).Size(), mols.size());
    return source->Threads();
}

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

} // namespace

TEST(CalculateFromReader, MordredBatchMatchesVectorOverload) {
    const std::string path =
        write_sdf("mordred", {flat("CCO", "ethanol"), flat("c1ccccc1O", "phenol"),
                              flat("CC(=O)Nc1ccc(O)cc1", "paracetamol"),
                              flat("C1CCNCC1", "piperidine"), flat("c1ccncc1", "pyridine")});
    const Calculator calculator({SourceEntry(std::make_shared<MordredSource>())});

    auto mols = read_all(path);
    const Batch expected = calculator.CalculateBatch(pointers(mols));
    const Batch batch = calculator.CalculateBatch(io::read(path), options(3, 2));

    EXPECT_EQ(batch, expected);
    EXPECT_EQ(batch.Titles(), (std::vector<std::string>{"ethanol", "phenol", "paracetamol",
                                                        "piperidine", "pyridine"}));
    EXPECT_EQ(batch.RecordIndices(), (std::vector<std::uint64_t>{0, 1, 2, 3, 4}));
}

TEST(CalculateFromReader, AtomBatchFromReaderKeepsEmptySegments) {
    const std::string path =
        write_sdf("atoms", {chain_3d("first"), flat("CC", "flat"), chain_3d("third")});
    const KallistoAtomSource atom_source;
    const KallistoBondSource bond_source;

    const AtomBatch atoms = atom_source.CalculateBatch(io::read(path), options(2, 1));
    ASSERT_EQ(atoms.Size(), 3u);
    EXPECT_EQ(atoms.SegmentAtomCount(0), 3u);
    EXPECT_EQ(atoms.SegmentAtomCount(1), 0u);
    EXPECT_EQ(atoms.SegmentAtomCount(2), 3u);
    EXPECT_EQ(atoms.Titles(), (std::vector<std::string>{"first", "flat", "third"}));
    EXPECT_EQ(atoms.RecordIndices(), (std::vector<std::uint64_t>{0, 1, 2}));

    const BondBatch bonds = bond_source.CalculateBatch(io::read(path), options(2, 1));
    ASSERT_EQ(bonds.Size(), 3u);
    EXPECT_EQ(bonds.SegmentBondCount(1), 0u);
    EXPECT_EQ(bonds.Titles(), (std::vector<std::string>{"first", "flat", "third"}));
    EXPECT_EQ(bonds.RecordIndices(), (std::vector<std::uint64_t>{0, 1, 2}));

    // The vector overloads build the same segments from the same molecules.
    auto mols = read_all(path);
    const AtomBatch from_vector = atom_source.CalculateBatch(pointers(mols));
    ASSERT_EQ(from_vector.Size(), atoms.Size());
    for (std::size_t molecule = 0; molecule < atoms.Size(); ++molecule) {
        EXPECT_EQ(from_vector.SegmentAtomCount(molecule), atoms.SegmentAtomCount(molecule));
    }
    EXPECT_EQ(from_vector.Identity(), atoms.Identity());
    for (std::size_t column = 0; column < atoms.Schema().Size(); ++column) {
        const auto* expected =
            reinterpret_cast<const double*>(from_vector.ColumnDataAddress(column));
        const auto* actual = reinterpret_cast<const double*>(atoms.ColumnDataAddress(column));
        for (std::size_t atom = 0; atom < atoms.AtomCount(); ++atom) {
            EXPECT_EQ(actual[atom], expected[atom]) << "column " << column << " atom " << atom;
        }
    }
}

TEST(CalculateFromReaderPoolMode, BuildsRunOnWorkersUnderTheDefaultPool) {
    const std::string path =
        write_sdf("default_pool", std::vector<OEChem::OEGraphMol>(200, flat("CCO", "ethanol")));
    const auto threads = threads_of_both_builds(path);
    EXPECT_EQ(threads.count(std::this_thread::get_id()), 0u);
    EXPECT_FALSE(threads.empty());
}

// A process may set the pool mode once, so this runs in a child, which the threadsafe style
// starts anew at this test.
TEST(CalculateFromReaderPoolModeDeathTest, BuildsStayOnTheCallingThreadUnderAnUnsafePool) {
    GTEST_FLAG_SET(death_test_style, "threadsafe");
    const std::string path =
        write_sdf("unsafe_pool", std::vector<OEChem::OEGraphMol>(200, flat("CCO", "ethanol")));
    EXPECT_EXIT(
        {
            OESystem::OESetMemPoolMode(OESystem::OEMemPoolMode::UnboundedCache);
            const std::set<std::thread::id> caller{std::this_thread::get_id()};
            std::exit(threads_of_both_builds(path) == caller ? 0 : 1);
        },
        ::testing::ExitedWithCode(0), "");
}

TEST(CalculateFromReader, EmptyInputKeepsTheSchema) {
    const Calculator calculator({SourceEntry(std::make_shared<MordredSource>())});
    const Batch batch = calculator.CalculateBatch(empty_reader());
    EXPECT_EQ(batch.Size(), 0u);
    EXPECT_EQ(&batch.Schema(), &calculator.Schema());
}

TEST(CalculateFromReader, EmptyInputGivesEmptyAtomAndBondBatches) {
    const KallistoAtomSource atom_source;
    const AtomBatch atoms = atom_source.CalculateBatch(empty_reader());
    EXPECT_EQ(atoms.Size(), 0u);
    EXPECT_EQ(atoms.AtomCount(), 0u);
    EXPECT_EQ(&atoms.Schema(), atom_source.Schema().get());

    const KallistoBondSource bond_source;
    const BondBatch bonds = bond_source.CalculateBatch(empty_reader());
    EXPECT_EQ(bonds.Size(), 0u);
    EXPECT_EQ(bonds.BondCount(), 0u);
    EXPECT_EQ(&bonds.Schema(), bond_source.Schema().get());
}

// The vector overloads run through the pipeline with its default OnError::SKIP: a
// molecule whose computation throws is left out and leaves a gap, where it used to
// propagate the exception.
TEST(CalculateFromReader, VectorOverloadSkipsAFailingMolecule) {
    const Calculator calculator({SourceEntry(std::make_shared<NitrogenRejectingSource>())});
    std::vector<OEChem::OEGraphMol> mols{flat("CCO", "ethanol"), flat("CCN", "ethylamine"),
                                         flat("CCC", "propane")};

    const ScopedWarningCapture capture;
    const Batch batch = calculator.CalculateBatch(pointers(mols));

    EXPECT_EQ(batch.RecordIndices(), (std::vector<std::uint64_t>{0, 2}));
    EXPECT_EQ(batch.Titles(), (std::vector<std::string>{"ethanol", "propane"}));
    EXPECT_EQ(capture.Warnings(),
              (std::vector<std::string>{"descriptor: 1 of 3 records were skipped (first: "
                                        "nitrogen rejected at record 1)"}));
}

TEST(Calculator, VectorOverloadHonoursRaise) {
    const Calculator calculator({SourceEntry(std::make_shared<NitrogenRejectingSource>())});
    std::vector<OEChem::OEGraphMol> mols{flat("CCO", "ethanol"), flat("CCN", "ethylamine"),
                                         flat("CCC", "propane")};
    const std::vector<const OEChem::OEMolBase*> list = pointers(mols);

    BuildOptions raise = options(2, 1);
    raise.on_error = OnError::RAISE;
    try {
        (void)calculator.CalculateBatch(list, raise);
        FAIL() << "expected BuildError";
    } catch (const BuildError& error) {
        EXPECT_EQ(error.RecordIndex(), 1u);
        EXPECT_NE(std::string(error.what()).find("nitrogen rejected"), std::string::npos)
            << error.what();
    }

    const ScopedWarningCapture capture;
    const Batch batch = calculator.CalculateBatch(list, BuildOptions{});
    EXPECT_EQ(batch.Size(), list.size() - 1);
    EXPECT_EQ(batch.RecordIndices(), (std::vector<std::uint64_t>{0, 2}));
}

// Kallisto leaves an ineligible molecule with an empty segment instead of throwing, so no
// molecule fails under RAISE. A zero chunk size, which only the pipeline rejects, shows
// that the options reach it; the one-argument form picks its own and builds.
TEST(KallistoAtomSource, VectorOverloadPassesItsOptions) {
    const KallistoAtomSource source;
    std::vector<OEChem::OEGraphMol> mols{chain_3d("a"), chain_3d("b")};
    const std::vector<const OEChem::OEMolBase*> list = pointers(mols);

    EXPECT_EQ(source.CalculateBatch(list).Size(), list.size());
    try {
        (void)source.CalculateBatch(list, options(2, 0));
        FAIL() << "expected the pipeline to reject a zero chunk size";
    } catch (const std::invalid_argument& error) {
        EXPECT_STREQ(error.what(), "BuildOptions.chunk_size must be positive.");
    }
}

TEST(KallistoBondSource, VectorOverloadPassesItsOptions) {
    const KallistoBondSource source;
    std::vector<OEChem::OEGraphMol> mols{chain_3d("a"), chain_3d("b")};
    const std::vector<const OEChem::OEMolBase*> list = pointers(mols);

    EXPECT_EQ(source.CalculateBatch(list).Size(), list.size());
    try {
        (void)source.CalculateBatch(list, options(2, 0));
        FAIL() << "expected the pipeline to reject a zero chunk size";
    } catch (const std::invalid_argument& error) {
        EXPECT_STREQ(error.what(), "BuildOptions.chunk_size must be positive.");
    }
}

TEST(KallistoBondBatch, VectorOverloadPassesItsOptions) {
    std::vector<OEChem::OEGraphMol> mols{chain_3d("a"), chain_3d("b")};
    const std::vector<const OEChem::OEMolBase*> list = pointers(mols);

    EXPECT_EQ(kallisto_bond_batch(list).Size(), list.size());
    try {
        (void)kallisto_bond_batch(list, options(2, 0));
        FAIL() << "expected the pipeline to reject a zero chunk size";
    } catch (const std::invalid_argument& error) {
        EXPECT_STREQ(error.what(), "BuildOptions.chunk_size must be positive.");
    }
}

} // namespace vallis::chem::descriptor::test
