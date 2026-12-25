#include "vallis/chem/io/maestro_reader.h"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <istream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <variant>
#include <vector>

#include "bounded_queue.h"
#include "converter.h"
#include "ct_reader.h"
#include "mol.h"
#include "streams.h"
#include "vallis/chem/io/exceptions.h"
#include "vallis/chem/io/oechem_config.h"

namespace vallis::chem::io {

namespace {

using maestro::detail::BoundedQueue;
using maestro::detail::Converter;
using maestro::detail::CtReader;

// The five conformer tests io's OEChem handler offers, by the same constants.
std::unique_ptr<OEChem::OEConfTestBase> make_conf_test(const unsigned int conf_test) {
    switch (conf_test) {
        case oechem::CONF_TEST_DEFAULT:
            return std::make_unique<OEChem::OEDefaultConfTest>();
        case oechem::CONF_TEST_OMEGA:
            return std::make_unique<OEChem::OEOmegaConfTest>();
        case oechem::CONF_TEST_ABSOLUTE:
            return std::make_unique<OEChem::OEAbsoluteConfTest>();
        case oechem::CONF_TEST_ISOMERIC:
            return std::make_unique<OEChem::OEIsomericConfTest>();
        case oechem::CONF_TEST_ABS_CANONICAL:
            return std::make_unique<OEChem::OEAbsCanonicalConfTest>();
        default:
            // ReaderConfig::SetConfTest refuses anything else, so this is unreachable
            // through the public API.
            throw std::invalid_argument("io: unknown conformer test " + std::to_string(conf_test));
    }
}

maestro::ReaderConfig with_at_least_one_thread(maestro::ReaderConfig config) {
    if (config.GetNumThreads() == 0) {
        config.SetNumThreads(1);
    }
    return config;
}

// An unopened oeifstream would otherwise read as an empty file.
std::shared_ptr<std::istream> open_input(OEPlatform::oeifstream& ifs) {
    if (ifs.fd() < 0) {
        throw FileError("io: cannot read Maestro input: the stream is not open");
    }
    return maestro::detail::make_input_stream(ifs);
}

} // namespace

struct MaestroReader::Impl {
    // A converted molecule, or the error that parsing or converting its CT block raised.
    // OEMol has no move constructor, so it travels through the queues by pointer.
    using Converted = std::variant<std::unique_ptr<OEChem::OEMol>, std::exception_ptr>;
    using InputItem = std::pair<std::uint64_t, maestro::detail::Mol>;
    using OutputItem = std::pair<std::uint64_t, Converted>;

    maestro::ReaderConfig config;
    // Null after Close, which releases the input.
    std::unique_ptr<CtReader> reader;
    Converter converter;
    std::unique_ptr<OEChem::OEConfTestBase> conf_test;
    OEChem::OEMol pending_mol;
    bool has_pending = false;
    // A CT block that failed during a grouped read's read-ahead. That read returns the
    // group it had built, and the next read rethrows this, so the error is reported
    // in file order, after every block before it.
    std::exception_ptr pending_error;
    maestro::detail::Mol maestro_buf;

    // Terminal-state latch for TryRead. Set when a RECORD_ERROR occurs; causes
    // subsequent TryRead calls to return END_OF_STREAM immediately without
    // consulting the underlying reader. The throwing/boolean Read path does
    // not consult this latch.
    bool failed = false;

    // Set by Close. Every later read reports end of input.
    bool closed = false;

    // With more than one thread: one producer parses CT blocks in file order into
    // input_queue, num_threads - 1 workers convert them into output_queue in any
    // order, and the caller's thread restores file order through reorder_buf.
    std::unique_ptr<BoundedQueue<InputItem>> input_queue;
    std::unique_ptr<BoundedQueue<OutputItem>> output_queue;
    std::thread producer;
    std::vector<std::thread> workers;
    std::atomic<bool> stopping{false};
    std::atomic<unsigned int> active_workers{0};
    std::map<std::uint64_t, Converted> reorder_buf;
    std::uint64_t next_seq = 0;

    Impl(const std::string& filename, const maestro::ReaderConfig& cfg)
        : config(with_at_least_one_thread(cfg)),
          reader(std::make_unique<CtReader>(filename)),
          converter(config.GetTags(), config.GetPerception()),
          conf_test(make_conf_test(config.GetConfTest())) {
        StartThreads();
    }

    Impl(OEPlatform::oeifstream& ifs, const maestro::ReaderConfig& cfg)
        : config(with_at_least_one_thread(cfg)),
          reader(std::make_unique<CtReader>(open_input(ifs))),
          converter(config.GetTags(), config.GetPerception()),
          conf_test(make_conf_test(config.GetConfTest())) {
        StartThreads();
    }

    // The threads use this object; it must not be destroyed while they run.
    ~Impl() { StopThreads(); }

    Impl(const Impl&) = delete;
    Impl& operator=(const Impl&) = delete;
    Impl(Impl&&) = delete;
    Impl& operator=(Impl&&) = delete;

    [[nodiscard]] bool Threaded() const { return config.GetNumThreads() > 1; }

    void StartThreads() {
        if (!Threaded()) return;
        // Twice the thread count keeps every worker busy without holding a large part
        // of the file in memory.
        const std::size_t capacity = 2 * static_cast<std::size_t>(config.GetNumThreads());
        input_queue = std::make_unique<BoundedQueue<InputItem>>(capacity);
        output_queue = std::make_unique<BoundedQueue<OutputItem>>(capacity);
        const unsigned int num_workers = config.GetNumThreads() - 1;
        active_workers = num_workers;
        try {
            producer = std::thread([this] { Produce(); });
            for (unsigned int i = 0; i < num_workers; ++i) {
                workers.emplace_back([this] { Work(); });
            }
        } catch (...) {
            // The destructor does not run for a constructor that throws, and a joinable
            // std::thread would terminate the process when destroyed.
            StopThreads();
            throw;
        }
    }

    // Shutdown works wherever each thread is blocked: Close wakes a producer waiting
    // for room in input_queue and a worker waiting for room in output_queue (their
    // Push fails), and a worker waiting for input (its Pop returns nothing). stopping
    // keeps the producer from parsing, and workers from converting, any further block.
    // A producer inside CtReader::Read finishes that one block first.
    void StopThreads() {
        stopping = true;
        if (input_queue) input_queue->Close();
        if (output_queue) output_queue->Close();
        if (producer.joinable()) producer.join();
        for (auto& worker : workers) {
            if (worker.joinable()) worker.join();
        }
    }

    // Stops the threads as the destructor does, then frees what they and the reads
    // held: the queued and reordered molecules, a read-ahead molecule or error, and
    // the input. The configuration and converter stay, so GetConfig still answers.
    void Close() noexcept {
        if (closed) return;
        closed = true;
        StopThreads();
        workers.clear();
        input_queue.reset();
        output_queue.reset();
        reorder_buf.clear();
        pending_error = nullptr;
        has_pending = false;
        pending_mol.Clear();
        reader.reset();
    }

    void Produce() {
        std::uint64_t seq = 0;
        try {
            maestro::detail::Mol buf;
            while (!stopping && reader->Read(buf)) {
                if (!input_queue->Push({seq++, std::move(buf)})) break;
                buf = maestro::detail::Mol{};
            }
        } catch (...) {
            // The error takes the failed block's place in file order, so the caller
            // gets every molecule before it first.
            output_queue->Push({seq, std::current_exception()});
        }
        input_queue->Close();
    }

    void Work() {
        const Converter local_converter(config.GetTags(), config.GetPerception());
        while (!stopping) {
            auto item = input_queue->Pop();
            if (!item) break;
            auto& [seq, maestro_mol] = *item;
            try {
                auto mol = std::make_unique<OEChem::OEMol>();
                local_converter.ConvertToOE(*mol, maestro_mol);
                output_queue->Push({seq, std::move(mol)});
            } catch (...) {
                output_queue->Push({seq, std::current_exception()});
            }
        }
        // The last worker out ends the output; the producer has closed the input by then.
        if (active_workers.fetch_sub(1) == 1) {
            output_queue->Close();
        }
    }

    // The next converted molecule in file order, or null at end of file.
    std::unique_ptr<OEChem::OEMol> NextThreaded() {
        while (true) {
            auto it = reorder_buf.find(next_seq);
            if (it != reorder_buf.end()) {
                Converted value = std::move(it->second);
                reorder_buf.erase(it);
                ++next_seq;
                return Unwrap(value);
            }
            auto item = output_queue->Pop();
            if (!item) return nullptr;
            if (item->first == next_seq) {
                ++next_seq;
                return Unwrap(item->second);
            }
            reorder_buf.emplace(item->first, std::move(item->second));
        }
    }

    static std::unique_ptr<OEChem::OEMol> Unwrap(Converted& value) {
        if (auto* error = std::get_if<std::exception_ptr>(&value)) {
            std::rethrow_exception(*error);
        }
        return std::move(std::get<std::unique_ptr<OEChem::OEMol>>(value));
    }

    // Reads the next CT block into mol. A template so that the copy out of the threaded
    // path assigns between the caller's concrete type and OEMol.
    template <typename MolType>
    bool NextBlock(MolType& mol) {
        if (Threaded()) {
            const auto next = NextThreaded();
            if (!next) return false;
            mol = *next;
            return true;
        }
        if (!reader->Read(maestro_buf)) return false;
        converter.ConvertToOE(mol, maestro_buf);
        return true;
    }

    void RethrowPendingError() {
        if (pending_error) {
            std::rethrow_exception(std::exchange(pending_error, nullptr));
        }
    }

    bool Read(OEChem::OEMol& mol) {
        if (closed) return false;
        RethrowPendingError();
        if (!conf_test->HasCompareMols()) {
            return NextBlock(mol);
        }
        if (has_pending) {
            mol = pending_mol;
            has_pending = false;
        } else if (!NextBlock(mol)) {
            return false;
        }
        // Read ahead until a CT block is not a conformer of mol. That block starts the
        // next molecule; end of file ends this one, which is still returned, and so
        // does a block that fails, which the next read reports.
        OEChem::OEMol next;
        while (ReadAhead(next)) {
            if (!conf_test->CompareMols(mol, next)) {
                pending_mol = next;
                has_pending = true;
                return true;
            }
            conf_test->CombineMols(mol, next);
        }
        return true;
    }

    // NextBlock for a grouped read's read-ahead: a block that fails ends the group like
    // end of file, and its error waits in pending_error for the next read.
    bool ReadAhead(OEChem::OEMol& next) {
        try {
            return NextBlock(next);
        } catch (const std::exception&) {
            pending_error = std::current_exception();
            return false;
        }
    }

    bool Read(OEChem::OEMolBase& mol) {
        if (closed) return false;
        RethrowPendingError();
        // A block a grouped Read(OEMol&) read ahead is the next one in the file.
        if (has_pending) {
            mol = pending_mol;
            has_pending = false;
            return true;
        }
        return NextBlock(mol);
    }

    // Stages through a local so that failure never contaminates the caller's molecule.
    // Cost: one molecule copy per successful read, paid for correctness.
    //
    // The try/catch covers only the read into the local, not the final copy into mol.
    // If that copy throws, the exception propagates, consistent with the documented
    // contract ("TryRead converts parse and I/O errors, not foreign throws"); failed
    // stays false, so the stream is not falsely reported as terminal.
    template <typename Staging, typename MolType>
    ReadResult TryRead(MolType& mol) {
        if (failed) {
            return read_end();
        }
        Staging staged;
        bool ok = false;
        try {
            ok = Read(static_cast<MolType&>(staged));
        } catch (const std::exception& e) {
            failed = true;
            return read_error(e.what(), false);
        }
        if (!ok) {
            return read_end();
        }
        mol = staged;
        return read_ok();
    }
};

MaestroReader::MaestroReader(const std::string& filename, maestro::ReaderConfig config)
    : pimpl_(std::make_unique<Impl>(filename, config)) {}

MaestroReader::MaestroReader(OEPlatform::oeifstream& ifs, maestro::ReaderConfig config)
    : pimpl_(std::make_unique<Impl>(ifs, config)) {}

MaestroReader::~MaestroReader() = default;
MaestroReader::MaestroReader(MaestroReader&&) noexcept = default;
MaestroReader& MaestroReader::operator=(MaestroReader&&) noexcept = default;

bool MaestroReader::Read(OEChem::OEMol& mol) { return pimpl_->Read(mol); }

bool MaestroReader::Read(OEChem::OEMolBase& mol) { return pimpl_->Read(mol); }

void MaestroReader::Close() noexcept {
    // A moved-from reader has nothing to close.
    if (pimpl_) pimpl_->Close();
}

ReadResult MaestroReader::TryRead(OEChem::OEMol& mol) {
    return pimpl_->TryRead<OEChem::OEMol>(mol);
}

ReadResult MaestroReader::TryRead(OEChem::OEMolBase& mol) {
    // OEGraphMol keeps the overload's one-block-per-molecule reading.
    return pimpl_->TryRead<OEChem::OEGraphMol>(mol);
}

bool MaestroReader::CanResynchronize() const { return false; }

maestro::Perception MaestroReader::GetPerception() const {
    return pimpl_->converter.GetPerception();
}

maestro::Tag MaestroReader::GetTagFormat() const { return pimpl_->converter.GetTagFormat(); }

maestro::ReaderConfig MaestroReader::GetConfig() const { return pimpl_->config; }

MaestroReader read_maestro(const std::string& filename, maestro::ReaderConfig config) {
    return MaestroReader(filename, config);
}

MaestroReader read_maestro(OEPlatform::oeifstream& ifs, maestro::ReaderConfig config) {
    return MaestroReader(ifs, config);
}

// One block needs no worker threads, so these read on the calling thread.
bool read_maestro(const std::string& filename, OEChem::OEMolBase& mol,
                  maestro::ReaderConfig config) {
    config.SetNumThreads(1);
    MaestroReader reader(filename, config);
    return reader.Read(mol);
}

bool read_maestro(OEPlatform::oeifstream& ifs, OEChem::OEMolBase& mol,
                  maestro::ReaderConfig config) {
    config.SetNumThreads(1);
    MaestroReader reader(ifs, config);
    return reader.Read(mol);
}

} // namespace vallis::chem::io
