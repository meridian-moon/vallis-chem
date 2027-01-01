// swig/build_in.i
// Batch builds from Python: the record producers, the KeyboardInterrupt
// checkpoint and the error handling shared by the fingerprint and descriptor
// interfaces.
//
// A build's source is either a producer capsule made by io's _reader_producer
// for an io Reader (vallis/chem/_build.py makes it), whose records the C++
// build reads with the GIL released, or any Python iterable of molecules, which
// the build's reader thread takes items from, holding the GIL only while it
// takes and copies one. The calling thread releases the GIL for the whole build
// and takes it back only in the checkpoint, which runs Python's signal handlers,
// so Ctrl-C stops a build. When OpenEye's memory pool is not thread-safe, the C++
// build has no threads: the calling thread takes the items too, and it keeps the
// GIL throughout, which keeps out other calls of this library, but not a thread
// already inside OpenEye: the application answers for its own calls. A Python
// exception raised in the producer or the checkpoint is fetched while the GIL is
// held and raised again once the build has joined its threads.
//
// Include this file after openeye_typemaps.i, whose molecule checks it uses.
// Each interface applies VALLIS_BUILD_EXCEPTION to its build functions, whose
// bodies call vallis_build_from_source.

%{
#include "vallis/chem/build.h"
#include "vallis/chem/detail/pool_mode.h"
#include "vallis/chem/detail/record_producer.h"

#include <oesystem.h>

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <memory>
#include <new>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

namespace {

/// Must match READER_PRODUCER_CAPSULE in io.i.
const char* const VALLIS_READER_PRODUCER_CAPSULE = "vallis.chem.io._ReaderProducer";

/// The shortest time between two signal checks of a build's checkpoint.
constexpr std::chrono::milliseconds VALLIS_CHECK_INTERVAL{50};

/// Thrown through a build when a Python exception waits in a VallisPendingError.
/// Private to the wrappers: vallis_build_from_source turns it back into the
/// Python exception.
struct VallisPythonErrorPending {};

/// Thrown out of a build function when a Python exception is set; the build
/// exception handler only fails the wrapper.
struct VallisPythonErrorSet {};

/// Holds the first Python exception a producer or checkpoint caught, from one
/// thread with the GIL to the wrapper, which raises it again with the GIL.
/// Every member is called with the GIL held.
class VallisPendingError {
public:
    VallisPendingError() = default;
    ~VallisPendingError() { Clear(); }

    VallisPendingError(const VallisPendingError&) = delete;
    VallisPendingError& operator=(const VallisPendingError&) = delete;
    VallisPendingError(VallisPendingError&&) = delete;
    VallisPendingError& operator=(VallisPendingError&&) = delete;

    /// Take the exception set on this thread. A later one is dropped: the build
    /// stops at the first, and only one can reach the caller.
    void Fetch() {
        PyObject* type = nullptr;
        PyObject* value = nullptr;
        PyObject* traceback = nullptr;
        PyErr_Fetch(&type, &value, &traceback);
        if (type_ != nullptr) {
            Py_XDECREF(type);
            Py_XDECREF(value);
            Py_XDECREF(traceback);
            return;
        }
        type_ = type;
        value_ = value;
        traceback_ = traceback;
    }

    /// Set the held exception on this thread. \returns False when none is held.
    bool Restore() {
        if (type_ == nullptr) {
            return false;
        }
        PyErr_Restore(type_, value_, traceback_);
        type_ = value_ = traceback_ = nullptr;
        return true;
    }

private:
    void Clear() {
        Py_XDECREF(type_);
        Py_XDECREF(value_);
        Py_XDECREF(traceback_);
        type_ = value_ = traceback_ = nullptr;
    }

    PyObject* type_ = nullptr;
    PyObject* value_ = nullptr;
    PyObject* traceback_ = nullptr;
};

/// Holds the GIL for a scope, on any thread, including the build's own threads,
/// which Python has never seen.
class VallisGilHold {
public:
    VallisGilHold() : state_(PyGILState_Ensure()) {}
    ~VallisGilHold() { PyGILState_Release(state_); }

    VallisGilHold(const VallisGilHold&) = delete;
    VallisGilHold& operator=(const VallisGilHold&) = delete;
    VallisGilHold(VallisGilHold&&) = delete;
    VallisGilHold& operator=(VallisGilHold&&) = delete;

private:
    PyGILState_STATE state_;
};

/// Releases the calling thread's GIL for a scope.
class VallisGilRelease {
public:
    VallisGilRelease() : state_(PyEval_SaveThread()) {}
    ~VallisGilRelease() { PyEval_RestoreThread(state_); }

    VallisGilRelease(const VallisGilRelease&) = delete;
    VallisGilRelease& operator=(const VallisGilRelease&) = delete;
    VallisGilRelease(VallisGilRelease&&) = delete;
    VallisGilRelease& operator=(VallisGilRelease&&) = delete;

private:
    PyThreadState* state_;
};

/// Set "item <index> is <type>, not an OEMolBase" as a TypeError.
void vallis_set_not_a_molecule(PyObject* item, std::uint64_t index) {
    PyObject* name = PyObject_GetAttrString(reinterpret_cast<PyObject*>(Py_TYPE(item)), "__name__");
    if (name == nullptr) {
        PyErr_Clear();
        PyErr_Format(PyExc_TypeError, "item %llu is not an OEMolBase",
                     static_cast<unsigned long long>(index));
        return;
    }
    PyErr_Format(PyExc_TypeError, "item %llu is %S, not an OEMolBase",
                 static_cast<unsigned long long>(index), name);
    Py_DECREF(name);
}

/// Produces a build's records from a Python iterator.
///
/// The build's reader thread calls Next, or the calling thread in a build that has
/// no threads. When its buffer is empty, Next takes the GIL and takes items until
/// it has MAX_TAKEN, or for at most TAKE_TIME, so a busy Python thread costs one
/// GIL handover per batch of items rather than one per item, while the pipeline's
/// stop check, which runs between records, still comes soon after a slow iterator's
/// next item. Each item is checked to be an OEMolBase and copied into a new
/// molecule (the graph molecule an OEGraphMol wraps, so a multi-conformer molecule
/// gives its active conformer) while the GIL is held, because Python may change or
/// free the object once it is released. Records are numbered from zero in the order
/// the iterator gives them. A non-molecule item, or an exception from the iterator,
/// stops the build whatever its on_error, since it is a calling error and not a
/// failed record.
class VallisIterableProducer final : public vallis::chem::detail::RecordProducer {
public:
    /// Take over a new reference to \p iterator. Made and destroyed with the GIL.
    VallisIterableProducer(PyObject* iterator, VallisPendingError& pending)
        : iterator_(iterator), pending_(pending) {}

    ~VallisIterableProducer() override { Py_XDECREF(iterator_); }

    VallisIterableProducer(const VallisIterableProducer&) = delete;
    VallisIterableProducer& operator=(const VallisIterableProducer&) = delete;
    VallisIterableProducer(VallisIterableProducer&&) = delete;
    VallisIterableProducer& operator=(VallisIterableProducer&&) = delete;

    bool Next(vallis::chem::detail::ProducedRecord& out) override {
        if (taken_.empty()) {
            if (exhausted_) {
                return false;
            }
            Take();
            if (taken_.empty()) {
                return false;
            }
        }
        out = std::move(taken_.front());
        taken_.pop_front();
        return true;
    }

private:
    static constexpr std::size_t MAX_TAKEN = 64;
    static constexpr std::chrono::milliseconds TAKE_TIME{10};

    /// Take the next items into taken_, with the GIL held.
    void Take() {
        const VallisGilHold gil;
        const auto deadline = std::chrono::steady_clock::now() + TAKE_TIME;
        while (taken_.size() < MAX_TAKEN) {
            PyObject* item = PyIter_Next(iterator_);
            if (item == nullptr) {
                if (PyErr_Occurred() != nullptr) {
                    pending_.Fetch();
                    throw VallisPythonErrorPending{};
                }
                exhausted_ = true;
                return;
            }
            void* source = _vallis_is_oemolbase(item) ? _vallis_extract_oemolbase(item) : nullptr;
            if (source == nullptr) {
                // Keep the extractor's TypeError, which names the SWIG type it refused.
                if (PyErr_Occurred() == nullptr) {
                    vallis_set_not_a_molecule(item, next_index_);
                }
                Py_DECREF(item);
                pending_.Fetch();
                throw VallisPythonErrorPending{};
            }
            vallis::chem::detail::ProducedRecord record;
            try {
                record.mol.reset(
                    OEChem::OENewMolBase(*static_cast<const OEChem::OEMolBase*>(source)));
                record.title = record.mol->GetTitle();
                record.record_index = next_index_;
                taken_.push_back(std::move(record));
            } catch (...) {
                Py_DECREF(item);
                throw;
            }
            Py_DECREF(item);
            ++next_index_;
            if (std::chrono::steady_clock::now() >= deadline) {
                return;
            }
        }
    }

    PyObject* iterator_;
    VallisPendingError& pending_;
    std::deque<vallis::chem::detail::ProducedRecord> taken_;
    std::uint64_t next_index_ = 0;
    bool exhausted_ = false;
};

/// Raise vallis.chem.BuildError for \p error, the class the fingerprint and
/// descriptor extensions share.
void vallis_raise_build_error(const vallis::chem::BuildError& error) {
    PyObject* module = PyImport_ImportModule("vallis.chem._build");
    if (module == nullptr) {
        return;
    }
    PyObject* error_class = PyObject_GetAttrString(module, "BuildError");
    Py_DECREF(module);
    if (error_class == nullptr) {
        return;
    }
    // A parse error's message can quote the input, which need not be UTF-8.
    const std::string message = error.what();
    PyObject* text = PyUnicode_DecodeUTF8(message.data(), static_cast<Py_ssize_t>(message.size()),
                                          "replace");
    PyObject* instance =
        text == nullptr
            ? nullptr
            : PyObject_CallFunction(error_class, "OK", text,
                                    static_cast<unsigned long long>(error.RecordIndex()));
    Py_XDECREF(text);
    if (instance != nullptr) {
        PyErr_SetObject(error_class, instance);
        Py_DECREF(instance);
    }
    Py_DECREF(error_class);
}

/// Run \p build on \p source with the GIL released, or held when OpenEye's memory
/// pool is not thread-safe.
///
/// \p source is a reader producer capsule or an iterable of molecules (see the
/// top of this file). \p build is called as build(producer, options, checkpoint)
/// and returns the batch. It must run the build pipeline (run_chunks in
/// src/detail/build_pipeline.h), which starts no thread under the same pool modes: a
/// thread that needed the GIL would wait for it for ever.
///
/// \throws VallisPythonErrorSet With the Python exception set: the source is not
///     iterable, the iterator raised or gave a non-molecule, or the checkpoint
///     ran a signal handler that raised (KeyboardInterrupt).
/// \throws vallis::chem::BuildError Under on_error raise, for the failing record
///     with the lowest index.
template <typename Build>
auto vallis_build_from_source(PyObject* source, std::size_t threads, std::size_t chunk_size,
                              bool raise_errors, Build build) {
    // Declared first, so they are destroyed last, after the GIL is taken back.
    VallisPendingError pending;
    std::unique_ptr<VallisIterableProducer> iterable;
    vallis::chem::detail::RecordProducer* producer = nullptr;

    if (PyCapsule_IsValid(source, VALLIS_READER_PRODUCER_CAPSULE)) {
        producer = static_cast<vallis::chem::detail::RecordProducer*>(
            PyCapsule_GetPointer(source, VALLIS_READER_PRODUCER_CAPSULE));
        if (producer == nullptr) {
            throw VallisPythonErrorSet{};
        }
    } else {
        if (PyUnicode_Check(source) || PyBytes_Check(source)) {
            PyErr_Format(PyExc_TypeError,
                         "source must be an io.Reader or an iterable of OEMolBase, not %R",
                         reinterpret_cast<PyObject*>(Py_TYPE(source)));
            throw VallisPythonErrorSet{};
        }
        PyObject* iterator = PyObject_GetIter(source);
        if (iterator == nullptr) {
            throw VallisPythonErrorSet{};
        }
        try {
            iterable = std::make_unique<VallisIterableProducer>(iterator, pending);
        } catch (...) {
            Py_DECREF(iterator);
            throw;
        }
        producer = iterable.get();
    }

    vallis::chem::BuildOptions options;
    options.threads = threads;
    options.chunk_size = chunk_size;
    options.on_error = raise_errors ? vallis::chem::OnError::RAISE : vallis::chem::OnError::SKIP;

    // The pipeline calls this on the calling thread after each chunk and at least
    // every 100 ms while it waits. Taking the GIL can wait a whole switch interval
    // while another Python thread runs, so it is taken at most every
    // VALLIS_CHECK_INTERVAL; the timed calls keep Ctrl-C answered within about
    // 100 ms.
    // Python runs signal handlers only on the main thread, so a build started on
    // another thread is not interrupted by Ctrl-C.
    auto last_check = std::chrono::steady_clock::now() - VALLIS_CHECK_INTERVAL;
    const vallis::chem::detail::Checkpoint checkpoint = [&pending, &last_check] {
        const auto now = std::chrono::steady_clock::now();
        if (now - last_check < VALLIS_CHECK_INTERVAL) {
            return;
        }
        last_check = now;
        const VallisGilHold gil;
        if (PyErr_CheckSignals() != 0) {
            pending.Fetch();
            throw VallisPythonErrorPending{};
        }
    };

    try {
        std::optional<VallisGilRelease> released;
        if (vallis::chem::detail::pool_is_thread_safe(OESystem::OEGetMemPoolMode())) {
            released.emplace();
        }
        return build(*producer, options, checkpoint);
    } catch (const VallisPythonErrorPending&) {
        if (!pending.Restore()) {
            PyErr_SetString(PyExc_SystemError, "a batch build lost the Python exception it caught");
        }
        throw VallisPythonErrorSet{};
    }
}

}  // namespace
%}

// The exception handler of a build function. Its body runs the build through
// vallis_build_from_source, which releases and retakes the GIL itself, so the
// handler runs with the GIL held.
%define VALLIS_BUILD_EXCEPTION(FUNC)
%exception FUNC {
    try {
        $action
    } catch (const VallisPythonErrorSet&) {
        SWIG_fail;
    } catch (const VallisPythonErrorPending&) {
        SWIG_exception(SWIG_SystemError, "a batch build lost the Python exception it caught");
    } catch (const vallis::chem::BuildError& e) {
        vallis_raise_build_error(e);
        SWIG_fail;
    } catch (const std::invalid_argument& e) {
        SWIG_exception(SWIG_ValueError, e.what());
    } catch (const std::bad_alloc&) {
        PyErr_NoMemory();
        SWIG_fail;
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}
%enddef
