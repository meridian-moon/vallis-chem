// swig/arrow_in.i
// Builds a batch from the "arrow_array_stream" capsule of any Arrow producer,
// shared by the fingerprint and descriptor interfaces.
//
// The package's from_arrow passes the capsule that __arrow_c_stream__
// returned. The helper moves the stream out of it (a consumer leaves the
// capsule's struct released) and builds the batch with the GIL released:
// FromArrow touches no Python object, and a producer that needs Python (a
// pyarrow reader over a Python iterator, say) takes the GIL in its own
// callbacks.
//
// Include this file before any %import of another vallis .i file, for the
// reason storage_buffer.i gives.

%{
#include "vallis/chem/io/arrow_stream.h"

#include <exception>
#include <optional>
#include <stdexcept>
#include <utility>

namespace {

const char* const VALLIS_ARROW_STREAM_CAPSULE = "arrow_array_stream";

template <typename BatchType>
BatchType vallis_batch_from_arrow_capsule(PyObject* capsule) {
    if (!PyCapsule_IsValid(capsule, VALLIS_ARROW_STREAM_CAPSULE)) {
        throw std::invalid_argument(
            "__arrow_c_stream__ did not return an 'arrow_array_stream' PyCapsule");
    }
    auto* raw = static_cast<ArrowArrayStream*>(
        PyCapsule_GetPointer(capsule, VALLIS_ARROW_STREAM_CAPSULE));
    if (raw->release == nullptr) {
        throw std::invalid_argument("The Arrow stream was already consumed.");
    }
    vallis::chem::io::ArrowStream stream(std::move(*raw));

    std::optional<BatchType> batch;
    std::exception_ptr failure;
    PyThreadState* thread_state = PyEval_SaveThread();
    try {
        batch.emplace(BatchType::FromArrow(std::move(stream)));
    } catch (...) {
        failure = std::current_exception();
    }
    PyEval_RestoreThread(thread_state);
    if (failure) {
        std::rethrow_exception(failure);
    }
    return std::move(*batch);
}

}  // namespace
%}
