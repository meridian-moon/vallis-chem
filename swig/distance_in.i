// swig/distance_in.i
// The exception mapping, memory-pool gate, signal check and progress callbacks
// shared by the interfaces that run comparisons: distance.i, cluster.i and vallis-bio's.
//
// Include openeye_typemaps.i first: this file uses its
// VALLIS_TYPEMAP_ALLOCATION_CATCH. Include this file before the interface's
// %import lines, so its support code
// is emitted into the including module (SWIG reads each file once, and a file
// first read under %import contributes its macros and typemaps but not its
// code). Then apply VALLIS_DISTANCE_EXCEPTION after the last %import, and
// VALLIS_POOL_SCOPED_CALL to each function that takes a molecule or runs a
// comparison, before the declaration it names.
//
// The Python exception classes DistanceError, ComparisonError and StorageError
// are created by the distance extension. The other extensions find them on it
// when they raise one, so every extension raises the same classes.

%{
#include "vallis/chem/detail/checkpoint.h"
#include "vallis/chem/distance/detail/pool_mode.h"
#include "vallis/chem/distance/error.h"

#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <new>
#include <optional>
#include <stdexcept>
#include <utility>

namespace {

// A Python exception raised by a progress callback or a signal handler, carried
// through the C++ run as a C++ exception. The thread pool stops the other
// workers at the first exception, joins them and rethrows it on the calling
// thread, where the wrapper's handler raises the Python exception again. The
// references are shared between copies of the exception and released with the
// GIL taken, on whichever thread drops the last copy.
//
// It does not derive from std::exception, because some comparisons report any
// std::exception they meet as a ComparisonError of their own.
class VallisPendingPythonError {
public:
    // Takes the exception set on this thread, which must hold the GIL.
    VallisPendingPythonError() : held_(std::make_shared<Held>()) {
        PyErr_Fetch(&held_->type, &held_->value, &held_->traceback);
    }

    // Sets the held exception on this thread, which must hold the GIL. Only
    // the first restore of the shared exception sets anything.
    void Restore() const {
        PyErr_Restore(held_->type, held_->value, held_->traceback);
        held_->type = held_->value = held_->traceback = nullptr;
    }

private:
    struct Held {
        PyObject* type = nullptr;
        PyObject* value = nullptr;
        PyObject* traceback = nullptr;
        Held() = default;
        Held(const Held&) = delete;
        Held& operator=(const Held&) = delete;
        ~Held() {
            if (type == nullptr && value == nullptr && traceback == nullptr) {
                return;
            }
            const PyGILState_STATE state = PyGILState_Ensure();
            Py_XDECREF(type);
            Py_XDECREF(value);
            Py_XDECREF(traceback);
            PyGILState_Release(state);
        }
    };
    std::shared_ptr<Held> held_;
};

// The callable a progress typemap wraps. Named, rather than a lambda, so the
// progress getter can recognise it with std::function::target and hand back
// the Python callable it holds. It takes the GIL for each call, on whichever
// thread calls it; an exception the callable raises stops the run.
//
// The callable runs outside the run's checkpoint and stop flag. A call it makes
// that has no scope of its own, such as one to vallis.chem.similarity, would
// otherwise be stopped by them, with a C++ exception its wrapper does not know.
struct VallisProgressCallback {
    std::shared_ptr<PyObject> callable;
    void operator()(std::size_t completed, std::size_t total) const {
        const vallis::chem::detail::CheckpointScope no_checkpoint(nullptr);
        const PyGILState_STATE state = PyGILState_Ensure();
        PyObject* result = PyObject_CallFunction(callable.get(), "nn",
                                                 static_cast<Py_ssize_t>(completed),
                                                 static_cast<Py_ssize_t>(total));
        if (result == nullptr) {
            VallisPendingPythonError error;
            PyGILState_Release(state);
            throw error;
        }
        Py_DECREF(result);
        PyGILState_Release(state);
    }
};

// Runs the handlers of the signals that have arrived, KeyboardInterrupt's for
// Ctrl-C included, and stops the run when one raises. This is the checkpoint of
// a wrapped call, which calls it about every 50 ms on the thread that made the
// call. It takes the GIL, which that thread may or may not hold, so it is only
// for a call made on Python's main thread (vallis_on_main_thread).
void vallis_check_signals() {
    const PyGILState_STATE state = PyGILState_Ensure();
    std::optional<VallisPendingPythonError> raised;
    if (PyErr_CheckSignals() != 0) {
        raised.emplace();
    }
    PyGILState_Release(state);
    if (raised) {
        throw *raised;
    }
}

// Runs a read of the application's state that calls Python functions, holding
// the GIL. `read` returns false with a Python exception set when one raised.
//
// A signal's handler can run inside such a function and raise there, and its
// exception has to reach the caller: a Ctrl-C would be lost otherwise. One that
// is not an Exception (KeyboardInterrupt, SystemExit) is thrown at once. For any
// other the read is repeated: a handler's exception does not come back, so the
// first one is thrown when the second read succeeds. When that fails as well, the
// function itself is broken; the result is then false, with no exception set.
template <typename Read>
bool vallis_read_python_state(const Read& read) {
    if (read()) {
        return true;
    }
    if (!PyErr_ExceptionMatches(PyExc_Exception)) {
        throw VallisPendingPythonError();
    }
    const VallisPendingPythonError first;
    if (read()) {
        throw first;
    }
    if (!PyErr_ExceptionMatches(PyExc_Exception)) {
        throw VallisPendingPythonError();
    }
    PyErr_Clear();
    return false;
}

// The memory-pool mode the application set through OpenEye's Python layer,
// read while the wrapper still holds the GIL. Looked up in sys.modules rather
// than imported: importing vallis.chem.distance does not import
// openeye.oechem, and an application that never loaded it cannot have set a
// mode through it, so the native mode stands. A failed read answers 0, an
// unsafe mode: a call wrongly kept serial is slow, while one wrongly run in
// parallel crashes. A result that is not a plain int within unsigned int's
// range also answers 0. Only a cleanly missing module answers "no value".
// Throws what a signal handler raised during the read.
std::optional<unsigned int> vallis_caller_pool_mode() {
    std::optional<unsigned int> mode;
    const bool answered = vallis_read_python_state([&mode] {
        mode.reset();
        PyObject* modules = PyImport_GetModuleDict();  // borrowed
        PyObject* key = modules != nullptr ? PyUnicode_FromString("openeye.oechem") : nullptr;
        if (key == nullptr) {
            return false;
        }
        // PyDict_GetItemWithError tells a missing key (no error set) from a failed
        // lookup (error set); only the first means "never loaded".
        PyObject* oechem = PyDict_GetItemWithError(modules, key);  // borrowed
        Py_DECREF(key);
        if (oechem == nullptr) {
            return PyErr_Occurred() == nullptr;
        }
        PyObject* value = PyObject_CallMethod(oechem, "OEGetMemPoolMode", nullptr);
        if (value == nullptr) {
            return false;
        }
        mode = 0u;
        // Exact, because bool is an int subclass and True would read as 1, which
        // is Mutexed and thread-safe.
        if (PyLong_CheckExact(value)) {
            const unsigned long number = PyLong_AsUnsignedLong(value);
            // unsigned long is wider than unsigned int on LP64, where the cast
            // below would turn 2**32 + 1 into 1.
            if (PyErr_Occurred()) {
                PyErr_Clear();
            } else if (number <= (std::numeric_limits<unsigned int>::max)()) {
                mode = static_cast<unsigned int>(number);
            }
        }
        Py_DECREF(value);
        return true;
    });
    return answered ? mode : 0u;
}

// Whether this thread, which must hold the GIL, is Python's main thread, the
// only one that runs signal handlers. A failed read answers no, because with a
// checkpoint a call on another thread can crash the process when the interpreter
// exits. Throws what a signal handler raised during the read.
bool vallis_on_main_thread() {
    unsigned long main_ident = 0;
    const bool answered = vallis_read_python_state([&main_ident] {
        PyObject* threading = PyImport_ImportModule("threading");
        PyObject* main_thread =
            threading != nullptr ? PyObject_CallMethod(threading, "main_thread", nullptr) : nullptr;
        PyObject* ident =
            main_thread != nullptr ? PyObject_GetAttrString(main_thread, "ident") : nullptr;
        main_ident = ident != nullptr ? PyLong_AsUnsignedLong(ident) : 0;
        Py_XDECREF(ident);
        Py_XDECREF(main_thread);
        Py_XDECREF(threading);
        return PyErr_Occurred() == nullptr;
    });
    return answered && main_ident == PyThread_get_thread_ident();
}

// Builds the std::function for a callable. The shared_ptr's deleter drops the
// reference with the GIL taken.
std::function<void(std::size_t, std::size_t)> vallis_make_progress(PyObject* callable) {
    Py_INCREF(callable);
    std::shared_ptr<PyObject> guard(callable, [](PyObject* held) {
        const PyGILState_STATE state = PyGILState_Ensure();
        Py_DECREF(held);
        PyGILState_Release(state);
    });
    return VallisProgressCallback{guard};
}

// Raises one of the distance extension's exception classes, looked up on the
// extension module, or RuntimeError when it cannot be found.
void vallis_raise_distance_error(const char* name, const char* message) {
    PyObject* module = PyImport_ImportModule("vallis.chem._distance_ext");
    PyObject* type = module != nullptr ? PyObject_GetAttrString(module, name) : nullptr;
    Py_XDECREF(module);
    if (type == nullptr) {
        PyErr_Clear();
        PyErr_SetString(PyExc_RuntimeError, message);
        return;
    }
    PyErr_SetString(type, message);
    Py_DECREF(type);
}

// Sets the Python exception for the C++ exception being handled. Call it from
// a catch block, holding the GIL. The distance and cluster errors become the
// classes of those names, std::invalid_argument becomes ValueError, a failed
// allocation (std::bad_alloc, or a container asked to exceed its max_size())
// becomes MemoryError, and anything else RuntimeError.
void vallis_distance_set_error() {
    try {
        throw;
    } catch (const VallisPendingPythonError& error) {
        error.Restore();
    } catch (const vallis::chem::distance::ComparisonError& error) {
        vallis_raise_distance_error("ComparisonError", error.what());
    } catch (const vallis::chem::distance::StorageError& error) {
        vallis_raise_distance_error("StorageError", error.what());
    } catch (const vallis::chem::distance::DistanceError& error) {
        vallis_raise_distance_error("DistanceError", error.what());
    } catch (const std::invalid_argument& error) {
        PyErr_SetString(PyExc_ValueError, error.what());
    } catch (const std::bad_alloc&) {
        PyErr_SetString(PyExc_MemoryError, "out of memory");
    } catch (const std::length_error& error) {
        PyErr_SetString(PyExc_MemoryError, error.what());
    } catch (const std::exception& error) {
        PyErr_SetString(PyExc_RuntimeError, error.what());
    } catch (...) {
        PyErr_SetString(PyExc_RuntimeError, "Unknown C++ exception");
    }
}

}  // namespace
%}

// The module's default handler. Defined as a macro so that an interface
// applies it after its %import lines and does not pick up the handlers of the
// interfaces it imports.
%define VALLIS_DISTANCE_EXCEPTION
%exception {
    try {
        $action
    } catch (...) {
        vallis_distance_set_error();
        SWIG_fail;
    }
}
%enddef

// Runs the named function under the memory-pool gate and maps C++ exceptions
// as VALLIS_DISTANCE_EXCEPTION does.
//
// The gate reads the caller's mode from openeye.oechem (vallis_caller_pool_mode)
// and records it with a CallerPoolModeScope for the call, so the C++ worker
// counts follow the application's mode. When that mode is thread-safe the GIL
// is released for the call; a progress callback then runs on whichever worker
// finished a chunk and takes the GIL for its call. When it is not, the call
// keeps the GIL, which keeps every other thread out of Python and out of this
// library, so two calls never run their native work at once. Python code that
// the call runs, in a progress callback or in a signal handler run by the
// checkpoint, can give the GIL up; another thread may then start a call, while
// this one's native work waits for that code to return. The scope tells the C++
// side that a callback can then run only on this thread. It does not stop native
// code another thread is already running without the GIL, an OpenEye call
// included: an application that sets such a mode must keep its own OpenEye work
// off other threads meanwhile.
//
// For a call on Python's main thread, vallis_check_signals is the checkpoint, so
// Ctrl-C stops a long computation with the GIL released or kept: the run joins
// its workers and the wrapper raises what the signal handler raised. A call on
// another thread has none: no handler would run there, and Python can end a
// thread that asks for the GIL while the interpreter finalizes, although the
// workers still read that thread's stack. Such a call has a scope all the same,
// an empty one, which hides the stop flag of an outer run whose callback made it.
//
// Both reads run Python code, in which a signal's handler can raise. The wrapper
// then raises that exception before any native work and with the GIL still held.
//
// The braces keep the initialized locals out of the scope that SWIG's earlier
// `goto fail` jumps cross. The GIL is taken back through the one guarded line
// in each catch and after the try, before any Python object is touched; the
// scope is destroyed on every exit, including the jump to `fail`.
%define VALLIS_POOL_SCOPED_CALL(function)
%exception function {
    {
        std::optional<unsigned int> _vallis_python_mode;
        bool _vallis_main_thread = false;
        try {
            _vallis_python_mode = vallis_caller_pool_mode();
            _vallis_main_thread = vallis_on_main_thread();
        } catch (...) {
            vallis_distance_set_error();
            SWIG_fail;
        }
        const bool _vallis_keep_gil = !vallis::chem::distance::detail::pool_is_thread_safe(
            vallis::chem::distance::detail::resolve_pool_mode(_vallis_python_mode));
        vallis::chem::distance::detail::CallerPoolModeScope _vallis_pool_scope(
            _vallis_python_mode, _vallis_keep_gil);
        const vallis::chem::detail::CheckpointScope _vallis_checkpoint(
            _vallis_main_thread ? &vallis_check_signals : nullptr);
        PyThreadState* _vallis_saved = _vallis_keep_gil ? nullptr : PyEval_SaveThread();
        try {
            $action
        } catch (...) {
            if (_vallis_saved) PyEval_RestoreThread(_vallis_saved);
            vallis_distance_set_error();
            SWIG_fail;
        }
        if (_vallis_saved) PyEval_RestoreThread(_vallis_saved);
    }
}
%enddef

// ============================================================================
// Progress callbacks
// ============================================================================
// A member or parameter named ``progress`` of type
// std::function<void(std::size_t, std::size_t)> takes a Python callable or
// None, and reads back the callable it was given.
//
// SWIG applies no %exception to member-variable accessors, so a std::bad_alloc
// from copying a std::function in the setter would escape the extension and
// terminate the interpreter; every copy below sits in its own typemap's catch
// ladder instead. Declare the member %naturalvar, so the getter passes it by
// const reference and copies nothing, and the setter's one copy is the
// assignment in memberin, where it can be guarded. %naturalvar acts only on
// types SWIG knows as classes, hence the parse-only declaration below; the
// empty-name %template() registers the type without generating a proxy class.
namespace std {
  template <typename> class function;
  template <typename RET, typename... ARGS> class function<RET(ARGS...)> {};
}
%template() std::function<void(std::size_t, std::size_t)>;

%typemap(in) const std::function<void(std::size_t, std::size_t)>& progress
        (std::function<void(std::size_t, std::size_t)> temp) {
    if ($input == Py_None) {
        temp = nullptr;
    } else if (PyCallable_Check($input)) {
        // vallis_make_progress takes a reference, then allocates the
        // shared_ptr's control block and, perhaps, the std::function's copy of
        // the functor. Neither leaks the reference if it throws: shared_ptr
        // calls the deleter when its control block cannot be allocated, and a
        // throwing std::function construction unwinds through the guard.
        try {
            temp = vallis_make_progress($input);
        } VALLIS_TYPEMAP_ALLOCATION_CATCH("converting a progress callback")
    } else {
        SWIG_exception_fail(SWIG_TypeError, "Expected callable or None for progress callback");
    }
    $1 = &temp;
}

%typemap(memberin) std::function<void(std::size_t, std::size_t)> progress {
    try {
        $1 = *$input;
    } VALLIS_TYPEMAP_ALLOCATION_CATCH("setting a progress callback")
}

%typemap(out) const std::function<void(std::size_t, std::size_t)>& progress {
    if (!*$1) {
        $result = Py_None;
        Py_INCREF($result);
    } else if (const VallisProgressCallback* held = $1->target<VallisProgressCallback>()) {
        $result = held->callable.get();
        Py_INCREF($result);
    } else {
        SWIG_exception_fail(SWIG_RuntimeError,
                            "progress holds a C++ callback that has no Python form");
    }
}
