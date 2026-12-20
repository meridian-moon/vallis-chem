// swig/view_exports.i
// Live numpy view bookkeeping for the vallis extensions that hand Python
// read-only numpy views over C++ storage in place (descriptor). The fingerprint
// extension does not use it: its batches' storage is copy-on-write, so a view
// holds the storage and is a snapshot (see swig/fingerprint.i).
//
// The package's views read storage in place (see vallis/chem/_views.py). Like
// bytearray, which cannot resize while a buffer export exists, the wrappers
// that reallocate or free that storage refuse while a view is alive. The check
// lives in the wrappers rather than in Python because the proxy methods and the
// flat _<module>_ext functions both run through them, and it runs while the
// wrapper holds the GIL, so no view can appear between the check and the call.
// Counts are keyed by the C++ object's address, because the flat functions
// accept either the proxy or its SwigPyObject.
//
// Each extension keeps its own table: a token can only name an object of the
// extension that issued it, so the tables never need to agree.
//
// Usage: before %include-ing this file, define the
//     %typemap(in, numinputs=1) (PyObject* owner, const void* storage_owner)
// typemap that resolves the module's storage-owning types (see
// vallis_view_storage_owner below), so _export_token and _export_count accept
// exactly those. Include this file before any %import of another vallis .i
// file: SWIG reads each file once, and a file first read under %import
// contributes no wrappers.

%{
#include <cstddef>
#include <unordered_map>

namespace {

constexpr const char* VALLIS_EXPORT_TOKEN_NAME = "vallis.chem.export_token";

std::unordered_map<const void*, std::size_t>& vallis_export_counts() {
    // Deliberately never destroyed, so a token released during interpreter
    // finalization never meets an already destroyed table.
    static auto* const counts = new std::unordered_map<const void*, std::size_t>();
    return *counts;
}

std::size_t vallis_export_count(const void* storage_owner) {
    const auto& counts = vallis_export_counts();
    const auto found = counts.find(storage_owner);
    return found == counts.end() ? 0 : found->second;
}

void vallis_release_export_token(PyObject* token) {
    const void* storage_owner = PyCapsule_GetPointer(token, VALLIS_EXPORT_TOKEN_NAME);
    auto& counts = vallis_export_counts();
    const auto found = counts.find(storage_owner);
    // Erasing at zero keeps a later object at a recycled address from
    // inheriting a count; the destructor guards make sure an address is never
    // freed while its count is above zero.
    if (found != counts.end() && --found->second == 0) {
        counts.erase(found);
    }
    // The owner goes last: dropping it may destroy the object, and the
    // destructor guard must already see this export released.
    Py_XDECREF(static_cast<PyObject*>(PyCapsule_GetContext(token)));
}

// Returns the C++ object behind a wrapped value of one of the given types, or
// null. None converts to a null pointer, which owns no storage.
const void* vallis_view_storage_owner(PyObject* input, swig_type_info* const* types,
                                      std::size_t type_count) {
    for (std::size_t index = 0; index < type_count; ++index) {
        void* pointer = nullptr;
        if (SWIG_IsOK(SWIG_ConvertPtr(input, &pointer, types[index], 0)) && pointer) {
            return pointer;
        }
    }
    return nullptr;
}

// _export_token returns an opaque token that counts as one live view until it
// is released; the package's views hold one each. A token can only release
// its own count, so no Python call can drop a count that a view still needs.
PyObject* vallis_view_export_token(PyObject* owner, const void* storage_owner) {
    PyObject* token =
        PyCapsule_New(const_cast<void*>(storage_owner), VALLIS_EXPORT_TOKEN_NAME, nullptr);
    if (!token) {
        return nullptr;
    }
    try {
        ++vallis_export_counts()[storage_owner];
    } catch (...) {
        Py_DECREF(token);
        throw;
    }
    Py_INCREF(owner);
    PyCapsule_SetContext(token, owner);
    // Installed last, so a capsule that failed half way never releases a
    // count it did not take.
    PyCapsule_SetDestructor(token, vallis_release_export_token);
    return token;
}

std::size_t vallis_view_export_count(PyObject* owner, const void* storage_owner) {
    (void)owner;
    return vallis_export_count(storage_owner);
}

}  // namespace
%}

// The definitions above have internal linkage, so two extensions loaded into
// one process never resolve each other's table; SWIG only sees these
// declarations.
%rename(_export_token) vallis_view_export_token;
%rename(_export_count) vallis_view_export_count;
PyObject* vallis_view_export_token(PyObject* owner, const void* storage_owner);
std::size_t vallis_view_export_count(PyObject* owner, const void* storage_owner);

// Wraps a method that reallocates storage (a batch's Append) so it refuses
// while a view of its object is alive.
%define VALLIS_REFUSE_WHILE_EXPORTED(METHOD, NAME)
%exception METHOD {
    if (vallis_export_count(arg1) > 0) {
        PyErr_SetString(PyExc_BufferError,
                        NAME "() cannot resize storage while numpy views of it are alive; "
                        "copy the views you need and release them first.");
        SWIG_fail;
    }
    try {
        $action
    } catch (const std::invalid_argument& e) {
        SWIG_exception(SWIG_ValueError, e.what());
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}
%enddef

// A view holds its owner alive, so ordinary collection never destroys an
// object with live views. An explicit delete_* call or a replaced proxy.this
// would, and the views would then read freed memory; refusing leaves the
// object alive instead. The argument conversion has already disowned the
// object by then, so ownership is restored on the proxy or SwigPyObject the
// wrapper received (swig_obj[0]) and the refused call does not leak it.
// DESTRUCTOR is the fully qualified destructor, e.g. ns::Batch::~Batch.
%define VALLIS_KEEP_WHILE_EXPORTED(DESTRUCTOR, NAME)
%exception DESTRUCTOR {
    if (vallis_export_count(arg1) > 0) {
        SwigPyObject* swig_this = SWIG_Python_GetSwigThis(swig_obj[0]);
        if (swig_this) {
            swig_this->own = SWIG_POINTER_OWN;
        }
        PyErr_SetString(PyExc_BufferError,
                        NAME " cannot be destroyed while numpy views of it are alive; "
                        "release the views first.");
        SWIG_fail;
    }
    try {
        $action
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}
%enddef
