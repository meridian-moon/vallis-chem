// swig/storage_buffer.i
// The read-only buffer object behind the numpy views of the fingerprint and
// descriptor packages.
//
// A view sits on a StorageBuffer, which holds, through a std::shared_ptr, the
// storage it exposes. A batch's buffer holds a copy of the batch, which shares
// the batch's copy-on-write storage, so the view reads that storage in place
// and a later append copies it rather than write under the view: the view is a
// snapshot. Nothing hands Python a raw address: the buffer is the only way to
// the memory, and it lives as long as some numpy array built on it does.
//
// Include this file before any %import of another vallis .i file: SWIG reads
// each file once, and a file first read under %import contributes no code to
// the module. Each module that includes it gets its own StorageBuffer type.

// The buffer protocol joined the stable ABI in Python 3.11. cmake-openeye
// defines Py_LIMITED_API as 3.10 for every module; the wheel is cp311-abi3
// (pyproject.toml), so the modules that make views may use the 3.11 limited
// API. %begin code precedes Python.h.
%begin %{
#undef Py_LIMITED_API
#define Py_LIMITED_API 0x030B0000
%}

%{
#include <cstddef>
#include <initializer_list>
#include <memory>

namespace {

struct VallisStorageBuffer {
    PyObject_HEAD
    // Owns the snapshot and points at the first element (an aliasing pointer).
    std::shared_ptr<const void>* data;
    Py_ssize_t length;
    // Bookkeeping only: nothing checks it, because the snapshot is immutable and
    // every Py_buffer keeps this object, and so the snapshot, alive.
    Py_ssize_t exports;
};

int vallis_storage_buffer_get(PyObject* self, Py_buffer* view, int flags) {
    auto* buffer = reinterpret_cast<VallisStorageBuffer*>(self);
    // An empty vector may have no storage at all; any valid address does for an
    // empty buffer.
    static char empty = 0;
    void* data = buffer->length == 0 ? &empty : const_cast<void*>(buffer->data->get());
    // Read-only: PyBuffer_FillInfo raises BufferError for a writable request.
    if (PyBuffer_FillInfo(view, self, data, buffer->length, 1, flags) != 0) {
        return -1;
    }
    ++buffer->exports;
    return 0;
}

void vallis_storage_buffer_release(PyObject* self, Py_buffer* /*view*/) {
    --reinterpret_cast<VallisStorageBuffer*>(self)->exports;
}

void vallis_storage_buffer_dealloc(PyObject* self) {
    auto* buffer = reinterpret_cast<VallisStorageBuffer*>(self);
    // Every Py_buffer holds a reference to its exporter, so none is left here.
    delete buffer->data;
    PyTypeObject* type = Py_TYPE(self);
    auto* free_object = reinterpret_cast<freefunc>(PyType_GetSlot(type, Py_tp_free));
    free_object(self);
    Py_DECREF(type);
}

PyTypeObject* vallis_storage_buffer_type() {
    static PyTypeObject* type = nullptr;
    if (type == nullptr) {
        static PyType_Slot slots[] = {
            {Py_tp_dealloc, reinterpret_cast<void*>(&vallis_storage_buffer_dealloc)},
            {Py_bf_getbuffer, reinterpret_cast<void*>(&vallis_storage_buffer_get)},
            {Py_bf_releasebuffer, reinterpret_cast<void*>(&vallis_storage_buffer_release)},
            {Py_tp_doc, const_cast<char*>("Read-only memory of a row or batch snapshot, "
                                          "behind the package's numpy views.")},
            {0, nullptr},
        };
        static PyType_Spec spec = {
            "vallis.chem." SWIG_name ".StorageBuffer",
            sizeof(VallisStorageBuffer),
            0,
            // Only this module makes them: a buffer made from Python would hold no
            // storage.
            Py_TPFLAGS_DEFAULT | Py_TPFLAGS_DISALLOW_INSTANTIATION,
            slots,
        };
        type = reinterpret_cast<PyTypeObject*>(PyType_FromSpec(&spec));
    }
    return type;
}

// Returns (buffer, shape): a StorageBuffer over the elements of `data`, which
// `owner` keeps alive, and the shape numpy gives the view.
template <typename Owner, typename T>
PyObject* vallis_storage_view(std::shared_ptr<const Owner> owner, const T* data,
                              std::size_t count, std::initializer_list<std::size_t> shape) {
    PyTypeObject* type = vallis_storage_buffer_type();
    if (type == nullptr) {
        return nullptr;
    }
    auto* buffer = PyObject_New(VallisStorageBuffer, type);
    if (buffer == nullptr) {
        return nullptr;
    }
    buffer->data = nullptr;
    buffer->length = static_cast<Py_ssize_t>(count * sizeof(T));
    buffer->exports = 0;
    try {
        buffer->data = new std::shared_ptr<const void>(std::move(owner), data);
    } catch (...) {
        Py_DECREF(reinterpret_cast<PyObject*>(buffer));
        PyErr_NoMemory();
        return nullptr;
    }
    PyObject* dims = PyTuple_New(static_cast<Py_ssize_t>(shape.size()));
    if (dims == nullptr) {
        Py_DECREF(reinterpret_cast<PyObject*>(buffer));
        return nullptr;
    }
    Py_ssize_t index = 0;
    for (const std::size_t extent : shape) {
        PyObject* item = PyLong_FromSize_t(extent);
        // PyTuple_SetItem steals item, even when it fails.
        if (item == nullptr || PyTuple_SetItem(dims, index++, item) != 0) {
            Py_DECREF(dims);
            Py_DECREF(reinterpret_cast<PyObject*>(buffer));
            return nullptr;
        }
    }
    return Py_BuildValue("(NN)", reinterpret_cast<PyObject*>(buffer), dims);
}

}  // namespace
%}
