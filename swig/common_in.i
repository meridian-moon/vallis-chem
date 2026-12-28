// swig/common_in.i
// The exception handling, GIL release and return-by-copy macros shared by the
// fingerprint, descriptor and similarity interfaces.
//
// Include this file before the interface's %import lines, so its support is
// read here and not first under %import. Each interface then calls
// VALLIS_DEFAULT_EXCEPTION after its last %import: io.i installs its own global
// %exception, which would replace this one if it came earlier, and this module
// must not pick up the handlers of the interfaces it imports.

%{
#include "vallis/chem/detail/pool_mode.h"
%}

// std::invalid_argument (bad options, mismatched specs) becomes ValueError;
// every other C++ exception becomes RuntimeError.
%define VALLIS_DEFAULT_EXCEPTION
%exception {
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

// Runs the named function with the GIL released and maps C++ exceptions as
// VALLIS_DEFAULT_EXCEPTION does, taking the GIL back first. The caller must
// have checked that the function touches no Python object and no data another
// thread can change while it runs.
%define VALLIS_RELEASE_GIL(function)
VALLIS_RELEASE_GIL_WHEN(function, true)
%enddef

// VALLIS_RELEASE_GIL for a function that runs OpenEye's own algorithms. Under a
// memory-pool mode that is not thread-safe it keeps the GIL, which keeps
// out other such calls. The application answers for its own OpenEye calls.
%define VALLIS_RELEASE_GIL_FOR_OPENEYE(function)
VALLIS_RELEASE_GIL_WHEN(
    function, vallis::chem::detail::pool_is_thread_safe(OESystem::OEGetMemPoolMode()))
%enddef

// The shared body: releases the GIL when the C++ expression condition is true, read
// once before the call.
%define VALLIS_RELEASE_GIL_WHEN(function, condition)
%exception function {
    PyThreadState* _vallis_thread_state = (condition) ? PyEval_SaveThread() : nullptr;
    const auto _vallis_take_gil = [&_vallis_thread_state] {
        if (_vallis_thread_state != nullptr) {
            PyEval_RestoreThread(_vallis_thread_state);
        }
    };
    try {
        $action
        _vallis_take_gil();
    } catch (const std::invalid_argument& e) {
        _vallis_take_gil();
        SWIG_exception(SWIG_ValueError, e.what());
    } catch (const std::exception& e) {
        _vallis_take_gil();
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        _vallis_take_gil();
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}
%enddef

// Accessors that return a reference into their owner give Python a copy,
// because a view would dangle once Python collects the owner. Each argument
// is one C++ type name.
%define VALLIS_RETURN_COPY(...)
%formacro(VALLIS_RETURN_COPY_ONE, __VA_ARGS__)
%enddef

%define VALLIS_RETURN_COPY_ONE(TYPE)
%typemap(out) const TYPE& {
    $result = SWIG_NewPointerObj(new TYPE(*$1), $descriptor(TYPE*), SWIG_POINTER_OWN);
}
%enddef
