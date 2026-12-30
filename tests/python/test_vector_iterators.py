"""No SWIG vector or set class of any vallis.chem extension exports iterator methods.

SWIG_NO_EXPORT_ITERATOR_METHODS is module-wide, so it also strips the std::set
wrappers (``SelectorSet``, ``StringSet``) of ``_select`` and the std::array
wrappers (``Double3Array``, ``Double9Array``) of ``_grid``.
"""

import importlib
import pkgutil

import pytest
from _vector_constructors import has_size_constructor

import vallis.chem
from vallis.chem import _grid, _select
from vallis.chem.select import parse_selector_set

# SWIG's proxy module of each extension, found by listing the package so that a new module is
# covered without being named here.
MODULES = sorted(
    module.name.removesuffix("_ext")
    for module in pkgutil.iter_modules(vallis.chem.__path__)
    if module.name.endswith("_ext")
)
ITERATOR_METHODS = ["begin", "end", "rbegin", "rend", "iterator", "insert", "erase"]
# Sets never had the insert/erase iterator overloads, and erase(x) is still a
# supported key-based removal on them.
SET_ITERATOR_METHODS = ["begin", "end", "rbegin", "rend", "iterator", "__iter__"]


def _classes(suffix):
    for module_name in MODULES:
        module = importlib.import_module(f"vallis.chem.{module_name}")
        for name in sorted(vars(module)):
            cls = getattr(module, name)
            if name.endswith(suffix) and isinstance(cls, type):
                yield module_name, name, cls


def _vector_cases():
    for module_name, name, cls in _classes("Vector"):
        yield pytest.param(cls, id=f"{module_name}.{name}")


def _set_cases():
    # AnnotationSet is a plain class, not a std::set wrapper; `discard` marks
    # the SWIG std::set wrappers.
    for module_name, name, cls in _classes("Set"):
        if hasattr(cls, "discard"):
            yield pytest.param(cls, id=f"{module_name}.{name}")


def test_vector_wrappers_are_collected():
    names = {param.id for param in _vector_cases()}
    assert {
        "_annotation.StringVector",
        "_desalt.StringVector",
        "_grid.DoubleVector",
        "_grid.SymOpVector",
        "_grid.UnsignedIntVector",
        "_health.StringVector",
        "_io.StringVector",
        "_select.UnsignedIntVector",
    } <= names


@pytest.mark.parametrize("cls", list(_vector_cases()))
def test_no_extension_vector_exports_iterator_methods(cls):
    assert [method for method in ITERATOR_METHODS if hasattr(cls, method)] == []
    # Iteration must work without SWIG's iterator: through __getitem__, or the
    # copying __iter__ of _mmpa's vectors. A vector of an element type without
    # a default constructor has no cls(2) (%std_nodefconst_type), so it is
    # iterated empty; the next test keeps a class that has cls(2) from taking
    # that branch.
    if has_size_constructor(cls):
        assert len(list(cls(2))) == 2
    else:
        assert list(cls()) == []


def test_only_vectors_without_a_size_constructor_skip_it():
    without = [param for param in _vector_cases() if not has_size_constructor(param.values[0])]
    for param in without:
        with pytest.raises(TypeError):
            param.values[0](2)
    assert "_mmpa.SeriesMemberVector" in {param.id for param in without}


def test_set_wrappers_are_collected():
    names = {param.id for param in _set_cases()}
    assert {"_select.SelectorSet", "_select.StringSet"} <= names


@pytest.mark.parametrize("cls", list(_set_cases()))
def test_no_extension_set_exports_iterator_methods(cls):
    assert [method for method in SET_ITERATOR_METHODS if hasattr(cls, method)] == []


@pytest.mark.parametrize("cls, size", [(_grid.Double3Array, 3), (_grid.Double9Array, 9)])
def test_array_wrappers_iterate_without_iterator_methods(cls, size):
    values = [float(i) for i in range(size)]
    assert [method for method in SET_ITERATOR_METHODS if hasattr(cls, method)] == []
    assert list(cls(values)) == values


def _round_trip(cls, first, second):
    s = cls()
    s.add(first)
    s.add(second)
    # Iteration falls back to __getitem__ now that __iter__ is gone.
    assert len(s) == 2
    assert first in s
    assert second in s
    return list(s)


def test_string_set_iterates_through_fallback_protocol():
    items = _round_trip(_select.StringSet, "b", "a")
    assert sorted(items) == ["a", "b"]


def test_selector_set_iterates_through_fallback_protocol():
    first, second = parse_selector_set("ALA:1: :A,GLY:2: :A")
    items = _round_trip(_select.SelectorSet, first, second)
    assert sorted(item.to_string() for item in items) == ["ALA:1: :A", "GLY:2: :A"]
