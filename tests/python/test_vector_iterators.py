"""SWIG vector and set classes in io, health, annotation and select export no iterator methods.

SWIG_NO_EXPORT_ITERATOR_METHODS is module-wide, so it also strips the std::set
wrappers (``SelectorSet``, ``StringSet``) of ``_select``.
"""

import importlib

import pytest

from vallis.chem import _select
from vallis.chem.select import parse_selector_set

MODULES = ["_io", "_health", "_annotation", "_select"]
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


@pytest.mark.parametrize("cls", list(_vector_cases()))
def test_no_extension_vector_exports_iterator_methods(cls):
    assert [method for method in ITERATOR_METHODS if hasattr(cls, method)] == []
    # Iteration must fall back to __getitem__ now that __iter__ is gone.
    assert len(list(cls(2))) == 2


def test_set_wrappers_are_collected():
    names = {param.id for param in _set_cases()}
    assert {"_select.SelectorSet", "_select.StringSet"} <= names


@pytest.mark.parametrize("cls", list(_set_cases()))
def test_no_extension_set_exports_iterator_methods(cls):
    assert [method for method in SET_ITERATOR_METHODS if hasattr(cls, method)] == []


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
