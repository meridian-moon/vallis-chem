"""The GIL-released mmpa wrappers read no Python-owned aggregate in place.

Another thread may set a string field of an options struct, or append to a
``*List``, while a wrapper runs its C++ call with the GIL released; reading
that object in place would then read freed or moved storage. These tests scan
the generated wrapper source, as oemmpa's ``test_gil_release.py`` did, for the
copy swig/mmpa.i takes before the release.
"""

import re
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[3]
RELEASE = "SWIG_PYTHON_THREAD_BEGIN_ALLOW"
MMPA = "vallis::chem::mmpa::"


def _generated_wrapper():
    """Return the most recently generated mmpa wrapper source, or None."""
    candidates = sorted(
        REPO_ROOT.glob("build/*/swig/mmpaPYTHON_wrap.cxx"), key=lambda path: path.stat().st_mtime
    )
    return candidates[-1] if candidates else None


WRAP = _generated_wrapper()
pytestmark = pytest.mark.skipif(WRAP is None, reason="generated SWIG wrapper not built")


@pytest.fixture(scope="module")
def wrapper_text():
    """Return the whole generated wrapper translation unit."""
    assert WRAP is not None
    return WRAP.read_text()


def _wrapper_source(text, name):
    """Return the generated source of a single wrapper function.

    :param text: The whole generated wrapper translation unit.
    :param name: Wrapper function name without its ``_wrap_`` prefix.
    :returns: The text from that wrapper's definition to the next definition.
    """
    start = text.index("SWIGINTERN PyObject *_wrap_" + name + "(")
    return text[start : text.index("\nSWIGINTERN ", start + 1)]


def _assert_copied_before_release(text, wrapper, argument, held_type):
    """Assert that ``wrapper`` passes argument ``argument`` as a copy taken under the GIL.

    :param text: The whole generated wrapper translation unit.
    :param wrapper: Wrapper function name without its ``_wrap_`` prefix.
    :param argument: The argument's position, as in SWIG's ``argN``.
    :param held_type: The C++ type of the local copy, as SWIG spells it.
    """
    source = _wrapper_source(text, wrapper)
    before, macro, after = source.partition(RELEASE)
    assert macro, f"{wrapper} should release the GIL"
    copy = f"copy{argument}"
    assert f"{held_type} {copy} ;" in before, f"{wrapper} must hold argument {argument} by value"
    assert re.search(rf"\b{copy} = \*", before), (
        f"{wrapper} must copy argument {argument} before the GIL is released"
    )
    assert f"arg{argument} = &{copy};" in before, (
        f"{wrapper} must pass the copy of argument {argument} to the call"
    )
    # argpN is the pointer into the Python object; ptr is the same for a vector.
    assert not re.search(rf"\bargp{argument}\b|\bptr\b", after), (
        f"{wrapper} must not read the Python-owned argument {argument} after releasing the GIL"
    )


STRUCT_ARGUMENTS = (
    ("Analyzer_add_molecules_from_smiles_file__SWIG_0", 3, "SmilesFileOptions"),
    ("Analyzer_generate__SWIG_0", 3, "GenerateOptions"),
    ("Analyzer_find_opportunities__SWIG_0", 3, "OpportunityOptions"),
    ("annotate_kramer_statistics__SWIG_0", 2, "ExperimentalUncertainty"),
    ("annotate_kramer_statistics__SWIG_0", 3, "KramerConfig"),
    ("annotate_kramer_statistics__SWIG_1", 2, "ExperimentalUncertainty"),
    ("annotate_kramer_statistics__SWIG_2", 2, "ExperimentalUncertainty"),
    ("annotate_kramer_statistics__SWIG_2", 3, "KramerConfig"),
    ("annotate_kramer_statistics__SWIG_3", 2, "ExperimentalUncertainty"),
    ("compute_transform_statistics__SWIG_2", 4, "ExperimentalUncertainty"),
    ("compute_transform_statistics__SWIG_2", 5, "KramerConfig"),
    ("compute_transform_statistics__SWIG_3", 4, "ExperimentalUncertainty"),
    ("DuckDBStore_get_pairs__SWIG_1", 2, "QueryOptions"),
    ("DuckDBStore_get_transforms__SWIG_1", 2, "QueryOptions"),
    ("DuckDBStore_find_query_environments__SWIG_0", 3, "RuleSelection"),
    ("DuckDBStore_predict_query_property_delta__SWIG_0", 4, "RuleSelection"),
)


@pytest.mark.parametrize(("wrapper", "argument", "record"), STRUCT_ARGUMENTS)
def test_options_are_copied_before_the_gil_is_released(wrapper_text, wrapper, argument, record):
    _assert_copied_before_release(wrapper_text, wrapper, argument, MMPA + record)


VECTOR_ARGUMENTS = (
    *((f"compute_transform_statistics__SWIG_{n}", 1, f"{MMPA}Transform") for n in range(4)),
    ("Analyzer_add_properties_from_csv_file__SWIG_0", 4, "std::string"),
    ("DuckDBStore_add_properties_from_csv_file__SWIG_0", 4, "std::string"),
    ("DuckDBStore__transforms_for_rule_environments", 2, f"{MMPA}RuleEnvironmentStatistics"),
)


@pytest.mark.parametrize(("wrapper", "argument", "element"), VECTOR_ARGUMENTS)
def test_list_proxies_are_copied_before_the_gil_is_released(
    wrapper_text, wrapper, argument, element
):
    _assert_copied_before_release(wrapper_text, wrapper, argument, f"std::vector< {element} >")
    # A Python list is converted into a fresh vector the wrapper owns, so only
    # a proxy, which SWIG would pass in place, is copied: not twice for a list.
    before = _wrapper_source(wrapper_text, wrapper).partition(RELEASE)[0]
    assert f"if (SWIG_IsNewObj(res{argument})) {{\n      arg{argument} = ptr;" in before


# Python-owned pointer arguments a GIL-released wrapper may read in place, and why.
NOT_COPIED = {
    # A str is converted into a fresh std::string; nothing wraps std::string.
    "std::string",
    # The Analyzer DuckDBStore.save_analyzer reads is the call's subject, as
    # self is: oemmpa had it as self of Analyzer.SaveTo.
    MMPA + "Analyzer",
    # No Python mutator, so a concurrent read cannot see it change.
    "vallis::chem::desalt::Desalter",
}


def _releasing_wrappers(text):
    """Yield (name, source) for each generated wrapper that releases the GIL."""
    starts = [m.start() for m in re.finditer(r"^SWIGINTERN PyObject \*_wrap_", text, re.M)]
    for start, end in zip(starts, [*starts[1:], len(text)], strict=True):
        source = text[start:end]
        if RELEASE in source:
            yield re.match(r"SWIGINTERN PyObject \*_wrap_(\w+)", source).group(1), source


def test_every_releasing_wrapper_copies_its_python_owned_arguments(wrapper_text):
    # The sweep that keeps the rule as wrappers are added: every pointer
    # argument of a GIL-releasing wrapper either points at a copy taken
    # before the release, or at the local an optional converts into, or is a
    # type NOT_COPIED explains. The receiver (arg1 of a method wrapper, whose
    # name starts with its class) is self.
    releasing = dict(_releasing_wrappers(wrapper_text))
    assert len(releasing) > 50, "expected the GIL-released wrappers of swig/mmpa.i"
    unguarded = []
    for name, source in releasing.items():
        before = source.partition(RELEASE)[0]
        for match in re.finditer(r"^  (.+?) \*arg(\d+) = 0 ;$", before, re.M):
            pointee, argument = match.group(1), int(match.group(2))
            if argument == 1 and name[0].isupper():
                continue
            if pointee in NOT_COPIED:
                continue
            local = "temp" if pointee.startswith("std::optional<") else "copy"
            if f"arg{argument} = &{local}{argument};" not in before:
                unguarded.append(f"{name}: arg{argument} ({pointee})")
    assert not unguarded, "read in place with the GIL released: " + ", ".join(unguarded)
