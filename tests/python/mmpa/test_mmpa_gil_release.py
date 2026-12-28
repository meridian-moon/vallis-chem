"""The GIL-released mmpa wrappers read no Python-owned aggregate in place.

Another thread may set a string field of an options struct, or append to a
``*List``, while a wrapper runs its C++ call with the GIL released; reading
that object in place would then read freed or moved storage. These tests scan
the generated wrapper source, as oemmpa's ``test_gil_release.py`` did, for the
copy swig/mmpa.i takes before the release. That file's tests are ported at the
end of this one: which wrappers release the GIL (the %threadallow list of
swig/mmpa.i) and the by-value copies of a selection, request or options.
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


# ---------------------------------------------------------------------------
# oemmpa's test_gil_release.py, ported against the generated _mmpa wrapper.
# ---------------------------------------------------------------------------
SWIG_INTERFACE = REPO_ROOT / "swig" / "mmpa.i"


def _snake(name):
    """SWIG's undercase rename of a C++ method name."""
    return re.sub(r"(?<=[a-z0-9])(?=[A-Z])", "_", name).lower()


def _threadallow_wrappers():
    """The wrapper name prefix of each %threadallow line of swig/mmpa.i.

    A method ``Class::Method`` is wrapped as ``Class_method`` (or
    ``Class__method`` when Python renames it private), a free function under
    its own name.
    """
    names = re.findall(
        r"^%threadallow vallis::chem::mmpa::([\w:]+);", SWIG_INTERFACE.read_text(), re.M
    )
    assert len(names) > 30, "expected the %threadallow list of swig/mmpa.i"
    prefixes = []
    for name in names:
        owner, _, method = name.rpartition("::")
        prefixes.append(f"{owner}_" + _snake(method) if owner else name)
    return prefixes


def _wrappers_of(text, prefix):
    """Every wrapper body of ``prefix``: the method itself or one of its overloads."""
    private = re.escape(prefix).replace("_", "__", 1)
    pattern = rf"^SWIGINTERN PyObject \*_wrap_({re.escape(prefix)}|{private})(__SWIG_\d+)?\("
    return [match.group(0) for match in re.finditer(pattern, text, re.M)]


def test_target_methods_release_gil(wrapper_text):
    releasing = set(dict(_releasing_wrappers(wrapper_text)))
    listed = set()
    for prefix in _threadallow_wrappers():
        bodies = _wrappers_of(wrapper_text, prefix)
        assert bodies, f"{prefix} is not a wrapper any more"
        names = {re.match(r"SWIGINTERN PyObject \*_wrap_(\w+)\(", body).group(1) for body in bodies}
        # An overloaded method's dispatcher only picks an overload; each overload releases.
        overloads = {name for name in names if "__SWIG_" in name} or names
        assert overloads <= releasing, f"{prefix}: {sorted(overloads - releasing)} hold the GIL"
        listed |= overloads
    # Exclusivity: no wrapper outside the list releases the GIL.
    assert releasing <= listed, f"not in the %threadallow list: {sorted(releasing - listed)}"
    # Getters, and the Arrow exports, which read the Python-owned rows in place,
    # stay GIL-held.
    for name in ("Analyzer_get_method_name", "Analyzer_get_stripped_names",
                 "Analyzer_produces_series", "DuckDBStore_get_series_count",
                 "MatchedPairList__to_arrow", "PairQuery__to_arrow"):
        assert re.search(rf"^SWIGINTERN PyObject \*_wrap_{name}\(", wrapper_text, re.M), name
        assert name not in releasing, f"{name} should not release the GIL"


def _assert_held_by_value(text, wrapper, record):
    """Assert that ``wrapper`` copies its ``record`` argument before releasing the GIL.

    The argument is a Python object whose fields are writable, so the GIL-free
    call must read a copy taken while the GIL is still held: reading it through
    a pointer after the release would let another thread change it mid-call.
    """
    before, macro, after = _wrapper_source(text, wrapper).partition(RELEASE)
    assert macro, f"{wrapper} should release the GIL"
    assert re.search(rf"{MMPA}{record} arg\d+ ;", before), f"{wrapper} must take it by value"
    assert re.search(r"arg\d+ = \*\w+;", before), f"{wrapper} must copy it before the release"
    assert record not in after, f"{wrapper} must not read the Python-owned {record} afterwards"


def test_series_selection_is_copied_before_the_gil_is_released(wrapper_text):
    # All three Analyzer.get_series overloads release; only the selection one
    # takes a Python object, and it copies it first. The store's read likewise.
    for overload in ("Analyzer_get_series__SWIG_0", "Analyzer_get_series__SWIG_1",
                     "DuckDBStore_get_series__SWIG_1"):
        _, macro, after = _wrapper_source(wrapper_text, overload).partition(RELEASE)
        assert macro, f"{overload} should release the GIL"
        assert "SeriesSelection" not in after
    _assert_held_by_value(wrapper_text, "Analyzer_get_series__SWIG_2", "SeriesSelection")
    _assert_held_by_value(wrapper_text, "DuckDBStore_get_series__SWIG_0", "SeriesSelection")


@pytest.mark.parametrize(("wrapper", "record"), (
    ("DuckDBStore_rank_next_substituents", "SubstituentRankingRequest"),
    ("DuckDBStore_find_similar_series", "SeriesSimilarityRequest"),
    ("DuckDBStore_build_series_network", "SeriesNetworkRequest"),
))
def test_query_requests_are_copied_before_the_gil_is_released(wrapper_text, wrapper, record):
    _assert_held_by_value(wrapper_text, wrapper, record)


@pytest.mark.parametrize("wrapper", (
    "Analyzer_get_pairs__SWIG_1", "Analyzer_get_transforms__SWIG_1",
    "DuckDBStore_save_analyzer__SWIG_1",
))
def test_query_options_are_copied_before_the_gil_is_released(wrapper_text, wrapper):
    _assert_held_by_value(wrapper_text, wrapper, "QueryOptions")
