"""The registered entry points release the GIL in the built module.

The GIL assertions in test_native_bindings.py read swig/distance.i, which
describes the interface rather than what SWIG generated from it. A registration
naming a function SWIG never wraps passes them, and so does an extension built
before a registration existed. The tests here look at what a build produced.

The scan reads the wrapper source in the build tree whose shadow module the
import uses. For each function that runs a registered call, it replays the GIL
state through the function's text, from held at the top through every release
and re-acquire the text names, and requires the call to be reached released. It
fails a function whose text it cannot follow: a release or re-acquire out of
turn, a second call, a preprocessor conditional, a release that does not begin a
statement, or a branch, label or block end between that release and the call. A
GIL change or jump the text does not spell out, such as a helper function that
re-acquires the GIL internally, is invisible to that scan. The one condition it
accepts on a release is VALLIS_POOL_SCOPED_CALL's memory-pool gate, which keeps
the GIL when the caller's mode is not thread-safe; test_pool_mode.py checks
that branch.

The parser and replay helpers here are shared with the cluster copy of this
file, which scans the cluster wrapper.
"""

import pathlib
import re

import pytest

_REPO = pathlib.Path(__file__).resolve().parents[3]
_INTERFACE = _REPO / "swig" / "distance.i"
_BUILD_ROOT = _REPO / "build"

# Both comment forms SWIG honours, stripped before registrations are read so
# that a commented-out registration does not count as one. Double-quoted
# strings are matched too and kept, so that a comment marker inside one, such
# as the "/*" of a glob pattern, does not start a comment.
_SWIG_COMMENT_OR_STRING = re.compile(r'"(?:\\.|[^"\\\n])*"|/\*.*?\*/|//[^\n]*', re.DOTALL)
_REGISTRATION = re.compile(r"\bVALLIS_POOL_SCOPED_CALL\((vallis::chem(?:::\w+)+)\)")
# Looser than _REGISTRATION, to count the invocations it fails to parse.
_INVOCATION = re.compile(r"\bVALLIS_POOL_SCOPED_CALL\s*\(")
_DEFINE_LINE = re.compile(r"^[ \t]*%define\b[^\n]*", re.MULTILINE)
# No brace inside a SWIG wrapper body sits alone at the start of a line, so the
# first line holding only "}" closes the function.
_WRAPPER_FUNCTION = re.compile(r"^SWIGINTERN PyObject \*(_wrap_\w+)\(.*?^\}$",
                               re.MULTILINE | re.DOTALL)
# The calls that change whether the running thread holds the GIL. SWIG's
# SWIG_PYTHON_THREAD_* macros expand to PyGILState_Ensure, PyGILState_Release,
# PyEval_SaveThread and PyEval_RestoreThread when SWIG's thread support is on,
# and to nothing otherwise; they are counted as the calls they can become.
_RELEASING = ("Py_BEGIN_ALLOW_THREADS", "Py_UNBLOCK_THREADS", "PyEval_SaveThread",
              "PyEval_ReleaseThread", "PyGILState_Release",
              "SWIG_PYTHON_THREAD_BEGIN_ALLOW", "SWIG_PYTHON_THREAD_END_BLOCK")
_ACQUIRING = ("Py_END_ALLOW_THREADS", "Py_BLOCK_THREADS", "PyEval_RestoreThread",
              "PyEval_AcquireThread", "PyGILState_Ensure",
              "SWIG_PYTHON_THREAD_END_ALLOW", "SWIG_PYTHON_THREAD_BEGIN_BLOCK")
_GIL_CALL = re.compile(rf"\b(?:{'|'.join(_RELEASING + _ACQUIRING)})\b")
_BRANCH = re.compile(r"\b(?:if|else|for|while|do|switch|case|default|goto)\b")
_LABEL = re.compile(r"(?:^|[;{}])[ \t]*(\w+)[ \t]*:(?!:)", re.MULTILINE)
_CONDITIONAL_LINE = re.compile(r"^[ \t]*#[ \t]*(?:if|ifdef|ifndef|elif|else|endif)\b",
                               re.MULTILINE)
_QUALIFIED_CALL = re.compile(r"\b(?:new )?vallis::chem(?:::\w+)+\(")
# VALLIS_POOL_SCOPED_CALL's condition on the release, in swig/distance_in.i,
# as SWIG expands it into the wrapper: a declaration that begins a statement
# and skips the release only under an unsafe memory-pool mode. Text before a
# release that ends this way is the gate, not a condition the scan cannot
# follow. The /*@SWIG...@*/ markers SWIG puts around a nested expansion are
# comments, which the scan blanks.
_POOL_MODE_GATE = re.compile(r"(?:^|[;{}])\s*PyThreadState\s*\*\s*_vallis_saved\s*=\s*"
                             r"_vallis_keep_gil\s*\?\s*nullptr\s*:\s*\Z")
# Under build/, this repository builds into build/<preset> (the CMake presets)
# and build/{wheel_tag} (pyproject's build-dir).
_SHADOW_MODULE_PATTERNS = ("swig/__distance.py", "*/swig/__distance.py")
_WRAPPER_SOURCE = "distancePYTHON_wrap.cxx"


def _call_text(name):
    """Return the text a wrapper uses to run the registered function ``name``.

    A constructor, registered as ``Class::Class``, runs as ``new Class(``.

    :param name: Qualified C++ name of the registration.
    :returns: The call's text, up to its opening parenthesis.
    """
    scope, _, last = name.rpartition("::")
    if scope.rpartition("::")[2] == last:
        return f"new {scope}("
    return f"{name}("


def _registered_names(interface_text):
    """Return the function names registered for GIL release, in file order.

    :param interface_text: The text of swig/distance.i.
    :returns: One qualified C++ name per registration.
    :raises AssertionError: When an invocation of a GIL macro, outside
        comments and ``%define`` lines, does not parse as a registration, since
        the scan would otherwise leave it unchecked.
    """
    code = _SWIG_COMMENT_OR_STRING.sub(
        lambda match: match.group(0) if match.group(0).startswith('"') else "",
        interface_text)
    names = _REGISTRATION.findall(code)
    invocations = len(_INVOCATION.findall(_DEFINE_LINE.sub("", code)))
    assert invocations == len(names), (
        f"{invocations} GIL macro invocations, but only {len(names)} parse as "
        "VALLIS_POOL_SCOPED_CALL(vallis::chem::<scope>::<name>); the rest "
        "would go unchecked")
    return names


def _blank(match):
    """Blank a string literal to ``""`` and a comment to its own line breaks."""
    text = match.group(0)
    if text.startswith('"'):
        return '""'
    return "\n" * text.count("\n") or " "


def _release_problem(function, body, name):
    """Say why ``body`` does not run the registered call released, or None.

    :param function: The wrapper function's name, for the message.
    :param body: The wrapper function's text.
    :param name: The registered qualified name.
    :returns: A description of the first violation found, or None.
    """
    code = _SWIG_COMMENT_OR_STRING.sub(_blank, body)

    def line(position):
        return code.count("\n", 0, position) + 1

    action = _call_text(name)
    calls = [match.start() for match in re.finditer(rf"(?<![\w:]){re.escape(action)}", code)]
    if not calls:
        held = sorted({f"{call}...)" for call in _QUALIFIED_CALL.findall(code)})
        return (f"{function} never calls {action}...); it calls "
                f"{', '.join(held) or 'nothing in vallis::chem::'}")
    if len(calls) > 1:
        return (f"{function} calls {action}...) {len(calls)} times, and the replay "
                "vouches for one call only")
    call = calls[0]
    conditional = _CONDITIONAL_LINE.search(code, 0, call)
    if conditional:
        return (f"{function} has a preprocessor conditional on line "
                f"{line(conditional.start())}, before its call to {action}...)")

    held, last = True, None
    for match in _GIL_CALL.finditer(code, 0, call):
        releases = match.group(0) in _RELEASING
        if releases != held:
            state = "released" if releases else "held"
            return (f"{function} is malformed: {match.group(0)} on line "
                    f"{line(match.start())} finds the GIL already {state}")
        held, last = not releases, match
    if held:
        after = (f"after {last.group(0)} on line {line(last.start())}" if last
                 else "with no release before it")
        return f"{function} reaches {action}...) holding the GIL, {after}"

    # The replay reads the text top to bottom. That is the order that runs only
    # if the release it ended on always runs before the call: it must begin a
    # statement, so no condition governs it alone, and the text between it and
    # the call may hold no branch, no jump target, and no end of the block the
    # release sits in, which would also run the destructor of a scoped release.
    release = last.start()
    preceding = code[:release].rstrip()
    if (preceding and preceding[-1] not in ";{}"
            and not _POOL_MODE_GATE.search(preceding)):
        return (f"{function}'s {last.group(0)} on line {line(release)} does not "
                "begin a statement, so a condition may skip it")
    branch = _BRANCH.search(code, release, call)
    if branch:
        return (f"{function} has `{branch.group(0)}` on line {line(branch.start())}, "
                f"between its release and its call to {action}...)")
    label = _LABEL.search(code, release, call)
    if label:
        return (f"{function} has the label {label.group(1)}: on line "
                f"{line(label.start(1))}, between its release and its call to "
                f"{action}...)")
    depth = 0
    for position in range(release, call):
        depth += {"{": 1, "}": -1}.get(code[position], 0)
        if depth < 0:
            return (f"{function} closes the block holding its release, on line "
                    f"{line(position)}, before its call to {action}...)")
    return None


def _unreleased(names, wrapper_text):
    """Describe each registered call the wrapper does not run with the GIL released.

    The functions that run a registered call are the wrapper functions whose
    text calls it, ``name(`` for a function and ``new Class(`` for a
    constructor registered as ``Class::Class``, since a rename changes the
    wrapper function's name but not that text; and the leaves SWIG names after
    it, ``_wrap_<name>__SWIG_<n>``, or ``_wrap_<name>`` for a name with none.
    Comments and string literals blanked, each must call it exactly once, with
    no preprocessor conditional before the call, and must pass a replay of its
    text from the top down to the call. The replay starts with the GIL held;
    each call in _RELEASING releases it and each in _ACQUIRING re-acquires it,
    and a release while released or a re-acquire while held fails the function
    as malformed. The call must be reached released. So that the text order is
    the order that runs, the release the replay ended on must begin a
    statement, or end the memory-pool gate (_POOL_MODE_GATE), and between it
    and the call there may be no if, else, for, while, do, switch, case,
    default or goto, no label, and no brace closing the block the release sits
    in.

    A GIL change or jump the text does not spell out, such as a helper function
    that re-acquires the GIL internally, is invisible to this scan.

    :param names: Registered qualified names.
    :param wrapper_text: The text of the generated wrapper.
    :returns: One line per registration that no wrapper function calls, and
        one per function that breaks the rule above.
    """
    functions = {match.group(1): match.group(0)
                 for match in _WRAPPER_FUNCTION.finditer(wrapper_text)}
    problems = []
    for name in names:
        action = _call_text(name)
        pattern = re.compile(rf"(?<![\w:]){re.escape(action)}")
        blanked = {function: _SWIG_COMMENT_OR_STRING.sub(_blank, body)
                   for function, body in functions.items()}
        # The wrapper SWIG names after the function is checked too, so one
        # that calls something else is reported rather than overlooked. An
        # overloaded name gets one leaf per overload, which runs the call, and
        # a dispatcher under the plain name, which only picks a leaf.
        scope, _, last = name.rpartition("::")
        stem = f"new_{last}" if scope.rpartition("::")[2] == last else last
        leaf = re.compile(rf"_wrap_{stem}__SWIG_\d+")
        named = {function for function in functions if leaf.fullmatch(function)}
        if not named and f"_wrap_{stem}" in functions:
            named = {f"_wrap_{stem}"}
        checked = sorted(named | {function for function, code in blanked.items()
                                  if pattern.search(code)})
        if not checked:
            problems.append(f"{name} is registered, but no wrapper function calls "
                            f"{action}...)")
        for function in checked:
            problem = _release_problem(function, functions[function], name)
            if problem is not None:
                problems.append(f"{name}: {problem}")
    return problems


def _bound_wrapper(build_root, module_file):
    """Return the wrapper source in the build tree the import uses, or skip.

    A build tree's swig/__distance.py is the shadow module the build copies to
    python/vallis/chem/_distance.py and a wheel installs, so a byte-identical
    copy identifies the build tree whose shadow module is imported. It does not
    identify the extension: a GIL registration is an ``%exception`` directive,
    which changes the C++ wrapper and never the shadow module, so two trees
    whose interfaces differ only in registrations match alike. The scan
    therefore assumes that the matching tree's wrapper is the one the imported
    extension was compiled from. That fails when the wrapper was regenerated
    but did not compile, or when a tree outside the search wrote the imported
    module and an older tree here matches it.

    :param build_root: Directory whose swig/ and */swig/ subdirectories are
        searched for __distance.py.
    :param module_file: The imported vallis.chem._distance module's file.
    :returns: Path of the matching tree's wrapper source.
    """
    module_bytes = module_file.read_bytes()
    candidates = (sorted(path for pattern in _SHADOW_MODULE_PATTERNS
                         for path in build_root.glob(pattern))
                  if build_root.is_dir() else [])
    matches = [path.parent for path in candidates if path.read_bytes() == module_bytes]
    if len(matches) == 1:
        return matches[0] / _WRAPPER_SOURCE
    if matches:
        pytest.skip(f"{len(matches)} build trees hold a shadow module identical "
                    f"to {module_file}, so which wrapper to scan is ambiguous: "
                    f"{', '.join(map(str, matches))}")
    inspected = ", ".join(str(path.parent) for path in candidates) or "none found"
    pytest.skip(f"no {build_root}/swig/__distance.py or {build_root}/*/swig/__distance.py "
                f"is identical to {module_file}; directories inspected: {inspected}")


def test_every_registered_wrapper_releases_the_gil():
    """Every function that runs a registered call releases the GIL, unless
    the caller's memory-pool mode is not thread-safe.

    Scans the wrapper source in the build tree whose shadow module the import
    uses, assuming that wrapper is the one the imported extension was compiled
    from (see _bound_wrapper), and skips when no single build tree matches. A
    registration SWIG never applied fails it: one naming a function SWIG does
    not wrap has no wrapper function, and one placed after the declaration
    leaves the call outside any release.
    """
    from vallis.chem import _distance

    wrapper = _bound_wrapper(_BUILD_ROOT, pathlib.Path(_distance.__file__))
    names = _registered_names(_INTERFACE.read_text(encoding="utf-8"))
    assert names, f"no GIL registrations found in {_INTERFACE}"
    problems = _unreleased(names, wrapper.read_text(encoding="utf-8"))
    assert not problems, "\n".join(problems)


# One registration among lines that name the GIL macro but are not
# registrations: its %define line and two commented-out invocations.
_SYNTHETIC_INTERFACE = """\
%define VALLIS_POOL_SCOPED_CALL(function)
%enddef
// VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::commented)
/* VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::blocked) */
VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::first)
"""


def test_the_registration_parser_skips_defines_and_comments():
    assert _registered_names(_SYNTHETIC_INTERFACE) == ["vallis::chem::distance::first"]


@pytest.mark.parametrize("registration", [
    "VALLIS_POOL_SCOPED_CALL( vallis::chem::distance::spaced)",
    "VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::Outer<int>::nested)",
], ids=["space-after-parenthesis", "nested-scope"])
def test_a_registration_that_does_not_parse_is_refused(registration):
    with pytest.raises(AssertionError, match="2 GIL macro invocations, but only 1 parse"):
        _registered_names(_SYNTHETIC_INTERFACE + registration + "\n")


def test_a_comment_marker_in_a_string_does_not_hide_a_registration():
    text = (_SYNTHETIC_INTERFACE
            + '%pythoncode %{\n_SOURCES = "src/*.py"\n%}\n'
            + "VALLIS_POOL_SCOPED_CALL(vallis::chem::distance::second)\n"
            + "// a later */ that a comment opened inside the string would close on\n")
    assert _registered_names(text) == ["vallis::chem::distance::first",
                                       "vallis::chem::distance::second"]


def _synthetic_wrapper(body):
    """Wrap ``body`` in the shape SWIG gives an unoverloaded wrapper of demo."""
    return ("SWIGINTERN PyObject *_wrap_demo(PyObject *self, PyObject *args) {\n"
            "  PyObject *resultobj = 0;\n"
            f"{body}"
            "  return resultobj;\n"
            "fail:\n"
            "  return NULL;\n"
            "}\n")


def test_a_registered_call_inside_its_release_is_accepted():
    body = ("  {\n"
            "    Py_BEGIN_ALLOW_THREADS\n"
            "    try {\n"
            "      result = vallis::chem::distance::demo(arg1);\n"
            "    } catch (...) {\n"
            "      Py_BLOCK_THREADS\n"
            '      SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception in " "demo");\n'
            "    }\n"
            "    Py_END_ALLOW_THREADS\n"
            "  }\n")
    assert _unreleased(["vallis::chem::distance::demo"], _synthetic_wrapper(body)) == []


def test_a_release_skipped_only_under_an_unsafe_pool_is_accepted():
    """The shape VALLIS_POOL_SCOPED_CALL generates, SWIG's expansion markers included:
    the release is skipped, and the GIL kept, only when the caller's
    memory-pool mode is not thread-safe."""
    marker = "/*@SWIG:swig/distance_in.i,1,VALLIS_POOL_SCOPED_CALL@*/"
    body = ("  {\n"
            f"    {marker}const bool _vallis_keep_gil = unsafe_mode();\n"
            "    PyThreadState* _vallis_saved =\n"
            "      _vallis_keep_gil ? nullptr : PyEval_SaveThread();\n"
            "    try {\n"
            "      result = vallis::chem::distance::demo(arg1);\n"
            "    } catch (...) {\n"
            "      if (_vallis_saved) PyEval_RestoreThread(_vallis_saved);\n"
            "      vallis_distance_set_error();\n"
            "      SWIG_fail;\n"
            "    }\n"
            "    if (_vallis_saved) PyEval_RestoreThread(_vallis_saved);\n"
            "    /*@SWIG@*/\n"
            "  }\n")
    assert _unreleased(["vallis::chem::distance::demo"], _synthetic_wrapper(body)) == []


def test_a_registration_with_no_wrapper_function_is_refused():
    """A registration naming a function SWIG never wrapped, as oecluster's
    removed ``cdist`` one did, has no function to check, and is reported
    rather than passed."""
    problems = _unreleased(["vallis::chem::distance::cdist"], _synthetic_wrapper(""))
    assert problems == [
        "vallis::chem::distance::cdist is registered, but no wrapper function calls "
        "vallis::chem::distance::cdist(...)"]


@pytest.mark.parametrize("body, reason", [
    (("  result = vallis::chem::distance::demo(arg1);\n"
      "  Py_BEGIN_ALLOW_THREADS\n"
      "  Py_END_ALLOW_THREADS\n"),
     "holding the GIL, with no release before it"),
    (("#if 0\n"
      "  Py_BEGIN_ALLOW_THREADS\n"
      "#endif\n"
      "  result = vallis::chem::distance::demo(arg1);\n"
      "#if 0\n"
      "  Py_END_ALLOW_THREADS\n"
      "#endif\n"),
     "preprocessor conditional"),
    (("  Py_BEGIN_ALLOW_THREADS\n"
      "  prepare(arg1);\n"
      "  Py_END_ALLOW_THREADS\n"
      "  result = vallis::chem::distance::demo(arg1);\n"),
     "holding the GIL, after Py_END_ALLOW_THREADS"),
    (("  Py_BEGIN_ALLOW_THREADS\n"
      "  result = vallis::chem::distance::other(arg1);\n"
      "  Py_END_ALLOW_THREADS\n"),
     "never calls vallis::chem::distance::demo(...); it calls "
     "vallis::chem::distance::other("),
    (("  Py_BEGIN_ALLOW_THREADS\n"
      "  Py_BLOCK_THREADS\n"
      "  result = vallis::chem::distance::demo(arg1);\n"
      "  Py_UNBLOCK_THREADS\n"
      "  Py_END_ALLOW_THREADS\n"),
     "holding the GIL, after Py_BLOCK_THREADS"),
    (("  Py_BEGIN_ALLOW_THREADS\n"
      "  PyGILState_STATE state = PyGILState_Ensure();\n"
      "  result = vallis::chem::distance::demo(arg1);\n"
      "  PyGILState_Release(state);\n"
      "  Py_END_ALLOW_THREADS\n"),
     "holding the GIL, after PyGILState_Ensure"),
    (("  Py_BEGIN_ALLOW_THREADS\n"
      "  Py_UNBLOCK_THREADS\n"
      "  result = vallis::chem::distance::demo(arg1);\n"
      "  Py_END_ALLOW_THREADS\n"),
     "malformed: Py_UNBLOCK_THREADS on line 4 finds the GIL already released"),
    (("  Py_BEGIN_ALLOW_THREADS\n"
      "  if (ready) {\n"
      "    result = vallis::chem::distance::demo(arg1);\n"
      "  }\n"
      "  Py_END_ALLOW_THREADS\n"),
     "has `if` on line 4"),
    (("  if (ready) {\n"
      "    Py_BEGIN_ALLOW_THREADS\n"
      "  }\n"
      "  result = vallis::chem::distance::demo(arg1);\n"
      "  Py_END_ALLOW_THREADS\n"),
     "closes the block"),
    (("  if (ready)\n"
      "    Py_BEGIN_ALLOW_THREADS\n"
      "  result = vallis::chem::distance::demo(arg1);\n"
      "  Py_END_ALLOW_THREADS\n"),
     "does not begin a statement"),
    (("  PyThreadState* saved = ready ? nullptr : PyEval_SaveThread();\n"
      "  result = vallis::chem::distance::demo(arg1);\n"
      "  if (saved) PyEval_RestoreThread(saved);\n"),
     "does not begin a statement"),
    (("  goto released;\n"
      "  Py_BEGIN_ALLOW_THREADS\n"
      "released:\n"
      "  result = vallis::chem::distance::demo(arg1);\n"
      "  Py_END_ALLOW_THREADS\n"),
     "label released: on line 5"),
], ids=["marker-after-the-call", "marker-only-under-if-0", "call-after-the-end",
        "no-call", "blocked-before-the-call", "gilstate-ensure-before-the-call",
        "double-release", "branch-after-the-release", "release-in-a-closed-block",
        "release-under-a-braceless-if", "release-under-another-condition",
        "label-after-the-release"])
def test_a_registered_call_outside_its_release_is_refused(body, reason):
    problems = _unreleased(["vallis::chem::distance::demo"], _synthetic_wrapper(body))
    assert len(problems) == 1, problems
    assert reason in problems[0], problems
