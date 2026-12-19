# Structure Annotations Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** `docs/hyperpowers/specs/2026-12-17-structure-annotations-design.md`

**Goal:** Add the MolAnnotation module to vallis-chem (annotation data model, indexed sets, sequence maps, JSON, attaching to and resolving against OpenEye objects, header annotations) and the StructureAnnotation module to vallis-bio (UniProtKB entry parser, annotator and fetch helper).

**Architecture:** Every annotation is one `Annotation` record; seven `<Kind>Annotation` subclasses add typed accessors and validation without data. `AnnotationSet` stores records by value with indexes, reference sequences and two-layer sequence maps built by a built-in semi-global aligner. Sets attach to molecules and design units as one JSON string; vallis-bio's annotator builds sets from UniProtKB REST JSON using the core functions.

**Tech Stack:** C++17, OpenEye Toolkits 2026.1 (OEChem, OEBio), nlohmann/json 3.11.3 (private), SWIG 4.4.1+, Python 3.11+, GoogleTest 1.15.2, pytest, CMake 3.26+.

## Global Constraints

- C++17, CMake >= 3.26, SWIG >= 4.4.1, Python >= 3.11, OpenEye Toolkits 2026.1 linked shared.
- MolAnnotation builds into the single `libvallis_chem` with its own SWIG extension `_MolAnnotation_ext`; headers and `MolAnnotation.i` ship in the SDK; vallis-bio `%import`s `MolAnnotation.i`.
- Names: `Vallis::MolAnnotation`, `vallis.chem.MolAnnotation`, headers `vallis/chem/MolAnnotation/`; `Vallis::StructureAnnotation`, `vallis.bio.StructureAnnotation`, headers `vallis/bio/StructureAnnotation/`.
- Correction (2026-12-18), names: main's decision record `2026-12-17-lowercase-module-names-under-vallis-chem.md` replaces the PascalCase `Mol*` names, and the user chose to rename the annotation modules now. vallis-chem: namespace `vallis::chem::annotation`, Python `vallis.chem.annotation`, headers `include/vallis/chem/annotation/` with the umbrella `include/vallis/chem/annotation.h`, sources `src/annotation/`, SWIG `swig/annotation.i`, tests `tests/cpp/annotation/` and `tests/python/annotation/`, laid out as main's `select` module is. vallis-bio: `vallis::bio::annotation`, `vallis.bio.annotation`, headers `include/vallis/bio/annotation/` with the umbrella `include/vallis/bio/annotation.h`, sources `src/annotation/`, SWIG `swig/annotation.i` (which `%import`s vallis-chem's `annotation.i`), tests `tests/cpp/annotation/` and `tests/python/annotation/`. Wherever a task below names `MolAnnotation` or `StructureAnnotation` paths, namespaces, modules or the `_MolAnnotation_ext` extension, use these names instead. Class names (`<Kind>Annotation`, `AnnotationSet`, `UniProtAnnotator`, ...) are unchanged.
- Classes and methods PascalCase, free functions lower_snake_case, constants and enumerators CAPITAL_SNAKE_CASE, variables lower_snake_case. Doxygen comments in the `/// \brief` style.
- New MolAnnotation and StructureAnnotation headers use `#pragma once` and `/// \file`, as MolIO's headers do.
- Logic is C++ with thin Python bindings; the UniProtKB fetch helper is the only Python-only logic.
- nlohmann/json is private: included only in `.cpp` files, linked `PRIVATE` through `$<BUILD_INTERFACE:...>`.
- Python reads fields and options by value (`naturalvar`, return-copy typemaps); no Python-visible object borrows a molecule.
- `std::invalid_argument` maps to Python `ValueError`, `std::out_of_range` to `IndexError`, other `std::exception` to `RuntimeError`.
- Tests never use the network. Fixtures are committed: wwPDB files (CC0) and UniProtKB JSON (CC BY 4.0, credited in `THIRD_PARTY_NOTICES.txt` of each repository that commits them).
- clang-format, clang-tidy, ruff and mypy cover all new code.
- Versions: vallis-chem 0.1.0 to 0.2.0 and vallis-bio 0.1.0 to 0.2.0 with `vrzn bump minor -y`; vallis-bio's `vallis-chem==` pins (`pyproject.toml` lines 2 and 27, and `.github/workflows/build-wheels.yml` `VALLIS_CHEM_VERSION`) edited by hand to `0.2.0`.
- Correction (2026-12-18), versions: main reached vallis-chem 0.2.0 after this branch began, so main is merged into the branch and vallis-chem goes 0.2.0 to 0.3.0 with `vrzn bump minor -y`; vallis-bio still goes 0.1.0 to 0.2.0, and its `vallis-chem==` pins are edited by hand to `0.3.0`.
- Commits follow the repository owner's git rules (no attribution lines) and pass `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` with `hits: 0`.
- Working copies: vallis-chem work happens only in `/Users/johnss51/Development/cpp/vallis-chem/.worktrees/structure-annotations` (branch `structure-annotations`); vallis-bio work only in `/Users/johnss51/Development/cpp/vallis-bio/.worktrees/structure-annotations` (branch `structure-annotations`, created in Task 25). Never build, install or switch branches in either repository's main checkout: other sessions are working there.
- Git commands that write under `.git/worktrees` (`add`, `commit`, `worktree add`) fail in the Bash sandbox; run them with the sandbox off.
- Network commands (package installs, fixture downloads, the Task 29 endpoint check) use the proxy settings the shell already has. Do not set or export `HTTP_PROXY`, `HTTPS_PROXY` or `NO_PROXY`; when a download is refused inside the sandbox, rerun that one command with the sandbox off.
- Spec addition (planning, 2026-12-17): the spec's map JSON stores runs and each construct position's observed residue, which cannot reproduce identity or the substitutions `annotate_sequence_differences` needs after a round trip. Each map entry therefore also carries `construct_sequence` (one letter per construct position) and `expression_tags` (1-based construct positions). The spec's fields keep their form.
- Spec addition (planning, 2026-12-17): the spec defines the omitted-value marker the writer emits but not what the reader returns. It reads back as a `Blob` with empty bytes, the recorded MIME type and `omitted = true`; the writer writes such a blob as the marker again, with `$type` `molecule` when its MIME type is one of the five molecule types, else `blob`.
- Spec deviation (planning, 2026-12-17): the spec's aligner takes a modified residue's parent "from MODRES, or the component's parent in OEBio's residue data". OEBio's `OEResidueCategoryData` has no parent lookup (checked in `oebio/api/oebio/`), so the parent comes from MODRES, then from the fixed table `MODIFIED_RESIDUE_PARENTS` (Task 12), else `X`.
- **Merge-expected files:** `CMakeLists.txt`, `swig/MolAnnotation.i`, `include/vallis/chem/MolAnnotation/MolAnnotation.h`, `tests/cpp/MolAnnotation/CMakeLists.txt`, `python/vallis/chem/MolAnnotation/__init__.py`, `swig/StructureAnnotation.i`, `include/vallis/bio/StructureAnnotation/StructureAnnotation.h`, `tests/cpp/StructureAnnotation/CMakeLists.txt`, `python/vallis/bio/StructureAnnotation/__init__.py`

## Review Focus

- Alternate locations: a residue with A and B atoms. A residue target resolves to both; an atom target keyed with `alt_loc` B resolves only to B; `ForAtom` on the B atom finds it. Test: Task 19 on `1A6M.pdb`.
- Insertion codes inside residue ranges: a range 52 to 53 contains 52A and 52B and not 51A. Test: Task 9.
- Multi-character chain ids: chains `AA` and `AB` never collide in keys, indexes or resolution. Test: Task 3 and Task 19.
- Molecules with no residue data or no header (an SDF ligand): keys have an empty chain and number 0, `annotate_from_header` adds nothing, `align_to_reference` on such a molecule throws `std::invalid_argument` naming the chain. Test: Task 3, Task 14, Task 23 on `STI_ideal.sdf`.
- Non-ASCII text and large values: a label, property and provenance with UTF-8 text and a 200 KB string survive JSON and attaching unchanged. Test: Task 11 and Task 20.

## Grounding

- Module registration checklist: `README.md:472-501` ("Adding a module"), every place a new module is named.
- Library sources per module: `CMakeLists.txt:128-134` (`VALLIS_CHEM_MODULES`), `CMakeLists.txt:170-193` (`VALLIS_CHEM_MolHealth_SOURCES`), `CMakeLists.txt:236-241` (per-module private include directory).
- nlohmann/json private link: `CMakeLists.txt:59-66` (FetchContent v3.11.3), `CMakeLists.txt:249-266` (`$<BUILD_INTERFACE:nlohmann_json::nlohmann_json>` PRIVATE).
- SDK staging: `CMakeLists.txt:339-352` (headers copied whole; `.i` files listed), `CMakeLists.txt:363` (`add_dependencies(vallis_chem_sdk ...)`), `CMakeLists.txt:410-421` (generated proxies excluded from the wheel).
- SWIG module declaration: `swig/CMakeLists.txt:71-88` (`openeye_add_swig_module(NAME _MolHealth ...)` and `OUTPUT_NAME _MolHealth_ext`), `swig/CMakeLists.txt:92-102` (wheel install list).
- SWIG interface shape: `swig/MolHealth.i:3-44` (module, includes, `%exception` mapping), `swig/MolHealth.i:89-106` (`naturalvar`, `MOLHEALTH_RETURN_COPY`), `swig/MolHealth.i:115-124` (vector templates), `swig/MolHealth.i:137-145` (`%extend` with `%pythoncode`).
- OpenEye objects into C++: `swig/openeye_typemaps.i:365` (`OEMolBase`), `:372` (`OEAtomBase`), `:397` (`OEDesignUnit`), `:402-403` (`OEInteractionHint`, `OEInteractionHintContainer`); no out typemaps exist (`:410-413` is the only one), so no function returns an OpenEye object to Python.
- Value structs and enums: `include/vallis/chem/MolHealth/result.h:16-55` (enum class with CAPITAL_SNAKE values, structs with default member initializers, `///<` docs).
- Residue identifiers from an atom: `src/MolHealth/common.cpp:43` (`chain_id_of` returns trimmed `GetExtChainID()`), `src/MolHealth/common.cpp:80-91` (`make_atom_ref`), `include/vallis/chem/MolHealth/detail/common.h:22-31`.
- Writing generic data on atoms: `src/MolHealth/index.cpp:174-238` (`annotate_molecule`: validate first, `OEGetTag`, delete then write).
- JSON writing: `src/MolHealth/json.cpp:5,16` (nlohmann only in the `.cpp`, `nlohmann::ordered_json`), `src/MolHealth/json.cpp:142-149` (schema version and library version at the root). No JSON reader exists in the repository: none.
- Process-wide singleton: `include/vallis/chem/MolIO/format_registry.h:20-31,57-79`, `src/MolIO/format_registry.cpp:31-34` (function-local static, `std::shared_mutex`).
- Header model: `include/vallis/chem/MolIO/structure/oemol_bridge.h:56-68` (`from_oemol`), `include/vallis/chem/MolIO/structure/structure.h:33-39,116-159,237-245,407-447`; production caller `src/MolIO/mmcif_handler.cpp:186-199`.
- C++ tests: `tests/cpp/CMakeLists.txt:1-14`, `tests/cpp/MolHealth/CMakeLists.txt:1-47` (executable, data-dir define, `gtest_discover_tests`), `tests/cpp/test_helpers.h:16-32` (fixture paths), `tests/cpp/MolHealth/test_index.cpp:174-239` (`TEST(Suite, Name)` shape).
- Python tests: `tests/python/conftest.py:8-33` (`DATA_DIR`, fixtures), `tests/python/MolHealth/test_locations.py:1-58` (imports, test classes).
- Python subpackage: `python/vallis/chem/MolHealth/__init__.py:1-106` (explicit re-exports, sorted `__all__`), `python/vallis/chem/__init__.py:18` (`_prepare` extension list).
- Packaging lists: `pyproject.toml:50,117-122,147-166`, `python/pyproject.toml:27-36`, `scripts/check_wheel.py:35-43,96`, `tests/python/test_check_wheel.py:23-35`, `tests/python/MolHealth/test_extension_layout.py:23`, `.gitignore:207-214`, `.clang-tidy:20`, `scripts/lint_cpp.sh:24-27`.
- vallis-bio module wiring: `bio:CMakeLists.txt:70-114` (finds vallis-chem through Python, `find_package(VallisChem ... EXACT)`), `bio:CMakeLists.txt:133-155` (flat `VALLIS_BIO_SOURCES`), `bio:CMakeLists.txt:200-205` (links), `bio:swig/CMakeLists.txt:47-68`, `bio:swig/StructureHealth.i:3-55` (`%import "MolHealth.i"`, includes before the import), `bio:python/vallis/bio/__init__.py:51`, `bio:tests/cpp/StructureHealth/CMakeLists.txt:1-52`, `bio:tests/cpp/test_helpers.h:14-37`. (`bio:` is `/Users/johnss51/Development/cpp/vallis-bio`.)
- Changelog and docs: `CHANGELOG.md:1-24`, `README.md:8-18` (module list), `THIRD_PARTY_NOTICES.txt:4-37` (entry format; no data-source entry exists yet).
- HTTP from Python: none in either repository.

---

## Stage 1: Module scaffold and core values

### Task 1: Worktree environment and MolAnnotation scaffold

**Risk tier:** standard — multi-file build and packaging integration

**Depends on:** none

**Files:**
- Create: `CMakeUserPresets.json` (gitignored; copy of the main checkout's), `.venv/` (not committed)
- Create: `include/vallis/chem/MolAnnotation/MolAnnotation.h`, `include/vallis/chem/MolAnnotation/value.h` (Point3 and Blob only in this task), `src/MolAnnotation/value.cpp`
- Create: `swig/MolAnnotation.i`, `python/vallis/chem/MolAnnotation/__init__.py`
- Create: `tests/cpp/MolAnnotation/CMakeLists.txt`, `tests/cpp/MolAnnotation/test_value.cpp`, `tests/python/MolAnnotation/__init__.py` (only if `tests/python/MolHealth/` has one), `tests/python/MolAnnotation/test_values.py`
- Modify: every place in `README.md:472-501`'s checklist: `CMakeLists.txt` (modules list, `VALLIS_CHEM_MolAnnotation_SOURCES`, private include, `.i` copy list, `add_dependencies`, proxy exclusion), `swig/CMakeLists.txt` (module declaration and install lists), `python/vallis/chem/__init__.py` (`_prepare` list), `python/pyproject.toml`, `pyproject.toml` (build targets, ruff, mypy), `.gitignore`, `tests/cpp/CMakeLists.txt`, `.clang-tidy`, `scripts/lint_cpp.sh`, `scripts/check_wheel.py`, `tests/python/test_check_wheel.py`, `tests/python/MolHealth/test_extension_layout.py`, `.github/workflows/build-wheels.yml:480` (smoke import)

**Interfaces:**
- Produces: `struct Point3 { double x = 0.0, y = 0.0, z = 0.0; }` with `operator==`; `struct Blob { std::string bytes; std::string mime_type; bool omitted = false; }` with `operator==` over all three fields (`omitted` marks a value the JSON writer left out; Task 11); both in `namespace Vallis::MolAnnotation`. Python `vallis.chem.MolAnnotation.Point3(x, y, z)` and `Blob(data: bytes, mime_type: str)` with `Blob.GetBytes() -> bytes` and `Blob.SetBytes(data: bytes)`.
- Produces: the build wiring every later vallis-chem task adds files to: `VALLIS_CHEM_MolAnnotation_SOURCES` (sorted), `tests/cpp/MolAnnotation/CMakeLists.txt` executable `vallis_chem_molannotation_tests` with define `VALLIS_MOLANNOTATION_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data"`, linking `vallis_chem`, `nlohmann_json::nlohmann_json`, `GTest::gtest_main`.

**Mirror:** `swig/CMakeLists.txt:71-88` for the SWIG declaration; `tests/cpp/MolHealth/CMakeLists.txt:1-47` for the test executable; `python/vallis/chem/MolHealth/__init__.py` for the subpackage.

- [ ] **Step 1: Set up the worktree build environment**

From the worktree root: copy `/Users/johnss51/Development/cpp/vallis-chem/CMakeUserPresets.json` to `CMakeUserPresets.json` unchanged (it uses `${sourceDir}/.venv/bin/python`). Then:

```bash
uv venv --python 3.12
uv pip install --upgrade "openeye-toolkits>=2026.1" --index-url https://pypi.anaconda.org/openeye/simple
uv pip install pytest click rich rich-click
cmake --preset local
cmake --build --preset local
uv pip install --config-settings editable_mode=compat -e python/
.venv/bin/python -m pytest tests/python -q
ctest --test-dir build/debug --output-on-failure
```

Expected: the existing suites pass before any change. If a network install is refused by the sandbox, rerun that command with the sandbox off.

- [ ] **Step 2: Write the failing tests**

`tests/cpp/MolAnnotation/test_value.cpp`:

```cpp
TEST(Point3, DefaultsToOriginAndCompares) {
    EXPECT_EQ(Point3{}, (Point3{0.0, 0.0, 0.0}));
    EXPECT_FALSE((Point3{1.0, 2.0, 3.0}) == (Point3{1.0, 2.0, 3.5}));
}
TEST(Blob, KeepsBinaryBytesAndMimeType) {
    Blob b{std::string("\x00\xff\x10", 3), "image/png"};
    EXPECT_EQ(b.bytes.size(), 3u);
    EXPECT_EQ(b, (Blob{std::string("\x00\xff\x10", 3), "image/png"}));
}
```

`tests/python/MolAnnotation/test_values.py`:

```python
def test_module_imports_from_its_own_extension():
    from vallis.chem import MolAnnotation
    assert MolAnnotation.Point3(1.0, 2.0, 3.0).y == 2.0

def test_blob_round_trips_binary_bytes():
    from vallis.chem import MolAnnotation
    blob = MolAnnotation.Blob(b"\x00\xff\x10", "image/png")
    assert blob.GetBytes() == b"\x00\xff\x10"
    assert blob.mime_type == "image/png"
```

Extend `tests/python/test_check_wheel.py`'s `COMPLETE` list and `tests/python/MolHealth/test_extension_layout.py`'s subpackage tuple with `MolAnnotation`.

- [ ] **Step 3: Run the tests to see them fail**

Run: `cmake --build --preset local` then `.venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: build or import failure (`MolAnnotation` does not exist).

- [ ] **Step 4: Add the module in every checklist place and implement Point3 and Blob**

`swig/MolAnnotation.i`: `%module(package="vallis.chem") _MolAnnotation`; the `%exception` block of `swig/MolHealth.i:32-44` plus `catch (const std::out_of_range& e) { SWIG_exception(SWIG_IndexError, e.what()); }` before the generic catch; `%include "openeye_typemaps.i"`, `std_string.i`, `stdint.i`, `exception.i`, `std_vector.i`; `%feature("naturalvar", "1");`; a `MOLANNOTATION_RETURN_COPY(TYPE)` macro identical in shape to `MOLHEALTH_RETURN_COPY`. Blob bytes: `%ignore Blob::bytes;` and `%extend Vallis::MolAnnotation::Blob` with `Blob(PyObject* data, const std::string& mime_type)`, `PyObject* GetBytes() const` (`PyBytes_FromStringAndSize`) and `void SetBytes(PyObject* data)` (accepts only `bytes`; raises `TypeError` otherwise). These use only stable-ABI calls.

- [ ] **Step 5: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Point3|Blob" --output-on-failure && .venv/bin/python -m pytest tests/python -q`
Expected: PASS, including `test_check_wheel.py` and `test_extension_layout.py`.

- [ ] **Step 6: Commit**

```bash
git add -A ':!CMakeUserPresets.json' && git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add the MolAnnotation module scaffold with points and blobs"
```

### Task 2: Value

**Risk tier:** standard — core type with C++ and Python conversions

**Depends on:** Task 1

**Files:**
- Modify: `include/vallis/chem/MolAnnotation/value.h`, `src/MolAnnotation/value.cpp`, `swig/MolAnnotation.i`, `python/vallis/chem/MolAnnotation/__init__.py`
- Create: `python/vallis/chem/MolAnnotation/_values.py`
- Test: `tests/cpp/MolAnnotation/test_value.cpp`, `tests/python/MolAnnotation/test_values.py`

**Interfaces:**
- Produces (C++): `enum class ValueKind { BOOL, INTEGER, REAL, STRING, LIST, POINT, MOLECULE, BLOB };` and `class Value` with static factories `FromBool(bool)`, `FromInt(std::int64_t)`, `FromReal(double)`, `FromString(std::string)`, `FromList(std::vector<Value>)`, `FromPoint(Point3)`, `FromMolecule(const OEChem::OEMolBase&)`, `FromBlob(Blob)`; default constructor is `FromBool(false)`; `ValueKind Kind() const`; accessors `bool AsBool() const`, `std::int64_t AsInt() const`, `double AsReal() const`, `const std::string& AsString() const`, `const std::vector<Value>& AsList() const`, `Point3 AsPoint() const`, `bool GetMolecule(OEChem::OEMolBase& out) const` (clears `out`, copies the stored molecule, returns true), `std::shared_ptr<const OEChem::OEMolBase> MoleculePtr() const` (C++ only, `%ignore`d), `const Blob& AsBlob() const`; `bool operator==(const Value&) const`; `std::string KindName(ValueKind)` free function returning lower-case names (`bool`, `integer`, `real`, `string`, `list`, `point`, `molecule`, `blob`). A wrong-kind accessor throws `std::invalid_argument("value is <actual>, not <expected>")`.
- Produces (Python): `to_value(obj) -> Value` and `from_value(value) -> object` in `vallis.chem.MolAnnotation` (implemented in `_values.py`, re-exported).

- [ ] **Step 1: Write the failing tests**

C++ (`test_value.cpp`):

```cpp
TEST(Value, EachAlternativeReportsItsKind) {
    EXPECT_EQ(Value::FromBool(true).Kind(), ValueKind::BOOL);
    EXPECT_EQ(Value::FromInt(3).AsInt(), 3);
    EXPECT_DOUBLE_EQ(Value::FromReal(8.3).AsReal(), 8.3);
    EXPECT_EQ(Value::FromList({Value::FromInt(1), Value::FromString("a")}).AsList().size(), 2u);
    EXPECT_EQ(Value::FromPoint({1, 2, 3}).AsPoint(), (Point3{1, 2, 3}));
    EXPECT_EQ(Value().Kind(), ValueKind::BOOL);
}
TEST(Value, WrongKindAccessorThrowsNamingBothKinds) {
    try { (void)Value::FromInt(3).AsString(); FAIL(); }
    catch (const std::invalid_argument& e) { EXPECT_STREQ(e.what(), "value is integer, not string"); }
}
TEST(Value, IntegerAndRealAreDifferentValues) {
    EXPECT_FALSE(Value::FromInt(3) == Value::FromReal(3.0));
}
TEST(Value, MoleculeIsACopyIndependentOfTheCaller) {
    OEChem::OEGraphMol mol; OEChem::OESmilesToMol(mol, "CCO");
    Value v = Value::FromMolecule(mol);
    mol.Clear();
    OEChem::OEGraphMol out; ASSERT_TRUE(v.GetMolecule(out));
    EXPECT_EQ(out.NumAtoms(), 3u);
}
TEST(Value, CopyingAValueSharesTheMolecule) {
    OEChem::OEGraphMol mol; OEChem::OESmilesToMol(mol, "CCO");
    Value a = Value::FromMolecule(mol); Value b = a;
    EXPECT_EQ(a.MoleculePtr().get(), b.MoleculePtr().get());
}
TEST(Value, MoleculesCompareByOebBytes) {
    OEChem::OEGraphMol m1, m2; OEChem::OESmilesToMol(m1, "CCO"); OEChem::OESmilesToMol(m2, "CCN");
    EXPECT_EQ(Value::FromMolecule(m1), Value::FromMolecule(m1));
    EXPECT_FALSE(Value::FromMolecule(m1) == Value::FromMolecule(m2));
}
```

Python (`test_values.py`):

```python
@pytest.mark.parametrize("obj", [True, 3, 8.3, "text", [1, "a", [2.5]]])
def test_native_values_round_trip(obj):
    from vallis.chem.MolAnnotation import from_value, to_value
    back = from_value(to_value(obj))
    assert back == obj and type(back) is type(obj)

def test_bool_is_not_converted_to_integer():
    from vallis.chem.MolAnnotation import ValueKind_BOOL, to_value
    assert to_value(True).Kind() == ValueKind_BOOL

def test_molecule_value_returns_a_new_oemol():
    from openeye import oechem
    from vallis.chem.MolAnnotation import from_value, to_value
    mol = oechem.OEGraphMol(); oechem.OESmilesToMol(mol, "CCO")
    out = from_value(to_value(mol))
    assert isinstance(out, oechem.OEMol) and out.NumAtoms() == 3

def test_unsupported_type_raises_type_error():
    from vallis.chem.MolAnnotation import to_value
    with pytest.raises(TypeError):
        to_value({"a": 1})
```

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R Value --output-on-failure`
Expected: compile failure (`Value` undefined).

- [ ] **Step 3: Implement `Value`**

Store a `std::variant<bool, std::int64_t, double, std::string, std::vector<Value>, Point3, std::shared_ptr<const OEChem::OEMolBase>, Blob>` (hidden from SWIG with `%ignore`). `FromMolecule` copies into a new `OEChem::OEMol`. Molecule equality writes both molecules to OEB strings (`oemolostream::openstring`, `OEFormat::OEB`) and compares the bytes; reals compare with `==` except that two NaNs are equal. `to_value` checks `bool` before `int`, accepts `list` and `tuple`, any `oechem.OEMolBase`, `Point3`, `Blob` and `Value`; `bytes` raises `TypeError` with the message `use Blob(data, mime_type) for binary data`.

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R Value --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i python/vallis/chem/MolAnnotation tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: add MolAnnotation values with Python conversions"
```

### Task 3: Provenance, keys and targets

**Risk tier:** standard — core types shared by every later task

**Depends on:** Task 2

**Files:**
- Create: `include/vallis/chem/MolAnnotation/provenance.h`, `include/vallis/chem/MolAnnotation/target.h`, `src/MolAnnotation/target.cpp`
- Modify: `include/vallis/chem/MolAnnotation/MolAnnotation.h`, `swig/MolAnnotation.i`, `CMakeLists.txt`, `tests/cpp/MolAnnotation/CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_target.cpp`, `tests/python/MolAnnotation/test_targets.py`

**Interfaces:**
- Produces: `struct Reference { std::string database, id, url; }`; `struct Provenance { std::string source, source_version, record_id; std::vector<std::string> evidence; std::vector<Reference> references; std::string created_by; bool Empty() const; }`, both with `operator==`.
- Produces: `struct ResidueKey { std::string chain; int number = 0; char insertion_code = ' '; std::string name; std::string component; }` and `struct AtomKey { ResidueKey residue; std::string atom_name; char alt_loc = ' '; }`, with `operator==`, `operator<` and `std::hash` specializations (`name` excluded from equality, ordering and hashing of `ResidueKey`, because residue names are not part of index keys; `bool SameName(const ResidueKey&, const ResidueKey&)` compares names when both are non-empty).
- Produces: `ResidueKey residue_key_of(const OEChem::OEAtomBase& atom, const std::string& component = "")` and `AtomKey atom_key_of(const OEChem::OEAtomBase& atom, const std::string& component = "")` (trimmed `GetExtChainID()`, residue number, insertion code with `' '` for blank, trimmed residue name, trimmed atom name, alternate location with `' '` for blank).
- Produces: `enum class TargetForm { ATOM, RESIDUE, RESIDUE_RANGE, REFERENCE_RANGE, FRAGMENT, COMPONENT, INTERACTION, POINT };` and `struct Target` with fields `form`, `role` (default `ROLE_SUBJECT`), `atom` (AtomKey), `residue` (ResidueKey), `chain`, `component`, `begin_number`, `begin_insertion_code` (`' '`), `end_number`, `end_insertion_code` (`' '`), `reference_id`, `begin`, `end` (int), `atom_name`, `atoms` (`std::vector<AtomKey>`), `residues` (`std::vector<ResidueKey>`), `interaction_type`, `begin_atoms`, `end_atoms` (`std::vector<AtomKey>`), `point` (Point3), `conformer` (int, `-1` = unset); `operator==`; static factories `Target::Atom(AtomKey, std::string role = ROLE_SUBJECT)`, `Residue(ResidueKey, role)`, `ResidueRange(std::string chain, int begin_number, char begin_icode, int end_number, char end_icode, role, std::string component = "")`, `ReferenceRange(std::string reference_id, int begin, int end, role)`, `FragmentOfAtoms(std::vector<AtomKey>, role)`, `FragmentOfResidues(std::vector<ResidueKey>, role)`, `Component(std::string tag, role)`, `Interaction(std::string type, std::vector<AtomKey> begin, std::vector<AtomKey> end, role)`, `Point(Point3, role)`; `void Check() const` throws `std::invalid_argument` for a malformed target (empty `reference_id`; `begin > end + 1`; `atom_name` set when `begin != end`; `end < begin` in a residue range by `residue_order`; empty fragment; empty component tag; empty interaction type or side; `conformer < -1`).
- Produces: `std::pair<int, int> residue_order(int number, char insertion_code)` returning `(number, 0)` for `' '` and `(number, 1 + (code - 'A'))` for a letter (upper-cased), so 52 < 52A < 52B < 53.
- Produces constants (`constexpr const char*`): `ROLE_SUBJECT = "SUBJECT"`, `ROLE_ANCHOR = "ANCHOR"`, `ROLE_REACTIVE_ATOM = "REACTIVE_ATOM"`, `ROLE_PARTNER = "PARTNER"`, `ROLE_CONTEXT = "CONTEXT"`, `ROLE_BEGIN = "BEGIN"`, `ROLE_END = "END"`.

**Mirror:** `src/MolHealth/common.cpp:43,80-91` for reading identifiers from an atom; `include/vallis/chem/MolHealth/result.h:37-55` for struct style.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(Keys, ReadIdentifiersFromAnAtom) {          // 1crn residue THR 1, atom N
    OEChem::OEGraphMol mol; read_test_molecule(mol, "1crn.pdb");
    AtomKey k = atom_key_of(*mol.GetAtom(OEChem::OEHasAtomIdx(0)));
    EXPECT_EQ(k.residue.chain, "A"); EXPECT_EQ(k.residue.number, 1);
    EXPECT_EQ(k.residue.insertion_code, ' '); EXPECT_EQ(k.residue.name, "THR");
    EXPECT_EQ(k.atom_name, "N"); EXPECT_EQ(k.alt_loc, ' ');
}
TEST(Keys, MultiCharacterChainsStayDistinct) {
    // set ExtChainID "AA" and "AB" on two copies of one atom's residue
    EXPECT_FALSE(residue_key_of(atom_aa) == residue_key_of(atom_ab));
    EXPECT_NE(std::hash<ResidueKey>{}(residue_key_of(atom_aa)), std::hash<ResidueKey>{}(residue_key_of(atom_ab)));
}
TEST(Keys, ResidueNameIsNotPartOfIdentity) {
    EXPECT_EQ((ResidueKey{"A", 5, ' ', "ALA", ""}), (ResidueKey{"A", 5, ' ', "GLY", ""}));
    EXPECT_FALSE(SameName({"A", 5, ' ', "ALA", ""}, {"A", 5, ' ', "GLY", ""}));
}
TEST(Keys, SdfAtomHasEmptyChainAndNumberZero) {
    OEChem::OEGraphMol mol; read_test_molecule(mol, "STI_ideal.sdf");
    ResidueKey k = residue_key_of(*mol.GetAtoms());
    EXPECT_EQ(k.chain, ""); EXPECT_EQ(k.number, 0);
}
TEST(Targets, ResidueOrderPutsInsertionCodesBetweenNumbers) {
    EXPECT_LT(residue_order(52, ' '), residue_order(52, 'A'));
    EXPECT_LT(residue_order(52, 'B'), residue_order(53, ' '));
}
TEST(Targets, EmptyReferenceRangeMarksAnInsertionPoint) {
    EXPECT_NO_THROW(Target::ReferenceRange("UniProtKB:P1", 11, 10, ROLE_SUBJECT).Check());
    EXPECT_THROW(Target::ReferenceRange("UniProtKB:P1", 12, 10, ROLE_SUBJECT).Check(), std::invalid_argument);
}
TEST(Targets, AtomNameNeedsAOnePositionRange) {
    Target t = Target::ReferenceRange("r", 5, 6, ROLE_SUBJECT); t.atom_name = "SG";
    EXPECT_THROW(t.Check(), std::invalid_argument);
}
TEST(Targets, ConformerDefaultsToUnset) { EXPECT_EQ(Target::Point({1, 2, 3}, ROLE_SUBJECT).conformer, -1); }
```

Python (`test_targets.py`): `Target.Atom(...)` built from `atom_key_of(atom)` on crambin keeps `atom_name == "N"`; a `Target` taken from a list survives `del` of the list (ownership); `ROLE_REACTIVE_ATOM == "REACTIVE_ATOM"`.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Keys|Targets" --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement the types, `residue_key_of`, `atom_key_of`, `residue_order`, `Target` factories and `Check`**

SWIG: `MOLANNOTATION_RETURN_COPY` for `ResidueKey`, `AtomKey`, `Target`, `Provenance`, `Reference`; `%template` vectors `StringVector`, `ReferenceVector`, `ResidueKeyVector`, `AtomKeyVector`, `TargetVector`; `%ignore` the `std::hash` specializations.

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Keys|Targets" --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: add annotation provenance, residue and atom keys and targets"
```

### Task 4: Annotation record

**Risk tier:** standard — the record every class and the set build on

**Depends on:** Task 3

**Files:**
- Create: `include/vallis/chem/MolAnnotation/annotation.h`, `src/MolAnnotation/annotation.cpp`, `python/vallis/chem/MolAnnotation/_views.py`
- Modify: `include/vallis/chem/MolAnnotation/MolAnnotation.h`, `swig/MolAnnotation.i`, `python/vallis/chem/MolAnnotation/__init__.py`, `CMakeLists.txt`, `tests/cpp/MolAnnotation/CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_annotation.cpp`, `tests/python/MolAnnotation/test_annotations.py`

**Interfaces:**
- Produces: `class Annotation` with `Annotation()` and `explicit Annotation(std::string kind)`; `GetId/SetId`, `GetKind/SetKind`, `GetType/SetType`, `GetLabel/SetLabel` (strings); `GetTags() const -> std::vector<std::string>` (sorted), `AddTag`, `RemoveTag`, `HasTag`; `GetProvenance() const -> const Provenance&`, `SetProvenance(Provenance)`; `GetProperty(const std::string&) const -> const Value&` (throws `std::out_of_range("no property '<name>'")`), `SetProperty(const std::string&, Value)`, `HasProperty`, `RemoveProperty`, `PropertyNames() const -> std::vector<std::string>` (sorted); `AddTarget(Target)` (calls `Target::Check`), `GetTargets() const -> const std::vector<Target>&`, `TargetsWithRole(const std::string&) const -> std::vector<Target>`, `RemoveTarget(std::size_t)` (throws `std::out_of_range`), `ClearTargets()`; `virtual void Validate() const` (base: checks each target); `bool operator==(const Annotation&) const`. Tags are a `std::set<std::string>`, properties a `std::map<std::string, Value>`. A virtual destructor; no other data members may be added by subclasses.
- Produces (Python): `Annotation.properties` (mutable mapping view: `__getitem__` returns `from_value(GetProperty(k))`, `__setitem__` calls `SetProperty(k, to_value(v))`, `__delitem__`, `__iter__` over `PropertyNames()`, `__len__`, `__contains__`) and `Annotation.tags` (mutable set view over `GetTags`, `AddTag`, `RemoveTag`, `HasTag`), both attached with `%extend Annotation { %pythoncode %{ ... %} }` calling helpers in `_views.py`.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(Annotation, PropertiesAndTagsAreSortedByName) {
    Annotation a("note"); a.SetProperty("pKa", Value::FromReal(8.3)); a.SetProperty("count", Value::FromInt(2));
    EXPECT_EQ(a.PropertyNames(), (std::vector<std::string>{"count", "pKa"}));
    a.AddTag("b"); a.AddTag("a"); a.AddTag("a");
    EXPECT_EQ(a.GetTags(), (std::vector<std::string>{"a", "b"}));
}
TEST(Annotation, MissingPropertyThrowsOutOfRange) { EXPECT_THROW(Annotation("note").GetProperty("x"), std::out_of_range); }
TEST(Annotation, AddTargetChecksTheTarget) {
    EXPECT_THROW(Annotation("note").AddTarget(Target::ReferenceRange("", 1, 2, ROLE_SUBJECT)), std::invalid_argument);
}
TEST(Annotation, TargetsWithRoleFilters) { /* one SUBJECT, two ANCHOR targets -> 2 anchors returned in order */ }
TEST(Annotation, CopiesAreIndependent) {
    Annotation a("note"); Annotation b = a; b.SetLabel("x"); EXPECT_EQ(a.GetLabel(), "");
}
```

```python
def test_properties_view_writes_through_to_the_annotation():
    from vallis.chem.MolAnnotation import Annotation
    ann = Annotation("note")
    ann.properties["pKa"] = 8.3
    assert ann.GetProperty("pKa").AsReal() == 8.3
    assert dict(ann.properties) == {"pKa": 8.3}
    del ann.properties["pKa"]
    assert "pKa" not in ann.properties

def test_tags_view_is_a_mutable_set():
    from vallis.chem.MolAnnotation import Annotation
    ann = Annotation("note"); ann.tags.add("fusion")
    assert ann.HasTag("fusion") and set(ann.tags) == {"fusion"}
```

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R Annotation --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement `Annotation`, the SWIG declarations (`MOLANNOTATION_RETURN_COPY(Annotation)`, `ValueVector`, `AnnotationVector` templates) and the Python views**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R Annotation --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i python/vallis/chem/MolAnnotation CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: add the Annotation record with property and tag views"
```

## Stage 2: Annotation classes and the kind registry

### Task 5: Kind registry, RegionAnnotation and SegmentAnnotation

**Risk tier:** standard — introduces the class pattern every other kind follows

**Depends on:** Task 4

**Files:**
- Create: `include/vallis/chem/MolAnnotation/kinds.h`, `include/vallis/chem/MolAnnotation/registry.h`, `src/MolAnnotation/registry.cpp`, `src/MolAnnotation/kinds/region.cpp`, `src/MolAnnotation/kinds/segment.cpp`, `python/vallis/chem/MolAnnotation/_typed.py`
- Modify: `include/vallis/chem/MolAnnotation/MolAnnotation.h`, `swig/MolAnnotation.i`, `python/vallis/chem/MolAnnotation/__init__.py`, `CMakeLists.txt`, `tests/cpp/MolAnnotation/CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_kinds.cpp`, `tests/cpp/MolAnnotation/test_registry.cpp`, `tests/python/MolAnnotation/test_kinds.py`

**Interfaces:**
- Produces: `class KindRegistry` with `static KindRegistry& Instance()`, `void Register(const std::string& kind, std::function<void(const Annotation&)> validator)` (throws `std::logic_error("kind '<kind>' is already registered")`), `bool IsRegistered(const std::string&) const`, `void Validate(const Annotation&) const` (runs the kind's validator; no-op for an unregistered kind), `std::vector<std::string> Kinds() const` (sorted). The seven built-in kinds are registered in the private constructor, not by static initializers in other files. Guarded by a `std::shared_mutex`.
- Produces: kind constants `KIND_REGION = "region"`, `KIND_SEGMENT = "segment"`, `KIND_SITE = "site"`, `KIND_CONNECTION = "connection"`, `KIND_VARIANT = "variant"`, `KIND_MISSING = "missing"`, `KIND_INTERACTION = "interaction"`, `KIND_CIS_PEPTIDE = "cis_peptide"`, `KIND_UNIPROT_FEATURE = "uniprot_feature"`.
- Produces: region type constants `REGION_DOMAIN`, `REGION_REPEAT`, `REGION_ZINC_FINGER`, `REGION_MOTIF`, `REGION_REGION`, `REGION_COILED_COIL`, `REGION_COMPOSITIONAL_BIAS`, `REGION_TRANSMEMBRANE`, `REGION_INTRAMEMBRANE`, `REGION_TOPOLOGICAL_DOMAIN`, `REGION_SIGNAL_PEPTIDE`, `REGION_TRANSIT_PEPTIDE`, `REGION_PROPEPTIDE`, `REGION_CHAIN`, `REGION_PEPTIDE`, `REGION_DISORDERED`, `REGION_HELIX`, `REGION_STRAND`, `REGION_TURN`, with values the lower-case spec strings (`"domain"`, ..., `"zinc_finger"`, `"signal_peptide"`, ...); segment types `SEGMENT_REFERENCE = "reference"`, `SEGMENT_EXPRESSION_TAG = "expression_tag"`, `SEGMENT_LINKER = "linker"`, `SEGMENT_FUSION_PARTNER = "fusion_partner"`.
- Produces: `class RegionAnnotation : public Annotation` with `RegionAnnotation()` (kind `region`), `std::string GetRegionType() const` (= `GetType()`), `SetRegionType`, `GetPattern/SetPattern` (property `pattern`), `static RegionAnnotation Domain(std::string reference_id, int begin, int end, std::string label)`, `static RegionAnnotation OfResidues(std::string region_type, std::string chain, int begin_number, char begin_icode, int end_number, char end_icode, std::string component = "")`, `static RegionAnnotation FromAnnotation(const Annotation&)` (throws `std::invalid_argument("annotation <id> is kind '<k>', not 'region'")`), `void Validate() const override`.
- Produces: `class SegmentAnnotation : public Annotation` with `GetSegmentType/SetSegmentType`, `GetSourceReference/SetSourceReference` (property `reference_id`), `GetSourceBegin/GetSourceEnd` and `SetSourceRange(int, int)` (properties `source_begin`, `source_end`), `GetOrganism/SetOrganism`, `GetTaxonId/SetTaxonId` (properties `organism`, `taxon_id`), `static SegmentAnnotation OfResidues(std::string segment_type, std::string chain, int begin_number, char begin_icode, int end_number, char end_icode, std::string component = "")`, `FromAnnotation`, `Validate`.
- Validation rules (exact, from the spec): region needs at least one `SUBJECT` target of form `REFERENCE_RANGE`, `RESIDUE_RANGE` or `FRAGMENT` of residues; segment needs exactly one `SUBJECT` target that is a `RESIDUE_RANGE` or a `REFERENCE_RANGE` whose `reference_id` starts with `entity:`, and for types `reference` and `fusion_partner` the properties `reference_id`, `source_begin`, `source_end`. Messages: `annotation <id>: <rule>` with `<id>` the annotation id or `(no id)`.
- Produces (Python): `KIND_CLASSES: dict[str, type]` in `_typed.py`, `register_kind_class(kind: str, cls: type) -> None`, `typed(annotation) -> Annotation` (returns `KIND_CLASSES[kind].FromAnnotation(annotation)` when registered, else the annotation).
- Each subclass source file carries `static_assert(sizeof(<Class>) == sizeof(Annotation));`.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(KindRegistry, BuiltInKindsAreRegistered) {
    EXPECT_EQ(KindRegistry::Instance().Kinds(), (std::vector<std::string>{"connection", "interaction", "missing", "region", "segment", "site", "variant"}));
}
TEST(KindRegistry, RegisteringAKindTwiceThrows) { EXPECT_THROW(KindRegistry::Instance().Register("region", [](const Annotation&) {}), std::logic_error); }
TEST(KindRegistry, UnregisteredKindValidatesWithoutRules) { EXPECT_NO_THROW(KindRegistry::Instance().Validate(Annotation("note"))); }
TEST(RegionAnnotation, DomainConstructorIsValid) {
    RegionAnnotation r = RegionAnnotation::Domain("UniProtKB:P00533", 712, 979, "Protein kinase");
    EXPECT_NO_THROW(r.Validate()); EXPECT_EQ(r.GetRegionType(), "domain"); EXPECT_EQ(r.GetKind(), "region");
}
TEST(RegionAnnotation, WithoutASubjectIsInvalid) { RegionAnnotation r; EXPECT_THROW(r.Validate(), std::invalid_argument); }
// Validation matrix: each case starts from a valid annotation, breaks one rule, and expects std::invalid_argument
// whose message starts with "annotation ". Region: subject only in ANCHOR role; subject of form ATOM; subject FRAGMENT of atoms.
// Segment: no subject; two subjects; subject of form RESIDUE; REFERENCE_RANGE subject on "UniProtKB:P1" (not entity:);
// type reference missing reference_id; missing source_begin; missing source_end; type fusion_partner missing reference_id.
TEST_P(RegionSegmentValidation, RejectsEachBrokenRule) { EXPECT_THROW(GetParam().make().Validate(), std::invalid_argument); }
TEST(RegionAnnotation, FromAnnotationRefusesAnotherKind) { EXPECT_THROW(RegionAnnotation::FromAnnotation(Annotation("site")), std::invalid_argument); }
TEST(SegmentAnnotation, ReferenceTypeNeedsSourceRange) {
    SegmentAnnotation s = SegmentAnnotation::OfResidues("reference", "A", 1, ' ', 306, ' ');
    EXPECT_THROW(s.Validate(), std::invalid_argument);
    s.SetSourceReference("UniProtKB:P0DTD1"); s.SetSourceRange(3264, 3569);
    EXPECT_NO_THROW(s.Validate());
}
TEST(SegmentAnnotation, ExpressionTagNeedsNoSource) { EXPECT_NO_THROW(SegmentAnnotation::OfResidues("expression_tag", "A", -5, ' ', 0, ' ').Validate()); }
```

```python
def test_typed_returns_the_registered_class():
    from vallis.chem.MolAnnotation import Annotation, RegionAnnotation, typed
    region = RegionAnnotation.Domain("UniProtKB:P00533", 712, 979, "Protein kinase")
    assert isinstance(typed(Annotation(region)), RegionAnnotation)
    assert type(typed(Annotation("note"))) is Annotation
```

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "KindRegistry|RegionAnnotation|SegmentAnnotation" --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement the registry, the two classes, their SWIG declarations (`MOLANNOTATION_RETURN_COPY` for both; an `Annotation(const Annotation&)` copy constructor visible to Python) and `_typed.py`**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "KindRegistry|RegionAnnotation|SegmentAnnotation" --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i python/vallis/chem/MolAnnotation CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: add the kind registry with region and segment annotations"
```

### Task 6: SiteAnnotation, ConnectionAnnotation and InteractionAnnotation

**Risk tier:** standard — three classes on the Task 5 pattern

**Depends on:** Task 5

**Files:**
- Create: `src/MolAnnotation/kinds/site.cpp`, `src/MolAnnotation/kinds/connection.cpp`, `src/MolAnnotation/kinds/interaction.cpp`
- Modify: `kinds.h`, `swig/MolAnnotation.i`, `python/vallis/chem/MolAnnotation/_typed.py`, `python/vallis/chem/MolAnnotation/__init__.py`, `CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_kinds.cpp`, `tests/python/MolAnnotation/test_kinds.py`

**Interfaces:**
- Consumes: Task 5's registry, `FromAnnotation` pattern and `KIND_CLASSES`.
- Produces: site types `SITE_CATALYTIC = "catalytic"`, `SITE_COVALENT = "covalent"`, `SITE_BINDING = "binding"`, `SITE_METAL = "metal"`, `SITE_MODIFIED_RESIDUE = "modified_residue"`, `SITE_PTM = "ptm"`, `SITE_GLYCOSYLATION = "glycosylation"`, `SITE_LIPIDATION = "lipidation"`, `SITE_SITE = "site"`; connection types `CONNECTION_DISULFIDE = "disulfide"`, `CONNECTION_COVALENT = "covalent"`, `CONNECTION_METAL_COORDINATION = "metal_coordination"`, `CONNECTION_CROSS_LINK = "cross_link"`.
- Produces: `class SiteAnnotation` with `GetSiteType/SetSiteType`, `GetMechanism/SetMechanism` (property `mechanism`), `GetLigandName/SetLigandName`, `GetLigandId/SetLigandId` (properties `ligand_name`, `ligand_id`), `std::vector<Target> ReactiveAtoms() const` and `std::vector<Target> Partners() const` (targets with those roles), `static SiteAnnotation Catalytic(const ResidueKey& residue, const AtomKey& reactive_atom)`, `static SiteAnnotation Covalent(const ResidueKey& residue, const AtomKey& reactive_atom, const AtomKey& partner_atom)`, `static SiteAnnotation Binding(std::vector<ResidueKey> residues, std::string ligand_name)`, `FromAnnotation`, `Validate` (at least one `SUBJECT` of form `RESIDUE`, `ATOM` or `REFERENCE_RANGE`).
- Produces: `class ConnectionAnnotation` with `GetConnectionType/SetConnectionType`, `GetDistance() const -> double` (NaN when unset) and `SetDistance(double)` (property `distance`), `static ConnectionAnnotation Between(std::string connection_type, const AtomKey& a, const AtomKey& b)`, `static ConnectionAnnotation BetweenPositions(std::string connection_type, std::string reference_id, int position_a, std::string atom_a, int position_b, std::string atom_b)` (empty atom names allowed), `FromAnnotation`, `Validate` (exactly two `SUBJECT` targets, each `ATOM` or `REFERENCE_RANGE` with `begin == end`).
- Produces: `class InteractionAnnotation` with `GetInteractionType() const` (= `GetType()`), `GetNote/SetNote` (property `note`), `static InteractionAnnotation For(const Target& interaction_target)` (sets type from `interaction_target.interaction_type`), `FromAnnotation`, `Validate` (exactly one `SUBJECT` of form `INTERACTION`).

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(SiteAnnotation, CatalyticHasSubjectResidueAndReactiveAtom) {
    ResidueKey cys{"A", 145, ' ', "CYS", ""};
    SiteAnnotation s = SiteAnnotation::Catalytic(cys, AtomKey{cys, "SG", ' '});
    EXPECT_NO_THROW(s.Validate());
    ASSERT_EQ(s.ReactiveAtoms().size(), 1u); EXPECT_EQ(s.ReactiveAtoms()[0].atom.atom_name, "SG");
    EXPECT_EQ(s.TargetsWithRole(ROLE_SUBJECT)[0].form, TargetForm::RESIDUE);
}
TEST(SiteAnnotation, ReactiveAtomAloneIsInvalid) { /* only a REACTIVE_ATOM target -> throws */ }
// Validation matrix (as in Task 5): Site: no subject; subject of form FRAGMENT; subject of form POINT.
// Connection: zero, one and three SUBJECT targets; a RESIDUE subject; a REFERENCE_RANGE subject with begin != end.
// Interaction: no subject; two INTERACTION subjects; a RESIDUE subject.
TEST_P(SiteConnectionInteractionValidation, RejectsEachBrokenRule) { EXPECT_THROW(GetParam().make().Validate(), std::invalid_argument); }
TEST(ConnectionAnnotation, NeedsExactlyTwoSubjects) { /* one target throws; Between(...) validates */ }
TEST(ConnectionAnnotation, PositionsWithAtomNamesAreValid) {
    EXPECT_NO_THROW(ConnectionAnnotation::BetweenPositions("disulfide", "UniProtKB:P1", 31, "SG", 85, "SG").Validate());
}
TEST(InteractionAnnotation, TypeComesFromTheTarget) {
    Target t = Target::Interaction("hbond", {/*one AtomKey*/}, {/*one AtomKey*/}, ROLE_SUBJECT);
    EXPECT_EQ(InteractionAnnotation::For(t).GetInteractionType(), "hbond");
}
```

Python: `typed` returns `SiteAnnotation`, `ConnectionAnnotation` and `InteractionAnnotation` for their kinds; `SITE_CATALYTIC == "catalytic"`.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "SiteAnnotation|ConnectionAnnotation|InteractionAnnotation" --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement the three classes, register them in `KindRegistry`'s constructor and in `KIND_CLASSES`**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Annotation|KindRegistry" --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i python/vallis/chem/MolAnnotation CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: add site, connection and interaction annotations"
```

### Task 7: VariantAnnotation and MissingAnnotation

**Risk tier:** standard — two classes with the most involved validation

**Depends on:** Task 6

**Files:**
- Create: `src/MolAnnotation/kinds/variant.cpp`, `src/MolAnnotation/kinds/missing.cpp`
- Modify: `kinds.h`, `swig/MolAnnotation.i`, `python/vallis/chem/MolAnnotation/_typed.py`, `python/vallis/chem/MolAnnotation/__init__.py`, `CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_kinds.cpp`, `tests/python/MolAnnotation/test_kinds.py`

**Interfaces:**
- Produces: variant types `VARIANT_SUBSTITUTION`, `VARIANT_INSERTION`, `VARIANT_DELETION`, `VARIANT_DELINS` (`"substitution"`, `"insertion"`, `"deletion"`, `"delins"`); origins `ORIGIN_ENGINEERED = "engineered"`, `ORIGIN_NATURAL = "natural"`, `ORIGIN_CONFLICT = "conflict"`, `ORIGIN_MUTAGENESIS = "mutagenesis"`, `ORIGIN_ISOFORM = "isoform"`, `ORIGIN_SPECIES_DIFFERENCE = "species_difference"`, `ORIGIN_UNCLASSIFIED = "unclassified"`; missing types `MISSING_RESIDUES = "residues"`, `MISSING_ATOMS = "atoms"`; segment positions `SEGMENT_N_TERMINAL = "n_terminal"`, `SEGMENT_INTERNAL = "internal"`, `SEGMENT_C_TERMINAL = "c_terminal"`.
- Produces: `class VariantAnnotation` with `GetVariantType/SetVariantType`, `GetOrigin/SetOrigin` (property `origin`), `GetReferenceResidues/SetReferenceResidues`, `GetObservedResidues/SetObservedResidues` (properties `reference_residues`, `observed_residues`), `bool GetReferenceRange(Target& out) const` (the `REFERENCE_RANGE` `SUBJECT`, false when none), `std::vector<ResidueKey> ObservedResidueKeys() const` (`RESIDUE` subjects in order), `std::vector<Target> Anchors() const`, `static VariantAnnotation Substitution(std::string reference_id, int position, std::string from, std::string to, std::string origin)`, `static VariantAnnotation Insertion(std::string reference_id, int after_position, std::string inserted, std::string origin)` (reference range `after_position + 1 .. after_position`), `static VariantAnnotation Deletion(std::string reference_id, int begin, int end, std::string deleted, std::string origin)`, `FromAnnotation`, `Validate`: at least one `SUBJECT` that is a `REFERENCE_RANGE` or `RESIDUE`; properties `reference_residues`, `observed_residues` (strings, either may be empty) and `origin` present; `origin` non-empty; when a reference range is present, `substitution` needs `begin == end` and one-letter strings of length 1, `insertion` needs `begin == end + 1` and empty `reference_residues`, `deletion` needs empty `observed_residues` and `reference_residues` length `end - begin + 1`.
- Produces: `class MissingAnnotation` with `GetMissingType/SetMissingType`, `GetLength() const -> int` (`-1` when unknown) and `SetLength(int)` (property `length`; `-1` removes it), `GetSegmentPosition/SetSegmentPosition` (property `segment_position`), `std::vector<std::string> GetAtomNames() const` and `SetAtomNames(std::vector<std::string>)` (property `atom_names`, a list value), `std::vector<Target> Anchors() const`, `static MissingAnnotation Residues(std::string segment_position, int length, const ResidueKey* before, const ResidueKey* after)` (adds `ANCHOR` `ATOM` targets for `C` of `before` and `N` of `after` when given; `length` -1 for unknown; `%ignore`d in SWIG in favour of `ResiduesBetween(std::string segment_position, int length, const ResidueKey& before, const ResidueKey& after)`, `ResiduesAfter(..., const ResidueKey& before)` and `ResiduesBefore(..., const ResidueKey& after)`), `static MissingAnnotation Atoms(const ResidueKey& residue, std::vector<std::string> atom_names)`, `FromAnnotation`, `Validate`: `residues` needs `segment_position` in the three constants, `internal` needs two anchors and terminal ones one anchor; `atoms` needs exactly one `RESIDUE` `SUBJECT` and a non-empty `atom_names`.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(VariantAnnotation, SubstitutionIsIndexedByItsReferenceRange) {
    VariantAnnotation v = VariantAnnotation::Substitution("UniProtKB:P00720", 54, "C", "T", ORIGIN_ENGINEERED);
    EXPECT_NO_THROW(v.Validate());
    Target r; ASSERT_TRUE(v.GetReferenceRange(r)); EXPECT_EQ(r.begin, 54); EXPECT_EQ(r.end, 54);
}
TEST(VariantAnnotation, InsertionUsesAnEmptyRange) {
    VariantAnnotation v = VariantAnnotation::Insertion("UniProtKB:P07550", 230, "NIFEMLRIDEGLRLKIYKDTEGYYTIGIGHLLTKSPSLNAAKSELDKAIGRNTNGVITKDEAEKLFNQDVDAAVRGILRNAKLKPVYDSLDAVRRAAINMVFQMGETGVAGFTNSLRMLQQKRWDEAAVNLAKSRWYNQTPNRAKRVITTFRTGTWDAYKNL", ORIGIN_UNCLASSIFIED);
    Target r; ASSERT_TRUE(v.GetReferenceRange(r)); EXPECT_EQ(r.begin, 231); EXPECT_EQ(r.end, 230);
    EXPECT_NO_THROW(v.Validate());
}
TEST(VariantAnnotation, DeletionNeedsMatchingResidueCount) {
    EXPECT_THROW(VariantAnnotation::Deletion("r", 10, 12, "AB", ORIGIN_CONFLICT).Validate(), std::invalid_argument);
    EXPECT_NO_THROW(VariantAnnotation::Deletion("r", 10, 12, "ABC", ORIGIN_CONFLICT).Validate());
}
TEST(VariantAnnotation, MissingOriginIsInvalid) { /* origin "" throws */ }
// Validation matrix (as in Task 5): Variant: no subject; subject of form FRAGMENT; property origin absent; reference_residues absent;
// observed_residues absent; substitution with begin != end; substitution with two-letter reference_residues; insertion with begin == end;
// insertion with non-empty reference_residues; deletion with non-empty observed_residues; deletion with a residue count that differs from the range.
// Missing: residues with segment_position "middle"; internal with one anchor; n_terminal with two anchors; c_terminal with none;
// atoms with no subject; atoms with two RESIDUE subjects; atoms with empty atom_names.
TEST_P(VariantMissingValidation, RejectsEachBrokenRule) { EXPECT_THROW(GetParam().make().Validate(), std::invalid_argument); }
TEST(MissingAnnotation, InternalLoopHasTwoAttachmentAnchors) {
    ResidueKey before{"A", 47, ' ', "GLU", ""}, after{"A", 52, ' ', "ASN", ""};
    MissingAnnotation m = MissingAnnotation::ResiduesBetween(SEGMENT_INTERNAL, 4, before, after);
    ASSERT_EQ(m.Anchors().size(), 2u);
    EXPECT_EQ(m.Anchors()[0].atom.atom_name, "C"); EXPECT_EQ(m.Anchors()[0].atom.residue.number, 47);
    EXPECT_EQ(m.Anchors()[1].atom.atom_name, "N"); EXPECT_EQ(m.Anchors()[1].atom.residue.number, 52);
    EXPECT_EQ(m.GetLength(), 4);
}
TEST(MissingAnnotation, UnknownLengthIsMinusOne) { EXPECT_EQ(MissingAnnotation::ResiduesBetween(SEGMENT_INTERNAL, -1, b, a).GetLength(), -1); }
TEST(MissingAnnotation, AtomsNeedNames) { EXPECT_THROW(MissingAnnotation::Atoms(res, {}).Validate(), std::invalid_argument); }
```

Python: `typed` returns `VariantAnnotation` and `MissingAnnotation`; `MissingAnnotation.ResiduesAfter("c_terminal", 3, key).Anchors()` has one anchor.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "VariantAnnotation|MissingAnnotation" --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement both classes and register them**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Annotation|KindRegistry" --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i python/vallis/chem/MolAnnotation CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: add variant and missing annotations"
```

## Stage 3: AnnotationSet, indexes and queries

### Task 8: AnnotationSet storage, ids and references

**Risk tier:** standard — owning container with id rules

**Depends on:** Task 7

**Files:**
- Create: `include/vallis/chem/MolAnnotation/annotation_set.h`, `include/vallis/chem/MolAnnotation/sequence.h` (`ReferenceSequence` only in this task), `src/MolAnnotation/annotation_set.cpp`
- Modify: `include/vallis/chem/MolAnnotation/MolAnnotation.h`, `swig/MolAnnotation.i`, `python/vallis/chem/MolAnnotation/__init__.py`, `CMakeLists.txt`, `tests/cpp/MolAnnotation/CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_annotation_set.cpp`, `tests/python/MolAnnotation/test_set.py`

**Interfaces:**
- Produces: `struct ReferenceSequence { std::string id, sequence, description, organism; int taxon_id = 0; Provenance provenance; }` with `operator==` over every field; `void Check() const` (non-empty id; sequence upper case letters only).
- Produces: `class AnnotationSet` with `std::string Add(Annotation)` (validates through `KindRegistry`; empty id gets the next free `a<N>`; a caller-given id matching `^a[1-9][0-9]*$` throws `std::invalid_argument("id '<id>' is reserved for generated ids")`; a used id throws `std::invalid_argument("id '<id>' is already used")`), `void Remove(const std::string& id)` and `void Replace(Annotation)` (unknown id throws `std::out_of_range("no annotation '<id>'")`; `Replace` validates and applies the reserved-id rule only to ids not already in the set), `Annotation Get(const std::string& id) const` (copy), `template <class T> T Get(const std::string& id) const` (C++ only), `bool Contains(const std::string& id) const`, `std::size_t Size() const`, `std::vector<Annotation> Annotations() const` (copies, insertion order), `void AddReference(ReferenceSequence)` (equal existing reference is a no-op; different content with the same id throws `std::invalid_argument("reference '<id>' already exists with different content")`), `ReferenceSequence GetReference(const std::string& id) const` (throws `std::out_of_range`), `bool HasReference(const std::string&) const`, `std::vector<ReferenceSequence> References() const` (insertion order). Private `std::string AddRestoring(Annotation)` (allows reserved ids; used by `from_json` and `Merge`, declared with friend functions or a `detail` accessor class `AnnotationSetAccess`) keeps the generated-id counter above every restored `a<N>`.
- Produces (Python): `len(s)`, `iter(s)` (yielding `typed(...)` copies), `id in s`, and `s.Get(id)` returning `typed(...)` (via `%feature("pythonappend")` or `%extend ... %pythoncode`).

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(AnnotationSet, GeneratedIdsCountUp) {
    AnnotationSet s;
    EXPECT_EQ(s.Add(Annotation("note")), "a1"); EXPECT_EQ(s.Add(Annotation("note")), "a2");
}
TEST(AnnotationSet, ReservedIdFormIsRejectedFromCallers) {
    AnnotationSet s; Annotation a("note"); a.SetId("a7");
    EXPECT_THROW(s.Add(a), std::invalid_argument);
    a.SetId("a07"); EXPECT_NO_THROW(s.Add(a));   // leading zero: not the reserved form
}
TEST(AnnotationSet, DuplicateGivenIdThrows) { /* "kinase" twice -> invalid_argument */ }
TEST(AnnotationSet, AddValidatesThroughTheRegistry) { AnnotationSet s; EXPECT_THROW(s.Add(RegionAnnotation()), std::invalid_argument); }
TEST(AnnotationSet, GetReturnsACopy) {
    AnnotationSet s; std::string id = s.Add(Annotation("note"));
    Annotation a = s.Get(id); a.SetLabel("changed"); EXPECT_EQ(s.Get(id).GetLabel(), "");
}
TEST(AnnotationSet, RemoveAndReplaceUnknownIdThrowOutOfRange) { /* both throw std::out_of_range */ }
TEST(AnnotationSet, EqualReferenceIsANoOpAndDifferentOrganismThrows) {
    AnnotationSet s; ReferenceSequence r{"UniProtKB:P1", "MKV", "", "Homo sapiens", 9606, {}};
    s.AddReference(r); EXPECT_NO_THROW(s.AddReference(r));
    r.organism = "Mus musculus"; EXPECT_THROW(s.AddReference(r), std::invalid_argument);
}
TEST(AnnotationSet, TypedGetConvertsToTheClass) { /* Get<RegionAnnotation>(id) returns the region */ }
```

Python (`test_set.py`): iteration yields typed classes in insertion order; an annotation taken from a set stays usable after `del s` and `gc.collect()`; `Add` of an invalid `RegionAnnotation()` raises `ValueError`; `Remove("missing")` raises `IndexError`.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R AnnotationSet --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement storage as `std::vector<Annotation>` plus `std::unordered_map<std::string, std::size_t>` from id to position (removal erases and re-numbers positions); references as a vector plus id map**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R AnnotationSet --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i python/vallis/chem/MolAnnotation CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: add AnnotationSet storage with reserved generated ids and references"
```

### Task 9: Indexes and queries

**Risk tier:** standard — index correctness is the searchability requirement

**Depends on:** Task 8

**Files:**
- Create: `src/MolAnnotation/set_index.h`, `src/MolAnnotation/set_index.cpp`, `src/MolAnnotation/interval_index.h`, `src/MolAnnotation/interval_index.cpp`, `include/vallis/chem/MolAnnotation/query.h`
- Modify: `annotation_set.h`, `src/MolAnnotation/annotation_set.cpp`, `swig/MolAnnotation.i`, `python/vallis/chem/MolAnnotation/__init__.py`, `CMakeLists.txt`, `tests/cpp/MolAnnotation/CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_query.cpp`, `tests/python/MolAnnotation/test_set.py`

**Interfaces:**
- Consumes: `ResidueKey`/`AtomKey` hashing and `residue_order` (Task 3).
- Produces: `struct Query { std::string kind, type; std::vector<std::string> tags_all, tags_any; std::string source; bool use_residue = false; ResidueKey residue; bool use_atom = false; AtomKey atom; std::string chain; std::string reference_id; int reference_begin = 0, reference_end = 0; std::string label_contains; }` (`reference_id` non-empty enables the overlap test on `[reference_begin, reference_end]`; `use_residue` with a non-empty `residue.name` also filters on name; `chain` non-empty keeps annotations with a target on that chain: an atom or residue key, a residue range or a fragment member with that chain, or a reference range whose `chain` is that chain; `label_contains` is a case-sensitive substring test).
- Produces on `AnnotationSet`: `std::vector<Annotation> Find(const Query&) const` (insertion order), `ForResidue(const ResidueKey&)`, `ForAtom(const AtomKey&)`, `ForAtom(const OEChem::OEAtomBase&, const std::string& component = "")`, `ForResidue(const OEChem::OEAtomBase&, const std::string& component = "")`, `OfKind(const std::string& kind, const std::string& type = "")`, `WithTag(const std::string&)`, each returning `std::vector<Annotation>`.
- Produces (private): `class IntervalIndex` keyed by `std::string` (a chain key or a reference id) holding `(begin, end, annotation position)` with `Insert`, `Erase(position)`, `Overlapping(key, begin, end) -> std::vector<std::size_t>`; storage is a per-key vector kept sorted by `begin` on every `Insert` and `Erase` (binary-search insertion; no work deferred to queries, so concurrent const queries never write), plus a per-key maximum range length used to start each query at `lower_bound(begin - max_length)`; the maximum is recomputed when an `Erase` removes the longest range. An empty reference range `begin == end + 1` is indexed as the closed range `[end, begin]`. Residue ranges are indexed under `component + "\x1f" + chain` with bounds encoded from `residue_order` as `number * 64 + code_rank`.
- Produces (private): `class SetIndex` with maps `kind -> positions`, `kind\x1ftype -> positions`, `tag -> positions`, `source -> positions`, `ResidueKey -> positions` (from `RESIDUE`, `ATOM`, `FRAGMENT` targets and the residue of each `ATOM` target and atom fragment), `AtomKey -> positions`, `interaction key -> positions`, plus the two `IntervalIndex`es; updated on `Add`, `Remove`, `Replace`. The interaction key is `type + "|" + join(sorted begin atom keys) + "|" + join(sorted end atom keys)` using a canonical text of each `AtomKey`; `SetIndex` exposes `static std::string InteractionKey(const Target&)`.
- Produces (Python): `AnnotationSet.find(*, kind=None, type=None, tags=None, tags_any=None, source=None, residue=None, atom=None, chain=None, reference=None, label_contains=None) -> list` where `reference` is `(reference_id, begin, end)` and results are `typed(...)`.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(Query, KindAndTypeTogether) { /* two regions (domain, helix), one site; OfKind("region","helix") -> 1 */ }
TEST(Query, ResidueFindsAtomLevelAnnotations) {
    // SiteAnnotation::Catalytic on A145 with SG reactive atom
    EXPECT_EQ(s.ForResidue(ResidueKey{"A", 145, ' ', "", ""}).size(), 1u);
    EXPECT_EQ(s.ForAtom(AtomKey{{"A", 145, ' ', "", ""}, "SG", ' '}).size(), 1u);
}
TEST(Query, ResidueRangeContainsInsertionCodes) {
    // RegionAnnotation::OfResidues("helix", "A", 52, ' ', 53, ' ')
    EXPECT_EQ(s.ForResidue({"A", 52, 'A', "", ""}).size(), 1u);
    EXPECT_EQ(s.ForResidue({"A", 52, 'B', "", ""}).size(), 1u);
    EXPECT_EQ(s.ForResidue({"A", 51, 'A', "", ""}).size(), 0u);
}
TEST(Query, ReferenceOverlapFindsADeletionByPosition) {
    s.Add(VariantAnnotation::Deletion("UniProtKB:P1", 100, 104, "ABCDE", ORIGIN_CONFLICT));
    Query q; q.reference_id = "UniProtKB:P1"; q.reference_begin = 103; q.reference_end = 110;
    EXPECT_EQ(s.Find(q).size(), 1u);
}
TEST(Query, InsertionPointOverlapsItsFlankingPositions) { /* Insertion after 230: query 230..230 and 231..231 both find it; 229 does not */ }
TEST(Query, ChainFilterMatchesAnyTargetOnTheChain) { /* site on A145 and region on B10..B20: chain "B" -> the region only */ }
TEST(Query, NameFilterAppliesOnlyWhenGiven) { /* residue key with name "GLY" on an ALA-named target -> 0; empty name -> 1 */ }
TEST(Query, ForAtomFromAnOEAtom) { /* crambin atom N of THR 1 finds an ATOM-target annotation built from atom_key_of */ }
TEST(Query, ConcurrentConstQueriesAgree) {
    // after building the 3000-annotation set below, 8 std::threads each run the same 500 queries;
    // every thread's results equal the single-threaded results (run under the TSan preset when available)
}
TEST(Query, IndexesMatchABruteForceScanAfterEdits) {
    // 3000 generated annotations over random kinds, types, tags, residues, residue ranges
    // and reference ranges (fixed seed 20261217); remove every 7th; replace every 11th;
    // for 500 random queries compare Find(q) ids with a linear scan applying the same rules.
}
```

Python: `s.find(kind="site", type="catalytic")` returns one `SiteAnnotation`; `s.find(reference=("UniProtKB:P1", 103, 110))` finds the deletion.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R Query --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement `SetIndex`, `IntervalIndex`, `Find` and the shortcuts**

`Find` starts from the smallest candidate list among the criteria that have an index (residue, atom, reference, kind and type, kind, tag, source) and filters the rest per annotation; with no indexed criterion it scans annotations, never atoms. A residue query also tests residue ranges for that chain. (Residue queries through sequence maps are added in Task 13.)

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Query|AnnotationSet" --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i python/vallis/chem/MolAnnotation CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: index annotation sets and add queries"
```

## Stage 4: JSON

### Task 10: Molecule and binary codecs

**Risk tier:** high — decoders for untrusted input (base64 and molecule data from JSON documents)

**Depends on:** Task 2

**Files:**
- Create: `include/vallis/chem/MolAnnotation/mime.h`, `src/MolAnnotation/codec.h`, `src/MolAnnotation/codec.cpp`
- Modify: `include/vallis/chem/MolAnnotation/MolAnnotation.h`, `swig/MolAnnotation.i`, `CMakeLists.txt`, `tests/cpp/MolAnnotation/CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_codec.cpp`

**Interfaces:**
- Produces (public, `mime.h`): `enum class MoleculeFormat { OEB, SMILES, SDF, MMCIF, PDB };`, `constexpr const char* MIME_OEB = "chemical/x-openeye-oeb"`, `MIME_SMILES = "chemical/x-daylight-smiles"`, `MIME_SDF = "chemical/x-mdl-sdfile"`, `MIME_MMCIF = "chemical/x-mmcif"`, `MIME_PDB = "chemical/x-pdb"`, `const char* mime_type_of(MoleculeFormat)`.
- Produces (private, `codec.h`): `std::string base64_encode(std::string_view bytes)`; `std::string base64_decode(std::string_view text)` (standard alphabet with `=` padding; throws `std::invalid_argument("invalid base64")` on any other character, bad padding or a length that is not a multiple of 4); `std::string encode_molecule(const OEChem::OEMolBase&, MoleculeFormat)` (OEB bytes, or text in the format, written with `oemolostream::openstring`); `void decode_molecule(std::string_view data, const std::string& mime_type, OEChem::OEMol& out)` (throws `std::invalid_argument("unknown molecule MIME type '<t>'")` or `std::invalid_argument("molecule data could not be read as <t>")`); `bool encoding_is_base64(MoleculeFormat)` (true only for OEB).

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(Base64, RoundTripsEveryByteValue) { std::string all; for (int i = 0; i < 256; ++i) all.push_back(char(i)); EXPECT_EQ(base64_decode(base64_encode(all)), all); }
TEST(Base64, KnownVector) { EXPECT_EQ(base64_encode("foob"), "Zm9vYg=="); }
TEST(Base64, RejectsInvalidInput) {
    EXPECT_THROW(base64_decode("Zm9v!"), std::invalid_argument);
    EXPECT_THROW(base64_decode("Zm9vY"), std::invalid_argument);
    EXPECT_THROW(base64_decode("Z=9v"), std::invalid_argument);
}
TEST(MoleculeCodec, OebRoundTripKeepsCoordinatesAndTitle) { /* 3D ligand from STI_ideal.sdf, title kept, coordinates within 1e-6 */ }
TEST(MoleculeCodec, SmilesRoundTripKeepsGraph) { /* OECreateIsoSmiString equal before and after */ }
TEST(MoleculeCodec, SdfMmcifPdbRoundTripKeepAtomCount) { /* per format */ }
TEST(MoleculeCodec, GarbageDataThrows) { OEChem::OEMol m; EXPECT_THROW(decode_molecule("not a molecule", MIME_SDF, m), std::invalid_argument); }
TEST(MoleculeCodec, UnknownMimeThrows) { OEChem::OEMol m; EXPECT_THROW(decode_molecule("x", "image/png", m), std::invalid_argument); }
TEST(Value, MoleculeEqualAfterOebRoundTrip) {   // validates the Task 2 equality rule end to end
    OEChem::OEMol in; read_ligand(in); OEChem::OEMol out; decode_molecule(encode_molecule(in, MoleculeFormat::OEB), MIME_OEB, out);
    EXPECT_EQ(Value::FromMolecule(in), Value::FromMolecule(out));
}
```

Assumption: OEB bytes of a molecule equal the OEB bytes of its OEB round trip, so molecule values compare equal after JSON; validate via `Value.MoleculeEqualAfterOebRoundTrip` in this task, before Task 11. If it fails, stop and report: molecule equality then needs another rule, which is a spec change.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Base64|MoleculeCodec|MoleculeEqual" --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement the codecs**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Base64|MoleculeCodec|MoleculeEqual" --output-on-failure`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i CMakeLists.txt tests/cpp/MolAnnotation
git commit -m "feat: add base64 and molecule codecs with MIME types"
```

### Task 11: JSON reading and writing

**Risk tier:** high — parses untrusted documents into objects that later write files

**Depends on:** Task 9, Task 10

**Files:**
- Create: `include/vallis/chem/MolAnnotation/json.h`, `src/MolAnnotation/json_write.cpp`, `src/MolAnnotation/json_read.cpp`, `src/MolAnnotation/json_common.h`
- Modify: `include/vallis/chem/MolAnnotation/MolAnnotation.h`, `swig/MolAnnotation.i`, `python/vallis/chem/MolAnnotation/__init__.py`, `CMakeLists.txt`, `tests/cpp/MolAnnotation/CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_json.cpp`, `tests/python/MolAnnotation/test_json.py`

**Interfaces:**
- Consumes: `AnnotationSet`, its restoring add (Task 8), codecs (Task 10).
- Produces: `constexpr const char* ANNOTATION_JSON_SCHEMA = "vallis.annotations"`, `constexpr int ANNOTATION_JSON_SCHEMA_VERSION = 1`; `struct JsonWriteOptions { std::vector<std::string> kinds, types, tags_any, tags_exclude, sources; bool include_molecules = true; MoleculeFormat molecule_format = MoleculeFormat::OEB; bool include_blobs = true; bool include_references = true; bool include_sequence_maps = true; bool include_provenance = true; int indent = -1; }`; `std::string to_json(const AnnotationSet&, const JsonWriteOptions& = {})`; `AnnotationSet from_json(const std::string& text)`; `void write_json(const std::string& path, const AnnotationSet&, const JsonWriteOptions& = {})`; `AnnotationSet read_json(const std::string& path)` (file errors throw `std::runtime_error("cannot read <path>")` / `"cannot write <path>"`).
- JSON shape (exact; writer uses `nlohmann::ordered_json` and this key order): root `schema`, `schema_version`, `references`, `sequence_maps` (written as `[]` in this task; filled in Task 13), `annotations`. Annotation: `id`, `kind`, `type`, `label`, `tags`, `provenance` (omitted when empty or excluded), `properties`, `targets`. Provenance: `source`, `source_version`, `record_id`, `evidence`, `references` (`database`, `id`, `url`), `created_by`, each omitted when empty. Reference: `id`, `sequence`, then `description`, `organism`, `taxon_id`, `provenance`, each omitted when empty or 0. Residue key object: `chain`, `number`, `insertion_code` (one-character string), `name`, `component`. Atom key object: the residue key fields plus `atom_name`, `alt_loc`. Targets: `form` (the enumerator name), `role`, then per form: `ATOM` atom key fields and `conformer`; `RESIDUE` residue key fields; `RESIDUE_RANGE` `chain`, `component`, `begin_number`, `begin_insertion_code`, `end_number`, `end_insertion_code`; `REFERENCE_RANGE` `reference_id`, `begin`, `end`, and `chain`, `component`, `atom_name` when non-empty; `FRAGMENT` `atoms` or `residues`; `COMPONENT` `component`; `INTERACTION` `interaction_type`, `begin`, `end` (atom key objects), `conformer`; `POINT` `xyz`, `conformer`. `conformer` is written only when not -1.
- Values: bool, string and list as plain JSON; integers as JSON integers; finite reals as JSON floats (always with a decimal point or exponent); `{"$type": "real", "value": "NaN" | "Infinity" | "-Infinity"}`; `{"$type": "point", "xyz": [x, y, z]}`; `{"$type": "molecule", "mime": ..., "encoding": "base64" | "text", "data": ...}`; `{"$type": "blob", "mime": ..., "encoding": "base64", "data": ...}`; omitted values `{"$type": "molecule" | "blob", "omitted": true, "mime": ...}`. An omitted marker of either `$type` reads back as `Value::FromBlob(Blob{"", <recorded mime>, true})`. The writer writes a blob with `omitted == true` as the marker again: `$type` `molecule` when its MIME type is one of the five `MIME_*` molecule types, else `blob`. `include_blobs = false` leaves omitted blobs as they are.
- Reader errors (all `std::invalid_argument`, message starting with the JSON path such as `annotations[3].targets[0].form: `): not valid JSON (`$: <nlohmann message>`); `schema` other than `vallis.annotations`; `schema_version` above 1 or not an integer; unknown `form`; unknown `$type`; a property object without `$type`; missing required field; wrong JSON type for a field; a malformed target (`Target::Check`); invalid base64; unreadable molecule data; a validation failure from the kind registry (message includes the id).
- Filters: an annotation is written when it passes every non-empty filter (`kinds` contains its kind; `types` contains its type; `tags_any` shares a tag; none of `tags_exclude`; `sources` contains its provenance source). References and maps are written whatever the filters.
- Produces (Python): `AnnotationSet.to_json(self, options=None) -> str` and `AnnotationSet.from_json(text) -> AnnotationSet` (static), plus module functions `to_json`, `from_json`, `write_json`, `read_json`.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(Json, LosslessRoundTripWithDefaultOptions) {
    AnnotationSet s = make_rich_set();   // every class, every target form, every value kind incl. NaN, a molecule, a blob,
                                         // a reference with provenance, UTF-8 text "β-strand ✓" and a 200000-character property
    AnnotationSet back = from_json(to_json(s));
    ASSERT_EQ(back.Size(), s.Size());
    for (const Annotation& a : s.Annotations()) EXPECT_EQ(back.Get(a.GetId()), a);
    EXPECT_EQ(back.References(), s.References());
}
TEST(Json, RootCarriesSchemaAndVersion) { auto j = nlohmann::json::parse(to_json(AnnotationSet{})); EXPECT_EQ(j["schema"], "vallis.annotations"); EXPECT_EQ(j["schema_version"], 1); }
TEST(Json, RealsAndIntegersKeepTheirType) { /* property 3 (int) and 3.0 (real) read back as INTEGER and REAL; text contains "3.0" */ }
TEST(Json, GeneratedIdsAreRestoredAndCounterContinues) { /* set with a1,a2 -> from_json -> Add gives "a3" */ }
TEST(Json, MoleculeFormatsUseTheirMimeTypes) { /* SMILES option -> "chemical/x-daylight-smiles", encoding "text" */ }
TEST(Json, OmittedMoleculeIsMarkedAndSurvivesARewrite) {
    JsonWriteOptions o; o.include_molecules = false;
    std::string once = to_json(s, o);
    EXPECT_NE(once.find("\"omitted\":true"), std::string::npos);
    EXPECT_EQ(to_json(from_json(once)), once);
}
TEST(Json, FiltersSelectAnnotationsButKeepReferences) { /* kinds={"site"} -> only sites; references still present; tags_exclude drops tagged */ }
TEST(Json, ProvenanceCanBeLeftOut) { /* include_provenance=false -> no "provenance" key anywhere in annotations */ }
TEST(Json, ReaderErrorsNameTheirPath) {
    expect_error(R"({"schema":"other","schema_version":1,"references":[],"sequence_maps":[],"annotations":[]})", "schema: ");
    expect_error(R"({"schema":"vallis.annotations","schema_version":2,...})", "schema_version: ");
    expect_error(/* target form "ATOMS" in annotations[0].targets[0] */, "annotations[0].targets[0].form: ");
    expect_error(/* property {"x":1} */, "annotations[0].properties.p: ");
    expect_error(/* "$type":"image" */, "annotations[0].properties.p.$type: ");
    expect_error(/* molecule data "!!" base64 */, "annotations[0].properties.m.data: ");
    expect_error("not json", "$: ");
}
TEST(Json, InvalidKindContentIsRejectedWithItsId) { /* a "region" with no subject -> message contains "annotation k1" */ }
TEST(Json, WriteAndReadFile) { /* write_json to a temp path, read_json equal; unwritable path throws runtime_error */ }
```

```python
def test_to_json_from_json_round_trip_in_python():
    from vallis.chem.MolAnnotation import AnnotationSet, SiteAnnotation, ResidueKey, AtomKey
    s = AnnotationSet(); cys = ResidueKey(); cys.chain = "A"; cys.number = 145; cys.name = "CYS"
    atom = AtomKey(); atom.residue = cys; atom.atom_name = "SG"
    s.Add(SiteAnnotation.Catalytic(cys, atom))
    back = AnnotationSet.from_json(s.to_json())
    assert isinstance(next(iter(back)), SiteAnnotation)

def test_bad_document_raises_value_error():
    from vallis.chem.MolAnnotation import AnnotationSet
    with pytest.raises(ValueError, match=r"^schema: "):
        AnnotationSet.from_json('{"schema":"x","schema_version":1,"references":[],"sequence_maps":[],"annotations":[]}')
```

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R Json --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement writer and reader**

The reader builds a new set and adds annotations through the restoring add, so a throw leaves no partial set visible to the caller. Unknown object keys are ignored. Reals are parsed with nlohmann's number type: `number_integer`/`number_unsigned` become INTEGER (an unsigned value above `INT64_MAX` is an error), `number_float` becomes REAL.

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R Json --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i python/vallis/chem/MolAnnotation CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: read and write annotation sets as JSON"
```

## Stage 5: Reference sequences, sequence maps and the aligner

### Task 12: Semi-global aligner

**Risk tier:** standard — deterministic algorithm with its own tests

**Depends on:** Task 8

**Files:**
- Create: `src/MolAnnotation/aligner.h`, `src/MolAnnotation/aligner.cpp`, `src/MolAnnotation/blosum62.cpp`, `src/MolAnnotation/residue_codes.h`, `src/MolAnnotation/residue_codes.cpp`
- Modify: `include/vallis/chem/MolAnnotation/sequence.h`, `swig/MolAnnotation.i`, `CMakeLists.txt`, `tests/cpp/MolAnnotation/CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_aligner.cpp`, `tests/cpp/MolAnnotation/test_residue_codes.cpp`

**Interfaces:**
- Produces (private): `enum class RunType { MATCH, REFERENCE_ONLY, CONSTRUCT_ONLY };` (public; added to `include/vallis/chem/MolAnnotation/sequence.h`, which Task 8 created); `struct Run { RunType type; int reference_begin; int construct_begin; int length; }` (1-based positions; `-1` for the position a run type does not advance) in `sequence.h`; `struct AlignmentResult { std::vector<Run> runs; int score; }`; `AlignmentResult align_semi_global(std::string_view reference, std::string_view construct, int gap_open, int gap_extend, bool free_reference_end_gaps = true)`.
- Produces (public, `sequence.h`): `enum class AlignmentMode { SEMI_GLOBAL, GLOBAL };` and `std::vector<Run> align_sequences(const std::string& reference, const std::string& construct, AlignmentMode mode = AlignmentMode::SEMI_GLOBAL, int gap_open = 10, int gap_extend = 1)` (calls `align_semi_global` with `free_reference_end_gaps = (mode == SEMI_GLOBAL)`; vallis-bio's isoform carry-over in Task 28 uses `GLOBAL`). Exposed to Python.
- Scoring (exact): substitution score is BLOSUM62 (the NCBI matrix, 24 symbols `ARNDCQEGHILKMFPSTWYVBZX*`; any other letter scores as `X`); a gap of length `k` costs `gap_open + (k - 1) * gap_extend`; reference residues before the first and after the last aligned construct position cost nothing; leading and trailing gaps in the construct cost as internal gaps. Traceback tie order at every cell: match/mismatch, then gap in the construct (a `REFERENCE_ONLY` step), then gap in the reference (`CONSTRUCT_ONLY`). Runs merge consecutive steps of one type. Leading and trailing free reference residues appear as `REFERENCE_ONLY` runs.
- Produces (private): `char one_letter_code(const std::string& residue_name, const std::map<std::string, std::string>& modres_parents)` returning the code of a standard residue (`OEChem::OEGetAminoAcidCode(OEChem::OEGetResidueIndex(name))` when that gives a letter other than `X`), else of `modres_parents[name]`, else of `MODIFIED_RESIDUE_PARENTS`, else `'X'`. `MODIFIED_RESIDUE_PARENTS` is a `const std::map<std::string, std::string>`: `MSE`→`MET`, `SEP`→`SER`, `TPO`→`THR`, `PTR`→`TYR`, `CSO`→`CYS`, `CME`→`CYS`, `CSD`→`CYS`, `HYP`→`PRO`, `MLY`→`LYS`, `M3L`→`LYS`, `KCX`→`LYS`, `LLP`→`LYS`, `PCA`→`GLU`, `SAC`→`SER`, `NEP`→`HIS`.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(Aligner, IdenticalSequencesGiveOneMatchRun) {
    auto r = align_semi_global("MKVLAT", "MKVLAT", 10, 1);
    ASSERT_EQ(r.runs.size(), 1u); EXPECT_EQ(r.runs[0].type, RunType::MATCH); EXPECT_EQ(r.runs[0].length, 6);
}
TEST(Aligner, ConstructInsideALongReferenceCostsNoEndGaps) {
    auto r = align_semi_global("AAAAAAAAAAMKVLATWWWWWWWW", "MKVLAT", 10, 1);
    ASSERT_EQ(r.runs.size(), 3u);
    EXPECT_EQ(r.runs[0].type, RunType::REFERENCE_ONLY); EXPECT_EQ(r.runs[0].length, 10);
    EXPECT_EQ(r.runs[1].type, RunType::MATCH); EXPECT_EQ(r.runs[1].reference_begin, 11); EXPECT_EQ(r.runs[1].construct_begin, 1);
    EXPECT_EQ(r.runs[2].type, RunType::REFERENCE_ONLY);
}
TEST(Aligner, InternalDeletionAndInsertion) {
    // reference MKVLATGHEW, construct MKVLGHEW: REFERENCE_ONLY run of 2 at reference 5..6
    // reference MKVLGHEW, construct MKVLPPPGHEW: CONSTRUCT_ONLY run of 3 at construct 5..7
}
TEST(Aligner, AffineGapScoreIsOpenPlusExtend) { /* score of MKVLATGHEW vs MKVLGHEW equals sum(BLOSUM62 matches) - (10 + 1) */ }
TEST(Aligner, TiesBreakDeterministically) { /* "AA" vs "A": the construct A aligns to reference position 1, run REFERENCE_ONLY at 2 */ }
TEST(Aligner, GlobalModeChargesReferenceEndGaps) {
    // "AAAAMKVLAT" vs "MKVLAT": SEMI_GLOBAL score exceeds GLOBAL score by gap_open + 3 * gap_extend; both give the same runs
    EXPECT_EQ(align_sequences("AAAAMKVLAT", "MKVLAT", AlignmentMode::GLOBAL).size(), 2u);
}
TEST(Aligner, UnknownLettersScoreAsX) { /* "MKJ" vs "MKX" aligns 3 MATCH columns */ }
TEST(Aligner, MproChainInsideP0DTD1) {
    // tests/data/sequences/P0DTD1.fasta (single record) and 6LU7 chain A one-letter sequence
    // -> one MATCH run of 306 at reference_begin 3264
}
TEST(ResidueCodes, StandardModresAndTableParents) {
    EXPECT_EQ(one_letter_code("CYS", {}), 'C');
    EXPECT_EQ(one_letter_code("MSE", {}), 'M');
    EXPECT_EQ(one_letter_code("XYZ", {{"XYZ", "TRP"}}), 'W');
    EXPECT_EQ(one_letter_code("UNK", {}), 'X');
}
```

Fixture: create `tests/data/sequences/P0DTD1.fasta` from `https://rest.uniprot.org/uniprotkb/P0DTD1.fasta` (download with `curl -sS -o tests/data/sequences/P0DTD1.fasta <url>`, sandbox off if refused). Add a UniProtKB data entry to `THIRD_PARTY_NOTICES.txt` in the file's existing format: `UniProtKB (sequence and entry data used as test fixtures under tests/data)`, `License: Creative Commons Attribution 4.0 International (CC BY 4.0)`, `Source: https://www.uniprot.org`.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Aligner|ResidueCodes" --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement the Gotoh dynamic programme with three score matrices and the stated tie order, and `one_letter_code`**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Aligner|ResidueCodes" --output-on-failure`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation CMakeLists.txt tests/cpp/MolAnnotation tests/data/sequences THIRD_PARTY_NOTICES.txt
git commit -m "feat: add a semi-global BLOSUM62 aligner and residue codes"
```

### Task 13: SequenceMap and sets that hold maps

**Risk tier:** standard — map identity, lookups, JSON and residue queries through maps

**Depends on:** Task 11, Task 12

**Files:**
- Modify: `include/vallis/chem/MolAnnotation/sequence.h`, `annotation_set.h`, `src/MolAnnotation/annotation_set.cpp`, `src/MolAnnotation/set_index.cpp`, `src/MolAnnotation/json_write.cpp`, `src/MolAnnotation/json_read.cpp`, `swig/MolAnnotation.i`, `python/vallis/chem/MolAnnotation/__init__.py`, `CMakeLists.txt`
- Create: `src/MolAnnotation/sequence_map.cpp`
- Test: `tests/cpp/MolAnnotation/test_sequence_map.cpp`, `tests/cpp/MolAnnotation/test_json.cpp`, `tests/python/MolAnnotation/test_sequences.py`

**Interfaces:**
- Consumes: `Run`, `RunType` (Task 12); `AnnotationSet` (Tasks 8-9); JSON (Task 11).
- Produces: `struct ConstructResidue { char code = 'X'; bool observed = false; ResidueKey key; bool expression_tag = false; }` (`key` is meaningful only when `observed`; `operator==` compares `code`, `observed`, `expression_tag` and, when observed, `key` with `ResidueKey` equality plus `SameName`); `class SequenceMap` with constructor `SequenceMap(std::string reference_id, std::string chain, std::string component, std::vector<Run> runs, std::vector<ConstructResidue> residues)` (throws `std::invalid_argument` when the runs do not cover construct positions 1..N exactly once in order, or reference positions are not increasing), getters `GetReferenceId`, `GetChain`, `GetComponent`, `GetRuns`, `GetResidues`, `ConstructSequence() const -> std::string`, `GetIdentity() const`, `GetCoverage() const`, `void Recompute(const ReferenceSequence&)` (identity = identical MATCH columns / MATCH columns, 0 when none; coverage = construct positions in MATCH runs that are not expression tags / construct positions that are not expression tags, 0 when none), `int ReferenceToConstruct(int) const` and `int ConstructToReference(int) const` (`-1` when unaligned), `bool ReferenceToResidue(int position, ResidueKey& out) const` (false when unaligned or unobserved), `int ResidueToReference(const ResidueKey&) const` (`-1`), `bool SameContent(const SequenceMap&) const` (identity, runs and residues; never identity/coverage numbers).
- Produces: `SequenceMap sequence_map_from_pairs(const std::string& reference_id, const std::string& chain, const std::vector<std::pair<int, ResidueKey>>& pairs, const std::string& component = "")` (pairs sorted by reference position, strictly increasing; construct = the given residues, all observed with code `X`; gaps between consecutive reference positions become `REFERENCE_ONLY` runs); Python takes a list of `(int, ResidueKey)` tuples.
- Produces on `AnnotationSet`: `void AddSequenceMap(SequenceMap)` (reference must exist, else `std::invalid_argument("sequence map references unknown reference '<id>'")`; identity `(reference_id, component, chain)` taken with same content is a no-op, different content throws `std::invalid_argument("sequence map for <reference>/<component>/<chain> already exists with different content")`; calls `Recompute`), `std::vector<SequenceMap> GetSequenceMaps(const std::string& reference_id) const`, `SequenceMap GetSequenceMap(const std::string& reference_id, const std::string& chain, const std::string& component = "") const` (throws `std::out_of_range`), `bool HasSequenceMap(...)`, `std::vector<SequenceMap> SequenceMaps() const` (insertion order).
- Residue queries: `ForResidue`/`Find` with `use_residue` also look up the residue in every map whose chain and component match and add reference-range annotations overlapping `ResidueToReference`, honouring a target's `chain` and `component` when set.
- JSON: `sequence_maps` entries in this key order: `reference_id`, `chain`, `component`, `identity`, `coverage`, `runs` (each `[type, reference_begin | null, construct_begin | null, length]`), `residues` (per construct position `[chain, number, insertion_code, name]` when observed, else `null`), `construct_sequence` (string, one letter per construct position), `expression_tags` (sorted 1-based construct positions). Identity and coverage are written for readers and ignored on reading, because `AddSequenceMap` recomputes them. A `construct_sequence` whose length differs from `residues` is a reader error at `sequence_maps[i].construct_sequence`; reader errors name paths as in Task 11; the reader adds maps after references and before annotations.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(SequenceMap, LooksUpBothDirections) {
    // reference "MKVLATGHEW" (id r), construct residues A1..A8 observed with codes "MKVLGHEW",
    // runs MATCH(1,1,4), REFERENCE_ONLY(5,-1,2), MATCH(7,5,4)
    EXPECT_EQ(m.ReferenceToConstruct(7), 5); EXPECT_EQ(m.ReferenceToConstruct(5), -1);
    ResidueKey k; ASSERT_TRUE(m.ReferenceToResidue(8, k)); EXPECT_EQ(k.number, 6);
    EXPECT_EQ(m.ResidueToReference({"A", 6, ' ', "", ""}), 8);
}
TEST(SequenceMap, RunsMustCoverTheConstruct) { /* runs covering 7 of 8 construct positions throw invalid_argument */ }
TEST(SequenceMap, IdentityAndCoverageExcludeExpressionTags) { /* 2 tag positions unaligned -> coverage 1.0; one mismatch in 8 MATCH -> identity 0.875 */ }
TEST(SequenceMap, FromPairsFillsReferenceGaps) { /* pairs (10,A1),(11,A2),(15,A3) -> runs MATCH(10,1,2), REFERENCE_ONLY(12,-1,3), MATCH(15,3,1) */ }
TEST(AnnotationSet, MapIdentityIncludesComponent) {
    // same reference and chain "A" in components "protein" and "cofactor": both added; GetSequenceMap distinguishes them
}
TEST(AnnotationSet, MapWithUnknownReferenceThrows) { /* invalid_argument */ }
TEST(AnnotationSet, DifferentMapWithSameIdentityThrows) { /* invalid_argument; identical map no-op */ }
TEST(Query, ResidueFindsReferenceRangeAnnotationsThroughMaps) {
    // Domain on r 5..8 found by ForResidue({"A",5,...}) (reference 7) and not by ForResidue({"A",3,...})
}
TEST(Query, ComponentQualifiedReferenceRangeUsesOnlyThatComponentsMap) { /* domain with component "protein" not found for the cofactor's residue */ }
TEST(Json, SequenceMapsRoundTripAndRecompute) { /* to_json/from_json keep runs and residues; identity recomputed equals original */ }
```

Python (`test_sequences.py`): `sequence_map_from_pairs("r", "A", [(10, k1), (11, k2)])` then `AddSequenceMap` after `AddReference`; `GetSequenceMap("r", "A").ReferenceToConstruct(11) == 2`.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "SequenceMap|AnnotationSet|Query|Json" --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement `SequenceMap`, set storage of maps, map-aware residue queries and JSON**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "SequenceMap|AnnotationSet|Query|Json" --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i python/vallis/chem/MolAnnotation CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: add sequence maps with component identity and map-aware queries"
```

### Task 14: Constructs and align_to_reference

**Risk tier:** standard — reads headers through MolIO and builds maps from molecules

**Depends on:** Task 13

**Files:**
- Create: `src/MolAnnotation/construct.h`, `src/MolAnnotation/construct.cpp`, `src/MolAnnotation/align.cpp`
- Modify: `include/vallis/chem/MolAnnotation/sequence.h`, `swig/MolAnnotation.i`, `CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_construct.cpp`, `tests/cpp/MolAnnotation/test_align.cpp`, `tests/python/MolAnnotation/test_sequences.py`

**Interfaces:**
- Consumes: `from_oemol` (`oemol_bridge.h:56-68`), `align_semi_global`, `one_letter_code` (Task 12), `SequenceMap` (Task 13).
- Produces (private): `struct Construct { std::string entity_id; std::vector<ConstructResidue> residues; bool from_entity = false; }`; `Construct build_construct(const OEChem::OEMolBase& mol, const std::string& chain, const std::string& component = "")`. With a polymer entity whose `strand_ids` contains `chain` and whose `sequence` is non-empty: one construct position per entity sequence entry, code from `one_letter_code` (MODRES `std_res` as parent map), observed residues placed by the residue's `label_seq_id`, `expression_tag` set where a SEQADV with conflict `EXPRESSION TAG` names the chain and author residue number of an observed position, or (for unobserved positions) where the SEQADV names a residue whose author number lies between the flanking observed residues' numbers. Otherwise the chain's observed amino-acid residues in residue order (first atom index), all observed. Throws `std::invalid_argument("chain '<chain>' has no protein residues")` when the result is empty.
- Produces: `struct AlignmentOptions { double min_identity = 0.9; double min_coverage = 0.5; int gap_open = 10; int gap_extend = 1; }`; `SequenceMap align_to_reference(AnnotationSet& set, const std::string& reference_id, const OEChem::OEMolBase& mol, const std::string& chain, const AlignmentOptions& options = {})` and `SequenceMap align_to_reference(AnnotationSet& set, const std::string& reference_id, const OEBio::OEDesignUnit& du, const std::string& component, const std::string& chain, const AlignmentOptions& options = {})` (iterates `du.GetTaggedComponents(OEBio::OEDesignUnitComponents::All)` and uses the molecule whose tag equals `component`; an absent tag throws `std::invalid_argument("design unit has no component '<component>'")`). Unknown reference throws `std::invalid_argument`; below either threshold throws `std::invalid_argument("alignment of chain <chain> to <reference> reached identity <i> and coverage <c>, below <min_identity> / <min_coverage>")` with values printed to 3 decimals; on success the map is added to the set and returned.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(Construct, EntitySequenceGivesUnobservedPositions) {
    // 2rh1.cif.gz chain A (fixture downloaded in this task)
    Construct c = build_construct(mol, "A");
    EXPECT_TRUE(c.from_entity);
    EXPECT_GT(c.residues.size(), count_observed(c));         // missing residues exist in 2RH1
    EXPECT_TRUE(any_expression_tag(c));                      // 2RH1 SEQADV has EXPRESSION TAG rows
}
TEST(Construct, WithoutHeaderUsesObservedResidues) { /* 1crn.pdb with header stripped (OEClearPDBData and MMCIF block removed): 46 residues, all observed */ }
TEST(Construct, LigandOnlyMoleculeThrows) { /* STI_ideal.sdf chain "" -> invalid_argument containing "has no protein residues" */ }
TEST(AlignToReference, MproChainMapsInsideThePolyprotein) {
    // reference UniProtKB:P0DTD1 from tests/data/sequences/P0DTD1.fasta; 6LU7.pdb chain A
    SequenceMap m = align_to_reference(set, "UniProtKB:P0DTD1", mol, "A");
    EXPECT_EQ(m.ConstructToReference(1), 3264); EXPECT_EQ(m.ConstructToReference(306), 3569);
    EXPECT_DOUBLE_EQ(m.GetIdentity(), 1.0);
    EXPECT_TRUE(set.HasSequenceMap("UniProtKB:P0DTD1", "A"));
}
TEST(AlignToReference, ShortHighIdentityFragmentFailsOnCoverage) {
    // reference = crambin residues 1-20 (20 letters); construct = full crambin chain A (46): coverage 20/46 = 0.435 < 0.5 -> throws with "coverage"
}
TEST(AlignToReference, WrongReferenceFailsOnIdentity) { /* crambin vs P0DTD1 -> throws with "identity" */ }
TEST(AlignToReference, DesignUnitComponentChain) { /* DU from 6LU7 (protein + ligand) component "protein" chain "A" -> map component "protein" */ }
```

Fixtures: download `https://files.rcsb.org/download/2RH1.cif.gz` to `tests/data/mmcif/2rh1.cif.gz` and `https://files.rcsb.org/download/2RH1.pdb.gz` to `tests/data/mmcif/2rh1.pdb.gz` (`curl -sS -o <path> <url>`, sandbox off if refused). Test helper `read_test_molecule` reads gzipped files through `oemolistream` as the MolIO tests do.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Construct|AlignToReference" --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement `build_construct` and both `align_to_reference` overloads**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Construct|AlignToReference" --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation tests/data/mmcif/2rh1.cif.gz tests/data/mmcif/2rh1.pdb.gz
git commit -m "feat: build constructs from headers and align chains to references"
```

### Task 15: Merge

**Risk tier:** standard — collision rules across three record types

**Depends on:** Task 13

**Files:**
- Modify: `annotation_set.h`, `src/MolAnnotation/annotation_set.cpp`
- Test: `tests/cpp/MolAnnotation/test_merge.cpp`, `tests/python/MolAnnotation/test_set.py`

**Interfaces:**
- Produces: `void AnnotationSet::Merge(const AnnotationSet& other)`: references, then maps, then annotations, each in `other`'s order, with `AddReference`/`AddSequenceMap` rules; an incoming id of the reserved `a<N>` form already used here is renumbered to the next free `a<N>`; any other used id throws `std::invalid_argument("id '<id>' is already used")`. Strong guarantee: on any throw the set is unchanged (merge into a copy, then swap).

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(Merge, ReservedIdsAreRenumbered) { /* this {a1,a2}, other {a1} -> merged other's a1 becomes a3 */ }
TEST(Merge, GivenIdClashThrowsAndLeavesTheSetUnchanged) { /* both have "kinase" -> throws; Size and ids unchanged */ }
TEST(Merge, EqualReferencesAndMapsAreKeptOnce) { /* References().size()==1, SequenceMaps().size()==1 */ }
TEST(Merge, ConflictingReferenceThrowsBeforeAnyChange) { /* same id, different sequence -> throws; annotations from other not added */ }
TEST(Merge, IndexesCoverMergedAnnotations) { /* ForResidue finds an annotation that came from other */ }
```

Python: `a.Merge(b)` with a given-id clash raises `ValueError` and `len(a)` is unchanged.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R Merge --output-on-failure`
Expected: FAIL (`Merge` undefined).

- [ ] **Step 3: Implement `Merge`**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Merge|AnnotationSet" --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: merge annotation sets with id and reference collision rules"
```

## Stage 6: Sequence differences, chain breaks and motifs

### Task 16: annotate_sequence_differences

**Risk tier:** standard — turns maps into variant, segment and missing annotations

**Depends on:** Task 14

**Files:**
- Create: `include/vallis/chem/MolAnnotation/differences.h`, `src/MolAnnotation/differences.cpp`
- Modify: `include/vallis/chem/MolAnnotation/MolAnnotation.h`, `swig/MolAnnotation.i`, `CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_differences.cpp`, `tests/python/MolAnnotation/test_sequences.py`

**Interfaces:**
- Consumes: `SequenceMap`, `ConstructResidue` (Task 13), the Task 7 classes.
- Produces: `struct DifferenceOptions { std::string origin = ORIGIN_UNCLASSIFIED; Provenance provenance; }`; `std::vector<std::string> annotate_sequence_differences(AnnotationSet& set, const SequenceMap& map, const DifferenceOptions& options = {})` returning the added ids in order. Rules (exact, from the spec): one `SegmentAnnotation` of type `reference` per maximal run of MATCH columns (subject `RESIDUE_RANGE` from the first to the last observed residue in the run, or `REFERENCE_RANGE` on `entity:<id>` when the run has no observed residue and the map's construct came from an entity; source reference, `source_begin`, `source_end` from the run); a `substitution` `VariantAnnotation` per MATCH column whose letters differ (`REFERENCE_RANGE` subject `[p, p]` with the map's chain and component, `RESIDUE` subject when observed, `reference_residues` the reference letter, `observed_residues` the construct letter); `insertion` per internal `CONSTRUCT_ONLY` run that is not adjacent to a reference-only run (range `[p+1, p]` after the last aligned reference position `p`, observed residues as subjects, anchors the flanking observed residues); `deletion` per internal `REFERENCE_ONLY` run not adjacent to a construct-only run (range of the run, anchors the flanking residues); `delins` where a reference-only run and a construct-only run are adjacent (one annotation, range of the reference-only run); construct-only runs at either end become `SegmentAnnotation` type `expression_tag` when every position is an expression tag, else `insertion` variants; a `MissingAnnotation` of type `residues` per maximal run of unobserved construct positions (length = run length; `segment_position` `n_terminal` if the run starts at construct position 1, `c_terminal` if it ends at the last, else `internal`; anchors the flanking observed residues; `REFERENCE_RANGE` subject when the run's positions are aligned). Every annotation gets `options.provenance`; variants get `options.origin`.

- [ ] **Step 1: Write the failing tests**

```cpp
// Hand-built maps (reference "MKVLATGHEWRS", id "r"; chain A) for each rule:
TEST(SequenceDifferences, SubstitutionCarriesBothLetters) { /* construct MKVLTTGHEWRS -> one substitution at 5, A->T, RESIDUE subject A5 */ }
TEST(SequenceDifferences, DeletionInsideTheSpanHasAnchors) { /* construct MKVLGHEWRS -> deletion 5..6 "AT", anchors C of A4 and N of A5 */ }
TEST(SequenceDifferences, InsertionUsesTheEmptyRange) { /* runs MATCH(1,1,5), CONSTRUCT_ONLY(-1,6,2), MATCH(6,8,7) for construct MKVLAPPTGHEWRS -> one insertion, reference range [6,5], observed_residues "PP", RESIDUE subjects A6 and A7 */ }
TEST(SequenceDifferences, AdjacentGapsBecomeOneDelins) { /* reference-only then construct-only -> one delins */ }
TEST(SequenceDifferences, LeadingReferenceOnlyColumnsAreIgnored) { /* construct VLATGH inside reference -> no deletion */ }
TEST(SequenceDifferences, TerminalTagsBecomeExpressionTagSegments) { /* first 3 construct positions flagged expression_tag -> segment expression_tag, no insertion */ }
TEST(SequenceDifferences, UnobservedRunsBecomeMissingSegments) {
    // positions 5..7 unobserved, internal -> MissingAnnotation length 3, internal, anchors C of A4 and N of A8, reference range [5,7]
    // positions 1..2 unobserved -> n_terminal with one anchor (N of the first observed)
}
TEST(SequenceDifferences, MatchRunsBecomeReferenceSegments) { /* one MATCH run -> one SegmentAnnotation with source range */ }
TEST(SequenceDifferences, OptionsSetOriginAndProvenance) { /* origin "species_difference", provenance source "UniProtKB" on every added annotation */ }
TEST(SequenceDifferences, ResultsValidate) { /* every added annotation passes KindRegistry::Validate (Add would throw otherwise) */ }
```

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R SequenceDifferences --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement `annotate_sequence_differences`**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R SequenceDifferences --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: annotate sequence differences and missing segments from maps"
```

### Task 17: annotate_chain_breaks

**Risk tier:** standard — geometry-free topology check on molecules

**Depends on:** Task 16

**Files:**
- Modify: `include/vallis/chem/MolAnnotation/differences.h`, `swig/MolAnnotation.i`, `CMakeLists.txt`
- Create: `src/MolAnnotation/chain_breaks.cpp`
- Test: `tests/cpp/MolAnnotation/test_chain_breaks.cpp`

**Interfaces:**
- Produces: `std::vector<std::string> annotate_chain_breaks(AnnotationSet& set, const OEChem::OEMolBase& mol, const Provenance& provenance = {})`. Residues grouped by `OEAtomGetResidue`/`OESameResidue`, ordered by first atom index, per chain; an amino-acid residue is one with atoms named `N`, `CA` and `C`. Consecutive amino-acid residues of one chain whose `C` and next `N` are not bonded get a `MissingAnnotation` of type `residues`, length unknown (-1), `segment_position` `internal`, anchors `C` and `N`; a pair already covered by a missing-residues annotation in the set whose anchors name exactly those two residues is skipped.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(ChainBreaks, RemovedLoopIsFound) {
    // 1crn.pdb with residues 20-23 deleted (atoms removed) -> one break, anchors C of 19 and N of 24, length -1
}
TEST(ChainBreaks, IntactChainHasNone) { /* 1crn.pdb -> 0 */ }
TEST(ChainBreaks, ExistingMissingAnnotationIsNotDuplicated) { /* pre-add ResiduesBetween(internal, 4, A19, A24) -> 0 added */ }
TEST(ChainBreaks, ChainsAreSeparate) { /* last residue of chain A and first of chain B are never a break */ }
```

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R ChainBreaks --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement `annotate_chain_breaks`**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R ChainBreaks --output-on-failure`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i CMakeLists.txt tests/cpp/MolAnnotation
git commit -m "feat: annotate chain breaks in structures without a header"
```

### Task 18: find_motifs

**Risk tier:** standard — pattern translation and match-to-target mapping

**Depends on:** Task 16

**Files:**
- Create: `include/vallis/chem/MolAnnotation/motifs.h`, `src/MolAnnotation/motifs.cpp`
- Modify: `include/vallis/chem/MolAnnotation/MolAnnotation.h`, `swig/MolAnnotation.i`, `CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_motifs.cpp`, `tests/python/MolAnnotation/test_sequences.py`

**Interfaces:**
- Produces: `enum class MotifSyntax { PROSITE, REGEX };`, `struct MotifOptions { MotifSyntax syntax = MotifSyntax::PROSITE; std::string chain; std::string component; std::string label; Provenance provenance; }`, `std::string prosite_to_regex(const std::string& pattern)` (public, for tests and callers), `std::vector<std::string> find_motifs(AnnotationSet& set, const std::string& pattern, const MotifOptions& options = {})`.
- PROSITE translation (exact): elements separated by `-`; `x` → `.`; `[ABC]` → `[ABC]`; `{ABC}` → `[^ABC]`; `(n)` → `{n}`; `(n,m)` → `{n,m}`; leading `<` → `^`; trailing `>` → `$`; a trailing `.` is dropped; anything else throws `std::invalid_argument("invalid PROSITE pattern: <pattern>")`.
- Matching: ECMAScript `std::regex`; one match per start position (searched with `std::regex_constants::match_continuous` from each position), so matches may overlap. Without `options.chain`: search every reference sequence in the set; each match adds a `RegionAnnotation` type `motif`, `pattern` property set to the original pattern, `REFERENCE_RANGE` subject. With `options.chain`: use the construct of the first map for `(chain, component)`; throws `std::invalid_argument("no sequence map for chain <chain>")` when none; each match adds a `FRAGMENT` subject of the observed residues it covers, plus a `REFERENCE_RANGE` on the map's reference when that reference id starts with `entity:`, plus `partially_observed = true` when some covered positions are unobserved; a match with no observed residue and no entity reference is not added.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(Prosite, TranslatesEveryElement) {
    EXPECT_EQ(prosite_to_regex("C-x(2,4)-C-x(3)-[LIVMFYWC]"), "C.{2,4}C.{3}[LIVMFYWC]");
    EXPECT_EQ(prosite_to_regex("<M-{P}-x."), "^M[^P].");
    EXPECT_THROW(prosite_to_regex("C-?"), std::invalid_argument);
}
TEST(Motifs, OverlappingMatchesInAReference) { /* reference "NGTNGT" pattern "N-{P}-[ST]" -> 2 regions at 1..3 and 4..6; "NNTT" with "N-x-T" ... */ }
TEST(Motifs, ChainSearchUsesObservedResiduesAndEntityRange) { /* map from entity:1 with an unobserved position inside the match -> FRAGMENT of observed, REFERENCE_RANGE on entity:1, partially_observed true */ }
TEST(Motifs, ChainWithoutMapThrows) { /* invalid_argument */ }
TEST(Motifs, RegexSyntax) { /* MotifSyntax::REGEX "C..C" finds the same as PROSITE "C-x(2)-C" */ }
```

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Prosite|Motifs" --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement `prosite_to_regex` and `find_motifs`**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Prosite|Motifs" --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: find PROSITE and regex motifs in references and chains"
```

## Stage 7: Attaching, resolution and interactions

### Task 19: Resolution

**Risk tier:** standard — maps every target form onto atoms

**Depends on:** Task 13

**Files:**
- Create: `include/vallis/chem/MolAnnotation/resolve.h`, `src/MolAnnotation/resolve.cpp`
- Modify: `include/vallis/chem/MolAnnotation/MolAnnotation.h`, `swig/MolAnnotation.i`, `CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_resolve.cpp`, `tests/python/MolAnnotation/test_attach_resolve.py`

**Interfaces:**
- Produces: `struct AtomPosition { std::string component; unsigned index = 0; int conformer = -1; }` with `operator==`, `operator<` and a hash; `struct UnresolvedTarget { std::string annotation_id; std::size_t target_index = 0; std::string reason; }`; `struct ResolveOptions { bool strict = false; }`; `class Resolution` with `std::vector<AtomPosition> AtomsFor(const std::string& id) const`, `AtomsFor(const std::string& id, const std::string& role) const`, `std::vector<std::string> AnnotationsOn(const AtomPosition&) const` (ignores the position's conformer when looking up), `AnnotationsOn(unsigned atom_index) const`, `const std::vector<UnresolvedTarget>& Unresolved() const` (positions sorted; ids sorted).
- Produces: `Resolution resolve(const AnnotationSet&, const OEChem::OEMolBase&, const ResolveOptions& = {})` and `Resolution resolve(const AnnotationSet&, const OEBio::OEDesignUnit&, const ResolveOptions& = {})`.
- Rules (exact): one pass over atoms builds `AtomKey -> positions` and `ResidueKey -> positions` (`ResidueKey` without name) plus residue names; `ATOM` matches chain, number, insertion code, component, atom name and alternate location, and the residue name when given; `RESIDUE` covers every atom of the residue (every alternate location); `RESIDUE_RANGE` covers residues of that chain and component whose `residue_order` lies in range; `REFERENCE_RANGE` covers residues found through `ReferenceToResidue` in every map for the reference (restricted to the target's chain and component when set), with `atom_name` selecting one atom per residue; `FRAGMENT` covers its atoms or residues; `INTERACTION` covers both sides' atoms; `COMPONENT` covers every atom of the component (design units only); `POINT`, and `COMPONENT` on a molecule, resolve to nothing without being unresolved. A target is unresolved when it names something absent (`reason` `"no atom <path>"`, `"no residue <path>"`, `"residue name <name> does not match <actual>"`, `"no sequence map for <reference>"`, `"conformer <n> out of range"`). Conformer count is `NumConfs()` for an `OEMCMolBase`, else 1. Each position carries the target's conformer. With `strict`, the first unresolved target throws `std::invalid_argument("annotation <id> target <i>: <reason>")`. For design units the component tag of each atom is the tag paired with its molecule by `du.GetTaggedComponents(OEBio::OEDesignUnitComponents::All)` and `index` the atom index within that component molecule; a target with a component resolves only within it, without one in every component.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(Resolve, ResidueTargetCoversAllAlternateLocations) {   // 1A6M, a residue with A and B atoms (pick one in the test)
    // RESIDUE target -> positions include both A and B atoms; ATOM target with alt_loc 'B' -> only the B atom
    // ForAtom(B atom) on the set finds the atom-level annotation
}
TEST(Resolve, MultiCharacterChainsResolveSeparately) { /* molecule with chains AA and AB sharing residue numbers -> each target resolves only in its chain */ }
TEST(Resolve, ResidueRangeHonoursInsertionCodes) { /* residues 52, 52A, 53 built in a test molecule */ }
TEST(Resolve, ReferenceRangeResolvesThroughMaps) { /* 6LU7 chain A mapped to P0DTD1: REFERENCE_RANGE 3408..3408 with atom_name SG -> SG of CYS 145 */ }
TEST(Resolve, NameMismatchIsUnresolved) { /* RESIDUE key name "GLY" on an ALA -> Unresolved reason contains "does not match" */ }
TEST(Resolve, StrictModeThrows) { /* invalid_argument "annotation a1 target 0: no residue" */ }
TEST(Resolve, ConformerOutOfRangeIsUnresolved) { /* 2-conformer OEMol, POINT? use ATOM with conformer 5 -> "conformer 5 out of range"; conformer 1 resolves with position.conformer == 1 */ }
TEST(Resolve, DesignUnitComponentsShareChainIds) {
    // DU from 6LU7: protein chain A and ligand chain C; plus a target with component "ligand" -> only ligand atoms
    // COMPONENT "ligand" covers every ligand atom
}
TEST(Resolve, AnnotationsOnIsALookup) { /* AnnotationsOn(index of SG) == {"a1"} */ }
```

Python: a `Resolution` returned by `resolve(s, mol)` stays valid after `del mol, s` and `gc.collect()`; `AtomsFor` returns positions with `.index`.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R Resolve --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement `resolve` for molecules and design units**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R Resolve --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: resolve annotation targets against molecules and design units"
```

### Task 20: Attaching sets and the atom mirror

**Risk tier:** high — writes generic data that persists in users' molecule and design-unit files

**Depends on:** Task 19

**Files:**
- Create: `include/vallis/chem/MolAnnotation/attach.h`, `src/MolAnnotation/attach.cpp`
- Modify: `include/vallis/chem/MolAnnotation/MolAnnotation.h`, `swig/MolAnnotation.i`, `CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_attach.cpp`, `tests/python/MolAnnotation/test_attach_resolve.py`

**Interfaces:**
- Consumes: `to_json`/`from_json` (Tasks 11, 13), `resolve` (Task 19).
- Produces: `constexpr const char* ANNOTATIONS_TAG = "vallis.annotations"`, `constexpr const char* ANNOTATION_IDS_TAG = "vallis.annotation_ids"`; `void set_annotations(OEChem::OEMolBase&, const AnnotationSet&)`, `AnnotationSet get_annotations(const OEChem::OEMolBase&)`, `void clear_annotations(OEChem::OEMolBase&)`, and the same three for `OEBio::OEDesignUnit`. Storage: `SetData(OESystem::OEGetTag(ANNOTATIONS_TAG), to_json(set))` with default options; `get_annotations` returns an empty set without the tag and throws `std::invalid_argument("generic data 'vallis.annotations' is not a string")` when the tag holds another type.
- Produces: `struct MirrorOptions { std::vector<std::string> kinds; }` (entries `"<kind>"` or `"<kind>.<type>"`); `void mirror_to_atoms(OEChem::OEMolBase& mol, const AnnotationSet& set, const MirrorOptions& options = {})` (calls `clear_atom_mirror` first, then `resolve`; writes on each resolved atom the string `vallis.annotation_ids` (space-separated ids, sorted) and `true` under `vallis.<kind>` or `vallis.<kind>.<type>` for each listed entry the atom's annotations match); `void clear_atom_mirror(OEChem::OEMolBase& mol)`. `mirror_to_atoms` records the atom tag names it wrote in the molecule-level string `vallis.annotation_mirror_tags` (space-separated, sorted); `clear_atom_mirror` removes `vallis.annotation_ids` and exactly those tags from every atom, then removes the record, and touches no other tag.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(Attach, MoleculeRoundTripThroughOeb) {
    // rich set (Task 11 helper) attached to 1crn, written to a temp .oeb, read back -> get_annotations equals the set
}
TEST(Attach, MultiConformerMoleculeRoundTripThroughOeb) { /* OEMol with 2 conformers */ }
TEST(Attach, DesignUnitRoundTripThroughOedu) {
    // DU built from 6LU7 (protein, ligand = HETATM residues other than HOH) as in the planning probe
    // OEWriteDesignUnit/OEReadDesignUnit -> equal set
}
TEST(Attach, LargeUtf8SetSurvives) { /* 200000-character property and "β-strand ✓" label via .oedu */ }
TEST(Attach, MissingTagGivesAnEmptySetAndClearRemovesIt) { /* get on a fresh mol -> Size()==0; set then clear -> HasData false */ }
TEST(Attach, NonStringTagThrows) { /* SetData(tag, 3) -> invalid_argument */ }
TEST(AtomMirror, WritesIdsAndKindTags) {
    // catalytic site on crambin CYS 3 with SG reactive atom; mirror kinds {"site.catalytic"}
    // every atom of CYS 3 has vallis.annotation_ids == "a1" and vallis.site.catalytic == true; other atoms have neither
}
TEST(AtomMirror, ClearRemovesOnlyMirrorTags) { /* atoms also carrying "vallis.health.flag" and "other" keep both after clear_atom_mirror; vallis.site.catalytic and vallis.annotation_ids are gone; the molecule has no vallis.annotation_mirror_tags */ }
TEST(AtomMirror, RemirrorReplacesThePreviousMirror) { /* mirror kinds {"site"} then {"region"}: no atom keeps vallis.site */ }
```

Python: `set_annotations(mol, s)` then `get_annotations(mol)` equals by `to_json`; works for `oechem.OEDesignUnit`.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Attach|AtomMirror" --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement attaching and the mirror**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Attach|AtomMirror" --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: attach annotation sets to molecules and design units"
```

### Task 21: Interaction matching

**Risk tier:** standard — keys perceived OpenEye hints

**Depends on:** Task 19

**Files:**
- Create: `include/vallis/chem/MolAnnotation/interactions.h`, `src/MolAnnotation/interactions.cpp`
- Modify: `include/vallis/chem/MolAnnotation/MolAnnotation.h`, `swig/MolAnnotation.i`, `annotation_set.h`, `src/MolAnnotation/annotation_set.cpp`, `python/vallis/chem/MolAnnotation/__init__.py`, `CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_interactions.cpp`, `tests/python/MolAnnotation/test_attach_resolve.py`

**Interfaces:**
- Consumes: `SetIndex::InteractionKey` (Task 9), `atom_key_of` (Task 3).
- Produces: `Target interaction_target(const OEBio::OEInteractionHint& hint, const std::string& role = ROLE_SUBJECT)` (type from `hint.GetInteractionType().GetName()`, begin and end atoms from `GetBgnFragment()->GetAtoms()` and `GetEndFragment()->GetAtoms()` through `atom_key_of`); `std::vector<Annotation> annotations_for_hint(const AnnotationSet&, const OEBio::OEInteractionHint&)`; `AnnotationSet::ForInteraction(const OEBio::OEInteractionHint&) const` (same result); `const OEBio::OEInteractionHint* find_hint(const OEBio::OEInteractionHintContainer&, const Annotation&)` (C++ only, `%ignore`d in SWIG); `int find_hint_index(const OEBio::OEInteractionHintContainer&, const Annotation&)` (0-based position in `GetInteractions()` order, `-1` when none). Python: `find_hint(container, annotation)` returns the hint at that index from `list(container.GetInteractions())`, or `None`. All take `const` hints and containers.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(Interactions, HintsPerceivedOn6LU7AreMatchedByKey) {
    // protein = 6LU7 without HETATM ligand residues; ligand = HETATM residues other than HOH
    // OEInteractionHintContainer c(protein, ligand); OEPerceiveInteractionHints(c);
    // take the first hint h; set.Add(InteractionAnnotation::For(interaction_target(h)))
    EXPECT_EQ(annotations_for_hint(set, h).size(), 1u);
    EXPECT_EQ(find_hint_index(c, set.Get("a1")), 0);
}
TEST(Interactions, OtherHintsDoNotMatch) { /* second hint -> 0 annotations */ }
TEST(Interactions, KeyIgnoresAtomOrderWithinASide) { /* reversed begin atom list still matches */ }
```

Python: `find_hint(container, ann)` returns a hint whose `GetInteractionType().GetName()` equals the annotation's type; returns `None` for an unrelated annotation.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R Interactions --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement the four functions and `ForInteraction`**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R Interactions --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i python/vallis/chem/MolAnnotation CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: match interaction annotations to perceived hints"
```

## Stage 8: Annotations from headers

### Task 22: Header recovery check and fixtures

**Risk tier:** low — test-only: pins what `from_oemol` already returns

**Depends on:** Task 14

**Files:**
- Create: `tests/data/mmcif/1l63.cif.gz`, `tests/cpp/MolAnnotation/test_header_recovery.cpp`
- Modify: `tests/cpp/MolAnnotation/CMakeLists.txt`

**Interfaces:**
- Consumes: `from_oemol` only.

Assumption: `from_oemol` recovers DBREF, SEQADV (with conflict text), missing residues, missing atoms, connections, MODRES, SITE, helices, sheets, cis peptides and entity `ORGANISM_TAXID` source tokens from molecules read by OEChem's mmCIF and PDB readers; validate via this task's tests, before Task 23.

Assumption: `1L63` carries SEQADV `ENGINEERED MUTATION` rows against UniProtKB P00720 (T4 lysozyme C54T and C97A), and 2RH1 entity 1's first source row carries `ORGANISM_TAXID` 9606; validate via this task's tests, before Task 28.

- [ ] **Step 1: Download the fixture**

`curl -sS -o tests/data/mmcif/1l63.cif.gz https://files.rcsb.org/download/1L63.cif.gz` (sandbox off if refused).

- [ ] **Step 2: Write the tests**

```cpp
TEST(HeaderRecovery, SixLU7HasDbrefAndCovalentLink) {
    auto s = from_oemol(read("6LU7.pdb"));
    // dbref chain A db_accession "P0DTD1", db_seq_begin 3264, db_seq_end 3569
    // a connection type "covale" between CYS A 145 SG and PJE C 5 C20
}
TEST(HeaderRecovery, TwoRH1HasFusionTagsMissingResiduesAndTaxid) {
    for (path : {"mmcif/2rh1.cif.gz", "mmcif/2rh1.pdb.gz"}) {
        // dbrefs on chain A name at least two distinct accessions (P07550 and P00720)
        // at least one seqadv conflict "EXPRESSION TAG"; missing_residues non-empty; helices non-empty
        // entity of chain A: source token ORGANISM_TAXID == "9606" (mmCIF path)
    }
}
TEST(HeaderRecovery, OneL63HasEngineeredMutations) { /* seqadvs with conflict "ENGINEERED MUTATION" at db_seq 54 and 97 against P00720 */ }
TEST(HeaderRecovery, OtherRecordFamiliesUsedByTask23) {
    // mmcif/1aho.pdb.gz: missing_atoms non-empty; mmcif/1a14.pdb.gz: 3 modres and 3 cis peptides;
    // mmcif/3htb.pdb.gz: sites non-empty; 1crn.pdb: helices, sheet strands and 3 disulf connections
}
TEST(HeaderRecovery, CrambinMmcifHasEntitySequence) { /* mmcif/1crn.cif.gz entity 1 sequence size 46; strand_ids contains "A" */ }
```

If a fact is not recovered, the test documents what is returned instead; stop and report to the controller before Task 23 (the spec's header table then needs a correction).

- [ ] **Step 3: Run the tests**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R HeaderRecovery --output-on-failure`
Expected: PASS (these tests pin existing behaviour; there is no failing phase).

- [ ] **Step 4: Commit**

```bash
git add tests/data/mmcif/1l63.cif.gz tests/cpp/MolAnnotation
git commit -m "test: pin the header data from_oemol recovers for annotation fixtures"
```

### Task 23: annotate_from_header

**Risk tier:** standard — converts every header record family into annotations

**Depends on:** Task 22, Task 16

**Files:**
- Create: `include/vallis/chem/MolAnnotation/header.h`, `src/MolAnnotation/header.cpp`
- Modify: `include/vallis/chem/MolAnnotation/MolAnnotation.h`, `swig/MolAnnotation.i`, `CMakeLists.txt`
- Test: `tests/cpp/MolAnnotation/test_header.cpp`, `tests/python/MolAnnotation/test_header.py`

**Interfaces:**
- Consumes: `from_oemol`, `build_construct` (Task 14), `SequenceMap`, the classes.
- Produces: `std::vector<std::string> annotate_from_header(const OEChem::OEMolBase& mol, AnnotationSet& set)` returning added ids. Provenance: `source` `mmCIF` when `OEChem::OEHasMMCIFData(mol)` is true (the check `src/MolIO/structure/oemol_from.cpp:1232` uses), else `PDB`; `record_id` = `meta.id_code` or `meta.entry_id`. Conversions exactly as the spec's table: entity references `entity:<id>` (one-letter sequence through `one_letter_code` with MODRES parents) and per-strand maps built directly (MATCH run over the whole construct; residues from `build_construct`); DBREF segments (subject `RESIDUE_RANGE` author begin/end with insertion codes; `reference_id` `<db_name>:<db_accession>` with `UNP` written as `UniProtKB`; type `fusion_partner` plus tag `fusion` when the chain's DBREFs name two or more distinct accessions, else `reference`); SEQADV variants (origin mapping `ENGINEERED MUTATION`/`ENGINEERED` → engineered, `CONFLICT` → conflict, `VARIANT` → natural, `DELETION` → deletion variant, `INSERTION` → insertion variant, `EXPRESSION TAG` → expression-tag segment, `LINKER` → linker segment, other text → unclassified with property `conflict`; reference range from `db_seq` when present, `RESIDUE` subject from `res` when its name is non-empty); missing residues (contiguous runs per chain and model, anchors from neighbouring observed residues, reference range on `entity:<id>` when the chain has a map); missing atoms; helices and sheet strands (`RESIDUE_RANGE`); connections (`disulf` → disulfide, `covale` → covalent, `metalc` → metal_coordination, `ATOM` targets from partner atoms with alt locs, distance when set); MODRES sites with property `standard_residue`; SITE records (type `binding` when the description contains `BINDING SITE FOR`, else `site`; properties `evidence`, `description`; `RESIDUE` subjects); CISPEP plain annotations kind `cis_peptide` with property `angle` and two `RESIDUE` subjects. A headerless molecule (`meta.headerless`) adds nothing.

Correction (2026-12-18), from Task 22's header recovery tests: mmCIF input gives SEQADV conflict text in lower case (`expression tag`, `engineered mutation`) and PDB input in upper case, so the origin mapping compares the conflict text case-insensitively (as `build_construct` already does for `EXPRESSION TAG`), and the `conflict` property of an unclassified variant keeps the text as read. 1L63's two SEQADV rows say `conflict`, not `ENGINEERED MUTATION`, so 1L63 yields origin `conflict`; the engineered-mutation example is 2RH1, whose SEQADV rows put T4 lysozyme C54T and C97A at fusion residues A 1054 and A 1097 with `db_seq` 54 and 97 against P00720. `OneL63EngineeredMutationsCarryReferenceRanges` becomes `TwoRH1EngineeredMutationsCarryReferenceRanges` (for both `2rh1.cif.gz` and `2rh1.pdb.gz`: two variants origin `engineered` with reference ranges [54,54] and [97,97] on `UniProtKB:P00720` and `RESIDUE` subjects A 1054 and A 1097; Find by reference (`UniProtKB:P00720`, 54, 54) returns one), plus `OneL63ConflictRowsGetOriginConflict` (`1l63.cif.gz`: two variants origin `conflict` with reference ranges [54,54] and [97,97] on `UniProtKB:P00720`).

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(Header, SixLU7GivesReferenceSegmentAndCovalentConnection) {
    // segment type "reference", reference_id "UniProtKB:P0DTD1", source 3264..3569, subject A 1..306
    // connection type "covalent" between A145 SG and C5 C20; provenance source "PDB", record_id "6LU7"
}
TEST(Header, TwoRH1FusionSegmentsAreTaggedForBothFormats) {
    // chain A segments: types all "fusion_partner", tag "fusion", accessions include UniProtKB:P07550 and UniProtKB:P00720
    // expression-tag segments present; missing-residue annotations with reference ranges on entity:1
    // provenance source "mmCIF" for the .cif.gz, "PDB" for the .pdb.gz
}
TEST(Header, OneL63EngineeredMutationsCarryReferenceRanges) {
    // two variants origin "engineered" with reference ranges [54,54] and [97,97] on "UniProtKB:P00720"
    // and RESIDUE subjects; Find by reference ("UniProtKB:P00720", 54, 54) returns one
}
TEST(Header, EntityMapsResolveMissingLoopsToReferenceRanges) { /* 2RH1 missing run -> REFERENCE_RANGE on entity:1 with ANCHOR C and N atoms */ }
TEST(Header, MissingAtomsBecomeAtomsAnnotations) { /* mmcif/1aho.pdb.gz: MissingAnnotation type atoms per REMARK 470 residue, atom_names equal the record's names */ }
TEST(Header, HelicesAndSheetStrandsBecomeRegions) { /* 1crn.pdb: regions of type helix and strand with RESIDUE_RANGE subjects equal to the HELIX and SHEET records' ranges */ }
TEST(Header, ModresBecomesModifiedResidueSites) { /* mmcif/1a14.pdb.gz: 3 sites type modified_residue, property standard_residue equal to each MODRES std_res */ }
TEST(Header, SiteRecordsBecomeSites) { /* mmcif/3htb.pdb.gz: one site per SITE record; type binding when the description contains "BINDING SITE FOR"; RESIDUE subjects equal the record's residues */ }
TEST(Header, CispepBecomesCisPeptide) { /* mmcif/1a14.pdb.gz: 3 annotations kind cis_peptide, each with two RESIDUE subjects and property angle */ }
TEST(Header, DisulfidesBecomeConnections) { /* 1crn.pdb: 3 connections type disulfide between SG atoms */ }
TEST(Header, HeaderlessMoleculeAddsNothing) { /* STI_ideal.sdf -> 0 ids */ }
TEST(Header, EveryAddedAnnotationValidatesAndRoundTripsJson) { /* for 2rh1.cif.gz: from_json(to_json(set)) equal */ }
```

Python (`test_header.py`): `annotate_from_header(mol, s)` on 6LU7 returns ids; `s.find(kind="connection", type="covalent")` has one entry.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "^Header\." --output-on-failure`
Expected: compile failure.

- [ ] **Step 3: Implement `annotate_from_header`**

- [ ] **Step 4: Run the tests to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R Header --output-on-failure && .venv/bin/python -m pytest tests/python/MolAnnotation -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/vallis/chem/MolAnnotation src/MolAnnotation swig/MolAnnotation.i CMakeLists.txt tests/cpp/MolAnnotation tests/python/MolAnnotation
git commit -m "feat: annotate structures from their mmCIF and PDB headers"
```

## Stage 9: vallis-chem release preparation

### Task 24: vallis-chem documentation, version and full verification

**Risk tier:** low — documentation, version bump and verification only

**Depends on:** Task 15, Task 17, Task 18, Task 20, Task 21, Task 23

**Files:**
- Modify: `README.md` (module list at 8-18 gains **MolAnnotation**; a new `## MolAnnotation` section after `## MolHealth` with C++ and Python examples: build a catalytic site, align a chain, annotate from the header, query, resolve, attach, JSON with options), `CHANGELOG.md` (`## Unreleased` bullets for MolAnnotation), version files via vrzn
- Test: whole suites

**Interfaces:**
- Consumes: every public MolAnnotation function.

Correction (2026-12-18): this task first merges `main` into the branch (resolving its conflicts so both sides' content survives, with `MolAnnotation` registered next to main's `select` in `VALLIS_CHEM_MODULES`), then renames the module to `annotation` as the Global Constraints correction describes (directories, namespace, umbrella header, SWIG module and extension name, CMake, Python package and re-exports, tests, docs and comments; `git mv` so history follows), then writes the README and CHANGELOG with the new names, bumps 0.2.0 to 0.3.0 (the last line of Step 3 prints `0.3.0`) and runs every check. Risk tier: standard (merge and rename).

- [ ] **Step 1: Write the README section and CHANGELOG entries**

Every example in the README section is copied from a passing test (C++ from `tests/cpp/MolAnnotation`, Python from `tests/python/MolAnnotation`).

- [ ] **Step 2: Bump the version**

Run: `vrzn bump minor -y` (or `/Users/johnss51/Applications/micromamba/envs/main/bin/vrzn bump minor -y` when `vrzn` is not on `PATH`)
Expected: `0.1.0 -> 0.2.0` in every file `vrzn.toml` lists; then `cmake --preset local && cmake --build --preset local` and `uv pip install --config-settings editable_mode=compat -e python/` so the package reports 0.2.0.

- [ ] **Step 3: Run every check**

```bash
ctest --test-dir build/debug --output-on-failure
.venv/bin/python -m pytest tests/python -q
bash scripts/lint_cpp.sh
ruff check python tests scripts
mypy
.venv/bin/python -c "import vallis.chem.MolAnnotation as m, vallis.chem as c; print(c.__version__, len(m.__all__))"
```

Expected: all tests pass; lint, ruff and mypy report no findings; the last line prints `0.2.0` and a non-zero count.

- [ ] **Step 4: Commit**

```bash
git add README.md CHANGELOG.md $(git diff --name-only)
git commit -m "docs: document MolAnnotation and bump vallis-chem to 0.2.0"
```

## Stage 10: vallis-bio scaffold and UniProtKB entries

### Task 25: vallis-bio worktree, environment and StructureAnnotation scaffold

**Risk tier:** standard — second-repository build integration against the new SDK

**Depends on:** Task 24

**Files (in `/Users/johnss51/Development/cpp/vallis-bio/.worktrees/structure-annotations`):**
- Create: `CMakeUserPresets.json` (copy of `/Users/johnss51/Development/cpp/vallis-bio/CMakeUserPresets.json`), `.venv/`
- Create: `include/vallis/bio/StructureAnnotation/StructureAnnotation.h`, `swig/StructureAnnotation.i`, `python/vallis/bio/StructureAnnotation/__init__.py`, `tests/cpp/StructureAnnotation/CMakeLists.txt`, `tests/cpp/StructureAnnotation/test_scaffold.cpp`, `tests/python/StructureAnnotation/test_scaffold.py`
- Modify: `CMakeLists.txt` (nlohmann FetchContent v3.11.3 declared before `add_subdirectory(tests)`, linked `PRIVATE` with `$<BUILD_INTERFACE:...>`; StructureAnnotation sources in `VALLIS_BIO_SOURCES`; private include `src/StructureAnnotation`; proxy exclusion), `swig/CMakeLists.txt`, `python/vallis/bio/__init__.py` (`_prepare` list gains `_StructureAnnotation_ext`), `python/pyproject.toml`, `pyproject.toml` (build targets, ruff, mypy; `vallis-chem==0.2.0` at lines 2 and 27), `.github/workflows/build-wheels.yml` (`VALLIS_CHEM_VERSION: "0.2.0"`, smoke import), `.gitignore`, `tests/cpp/CMakeLists.txt`, `.clang-tidy`, `scripts/lint_cpp.sh`, `scripts/check_wheel.py`, and its test's manifest list

**Interfaces:**
- Consumes: the vallis-chem 0.2.0 SDK (`MolAnnotation.i`, headers, `VallisChem::vallis_chem`).
- Produces: `Vallis::StructureAnnotation` namespace; version macros stay in `include/vallis/bio/StructureHealth/StructureHealth.h`; `swig/StructureAnnotation.i` declaring `%module(package="vallis.bio") _StructureAnnotation`, including `openeye_typemaps.i` and the std library interfaces before `%import "MolAnnotation.i"`, with the `%exception` block of `bio:swig/StructureHealth.i:45-55` plus `std::out_of_range` → `IndexError`; test executable `vallis_bio_annotation_tests` with define `VALLIS_STRUCTUREANNOTATION_TEST_DATA_DIR`.

Correction (2026-12-18): use the names and versions from the Global Constraints corrections: vallis-bio module `annotation` (`vallis::bio::annotation`, `vallis.bio.annotation`, `include/vallis/bio/annotation/`, `src/annotation/`, `swig/annotation.i`, `tests/cpp/annotation/`, `tests/python/annotation/`), vallis-chem's module `vallis::chem::annotation` (`vallis/chem/annotation/`, `annotation.i`), and vallis-chem 0.3.0 for every pin and SDK reference.

- [ ] **Step 1: Create the worktree and environment**

```bash
git -C /Users/johnss51/Development/cpp/vallis-bio worktree add -b structure-annotations .worktrees/structure-annotations main
```

(sandbox off). In the new worktree: copy `CMakeUserPresets.json`; `uv venv --python 3.12`; install `openeye-toolkits>=2026.1` from OpenEye's index as in Task 1; `uv pip install pytest click rich rich-click`; build the vallis-chem worktree's Python package into this venv with `uv pip install --config-settings editable_mode=compat -e /Users/johnss51/Development/cpp/vallis-chem/.worktrees/structure-annotations/python/`; check `python -c "import vallis.chem as c; print(c.__file__, c.__version__)"` prints the worktree path and `0.2.0`. Then `cmake --preset local && cmake --build --preset local`, editable-install this worktree's `python/`, and run the existing vallis-bio suites: all pass.

- [ ] **Step 2: Write the failing tests**

```cpp
TEST(StructureAnnotationScaffold, UsesMolAnnotationTypes) {
    Vallis::MolAnnotation::AnnotationSet s; EXPECT_EQ(s.Size(), 0u);
}
```

```python
def test_structure_annotation_imports_and_shares_molannotation_classes():
    from vallis.bio import StructureAnnotation
    from vallis.chem import MolAnnotation
    assert StructureAnnotation.__name__ == "vallis.bio.StructureAnnotation"
    assert MolAnnotation.AnnotationSet is not None
```

- [ ] **Step 3: Run the tests to see them fail, add the module wiring, run them to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R StructureAnnotationScaffold --output-on-failure && .venv/bin/python -m pytest tests/python -q`
Expected: first FAIL (module missing), then PASS after the wiring, with the existing suites still passing.

- [ ] **Step 4: Commit (in the vallis-bio worktree)**

```bash
git add -A ':!CMakeUserPresets.json' && git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add the StructureAnnotation module scaffold on vallis-chem 0.2.0"
```

### Task 26: UniProtEntry parser and fixtures

**Risk tier:** high — parses untrusted downloaded JSON

**Depends on:** Task 25

**Files (vallis-bio worktree):**
- Create: `include/vallis/bio/StructureAnnotation/uniprot_entry.h`, `src/StructureAnnotation/uniprot_entry.cpp`, `tests/data/uniprot/P0DTD1.json.gz`, `P07550.json.gz`, `P18762.json.gz`, `P00720.json.gz`, `P00533.json.gz`, `P00533-2.json.gz`, `tests/data/mmcif/2rh1.cif.gz`, `tests/data/mmcif/1l63.cif.gz`, `tests/data/mmcif/1ivo.cif.gz`
- Modify: `include/vallis/bio/StructureAnnotation/StructureAnnotation.h`, `swig/StructureAnnotation.i`, `CMakeLists.txt`, `tests/cpp/StructureAnnotation/CMakeLists.txt`
- Create: `THIRD_PARTY_NOTICES.txt` (vallis-bio has none; start it with the header format of vallis-chem's `THIRD_PARTY_NOTICES.txt:1-3` and the UniProtKB entry worded as in Task 12; add the file to the wheel's license files where `python/pyproject.toml` lists vallis-bio's `LICENSE`)
- Test: `tests/cpp/StructureAnnotation/test_uniprot_entry.cpp`, `tests/python/StructureAnnotation/test_uniprot_entry.py`

**Interfaces:**
- Produces: `struct UniProtEvidence { std::string code, source, id; }`; `struct UniProtFeature { std::string type; int begin = 0, end = 0; std::string begin_modifier = "EXACT", end_modifier = "EXACT"; std::string description, feature_id; std::vector<UniProtEvidence> evidences; std::string ligand_name, ligand_id; std::string original_sequence; std::vector<std::string> alternative_sequences; }` (`begin`/`end` 0 when the position is unknown); `struct UniProtIsoform { std::string id; std::vector<std::string> names; bool displayed = false; }`; `class UniProtEntry` with `static UniProtEntry FromJson(const std::string& text)`, `static UniProtEntry FromFile(const std::string& path)` (reads plain or gzip-compressed text: a path ending `.gz` is read through `OEPlatform::oeigzstream(new OEPlatform::oeifstream(path), true)` from `oeplatform/oegzstream.h`, anything else through `std::ifstream`; an unreadable file throws `std::runtime_error("cannot read <path>")`), getters `GetAccession`, `GetEntryName`, `GetEntryVersion` (int), `GetSequenceVersion` (int), `GetProteinName`, `GetGeneNames`, `GetOrganism`, `GetTaxonId` (int), `GetSequence`, `GetFeatures`, `GetIsoforms`, `bool ListsIsoform(const std::string& accession) const`, `std::string DisplayedIsoform() const` (empty when none).
- JSON paths read (REST format): `primaryAccession`, `uniProtkbId`, `entryAudit.entryVersion`, `entryAudit.sequenceVersion`, `proteinDescription.recommendedName.fullName.value`, `genes[].geneName.value`, `organism.scientificName`, `organism.taxonId`, `sequence.value`, `features[]` (`type`, `location.start.value`/`.modifier`, `location.end.value`/`.modifier`, `description`, `featureId`, `evidences[]` (`evidenceCode`, `source`, `id`), `ligand.name`, `ligand.id`, `alternativeSequence.originalSequence`, `alternativeSequence.alternativeSequences[]`), `comments[]` with `commentType` `ALTERNATIVE PRODUCTS` → `isoforms[]` (`isoformIds[0]`, `name.value` and `synonyms[].value`, `isoformSequenceStatus == "Displayed"`). Errors: invalid JSON, missing `primaryAccession` or `sequence.value` throw `std::invalid_argument` with the JSON path (`$.primaryAccession: missing`). Unknown fields are ignored.

Correction (2026-12-18): use the names and versions from the Global Constraints corrections: vallis-bio module `annotation` (`vallis::bio::annotation`, `vallis.bio.annotation`, `include/vallis/bio/annotation/`, `src/annotation/`, `swig/annotation.i`, `tests/cpp/annotation/`, `tests/python/annotation/`), vallis-chem's module `vallis::chem::annotation` (`vallis/chem/annotation/`, `annotation.i`), and vallis-chem 0.3.0 for every pin and SDK reference.

- [ ] **Step 1: Download fixtures**

For each accession `A` in `P0DTD1 P07550 P18762 P00720 P00533 P00533-2`: `curl -sS https://rest.uniprot.org/uniprotkb/A.json | gzip -9n > tests/data/uniprot/A.json.gz`. Copy `2rh1.cif.gz` and `1l63.cif.gz` from the vallis-chem worktree's `tests/data/mmcif/`; download `https://files.rcsb.org/download/1IVO.cif.gz` to `tests/data/mmcif/1ivo.cif.gz`. Sandbox off if refused.

- [ ] **Step 2: Write the failing tests**

```cpp
TEST(UniProtEntry, ParsesTheCanonicalEntry) {
    UniProtEntry e = UniProtEntry::FromFile(data_path("uniprot/P00533.json.gz"));
    EXPECT_EQ(e.GetAccession(), "P00533"); EXPECT_EQ(e.GetTaxonId(), 9606);
    EXPECT_EQ(e.GetSequence().size(), 1210u);
    EXPECT_TRUE(e.ListsIsoform("P00533-2")); EXPECT_EQ(e.DisplayedIsoform(), "P00533-1");
    EXPECT_TRUE(has_feature(e, "Domain", "Protein kinase"));
}
TEST(UniProtEntry, IsoformEntryHasItsOwnSequenceAndNoFeatures) {
    UniProtEntry e = UniProtEntry::FromFile(data_path("uniprot/P00533-2.json.gz"));
    EXPECT_EQ(e.GetAccession(), "P00533-2"); EXPECT_EQ(e.GetSequence().size(), 405u); EXPECT_TRUE(e.GetFeatures().empty());
}
TEST(UniProtEntry, ActiveSitesDisulfidesAndBindingSiteLigands) { /* P0DTD1: an "Active site" feature; a "Binding site" with ligand_name non-empty; evidences carry ECO codes */ }
TEST(UniProtEntry, AlternativeSequenceFeature) { /* P00533 "Alternative sequence" features carry original_sequence or empty alternative (deletion) */ }
TEST(UniProtEntry, MalformedInputNamesThePath) {
    expect_error("{}", "$.primaryAccession: missing");
    expect_error(R"({"primaryAccession":"P1"})", "$.sequence.value: missing");
    expect_error("not json", "$: ");
}
TEST(UniProtEntry, UncertainLocationsKeepModifiers) { /* synthetic entry with start modifier "UNKNOWN" and no value -> begin 0, modifier UNKNOWN */ }
```

Python: `UniProtEntry.FromJson(text).GetAccession() == "P00720"`.

Note: the sequence length assertions (1210, 405) are UniProtKB release facts at download time; if the downloaded entries differ, use the downloaded lengths and record the release (`entryAudit`) in the test comment.

- [ ] **Step 3: Run the tests to see them fail, implement, run them to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R UniProtEntry --output-on-failure && .venv/bin/python -m pytest tests/python/StructureAnnotation -q`
Expected: compile failure, then PASS.

- [ ] **Step 4: Commit**

```bash
git add include src swig CMakeLists.txt tests THIRD_PARTY_NOTICES.txt && git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: parse UniProtKB REST entries"
```

## Stage 11: UniProtKB annotator

### Task 27: Feature conversion

**Risk tier:** standard — the feature-type mapping table

**Depends on:** Task 26

**Files (vallis-bio worktree):**
- Create: `src/StructureAnnotation/feature_mapping.h`, `src/StructureAnnotation/feature_mapping.cpp`
- Modify: `CMakeLists.txt`, `tests/cpp/StructureAnnotation/CMakeLists.txt`
- Test: `tests/cpp/StructureAnnotation/test_feature_mapping.cpp`

**Interfaces:**
- Produces (private): `struct FeatureConversion { bool converted = false; std::string reason; Vallis::MolAnnotation::Annotation annotation; }`; `FeatureConversion convert_feature(const UniProtFeature& feature, const std::string& reference_id, int begin, int end, const std::string& reference_sequence, bool infer_reactive_atoms)` where `begin`/`end` are positions already carried to the selected reference and `reference_sequence` is that reference's sequence (for reactive-atom inference). Mapping exactly as the spec's table: Domain → `domain`, Repeat → `repeat`, Zinc finger → `zinc_finger`, Motif → `motif`, Region → `region` (description `Disordered` → `disordered`), Coiled coil → `coiled_coil`, Compositional bias → `compositional_bias`, Transmembrane → `transmembrane`, Intramembrane → `intramembrane`, Topological domain → `topological_domain`, Signal → `signal_peptide`, Transit peptide → `transit_peptide`, Propeptide → `propeptide`, Chain → `chain`, Peptide → `peptide`, Helix → `helix`, Beta strand → `strand`, Turn → `turn` (all `RegionAnnotation` with label the description); Active site → `SiteAnnotation` `catalytic` with `mechanism` `Nucleophile`/`Proton donor`/`Proton acceptor`/`Charge relay system` when the description starts with one, else the description; Binding site → `binding` with `ligand_name`, `ligand_id`; Site → `site`; Modified residue → `modified_residue`, Lipidation → `lipidation`, Glycosylation → `glycosylation`; Disulfide bond → `ConnectionAnnotation::BetweenPositions("disulfide", ref, begin, "SG", end, "SG")`; Cross-link → `BetweenPositions("cross_link", ref, begin, "", end, "")` with label the description; Natural variant → `VariantAnnotation` origin `natural`, Mutagenesis → `mutagenesis`, Sequence conflict → `conflict`, Alternative sequence → `isoform` (variant type from residue counts: one-to-one substitution, empty alternative deletion, else delins; `reference_residues` = `original_sequence` or the reference slice, `observed_residues` = first alternative); any other type → plain `Annotation` kind `uniprot_feature`, type the UniProt type, properties `begin`, `end`, `description`. Location modifier other than `EXACT` → property `location_uncertain = true`; a begin or end of 0 → `converted = false`, reason `unknown position`. Reactive atoms: with `infer_reactive_atoms`, an Active site whose mechanism is `Nucleophile` at a residue `C`, `S`, `T`, `Y` or `K` gets a `REFERENCE_RANGE` `REACTIVE_ATOM` target at that position with atom name `SG`, `OG`, `OG1`, `OH` or `NZ`, and `reactive_atom_inferred = true`. Every converted annotation passes `KindRegistry::Validate`.

Correction (2026-12-18): use the names and versions from the Global Constraints corrections: vallis-bio module `annotation` (`vallis::bio::annotation`, `vallis.bio.annotation`, `include/vallis/bio/annotation/`, `src/annotation/`, `swig/annotation.i`, `tests/cpp/annotation/`, `tests/python/annotation/`), vallis-chem's module `vallis::chem::annotation` (`vallis/chem/annotation/`, `annotation.i`), and vallis-chem 0.3.0 for every pin and SDK reference.

Correction (2026-12-18), from Task 27's Codex gate: UniProtKB uses `Proton donor/acceptor` as an active-site description of its own, and a plain prefix match would record it as `Proton donor`. The mechanism is the first listed name the description starts with (a plain prefix match, no word-boundary rule), the list being `Proton donor/acceptor`, `Nucleophile`, `Proton donor`, `Proton acceptor`, `Charge relay system` in that order, else the description. So `Proton donor/acceptor` gives `Proton donor/acceptor`, `Proton donor; for X` gives `Proton donor`, and `Nucleophile/...` gives `Nucleophile`.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(FeatureMapping, DomainBecomesARegion) { /* type "Domain" desc "Protein kinase" 712..979 -> RegionAnnotation domain, label "Protein kinase", REFERENCE_RANGE 712..979 */ }
TEST(FeatureMapping, DisorderedRegion) { /* Region "Disordered" -> region_type disordered */ }
TEST(FeatureMapping, NucleophileCysteineGetsSG) {
    // Active site at 3 in reference "MKC..." description "Nucleophile" -> catalytic, mechanism Nucleophile,
    // REACTIVE_ATOM REFERENCE_RANGE 3..3 atom_name "SG", reactive_atom_inferred true
}
TEST(FeatureMapping, InferenceCanBeTurnedOff) { /* infer=false -> no REACTIVE_ATOM */ }
TEST(FeatureMapping, ProtonDonorGetsNoReactiveAtom) { /* His proton donor -> no REACTIVE_ATOM */ }
TEST(FeatureMapping, DisulfideNamesBothSulfurs) { /* two REFERENCE_RANGE targets with atom_name SG */ }
TEST(FeatureMapping, AlternativeSequenceDeletion) { /* original "VEAKSR", no alternative -> deletion, origin isoform */ }
TEST(FeatureMapping, UnknownTypeIsKept) { /* "Non-terminal residue" -> kind uniprot_feature, type "Non-terminal residue" */ }
TEST(FeatureMapping, UncertainAndUnknownLocations) { /* modifier OUTSIDE -> location_uncertain; begin 0 -> converted false, reason "unknown position" */ }
TEST(FeatureMapping, BindingSiteLigand) { /* ligand_name "Zn(2+)", ligand_id "ChEBI:CHEBI:29105" kept */ }
```

- [ ] **Step 2: Run the tests to see them fail, implement `convert_feature`, run them to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R FeatureMapping --output-on-failure`
Expected: compile failure, then PASS.

- [ ] **Step 3: Commit**

```bash
git add src CMakeLists.txt tests && git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: convert UniProtKB features to annotations"
```

### Task 28: UniProtAnnotator and its report

**Risk tier:** standard — orchestrates alignment, isoform carry-over and differences

**Depends on:** Task 27

**Files (vallis-bio worktree):**
- Create: `include/vallis/bio/StructureAnnotation/uniprot_annotator.h`, `src/StructureAnnotation/uniprot_annotator.cpp`
- Modify: `include/vallis/bio/StructureAnnotation/StructureAnnotation.h`, `swig/StructureAnnotation.i`, `python/vallis/bio/StructureAnnotation/__init__.py`, `CMakeLists.txt`
- Test: `tests/cpp/StructureAnnotation/test_uniprot_annotator.cpp`, `tests/python/StructureAnnotation/test_uniprot_annotator.py`

**Interfaces:**
- Consumes: `align_to_reference`, `AlignmentOptions`, `annotate_sequence_differences`, `DifferenceOptions`, `AnnotationSet`, `ReferenceSequence`, `from_oemol` (vallis-chem); `convert_feature` (Task 27); `UniProtEntry` (Task 26). The canonical-to-isoform carry-over calls vallis-chem's `align_sequences(isoform_sequence, canonical_sequence, AlignmentMode::GLOBAL)` (Task 12).
- Produces: `struct UniProtAnnotatorOptions { std::vector<std::string> feature_types; std::vector<std::string> chains; double min_identity = 0.9; double min_coverage = 0.5; bool annotate_differences = true; bool infer_reactive_atoms = true; }`; `struct AlignedChain { std::string chain, reference_id; double identity, coverage; }`; `struct SkippedChain { std::string chain, reason; }`; `struct SkippedFeature { std::string feature, reason; }` (`feature` is the feature id, or `<type> <begin>-<end>` when it has none); `struct UniProtAnnotationReport { std::vector<AlignedChain> aligned; std::vector<SkippedChain> skipped_chains; std::vector<SkippedFeature> skipped_features; }`; `struct AnnotationResult { Vallis::MolAnnotation::AnnotationSet set; UniProtAnnotationReport report; }`; `class UniProtAnnotator { explicit UniProtAnnotator(UniProtAnnotatorOptions = {}); AnnotationResult Annotate(const OEChem::OEMolBase& mol, const UniProtEntry& canonical) const; AnnotationResult Annotate(const OEChem::OEMolBase&, const UniProtEntry& canonical, const UniProtEntry& isoform) const; UniProtAnnotationReport AnnotateInto(const OEChem::OEMolBase&, const UniProtEntry& canonical, const UniProtEntry* isoform, AnnotationSet& set) const; AnnotationResult Annotate(const OEBio::OEDesignUnit&, const UniProtEntry& canonical, const UniProtEntry* isoform = nullptr) const; UniProtAnnotationReport AnnotateInto(const OEBio::OEDesignUnit&, const UniProtEntry& canonical, const UniProtEntry* isoform, AnnotationSet& set) const; }`. `Annotate` creates the set and returns it in the result; `AnnotateInto` adds to the caller's `set` in place and returns the report (the spec's "the caller's set when given": a by-value `AnnotationResult` cannot hold the caller's object, so the caller keeps it). Python: `Annotate(mol, canonical, isoform=None)` and `AnnotateInto(mol, canonical, isoform, set)` with `isoform` `None` allowed (SWIG maps `None` to a null pointer). The design-unit overload annotates the component tagged `protein`.
- Behaviour (exact, from the spec): references `UniProtKB:<accession>` and, for a non-displayed isoform, `UniProtKB:<isoform accession>`; an isoform not listed by the canonical entry throws `std::invalid_argument("isoform <acc> is not listed in <canonical>")`; selecting the displayed isoform behaves as no isoform. Chains: `options.chains` or every chain with an amino-acid residue, in order of first atom; `align_to_reference` failures are skipped with the exception text as reason. Features come from the canonical entry only; with an isoform selected, positions go through `align_sequences(isoform_sequence, canonical_sequence, AlignmentMode::GLOBAL)` (canonical as construct); a feature whose begin and end both map keeps both; one that maps only partly is trimmed to its mapped positions and gets `partial = true`; one with no mapped position is skipped (`not present in isoform`). `feature_types` filters by UniProt type. Differences: `annotate_sequence_differences` per aligned map with provenance below and origin `unclassified`; then each substitution whose structure residue matches a header `VariantAnnotation` (from `annotate_from_header` run on a scratch set) takes that variant's origin, and when the structure's entity `ORGANISM_TAXID` token is known and differs from the entry's taxon id, remaining `unclassified` substitutions take `species_difference`. Provenance on every annotation: `source` `UniProtKB`, `source_version` `entry <entryVersion>`, `record_id` the accession (isoform accession for differences against an isoform), evidence codes, `references` PubMed evidences as `Reference{"PubMed", id, ""}`, `created_by` `vallis-bio <major>.<minor>.<patch> UniProtAnnotator` built from the `VALLIS_BIO_VERSION_MAJOR`, `_MINOR` and `_PATCH` macros in `include/vallis/bio/StructureHealth/StructureHealth.h`.

Correction (2026-12-18), from Task 22's header recovery tests: 1L63's SEQADV rows say `conflict`, so `EngineeredOriginComesFromTheHeader` uses `2rh1.cif.gz` chain A with P00720 instead (substitutions at P00720 positions 54 and 97, residues A 1054 and A 1097, have origin `engineered`); if `align_to_reference` rejects the fusion chain against P00720 on its default thresholds, pass the options that accept the T4 lysozyme part and say so in the report. Add `ConflictOriginComesFromTheHeader` (`1l63.cif.gz` with P00720: substitutions at 54 and 97 have origin `conflict`). The entity `ORGANISM_TAXID` token can list several ids (`9606, 10665` for 2RH1 read from PDB, one per fusion partner): split it on commas and whitespace, treat it as known when at least one id parses, and give remaining `unclassified` substitutions `species_difference` only when the entry's taxon id is not among the listed ids. Task 26 still copies `1l63.cif.gz` for these tests.

Correction (2026-12-18): use the names and versions from the Global Constraints corrections: vallis-bio module `annotation` (`vallis::bio::annotation`, `vallis.bio.annotation`, `include/vallis/bio/annotation/`, `src/annotation/`, `swig/annotation.i`, `tests/cpp/annotation/`, `tests/python/annotation/`), vallis-chem's module `vallis::chem::annotation` (`vallis/chem/annotation/`, `annotation.i`), and vallis-chem 0.3.0 for every pin and SDK reference.

Correction (2026-12-18), from Task 28's implementation: the GLOBAL carry-over with the isoform as reference charges the canonical's trailing residues as one gap and pairs P00533-2's last residue (S405) with canonical A1210, so a canonical feature ending at 1210 lands on isoform 405 (Chain 25..1210 becomes 25..405 without `partial`, the cytoplasmic topological domain 669..1210 becomes a one-residue feature at 405). The carry-over instead calls `align_sequences(canonical_sequence, isoform_sequence, AlignmentMode::SEMI_GLOBAL)`, canonical as reference and isoform as construct, so canonical residues beyond either end of the isoform cost nothing. `IsoformTrimsAndSkipsFeatures` also asserts that with 1ivo.cif.gz chain A, P00533 and P00533-2, the canonical Chain feature 25..1210 becomes a `partial` feature ending at or before 405, and the cytoplasmic Topological domain beginning at 669 is in `skipped_features` with reason `not present in isoform`.

- [ ] **Step 1: Write the failing tests**

```cpp
TEST(UniProtAnnotator, MproInsideThePolyprotein) {
    AnnotationResult r = UniProtAnnotator().Annotate(read("6LU7.pdb"), entry("P0DTD1"));
    ASSERT_EQ(r.report.aligned.size(), 1u); EXPECT_EQ(r.report.aligned[0].chain, "A");
    // a catalytic site whose REACTIVE_ATOM resolves (vallis-chem resolve) to CYS A 145 SG, reactive_atom_inferred true
    // the chain C peptide inhibitor is reported in skipped_chains
}
TEST(UniProtAnnotator, FeaturesKeepTheirFullExtent) { /* a Domain feature outside residues 3264..3569 is still added as REFERENCE_RANGE */ }
TEST(UniProtAnnotator, IsoformTrimsAndSkipsFeatures) {
    // 1ivo.cif.gz chain A with P00533 + P00533-2: aligned to UniProtKB:P00533-2;
    // a feature beyond position 405 of the canonical is in skipped_features with reason "not present in isoform";
    // a feature crossing the isoform-specific end carries partial true
}
TEST(UniProtAnnotator, UnlistedIsoformThrows) { /* P00720 canonical + P00533-2 -> invalid_argument */ }
TEST(UniProtAnnotator, DisplayedIsoformIsTheCanonical) { /* passing an entry whose accession is P00533-1 adds no second reference (synthetic entry built from P00533's JSON with primaryAccession changed) */ }
TEST(UniProtAnnotator, EngineeredOriginComesFromTheHeader) {
    // 1l63.cif.gz with P00720: substitutions at 54 and 97 have origin "engineered"
}
TEST(UniProtAnnotator, SpeciesDifferenceAgainstAnOrtholog) {
    // 2rh1.cif.gz with P18762 (mouse) and min_identity 0.8: at least one substitution with origin "species_difference"
}
TEST(UniProtAnnotator, FeatureTypeFilter) { /* feature_types {"Active site"} -> no region annotations */ }
TEST(UniProtAnnotator, ProvenanceIsComplete) { /* every annotation: source UniProtKB, record_id P0DTD1, created_by == "vallis-bio " + version_text() + " UniProtAnnotator", where version_text() joins VALLIS_BIO_VERSION_MAJOR, _MINOR and _PATCH with dots */ }
TEST(UniProtAnnotator, AnnotateIntoChangesTheCallersSet) { /* set s with header annotations (n ids); AnnotateInto(mol, P0DTD1, nullptr, s): s.Size() > n, every original id still in s, report.aligned non-empty */ }
TEST(UniProtAnnotator, DesignUnitProteinComponent) { /* DU from 6LU7 -> maps have component "protein" */ }
```

Python: `UniProtAnnotator().Annotate(mol, UniProtEntry.FromJson(text))` returns a result whose `report.aligned[0].chain == "A"` and whose `set` iterates typed annotations.

- [ ] **Step 2: Run the tests to see them fail, implement, run them to see them pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R UniProtAnnotator --output-on-failure && .venv/bin/python -m pytest tests/python/StructureAnnotation -q`
Expected: compile failure, then PASS.

- [ ] **Step 3: Commit**

```bash
git add include src swig python CMakeLists.txt tests && git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: annotate structures from UniProtKB entries"
```

## Stage 12: Fetch helper and vallis-bio release preparation

### Task 29: fetch_uniprot_entry

**Risk tier:** high — network client and on-disk cache writer

**Depends on:** Task 26, Task 28

**Files (vallis-bio worktree):**
- Create: `python/vallis/bio/StructureAnnotation/fetch.py`
- Modify: `python/vallis/bio/StructureAnnotation/__init__.py`
- Test: `tests/python/StructureAnnotation/test_fetch.py`

**Interfaces:**
- Produces: `class UniProtFetchError(RuntimeError)` with attributes `accession: str`, `status: int | None`, `reason: str`; `ACCESSION_PATTERN = re.compile(r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-[0-9]+)?$")`; `fetch_uniprot_entry(accession: str, cache_dir: str | os.PathLike[str] | None = None, refresh: bool = False, timeout: float = 30.0) -> str` (raises `ValueError` for an accession not matching the pattern before any request; URL `https://rest.uniprot.org/uniprotkb/{accession}.json`; `urllib.request.urlopen` with a `Request` carrying `Accept: application/json` and a generic `User-Agent` `vallis-bio/<version>`; cache file `<cache_dir>/<accession>.json` written atomically through a temporary file in the same directory and `os.replace`; read from cache unless `refresh`; `HTTPError` → `UniProtFetchError(accession, e.code, e.reason)`; `URLError`, `TimeoutError`, `OSError` → `UniProtFetchError(accession, None, str(reason))`); `load_uniprot_entry(accession: str, **kwargs) -> UniProtEntry`.

Correction (2026-12-18): use the names and versions from the Global Constraints corrections: vallis-bio module `annotation` (`vallis::bio::annotation`, `vallis.bio.annotation`, `include/vallis/bio/annotation/`, `src/annotation/`, `swig/annotation.i`, `tests/cpp/annotation/`, `tests/python/annotation/`), vallis-chem's module `vallis::chem::annotation` (`vallis/chem/annotation/`, `annotation.i`), and vallis-chem 0.3.0 for every pin and SDK reference.

- [ ] **Step 1: Write the failing tests**

```python
def test_invalid_accession_is_rejected_before_any_request(monkeypatch):
    called = []
    monkeypatch.setattr(fetch.urllib.request, "urlopen", lambda *a, **k: called.append(1))
    with pytest.raises(ValueError):
        fetch.fetch_uniprot_entry("not an accession")
    assert called == []

def test_fetch_requests_the_rest_url_and_returns_text(monkeypatch):
    # fake urlopen records the Request; assert request.full_url == "https://rest.uniprot.org/uniprotkb/P00533-2.json",
    # request.get_header("Accept") == "application/json", and the return value equals the fake body text

def test_http_error_carries_status(monkeypatch):
    # fake raises urllib.error.HTTPError(url, 404, "Not Found", hdrs, None)
    # -> pytest.raises(UniProtFetchError); err.status == 404; err.accession == "P00720"

def test_timeout_becomes_fetch_error(monkeypatch):
    # fake raises TimeoutError -> UniProtFetchError with status None

def test_cache_is_written_and_reused(monkeypatch, tmp_path):
    # first call with cache_dir=tmp_path calls urlopen once and writes tmp_path / "P00720.json";
    # second call returns the same text and the fake's call count stays 1

def test_refresh_bypasses_the_cache(monkeypatch, tmp_path):
    # cached file holds "old"; refresh=True returns the fake's "new" text and rewrites the file

def test_load_parses_into_an_entry(monkeypatch):
    # fake returns the decompressed P00720 fixture text -> load_uniprot_entry("P00720").GetAccession() == "P00720"

@pytest.fixture(autouse=True)
def no_sockets(monkeypatch):
    # socket.socket replaced by a function raising AssertionError, so a test that reaches the network fails
```

Each test body uses a fake `urlopen` returning an object with `read()` and context-manager methods; write all bodies in the test file, none left as `...`.

- [ ] **Step 2: Run the tests to see them fail, implement, run them to see them pass**

Run: `.venv/bin/python -m pytest tests/python/StructureAnnotation/test_fetch.py -q && ruff check python tests && mypy`
Expected: import failure, then PASS with no ruff or mypy findings.

- [ ] **Step 3: Confirm the endpoint once by hand**

Run (sandbox off): `.venv/bin/python -c "from vallis.bio.StructureAnnotation import fetch_uniprot_entry as f; import json; print(json.loads(f('P00533-2'))['primaryAccession'])"`
Expected: `P00533-2`. Record the date in the task's completion note.

- [ ] **Step 4: Commit**

```bash
git add python tests && git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add the UniProtKB fetch helper with an on-disk cache"
```

### Task 30: vallis-bio documentation, version and full verification

**Risk tier:** low — documentation, version bump and verification only

**Depends on:** Task 28, Task 29

**Files (vallis-bio worktree):**
- Modify: `README.md` (module list gains **StructureAnnotation**; a `## StructureAnnotation` section with the fetch, parse, annotate, report and JSON example), `CHANGELOG.md`, version files via vrzn

**Interfaces:**
- Consumes: the StructureAnnotation public API.

Correction (2026-12-18): use the names and versions from the Global Constraints corrections: vallis-bio module `annotation` (`vallis::bio::annotation`, `vallis.bio.annotation`, `include/vallis/bio/annotation/`, `src/annotation/`, `swig/annotation.i`, `tests/cpp/annotation/`, `tests/python/annotation/`), vallis-chem's module `vallis::chem::annotation` (`vallis/chem/annotation/`, `annotation.i`), and vallis-chem 0.3.0 for every pin and SDK reference.

- [ ] **Step 1: Write the README section and CHANGELOG entries from passing tests**

- [ ] **Step 2: Bump the version**

Run: `vrzn bump minor -y` (fallback path as in Task 24)
Expected: `0.1.0 -> 0.2.0` in every file `vrzn.toml` lists. The `vallis-chem==0.2.0` pins were set in Task 25; confirm with `grep -n "vallis-chem==" pyproject.toml .github/workflows/build-wheels.yml` and `grep -n VALLIS_CHEM_VERSION .github/workflows/build-wheels.yml`.

- [ ] **Step 3: Run every check**

```bash
cmake --build --preset local
ctest --test-dir build/debug --output-on-failure
.venv/bin/python -m pytest tests/python -q
bash scripts/lint_cpp.sh
ruff check python tests scripts
mypy
```

Expected: all pass with no findings.

- [ ] **Step 4: Commit**

```bash
git add README.md CHANGELOG.md $(git diff --name-only) && git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "docs: document StructureAnnotation and bump vallis-bio to 0.2.0"
```
