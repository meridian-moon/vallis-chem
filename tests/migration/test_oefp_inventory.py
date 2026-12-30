"""Tests for the independent inventory of oefp's public API.

The API map was written with regular expressions. The inventory
(``docs/migration/oefp-inventory.tsv``) comes from ``api_inventory.py``, which
asks Clang for the C++ declarations and reads Python's ``__all__``, so these
tests catch a symbol the expressions missed. The script's own behaviour is
checked on small headers, because later tasks run it over vallis-chem's headers.
"""

import csv
import importlib
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = REPO_ROOT / "scripts" / "migration" / "api_inventory.py"
INVENTORY = REPO_ROOT / "docs" / "migration" / "oefp-inventory.tsv"
API_MAP = (
    REPO_ROOT / "docs" / "hyperpowers" / "specs" / "2026-12-17-fingerprint-integration-api-map.tsv"
)
sys.path.insert(0, str(SCRIPT.parent))
api_inventory = importlib.import_module("api_inventory")

needs_clang = pytest.mark.skipif(shutil.which("clang++") is None, reason="clang++ is not installed")


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Read a TSV file with a header row.

    :param path: File to read.
    :returns: One dict per row.
    """
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def normalize(row: dict[str, str]) -> str:
    """Write an inventory name in the form of the API map's ``old`` column.

    The map names oefp's stereo helpers ``OEFP::AtomStereoLabel`` without the
    ``detail`` namespace they are declared in, and its kallisto tables
    ``kallisto::D4_REFN`` outside ``OEFP``; the ``kallisto`` namespace stays
    visible so a ``kallisto::X`` cannot collide with an ``OEFP::X``. Macros
    are bare and Python names are ``oefp.<name>``.

    :param row: An inventory row.
    :returns: The ``old`` value the map should carry.
    """
    if row["language"] == "Python":
        return f"oefp.{row['name']}"
    return row["name"].replace("OEFP::kallisto::", "kallisto::").replace("OEFP::detail::", "OEFP::")


def run_cli(*args: str | Path) -> list[dict[str, str]]:
    """Run ``api_inventory.py`` and parse its TSV output.

    :param args: Command-line arguments.
    :returns: One dict per output row.
    """
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), *map(str, args)],
        capture_output=True,
        text=True,
        check=True,
    )
    lines = proc.stdout.splitlines()
    return list(csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE))


def test_every_oefp_public_symbol_has_a_map_row():
    inventory = read_tsv(INVENTORY)
    mapped = {row["old"] for row in read_tsv(API_MAP)}
    missing = [r["name"] for r in inventory if normalize(r) not in mapped]
    assert missing == []


def test_map_has_no_row_without_an_inventory_entry():
    inventory = {normalize(r) for r in read_tsv(INVENTORY)}
    assert [r["old"] for r in read_tsv(API_MAP) if r["old"] not in inventory] == []


def test_inventory_has_both_languages_and_the_version_macros():
    rows = read_tsv(INVENTORY)
    assert sum(r["language"] == "Python" for r in rows) == 95  # oefp's __all__ at df00397
    version = {"OEFP_VERSION_MAJOR", "OEFP_VERSION_MINOR", "OEFP_VERSION_PATCH"}
    assert version <= {r["name"] for r in rows}


SAMPLE_HEADER = """\
#ifndef SAMPLE_SHAPE_H
#define SAMPLE_SHAPE_H

#define SAMPLE_VERSION 3
#define SAMPLE_SQUARE(x) ((x) * (x))

namespace sample {
namespace geo {

using Scalar = double;
enum class Kind { Round, Flat };
inline constexpr int SIDES = 4;
extern const double TABLE[4];

class Shape {
public:
    struct Corner { int x; };
    Shape() = default;
    virtual ~Shape() = default;
    operator double() const;
    double Area() const;
    bool operator==(const Shape& other) const;
    template <typename T> T Scale(T factor) const;
private:
    int Hidden();
};

struct Plain { int v; };

class Token {
public:
    int id() const;
private:
    friend bool operator==(const Token& a, const Token& b) { return a.id() == b.id(); }
};

bool operator==(const Plain& a, const Plain& b);
double measure(const Shape& shape);
double measure(const Shape& shape, double scale, int digits = 2);

namespace detail {
class Secret {};
}  // namespace detail

}  // namespace geo
}  // namespace sample

#endif
"""


@pytest.fixture
def sample_root(tmp_path: Path) -> Path:
    """Create ``include/sample/shape.h`` and return the include root.

    :param tmp_path: Scratch directory.
    :returns: ``include/sample``.
    """
    root = tmp_path / "include" / "sample"
    root.mkdir(parents=True)
    (root / "shape.h").write_text(SAMPLE_HEADER)
    return root


@needs_clang
def test_cpp_lists_every_public_kind_relative_to_the_namespace(sample_root: Path):
    rows = run_cli("cpp", "--include-root", sample_root, "--namespace", "sample::geo")
    found = {(r["kind"], r["name"], r["header"]) for r in rows}
    assert found == {
        ("alias", "Scalar", "sample/shape.h"),
        ("enum", "Kind", "sample/shape.h"),
        ("constant", "SIDES", "sample/shape.h"),
        ("constant", "TABLE", "sample/shape.h"),
        ("class", "Shape", "sample/shape.h"),
        ("nested_type", "Shape::Corner", "sample/shape.h"),
        ("operator", "operator==(Shape, Shape)", "sample/shape.h"),
        ("class", "Token", "sample/shape.h"),
        ("operator", "operator==(Token, Token)", "sample/shape.h"),
        ("struct", "Plain", "sample/shape.h"),
        ("operator", "operator==(Plain, Plain)", "sample/shape.h"),
        ("function", "measure", "sample/shape.h"),
        ("macro", "SAMPLE_VERSION", "sample/shape.h"),
        ("macro", "SAMPLE_SQUARE", "sample/shape.h"),
        ("class", "detail::Secret", "sample/shape.h"),
    }
    assert {r["language"] for r in rows} == {"C++"}


@needs_clang
def test_cpp_without_a_namespace_writes_full_names(sample_root: Path):
    rows = run_cli("cpp", "--include-root", sample_root, "--namespace", "")
    names = {r["name"] for r in rows if r["kind"] == "class"}
    assert names == {"sample::geo::Shape", "sample::geo::Token", "sample::geo::detail::Secret"}


@needs_clang
def test_cpp_methods_adds_one_row_per_public_method(sample_root: Path):
    rows = run_cli("cpp", "--include-root", sample_root, "--namespace", "sample::geo", "--methods")
    methods = sorted(r["name"] for r in rows if r["kind"] == "method")
    # A constructor, destructor and conversion operator are separate Clang
    # declaration kinds; each is a public method like any other.
    assert methods == [
        "Shape::Area",
        "Shape::Scale",
        "Shape::Shape",
        "Shape::operator double",
        "Shape::operator==",
        "Shape::~Shape",
        "Token::id",
    ]


@needs_clang
def test_cpp_signatures_lists_each_overload_with_its_types(sample_root: Path):
    args = ("cpp", "--include-root", sample_root, "--namespace", "sample::geo", "--methods")
    assert "signature" not in run_cli(*args)[0]
    rows = run_cli(*args, "--signatures")
    callables = {"function", "method", "operator"}
    signatures = {(r["kind"], r["name"], r["signature"]) for r in rows if r["kind"] in callables}
    # Types are as the header spells them; a defaulted parameter ends in " =".
    assert {
        ("function", "measure", "double (const Shape &)"),
        ("function", "measure", "double (const Shape &, double, int =)"),
        ("method", "Shape::Area", "double ()"),
        ("method", "Shape::Scale", "T (T)"),
        ("method", "Shape::operator==", "bool (const Shape &)"),
        ("operator", "operator==(Plain, Plain)", "bool (const Plain &, const Plain &)"),
    } <= signatures
    assert all(r["signature"] == "" for r in rows if r["kind"] not in callables)


MEMBERS_HEADER = """\
namespace sample {

class Sample {
public:
    static constexpr int X = 1;
    static int counter;
    int value = 0;
    struct Inner { double depth; };
private:
    static constexpr int HIDDEN = 2;
    int hidden_ = 0;
};

struct Point { double x; double y; };

}  // namespace sample
"""


def member_fields(tmp_path: Path) -> list[str]:
    """Inventory :data:`MEMBERS_HEADER` with ``--methods`` and return its fields.

    :param tmp_path: Scratch directory.
    :returns: The ``field`` names, sorted.
    """
    root = tmp_path / "include" / "sample"
    root.mkdir(parents=True)
    (root / "members.h").write_text(MEMBERS_HEADER)
    rows = run_cli("cpp", "--include-root", root, "--namespace", "sample", "--methods")
    return sorted(r["name"] for r in rows if r["kind"] == "field")


@needs_clang
def test_inventory_lists_static_data_members(tmp_path: Path):
    fields = member_fields(tmp_path)
    assert {"Sample::X", "Sample::counter"} <= set(fields)
    assert "Sample::HIDDEN" not in fields


@needs_clang
def test_inventory_lists_non_static_data_members(tmp_path: Path):
    # A field of a nested struct is written with its full owner, as a method is.
    assert member_fields(tmp_path) == [
        "Point::x",
        "Point::y",
        "Sample::Inner::depth",
        "Sample::X",
        "Sample::counter",
        "Sample::value",
    ]


@needs_clang
def test_cpp_resolves_includes_from_extra_directories(tmp_path: Path, sample_root: Path):
    extra = tmp_path / "extra"
    extra.mkdir()
    (extra / "other.h").write_text("namespace other { class Base {}; }\n")
    (sample_root / "derived.h").write_text(
        '#include "other.h"\nnamespace sample { class Derived : public other::Base {}; }\n'
    )
    rows = run_cli("cpp", "--include-root", sample_root, "--namespace", "sample", "-I", extra)
    assert ("class", "Derived", "sample/derived.h") in {
        (r["kind"], r["name"], r["header"]) for r in rows
    }


@needs_clang
def test_include_guard_accepts_if_not_defined(sample_root: Path):
    (sample_root / "guarded.h").write_text(
        "#if !defined(SAMPLE_GUARD)\n#define SAMPLE_GUARD\n"
        "namespace sample { class Guarded {}; }\n#endif\n"
    )
    assert api_inventory.include_guard(sample_root / "guarded.h") == "SAMPLE_GUARD"
    rows = run_cli("cpp", "--include-root", sample_root, "--namespace", "sample")
    assert ("class", "Guarded") in {(r["kind"], r["name"]) for r in rows}
    assert "SAMPLE_GUARD" not in {r["name"] for r in rows if r["kind"] == "macro"}


@needs_clang
def test_include_guard_rejects_compound_conditions(sample_root: Path):
    (sample_root / "compound.h").write_text(
        "#if !defined(FEATURE) || FEATURE < 2\n#define FEATURE 2\n"
        "namespace sample { class Compound {}; }\n#endif\n"
    )
    assert api_inventory.include_guard(sample_root / "compound.h") is None
    rows = run_cli("cpp", "--include-root", sample_root, "--namespace", "sample")
    assert "FEATURE" in {r["name"] for r in rows if r["kind"] == "macro"}


def test_clang_command_uses_cpp20(tmp_path: Path):
    cmd = api_inventory.clang_command([], tmp_path / "x.h", [tmp_path])
    assert "-std=c++20" in cmd
    assert "-std=c++17" not in cmd


def test_normalize_keeps_kallisto_distinct():
    def row(name: str) -> dict[str, str]:
        return {"language": "C++", "name": name}

    assert normalize(row("OEFP::kallisto::X")) != normalize(row("OEFP::X"))
    assert normalize(row("OEFP::kallisto::X")) == "kallisto::X"
    assert normalize(row("OEFP::detail::X")) == "OEFP::X"


def test_python_reads_the_literal_all_without_importing(tmp_path: Path):
    source = tmp_path / "__init__.py"
    source.write_text('import not_installed_anywhere\n__all__ = ["Alpha", "beta"]\n')
    rows = run_cli("python", "--source", source)
    assert [(r["language"], r["name"]) for r in rows] == [("Python", "Alpha"), ("Python", "beta")]
