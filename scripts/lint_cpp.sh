#!/usr/bin/env bash
# Check the health, io, annotation, select, fingerprint, descriptor, similarity,
# grid, desalt, geometry, hierarchy, distance, cluster and mmpa modules' C++ (with
# the mmpa store library, and the detail helpers and libraries they share) with
# clang-format and clang-tidy, and check that select's parser object keeps its
# PEGTL 3 symbols out of gemmi's tao::pegtl namespace; exit non-zero on any
# finding, and when that object has no PEGTL symbols to check.
#
# Usage: bash scripts/lint_cpp.sh <build-dir>
#   <build-dir> must hold the compile_commands.json clang-tidy reads.
set -euo pipefail

if [[ $# -lt 1 ]]; then
    echo "usage: $0 <build-dir>" >&2
    exit 2
fi
build_dir=$1
if [[ ! -f "$build_dir/compile_commands.json" ]]; then
    echo "error: $build_dir/compile_commands.json not found; configure the build first" >&2
    exit 2
fi

repo_root=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
build_dir=$(cd "$build_dir" && pwd)
cd "$repo_root"

# git ls-files keeps generated sources (SWIG wrappers, build outputs) out.
lint_dirs=(
    include/vallis/chem/health.h include/vallis/chem/health src/health tests/cpp/health
    include/vallis/chem/io.h include/vallis/chem/io src/io tests/cpp/io
    include/vallis/chem/annotation.h include/vallis/chem/annotation src/annotation
    tests/cpp/annotation
    include/vallis/chem/select.h include/vallis/chem/select src/select tests/cpp/select
    include/vallis/chem/fingerprint.h include/vallis/chem/fingerprint src/fingerprint
    tests/cpp/fingerprint
    include/vallis/chem/descriptor.h include/vallis/chem/descriptor src/descriptor
    tests/cpp/descriptor
    include/vallis/chem/similarity.h include/vallis/chem/similarity src/similarity
    tests/cpp/similarity
    include/vallis/chem/grid.h include/vallis/chem/grid src/grid tests/cpp/grid
    include/vallis/chem/desalt.h include/vallis/chem/desalt src/desalt tests/cpp/desalt
    include/vallis/chem/geometry.h include/vallis/chem/geometry src/geometry tests/cpp/geometry
    include/vallis/chem/hierarchy.h include/vallis/chem/hierarchy src/hierarchy
    tests/cpp/hierarchy
    include/vallis/chem/distance.h include/vallis/chem/distance src/distance
    tests/cpp/distance
    include/vallis/chem/cluster.h include/vallis/chem/cluster src/cluster tests/cpp/cluster
    include/vallis/chem/mmpa.h include/vallis/chem/mmpa src/mmpa tests/cpp/mmpa
    src/mmpa_store tests/cpp/mmpa_store
    include/vallis/chem/detail src/detail tests/cpp/sequence
)
listing=$(git ls-files -- "${lint_dirs[@]}") || { echo "error: git ls-files failed" >&2; exit 2; }
# arrow_abi.h is Apache Arrow's C Data Interface header, vendored unchanged.
listing=$(grep -v '^include/vallis/chem/io/detail/arrow_abi\.h$' <<<"$listing" || true)
# The kallisto data tables are written by
# tests/python/descriptor/generate_kallisto_data.py, and
# tests/python/test_descriptor_generators.py compares them with the generator's
# output byte for byte, so they must never be reformatted by hand. clang-tidy
# leaves them out too (tidy list below; ExcludeHeaderFilterRegex in .clang-tidy).
format_listing=$(grep -vE '^(include/vallis/chem/descriptor/detail/kallisto_data\.h|src/descriptor/kallisto_data\.cpp)$' \
    <<<"$listing" || true)
# grep exits 1 on no match; "|| true" lets the empty-list guard report it.
format_files=()
while IFS= read -r f; do format_files+=("$f"); done \
    < <(grep -E '\.(h|hpp|cpp)$' <<<"$format_listing" || true)
if [[ ${#format_files[@]} -eq 0 ]]; then
    echo "error: no C++ files to lint" >&2
    exit 2
fi
# Headers are checked through the translation units that include them
# (.clang-tidy's HeaderFilterRegex); they have no compile command of their own.
# kallisto_data.cpp (kallisto's tables) and mordred_schema.cpp (Mordred's
# descriptor definitions, JSON parameters as escaped literals) are generated
# data: tests/python/test_descriptor_generators.py holds them to their
# generators' output, so clang-tidy's findings there (C arrays, data that lies
# near std::numbers constants, raw-string candidates) would have to be fixed in
# the generators.
tidy_files=()
while IFS= read -r f; do tidy_files+=("$f"); done \
    < <(grep -E '\.cpp$' <<<"$listing" \
        | grep -vE '^src/descriptor/(kallisto_data|mordred_schema)\.cpp$' || true)

status=0

clang-format --dry-run --Werror "${format_files[@]}" || status=1

tidy_args=(-p "$build_dir" --quiet --warnings-as-errors='*')
# Homebrew/LLVM clang-tidy does not find the macOS SDK on its own, so standard
# headers would fail to resolve without an explicit sysroot.
if [[ "$(uname -s)" == "Darwin" ]]; then
    tidy_args+=(--extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)")
fi
clang-tidy "${tidy_args[@]}" "${tidy_files[@]}" || status=1

# gemmi bundles PEGTL 2.8.3 in tao::pegtl; parser.cpp is compiled with
# TAO_PEGTL_NAMESPACE=vallis_select_pegtl so the two copies cannot collide (ODR).
# A tao::pegtl symbol in its object means that definition was lost.
if ! command -v nm >/dev/null 2>&1; then
    echo "error: nm not found; needed for the PEGTL namespace check" >&2
    exit 2
fi
parser_obj=$(find "$build_dir" \( -path '*src/select/parser.cpp.o' -o -path '*src/select/parser.cpp.obj' \) \
    -print -quit)
if [[ -z "$parser_obj" ]]; then
    echo "error: object file for src/select/parser.cpp not found under $build_dir; build first" >&2
    exit 2
fi
parser_syms=$(nm -C "$parser_obj") || { echo "error: nm failed on $parser_obj" >&2; exit 2; }
if grep -q 'tao::pegtl' <<<"$parser_syms"; then
    echo "error: PEGTL 3 symbols in tao::pegtl (see CMakeLists.txt)" >&2
    status=1
elif ! grep -q 'vallis_select_pegtl' <<<"$parser_syms"; then
    # A stripped or LTO object lists no symbols, so the check above would pass
    # without having looked at anything.
    echo "error: $parser_obj has no vallis_select_pegtl symbols to check;" \
        "build it unstripped and without LTO" >&2
    status=1
fi

exit "$status"
