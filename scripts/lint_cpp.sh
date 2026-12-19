#!/usr/bin/env bash
# Check MolHealth's, MolIO's, annotation's and select's C++ with clang-format and
# clang-tidy, and check that select's parser object keeps its PEGTL 3 symbols
# out of gemmi's tao::pegtl namespace; exit non-zero on any finding.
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
    include/vallis/chem/MolHealth src/MolHealth tests/cpp/MolHealth
    include/vallis/chem/MolIO src/MolIO tests/cpp/MolIO
    include/vallis/chem/annotation.h include/vallis/chem/annotation src/annotation tests/cpp/annotation
    include/vallis/chem/select.h include/vallis/chem/select src/select tests/cpp/select
)
listing=$(git ls-files -- "${lint_dirs[@]}") || { echo "error: git ls-files failed" >&2; exit 2; }
# grep exits 1 on no match; "|| true" lets the empty-list guard report it.
format_files=()
while IFS= read -r f; do format_files+=("$f"); done \
    < <(grep -E '\.(h|hpp|cpp)$' <<<"$listing" || true)
if [[ ${#format_files[@]} -eq 0 ]]; then
    echo "error: no C++ files to lint" >&2
    exit 2
fi
# Headers are checked through the translation units that include them
# (.clang-tidy's HeaderFilterRegex); they have no compile command of their own.
tidy_files=()
while IFS= read -r f; do tidy_files+=("$f"); done \
    < <(grep -E '\.cpp$' <<<"$listing" || true)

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
fi

exit "$status"
