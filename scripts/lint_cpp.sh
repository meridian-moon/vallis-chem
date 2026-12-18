#!/usr/bin/env bash
# Check the health and io modules' C++ with clang-format and clang-tidy; exit
# non-zero on any finding.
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
)
listing=$(git ls-files -- "${lint_dirs[@]}") || { echo "error: git ls-files failed" >&2; exit 2; }
# arrow_abi.h is Apache Arrow's C Data Interface header, vendored unchanged.
listing=$(grep -v '^include/vallis/chem/io/detail/arrow_abi\.h$' <<<"$listing" || true)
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

exit "$status"
