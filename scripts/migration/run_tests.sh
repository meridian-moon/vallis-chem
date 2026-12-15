#!/usr/bin/env bash
# Run a repository's GoogleTest binaries and pytest suite and keep the results.
#
# Usage: run_tests.sh <repo-root> <build-dir> [pytest args...]
#
# Writes <build-dir>/results/<binary>-cpp.xml for every executable named
# *_tests under <build-dir>/tests/cpp, and <build-dir>/results/<repo>-py.jsonl
# from `python -m pytest tests` run in <repo-root> (so node IDs are relative to
# the repository root), using the first `python` on PATH.
#
# The script exits 0 even when tests fail: the verdict comes from
# check_manifest.py reading the result files, not from this exit status. It
# exits non-zero only for usage errors.

set -u

if [ "$#" -lt 2 ]; then
    echo "usage: $0 <repo-root> <build-dir> [pytest args...]" >&2
    exit 2
fi

repo_root=$(cd "$1" && pwd) || exit 2
build_dir=$(cd "$2" && pwd) || exit 2
shift 2

results="$build_dir/results"
rm -rf "${results:?}"
mkdir -p "$results"

if [ -d "$build_dir/tests/cpp" ]; then
    while IFS= read -r binary; do
        name=$(basename "$binary")
        echo "--- $name"
        # gtest_discover_tests runs each binary from its own build directory,
        # so run it from there too.
        (cd "$(dirname "$binary")" && "$binary" --gtest_output="xml:$results/$name-cpp.xml" </dev/null)
        echo "--- $name exit status $?"
    done < <(find "$build_dir/tests/cpp" -type f -perm -u+x -name '*_tests' | sort)
else
    echo "--- no $build_dir/tests/cpp; skipping GoogleTest" >&2
fi

repo_name=$(basename "$repo_root")
echo "--- pytest ($repo_name)"
(cd "$repo_root" && python -m pytest tests --report-log="$results/$repo_name-py.jsonl" "$@")
echo "--- pytest exit status $?"

exit 0
