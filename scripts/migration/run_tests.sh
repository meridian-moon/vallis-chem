#!/usr/bin/env bash
# Run a repository's GoogleTest binaries and pytest suite and keep the results.
#
# Usage: run_tests.sh <repo-root> <build-dir> [pytest args...]
#
# Writes <build-dir>/results/<binary>-cpp.xml for every executable named
# *_tests under <build-dir>/tests/cpp, and <build-dir>/results/<repo>-py.jsonl
# from `python -m pytest tests` run in <repo-root> (so node IDs are relative to
# the repository root).
#
# The Python interpreter is $PYTHON when set; otherwise the checkout's own
# <repo-root>/.venv (bin/python, or Scripts/python.exe on Windows) when it is
# executable; otherwise `python3` from PATH. An interpreter that cannot be found
# is a usage error, so a missing pytest is not left for check_manifest.py to
# discover.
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

if [ -n "${PYTHON:-}" ]; then
    python=$PYTHON
elif [ -x "$repo_root/.venv/bin/python" ]; then
    python="$repo_root/.venv/bin/python"
elif [ -x "$repo_root/.venv/Scripts/python.exe" ]; then
    python="$repo_root/.venv/Scripts/python.exe"
else
    python=python3
fi
if ! command -v "$python" >/dev/null 2>&1; then
    echo "error: Python interpreter not found: $python; set PYTHON" >&2
    exit 2
fi
# The interpreter runs after `cd "$repo_root"`, so a relative path (one with a
# slash; a bare name is looked up on PATH) must be anchored to this directory.
# A Windows drive path (C:/..., C:\... or drive-relative C:foo) is left as given.
case $python in
    /*|[A-Za-z]:*) ;;
    */*) python="$PWD/$python" ;;
esac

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
(cd "$repo_root" && "$python" -m pytest tests --report-log="$results/$repo_name-py.jsonl" "$@")
echo "--- pytest exit status $?"

exit 0
