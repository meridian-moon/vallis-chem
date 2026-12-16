#!/usr/bin/env bash
# Refuse to publish wheels whose version differs from the release tag.
# Usage: check_tag.sh <tag> <wheel>...
set -u

if [ "$#" -lt 2 ]; then
    echo "usage: check_tag.sh <tag> <wheel>..." >&2
    exit 2
fi

tag=$1
shift
version=${tag#v}
status=0
for wheel in "$@"; do
    name=$(basename "$wheel")
    # Wheel file names are <name>-<version>-<tags>.whl, so the version is field 2.
    wheel_version=$(printf '%s' "$name" | cut -d- -f2)
    if [ "$wheel_version" != "$version" ]; then
        echo "::error::tag $tag does not match $wheel"
        status=1
    fi
done
exit "$status"
