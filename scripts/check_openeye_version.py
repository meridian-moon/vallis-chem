#!/usr/bin/env python3
"""Check the OpenEye version the wheel workflow builds against.

Two subcommands, both for ``.github/workflows/build-wheels.yml``:

``pin <version>``
    Pass when the version is a 2026.1 release, such as ``2026.1`` or ``2026.1.3``.

``installed <pin>``
    Pass when the running interpreter's ``openeye-toolkits`` is the pinned release.

Versions are compared by release, as PEP 440 does: trailing zeros do not count
(``2026.1.0`` is ``2026.1``), and a local ``+tag`` is ignored. A version that is
not a plain release, a pre-release included, never passes.

Exit status: 0 when the check passes, 1 when it does not (the reason is on
standard error), 2 for a usage error. Standard library only, because the
environments that test the wheel hold no ``packaging``.
"""

from __future__ import annotations

import importlib.metadata
import re
import sys

DIST_NAME = "openeye-toolkits"
RELEASE = (2026, 1)

_VERSION = re.compile(r"([0-9]+(?:\.[0-9]+)*)(?:\+[A-Za-z0-9]+(?:[-_.][A-Za-z0-9]+)*)?")


def parse_release(version: str) -> tuple[int, ...]:
    """Return a version's release numbers without trailing zeros or local tag.

    :param version: A release version, for example ``2026.1.0+local``.
    :returns: The release numbers, for example ``(2026, 1)``.
    :raises ValueError: When ``version`` is not a release version.
    """
    match = _VERSION.fullmatch(version)
    if match is None:
        raise ValueError(f"{version!r} is not a release version")
    release = [int(number) for number in match[1].split(".")]
    while release and release[-1] == 0:
        release.pop()
    return tuple(release)


def same_release(left: str, right: str) -> bool:
    """Return whether two versions name the same release.

    :param left: A release version.
    :param right: A release version.
    :returns: True when their release numbers are equal.
    :raises ValueError: When either is not a release version.
    """
    return parse_release(left) == parse_release(right)


def check_pin(version: str) -> str | None:
    """Return why ``version`` is not a usable pin, or None when it is one."""
    problem = f"{version!r} is not a {'.'.join(map(str, RELEASE))} release"
    try:
        release = parse_release(version)
    except ValueError:
        return problem
    return None if release[:2] == RELEASE and len(release) <= 3 else problem


def check_installed(pin: str) -> str | None:
    """Return why the installed OpenEye is not the pinned one, or None when it is."""
    try:
        version = importlib.metadata.version(DIST_NAME)
    except importlib.metadata.PackageNotFoundError:
        return f"{DIST_NAME} is not installed, expected {pin}"
    try:
        matches = same_release(version, pin)
    except ValueError as error:
        return f"cannot compare the installed {DIST_NAME} {version} with {pin}: {error}"
    return None if matches else f"{DIST_NAME} {version} is installed, expected {pin}"


def main(argv: list[str]) -> int:
    """Run one subcommand and report its problem.

    :param argv: Command-line arguments without the program name.
    :returns: The process exit status.
    """
    checks = {"pin": check_pin, "installed": check_installed}
    if len(argv) != 2 or argv[0] not in checks:
        print("usage: check_openeye_version.py pin <version> | installed <pin>", file=sys.stderr)
        return 2
    problem = checks[argv[0]](argv[1])
    if problem is not None:
        print(problem, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
