"""Doxygen input filter for the C++ headers.

Some header comments use reStructuredText fields (``:param x:``), which Doxygen
would print as plain text. This prints the named file with those fields as
Doxygen commands, and with friend declarations of ``detail`` types, which are
internal, left blank. The number of lines stays the same.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

_COMMENT_START = r"^(\s*(?:///<?|//!<?|/\*\*|\*)\s*)"
_REWRITES = [
    (re.compile(_COMMENT_START + r":param\s+(\w+):"), r"\1\\param \2"),
    (re.compile(_COMMENT_START + r":returns?:"), r"\1\\returns"),
    # The colon that ends the field, not one inside a name such as std::logic_error.
    (re.compile(_COMMENT_START + r":(?:throws|raises)\s+([\w:]*\w):(?!:)"), r"\1\\throws \2"),
]
_FUNCTION_ROLE = re.compile(r":cpp:func:`([\w:]+)`")
_CLASS_ROLE = re.compile(r":cpp:class:`([\w:]+)`")
_INTERNAL_FRIEND = re.compile(r"^\s*friend (?:class|struct) detail::\w+;")
_COMMENT = re.compile(r"^\s*(?:///|//!|/\*\*|\*)")


def rewrite_line(line: str) -> str:
    """Return the line of a header that Doxygen should read.

    :param line: One line of a C++ header.
    :returns: The line rewritten as the module docstring says, or unchanged.
    """
    if not _COMMENT.match(line):
        return _INTERNAL_FRIEND.sub("", line)
    for pattern, replacement in _REWRITES:
        line = pattern.sub(replacement, line)
    # Doxygen links a documented name by itself, given the parentheses for a function.
    line = _FUNCTION_ROLE.sub(r"\1()", line)
    return _CLASS_ROLE.sub(r"\1", line)


def main() -> None:
    """Print the header named on the command line with its fields rewritten."""
    text = Path(sys.argv[1]).read_text(encoding="utf-8")
    sys.stdout.reconfigure(encoding="utf-8")  # type: ignore[union-attr]
    sys.stdout.write("".join(rewrite_line(line) for line in text.splitlines(keepends=True)))


if __name__ == "__main__":
    main()
