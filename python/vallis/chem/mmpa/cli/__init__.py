"""The ``mol_mmpa`` command line: matched molecular pair workflows on :mod:`vallis.chem.mmpa`.

``build`` writes a DuckDB store; ``list``, the ``series`` commands and the
``--database`` forms of ``predict`` and ``generate`` read one;
``refresh-stats`` and the stateless ``predict`` and ``generate`` analyse
molecule and property files directly; ``rgroup2smarts`` converts R-group
SMILES to cut SMARTS. :func:`main` is the console script.
"""

from __future__ import annotations

import argparse
import sys

from vallis.chem.mmpa import InvalidMoleculeError
from vallis.chem.mmpa.cli import building, generation, series, statistics

# _UNSET, the sentinel the build-only options default to, is re-exported for
# callers that inspect a parsed namespace without reaching into the private
# modules.
from vallis.chem.mmpa.cli._common import _UNSET as _UNSET
from vallis.chem.mmpa.cli._common import PROG

__all__ = ["main"]

# The errors a user fixes by changing the command line or its inputs; they exit
# 2, argparse's usage-error code. An unreadable molecule is one: a bad --source
# is reported as oemmpa reported it.
_USAGE_ERRORS = (ValueError, KeyError, FileNotFoundError, InvalidMoleculeError)


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog=PROG)
    parser.add_argument(
        "--debug",
        action="store_true",
        help="Print a full traceback for unexpected runtime errors.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)
    for module in (building, series, statistics, generation):
        module.add_parsers(subparsers)
    return parser


def main(argv: list[str] | None = None) -> int:
    """Run ``mol_mmpa``.

    :param argv: Optional argument vector without the program name.
    :returns: Process exit code: 0 on success, 2 for a usage error or bad
        input, 1 for an unexpected runtime error.
    """
    parser = _build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except _USAGE_ERRORS as exc:
        # KeyError's str() quotes its message, so its message is taken from its
        # arguments. Only KeyError: the first argument of an OSError is the
        # errno, and that of a UnicodeDecodeError the codec name.
        message = exc.args[0] if isinstance(exc, KeyError) and exc.args else exc
        parser.exit(2, f"{PROG}: error: {message}\n")
    except Exception as exc:
        # Unexpected failures (internal bugs, I/O errors, a corrupt store) exit
        # 1 so a report of one is told apart from a usage error; --debug shows
        # the full traceback.
        if args.debug:
            raise
        print(
            f"{PROG}: runtime error: {exc}\nRe-run with --debug for a full traceback.",
            file=sys.stderr,
        )
        return 1
