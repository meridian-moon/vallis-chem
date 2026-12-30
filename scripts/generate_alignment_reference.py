"""Write the reference alignments that the sequence aligner is tested against.

Every case is aligned with Biopython's ``PairwiseAligner``, and the output holds
its score and every co-optimal alignment it reports.

Usage (from the repository root)::

    uv run --isolated --no-project --with biopython python \\
        scripts/generate_alignment_reference.py tests/data/sequence/alignment_reference.tsv

The command runs in a throwaway environment, so Biopython is never a dependency
of this project; it is imported only when the script runs. ``--no-project`` keeps
uv from building this library first, which the script does not use.

The output is tab-separated, after a header of ``#`` lines and a line of column
names. ``end_gaps`` is ``none`` (ends cost as internal gaps) or eight numbers:
the open and extend costs of ``a_leading``, ``a_trailing``, ``b_leading`` and
``b_trailing``. ``alignments`` joins the first MAX_LISTED alignments with ``|``,
each as ``a_begin:a_end:b_begin:b_end:runs``, or is ``none``. A run is ``M`` (aligned), ``A``
(residues of ``a`` only) or ``B`` (residues of ``b`` only), and its length.
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Iterator
from dataclasses import dataclass
from itertools import islice
from pathlib import Path
from typing import Any

COMMAND = (
    "uv run --isolated --no-project --with biopython python "
    "scripts/generate_alignment_reference.py tests/data/sequence/alignment_reference.tsv"
)
COLUMNS = (
    "case_id",
    "mode",
    "matrix",
    "match",
    "mismatch",
    "open",
    "extend",
    "end_gaps",
    "wildcard",
    "a",
    "b",
    "score",
    "n_optimal",
    "alignments",
)
MAX_LISTED = 50
MATCH = 1.0
MISMATCH = -1.0
MODES = ("GLOBAL", "LOCAL")
NCBI_COST = (10.0, 1.0)
IDENTITY_COST = (2.0, 0.0)
# Each scoring scheme with its internal gap cost (open, extend).
SCHEMES = (
    ("BLOSUM62", NCBI_COST),
    ("BLOSUM80", NCBI_COST),
    ("PAM30", NCBI_COST),
    ("PAM70", NCBI_COST),
    ("MATCH_MISMATCH", IDENTITY_COST),
)
END_SETTINGS = ("internal", "all_free", "a_free")
PAIRS = (
    ("identical", "MKVLATGHEW", "MKVLATGHEW"),
    ("substitution", "MKVLATGHEW", "MKVLSTGHEW"),
    ("deletion", "MKVLATGHEW", "MKVLGHEW"),
    ("insertion", "MKVLGHEW", "MKVLATGHEW"),
    ("fragment", "AAAAMKVLATGGGG", "MKVLAT"),
    ("overhangs", "GGMKVLATCC", "TTMKVLATSS"),
    ("unrelated", "WWWWW", "PPPPP"),
)
WILDCARD_PAIR = ("wildcard", "MKXLAT", "MKVLAT")

GapCost = tuple[float, float]


@dataclass(frozen=True)
class Case:
    """One alignment problem.

    ``end_gaps`` holds the (open, extend) costs of ``a_leading``, ``a_trailing``,
    ``b_leading`` and ``b_trailing``, or None when ends cost as internal gaps.
    """

    case_id: str
    mode: str
    matrix: str
    internal: GapCost
    end_gaps: tuple[GapCost, GapCost, GapCost, GapCost] | None
    wildcard: str | None
    a: str
    b: str


def end_gap_costs(
    setting: str, internal: GapCost
) -> tuple[GapCost, GapCost, GapCost, GapCost] | None:
    """Return the end-gap costs of one of END_SETTINGS."""
    free = (0.0, 0.0)
    if setting == "internal":
        return None
    if setting == "all_free":
        return (free, free, free, free)
    return (free, free, internal, internal)


def cases() -> Iterator[Case]:
    """Yield every case, in the order of the output."""
    problems = [(matrix, internal, None, pair) for matrix, internal in SCHEMES for pair in PAIRS]
    wildcard_problem = ("MATCH_MISMATCH", IDENTITY_COST, "X", WILDCARD_PAIR)
    for mode in MODES:
        for matrix, internal, wildcard, (name, a, b) in [*problems, wildcard_problem]:
            for setting in END_SETTINGS:
                yield Case(
                    case_id=f"{mode}-{matrix}-{setting}-{name}",
                    mode=mode,
                    matrix=matrix,
                    internal=internal,
                    end_gaps=end_gap_costs(setting, internal),
                    wildcard=wildcard,
                    a=a,
                    b=b,
                )


def make_aligner(case: Case) -> Any:
    """Return a Biopython aligner set up for one case.

    Biopython scores gaps where this library charges them, so the signs differ.
    Its target is ``a`` and its query ``b``: residues of ``a`` alone are
    deletions (gaps in the query) and residues of ``b`` alone are insertions
    (gaps in the target).
    """
    from Bio.Align import PairwiseAligner, substitution_matrices

    aligner = PairwiseAligner()
    aligner.mode = case.mode.lower()
    if case.matrix == "MATCH_MISMATCH":
        aligner.match_score = MATCH
        aligner.mismatch_score = MISMATCH
    else:
        aligner.substitution_matrix = substitution_matrices.load(case.matrix)
    if case.wildcard is not None:
        aligner.wildcard = case.wildcard
    aligner.open_gap_score = -case.internal[0]
    aligner.extend_gap_score = -case.internal[1]
    if case.end_gaps is not None:
        ends = ("left_deletion", "right_deletion", "left_insertion", "right_insertion")
        for end, (open_cost, extend_cost) in zip(ends, case.end_gaps, strict=True):
            setattr(aligner, f"open_{end}_score", -open_cost)
            setattr(aligner, f"extend_{end}_score", -extend_cost)
    return aligner


def render_alignment(coordinates: Any) -> str:
    """Return ``a_begin:a_end:b_begin:b_end:runs`` for Biopython's path coordinates."""
    a_points, b_points = ([int(point) for point in row] for row in coordinates)
    runs = []
    for k in range(1, len(a_points)):
        a_length = a_points[k] - a_points[k - 1]
        b_length = b_points[k] - b_points[k - 1]
        if a_length and b_length:
            runs.append(f"M{a_length}")
        elif a_length:
            runs.append(f"A{a_length}")
        else:
            runs.append(f"B{b_length}")
    return f"{a_points[0]}:{a_points[-1]}:{b_points[0]}:{b_points[-1]}:{''.join(runs)}"


def render_row(case: Case) -> str:
    """Align one case and return its line of the output."""
    alignments = make_aligner(case).align(case.a, case.b)
    listed = [render_alignment(x.coordinates) for x in islice(alignments, MAX_LISTED)]
    end_gaps = "none"
    if case.end_gaps is not None:
        end_gaps = ",".join(f"{cost:g}" for pair in case.end_gaps for cost in pair)
    fields = (
        case.case_id,
        case.mode,
        case.matrix,
        f"{MATCH:g}",
        f"{MISMATCH:g}",
        f"{case.internal[0]:g}",
        f"{case.internal[1]:g}",
        end_gaps,
        case.wildcard or "none",
        case.a,
        case.b,
        f"{alignments.score:g}",
        str(len(alignments)),
        "|".join(listed) or "none",
    )
    return "\t".join(fields)


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point."""
    parser = argparse.ArgumentParser(
        description="Write Biopython's alignments of the sequence aligner's test cases."
    )
    parser.add_argument("output", type=Path, help="path of the TSV file to write")
    args = parser.parse_args(argv)

    import Bio

    lines = [
        "# Reference alignments for tests/cpp/sequence/test_align.cpp. Do not edit by hand.",
        f"# Generated with Biopython {Bio.__version__}.",
        "# Command (from the repository root):",
        f"#   {COMMAND}",
        "\t".join(COLUMNS),
        *(render_row(case) for case in cases()),
    ]
    # Fixed LF endings keep the output byte-identical on Windows.
    args.output.write_text("\n".join(lines) + "\n", encoding="ascii", newline="\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
