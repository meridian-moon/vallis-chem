"""Command lines that compute a distance matrix between molecules.

:func:`make_cli` builds a command that reads one or two input files, computes
the matrix within one set or between two, and writes it in the format the
output's extension picks. :data:`main` is vallis-chem's ``mol_distance``;
vallis-bio's ``structure_distance`` calls :func:`make_cli` with its own
distances, reader and builder. ``from vallis.chem import distance`` never
imports this package.
"""

from __future__ import annotations

import contextlib
import functools
from collections.abc import Callable, Iterator, Mapping, Sequence
from typing import Any, TypeAlias

import rich_click as click
from openeye import oechem
from rich.console import Console
from rich.progress import BarColumn, Progress, TaskProgressColumn, TextColumn, TimeRemainingColumn

import vallis.chem
from vallis.chem import distance
from vallis.chem.distance import CrossMatrix
from vallis.chem.distance.cli.options import (
    DistanceSpec,
    describe,
    distance_options,
    keywords,
    metric_default,
    parse,
    recorded_params,
)
from vallis.chem.distance.cli.reading import excluded_molecules, labels_of, read_molecules
from vallis.chem.distance.cli.writing import check_output, write

__all__ = ["build_matrix", "failure_of", "main", "make_cli"]

AnyMatrix: TypeAlias = distance.Matrix | CrossMatrix
ProgressCallback: TypeAlias = Callable[[int, int], None]
# build(items_a, items_b or None, spec, num_threads=, cutoff=, progress=)
Builder: TypeAlias = Callable[..., AnyMatrix]

# Exceptions that say the request or the molecules are unusable, unless pdist
# or cdist marked them as raised while scoring pairs.
_INPUT_ERRORS = (TypeError, ValueError, distance.ComparisonError)

# The distances that read 3D coordinates.
_NEEDS_3D = ("rocs", "rmsd")

# Refused here, before any molecule is read, in the words pdist would use.
_SIMILARITY_CUTOFF_REFUSAL = distance._SIMILARITY_CUTOFF_REFUSAL

_COMMAND_HELP = (
    "Compute the distance matrix of the molecules in INPUT, or between INPUT and "
    "INPUT2, and write it to OUTPUT.\n\n"
    "The extension of OUTPUT picks the format: .npz keeps the labels, the parameters "
    "and the facts; .npy and .bin hold the bare array with a .json sidecar beside it; "
    ".csv holds the labelled table, which for one INPUT has 0 on its diagonal, with "
    "--similarity too.\n\n"
    "A molecule that is left out is reported on standard error, with --quiet too: one "
    "the distance excludes, and an SDF, .oeb or .oez record that could not be read, such as a "
    "molecule without atoms. Molecules and records count from 0. An .oeb or .oez file is "
    "refused when molecules after a damaged record were or may have been lost.\n\n"
    "Exit status 0 means the matrix was written, 2 a usage or input problem, and 1 a "
    "failure while computing or writing."
)


def _report_problem(prog_name: str, message: str) -> None:
    click.echo(f"{prog_name}: {message}", err=True)


def _describe_text(name: str) -> str:
    infos = describe(name)
    width = max([len("option"), *(len(info.name) for info in infos)])
    type_width = max([len("type"), *(len(info.type) for info in infos)])
    rows = [(info.name, info.type, _shown(info.default), info.description) for info in infos]
    default_width = max([len("default"), *(len(row[2]) for row in rows)])
    lines = [f"{'option':<{width}}  {'type':<{type_width}}  {'default':<{default_width}}  "
             "description"]
    for option, type_name, default, description in rows:
        lines.append(
            f"{option:<{width}}  {type_name:<{type_width}}  {default:<{default_width}}  "
            f"{description}".rstrip()
        )
    metric = metric_default(name)
    if metric is not None:
        lines.append("")
        lines.append(f"--metric sets the metric; the default is {metric}.")
    return "\n".join(lines)


def _shown(default: Any) -> str:
    if isinstance(default, bool):
        return "true" if default else "false"
    if isinstance(default, list):
        return ",".join(str(item) for item in default) or "-"
    if default == "":
        return "-"
    return str(default)


@contextlib.contextmanager
def _progress_bar(enabled: bool) -> Iterator[ProgressCallback | None]:
    """Show a progress bar on standard error while pairs are scored.

    Only on a terminal: a bar redrawn into a file or pipe is noise.
    """
    console = Console(stderr=True)
    if not enabled or not console.is_terminal:
        yield None
        return
    with Progress(
        TextColumn("Computing distances"),
        BarColumn(),
        TaskProgressColumn(),
        TimeRemainingColumn(),
        console=console,
        transient=True,
    ) as progress:
        task = progress.add_task("pairs", total=None)

        # Called from the worker that finished a chunk, one call at a time.
        def update(completed: int, total: int) -> None:
            progress.update(task, completed=completed, total=total)

        yield update


def _require_3d(name: str, sets: Sequence[tuple[str, Sequence[Any]]]) -> None:
    """Refuse a molecule without 3D coordinates, naming it, for a distance that needs them.

    The dimension is measured from the coordinates, as ROCSComparison measures
    it: the one a molecule reports can come from an SDF header over flat or
    missing coordinates. A planar molecule passes unless every z is 0, and only
    the active conformer counts.
    """
    if name not in _NEEDS_3D:
        return
    for set_name, mols in sets:
        for index, (mol, label) in enumerate(zip(mols, labels_of(mols), strict=True)):
            dimension = oechem.OEGetDimensionFromCoords(mol)
            if dimension < 3:
                has = f"only flat ones, of dimension {dimension}" if dimension else "none"
                raise ValueError(
                    f"--distance {name} needs 3D coordinates, but molecule {index} ({label}) "
                    f"of {set_name} has {has}"
                )


def build_matrix(
    items_a: Sequence[Any],
    items_b: Sequence[Any] | None,
    spec: DistanceSpec,
    *,
    num_threads: int,
    cutoff: float,
    progress: ProgressCallback | None,
) -> AnyMatrix:
    """Compute the matrix of one set, or between two, with :mod:`vallis.chem.distance`.

    The matrix's parameters gain :func:`recorded_params`, which the
    ``.npz`` archive and the sidecar hold.

    :param items_a: Molecules of the first input.
    :param items_b: Molecules of the second input, or None for one set.
    :param spec: The distance and its options.
    :param num_threads: Threads, 0 to choose.
    :param cutoff: The distance cutoff, 0 for none.
    :param progress: Called as ``progress(completed, total)``, or None.
    :returns: A ``Matrix`` for one set, a ``CrossMatrix`` for two.
    :raises ValueError: If ``rocs`` or ``rmsd`` is given a molecule without 3D
        coordinates, or the comparison refuses an option or input.
    """
    sets = [("INPUT", items_a)] if items_b is None else [("INPUT", items_a), ("INPUT2", items_b)]
    _require_3d(spec.name, sets)
    options = keywords(spec)
    matrix: AnyMatrix
    if items_b is None:
        matrix = distance.pdist(
            list(items_a), spec.name, similarity=spec.similarity, num_threads=num_threads,
            cutoff=cutoff, progress=progress, **options,
        )
    else:
        matrix = distance.cdist(
            list(items_a), list(items_b), spec.name, similarity=spec.similarity,
            num_threads=num_threads, cutoff=cutoff, progress=progress, **options,
        )
    # In place, as Matrix.params allows; ordered as oepdist's sidecar was,
    # with what pdist recorded beyond it (excluded items, say) last.
    params = matrix.params
    ordered = {key: params[key] for key in ("comparison_type",) if key in params}
    ordered.update(recorded_params(spec))
    ordered.update((key, value) for key, value in params.items() if key not in ordered)
    params.clear()
    params.update(ordered)
    return matrix


def failure_of(error: Exception) -> tuple[int, str]:
    """Return the exit status and the message for an exception a builder raised.

    :param error: What :func:`build_matrix`, or another builder of
        :func:`make_cli`, raised.
    :returns: 2 with the exception's own message for an input problem, 1 for a
        failure while computing.
    """
    scoring = getattr(error, "raised_while_scoring", False)
    if isinstance(error, _INPUT_ERRORS) and not scoring:
        return 2, str(error)
    return 1, f"computing the matrix failed: {error}"


def make_cli(
    prog_name: str,
    version: str,
    names: Sequence[str],
    read: Callable[[str], list[Any]],
    build: Builder,
    *,
    helps: Mapping[str, str] | None = None,
) -> click.Command:
    """Build a distance command over the given distances.

    The options are the same for every command; the program name, the version,
    the distances, the reader and the builder differ.

    :param prog_name: The program name, shown by ``--version`` and prefixed to
        every problem message.
    :param version: The version ``--version`` reports.
    :param names: The distances ``--distance`` and ``--describe`` accept,
        each registered with :func:`vallis.chem.distance.cli.options.register`.
    :param read: Reads one input file into a list of items. It raises
        ``ValueError`` for a file with no item, and ``OSError`` or a
        ``RuntimeError`` for one it cannot open or read.
    :param build: Called as ``build(items_a, items_b, spec, num_threads=,
        cutoff=, progress=)``, with ``items_b`` None for one input; returns
        the ``Matrix`` or ``CrossMatrix``. A ``TypeError``, ``ValueError`` or
        ``ComparisonError`` it raises is an input problem, unless ``pdist`` or
        ``cdist`` raised it while scoring pairs; that, and any other
        exception, is a failure while computing. The items ``pdist`` or
        ``cdist`` recorded as excluded are reported on standard error.
    :param helps: Help texts for a command that ``mol_distance``'s do not fit:
        ``command`` for the text above the options, and those that
        :func:`vallis.chem.distance.cli.options.distance_options` takes.
    :returns: The click command.
    """

    def show_description(ctx: click.Context, _param: click.Parameter, value: str | None) -> None:
        if value is None or ctx.resilient_parsing:
            return
        click.echo(_describe_text(value.lower()))
        ctx.exit(0)

    @click.command(
        name=prog_name,
        help=(helps or {}).get("command", _COMMAND_HELP),
    )
    @click.version_option(version, prog_name=prog_name)
    @click.option(
        "--describe",
        type=click.Choice(list(names), case_sensitive=False),
        is_eager=True,
        expose_value=False,
        callback=show_description,
        help="List a distance's options with their types and defaults, and exit.",
    )
    @click.argument("input_path", metavar="INPUT", type=click.Path(exists=True, dir_okay=False))
    @click.argument(
        "input2", metavar="[INPUT2]", required=False, type=click.Path(exists=True, dir_okay=False)
    )
    @click.option(
        "-o",
        "--output",
        metavar="OUTPUT",
        required=True,
        help="The matrix file: .npz, .npy, .bin or .csv.",
    )
    @distance_options(names, helps=helps)
    @click.option(
        "--threads",
        type=click.IntRange(min=0),
        default=0,
        show_default=True,
        help="Threads; 0 chooses.",
    )
    @click.option(
        "--cutoff",
        type=float,
        default=0.0,
        show_default=True,
        help="Zero the distances above this value; 0 keeps every one.",
    )
    @click.option("--quiet", is_flag=True, help="Hide the progress bar and the summary.")
    @click.pass_context
    def command(
        ctx: click.Context,
        input_path: str,
        input2: str | None,
        output: str,
        distance: str | None,
        metric: str | None,
        distance_option: tuple[str, ...],
        similarity: bool,
        threads: int,
        cutoff: float,
        quiet: bool,
    ) -> None:
        if distance is None:
            raise click.UsageError("Missing option '--distance'.")
        spec = parse(distance, metric, distance_option, similarity)
        if cutoff > 0.0 and similarity:
            raise click.UsageError(_SIMILARITY_CUTOFF_REFUSAL)
        inputs = [input_path] if input2 is None else [input_path, input2]
        try:
            destinations = check_output(output, inputs)
        except ValueError as error:
            raise click.UsageError(str(error)) from None

        sets = []
        for path in inputs:
            try:
                sets.append(read(path))
            except (ValueError, OSError, RuntimeError) as error:
                _report_problem(prog_name, f"{path}: {error}")
                ctx.exit(2)

        try:
            with _progress_bar(not quiet) as progress:
                matrix = build(
                    sets[0],
                    sets[1] if len(sets) == 2 else None,
                    spec,
                    num_threads=threads,
                    cutoff=cutoff,
                    progress=progress,
                )
        except Exception as error:
            status, message = failure_of(error)
            _report_problem(prog_name, message)
            ctx.exit(status)

        for message in excluded_molecules(matrix.params, list(zip(inputs, sets, strict=True))):
            _report_problem(prog_name, message)

        try:
            write(matrix, output, destinations=destinations, cutoff=cutoff)
        except Exception as error:
            _report_problem(prog_name, f"{output}: writing the matrix failed: {error}")
            ctx.exit(1)

        if not quiet:
            if isinstance(matrix, CrossMatrix):
                rows, cols = matrix.shape
            else:
                rows = cols = matrix.num_samples
            kind = "similarity" if similarity else "distance"
            _report_problem(prog_name, f"wrote the {rows} x {cols} {spec.name} {kind} matrix "
                            f"to {output}")

    return command


main = make_cli(
    "mol_distance",
    vallis.chem.__version__,
    distance._comparisons.supported_comparisons(),
    lambda path: read_molecules(path, functools.partial(_report_problem, "mol_distance")),
    build_matrix,
)
