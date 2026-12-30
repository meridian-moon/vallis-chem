"""Compare vallis.chem.mmpa's speed with oemmpa 6.0.0, the port's performance acceptance.

Each build runs in its own interpreter: ``--vallis-python`` imports the Release
wheel of vallis-chem and ``--oemmpa-python`` the Release build of oemmpa 6.0.0.
Before timing, each interpreter reports the file of the extension it loaded, and
the script refuses to go on unless both lie under the installs being compared,
so an editable debug build or a stray copy cannot stand in for either one.

Every run is a fresh process that loads the committed corpus untimed, then times
three stages of the stage benchmark with the benchmark's mmpdb-parity filters:

* ``analyze`` -- ``Analyzer.analyze()``, its worker count read from
  ``VALLIS_MMPA_ANALYZE_THREADS`` and ``OEMMPA_ANALYZE_THREADS``;
* ``save`` -- creating a DuckDB store, saving the analysis and closing it;
* ``store_read`` -- reopening the store read-only and reading its pairs,
  transforms and series.

For each thread setting, both builds run one discarded warm-up, then alternate
for ``--runs`` runs each. A stage passes when the vallis median is at most
``max(1.03 * oemmpa_median, oemmpa_max)``. The script prints every run and one
verdict per stage and thread setting, and exits 1 if any verdict fails.

Example::

    /private/tmp/mmpa-port/wheel-env/bin/python benchmarks/mmpa/compare_oemmpa.py \\
        --oemmpa-python /private/tmp/mmpa-port/oemmpa-python \\
        --vallis-python /private/tmp/mmpa-port/wheel-env/bin/python
"""

from __future__ import annotations

import argparse
import json
import os
import statistics
import subprocess
import sys
import tempfile
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from time import perf_counter
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
#: The timed stages, in the order a run executes them.
STAGES = ("analyze", "save", "store_read")
#: The builds, in the order each pair of runs executes them.
BUILDS = ("oemmpa", "vallis")
#: How much slower than oemmpa's median a vallis median may be.
TOLERANCE = 1.03
#: Where the plan installs the Release wheel; ``--vallis-root`` overrides it.
DEFAULT_VALLIS_ROOT = Path("/private/tmp/mmpa-port/wheel-env")
#: oemmpa's Release build and the package directory its launcher imports, which
#: holds a byte-identical copy of that build's extension; ``--oemmpa-root``
#: overrides them.
DEFAULT_OEMMPA_ROOTS = (
    Path("/private/tmp/mmpa-port/oemmpa-6.0.0/build-release"),
    Path("/private/tmp/mmpa-port/oemmpa-6.0.0/python/oemmpa"),
)
#: The stage benchmark's filters (mmpdb's index defaults), repeated from head_to_head
#: because the timed children import only the standard library.
MAX_HEAVY_ATOMS = 100
MAX_ROTATABLE_BONDS = 10
MAX_VARIABLE_HEAVIES = 10
#: Both variables are set for both builds; each reads its own.
THREAD_VARIABLES = ("VALLIS_MMPA_ANALYZE_THREADS", "OEMMPA_ANALYZE_THREADS")


def verdict(vallis_runs, oemmpa_runs):
    """Apply the acceptance rule to one stage's timings.

    :param vallis_runs: Seconds of each vallis run.
    :param oemmpa_runs: Seconds of each oemmpa run.
    :returns: ``True`` when the vallis median is at most
        ``max(1.03 * oemmpa_median, oemmpa_max)``.
    """
    return statistics.median(vallis_runs) <= _bound(oemmpa_runs)


def _bound(oemmpa_runs):
    """Return the slowest vallis median the rule accepts against ``oemmpa_runs``."""
    return max(TOLERANCE * statistics.median(oemmpa_runs), max(oemmpa_runs))


def check_loaded_paths(vallis_file, oemmpa_file, vallis_root, oemmpa_roots):
    """Refuse to time extensions loaded from anywhere but the compared installs.

    :param vallis_file: File of the vallis extension the vallis interpreter loaded.
    :param oemmpa_file: File of the oemmpa extension the oemmpa interpreter loaded.
    :param vallis_root: Directory the vallis extension must lie under.
    :param oemmpa_roots: Directories one of which the oemmpa extension must lie under.
    :raises SystemExit: Naming the extension that lies outside its roots.
    """
    checks = (("vallis", vallis_file, (vallis_root,)), ("oemmpa", oemmpa_file, oemmpa_roots))
    for build, loaded, roots in checks:
        resolved = Path(loaded).resolve()
        if not any(resolved.is_relative_to(Path(root).resolve()) for root in roots):
            expected = ", ".join(str(root) for root in roots)
            raise SystemExit(
                f"refusing to time: the {build} extension {loaded} is not under {expected}"
            )


# ---------------------------------------------------------------------------
# Child side: runs in the interpreter of one build and imports only that build.
# ---------------------------------------------------------------------------


@dataclass
class _Build:
    """What a run needs from one build's API."""

    extension: str
    make_analyzer: Callable[[], Any]
    accepted_count: Callable[[Any], int]
    options: Any
    open_store: Callable[[str, bool], Any]
    read_store: Callable[[Any], tuple[Any, Any, Any]]


def _vallis_build():
    from vallis.chem import _mmpa_ext, mmpa

    options = mmpa.QueryOptions()
    options.set_symmetric(False)
    options.set_max_variable_heavies(MAX_VARIABLE_HEAVIES)
    return _Build(
        extension=_mmpa_ext.__file__,
        make_analyzer=mmpa.Analyzer,
        accepted_count=lambda report: report.get_accepted_count(),
        options=options,
        open_store=lambda path, read_only: mmpa.DuckDBStore(path, read_only),
        read_store=lambda store: (
            store.get_pairs(options),
            store.get_transforms(options),
            store.get_series(),
        ),
    )


def _oemmpa_build():
    import oemmpa  # type: ignore[import-not-found]  # only in the oemmpa interpreter

    options = oemmpa._oemmpa.QueryOptions()
    options.SetSymmetric(False)
    options.SetMaxVariableHeavies(MAX_VARIABLE_HEAVIES)
    # oemmpa's store facade wraps every row in a Python object, which vallis's
    # SWIG lists do not; reading through .raw compares the same C++ work.
    return _Build(
        extension=oemmpa._oemmpa.__file__,
        make_analyzer=oemmpa.Analyzer,
        accepted_count=lambda report: report.accepted_count,
        options=options,
        open_store=lambda path, read_only: oemmpa.DuckDBStore(path, read_only=read_only),
        read_store=lambda store: (
            store.raw.GetPairs(options),
            store.raw.GetTransforms(options),
            store.raw.GetSeries(),
        ),
    )


def _read_corpus(path):
    """Return the ``(smiles, id)`` rows of a whitespace SMILES file."""
    with open(path, encoding="utf-8") as handle:
        return [tuple(line.split()[:2]) for line in handle if line.strip()]


def _run_child(build_name, corpus, probe):
    """Time one run of ``build_name`` and return its JSON-ready result.

    :param build_name: ``"vallis"`` or ``"oemmpa"``.
    :param corpus: Whitespace ``SMILES id`` file.
    :param probe: Only report the extension file, without timing anything.
    :returns: ``extension``, and unless probing ``seconds`` per stage and the
        ``counts`` that show both builds did the same work.
    """
    build = _vallis_build() if build_name == "vallis" else _oemmpa_build()
    if probe:
        return {"extension": build.extension}

    analyzer = build.make_analyzer()
    analyzer.configure_fragmentation(
        max_heavy_atoms=MAX_HEAVY_ATOMS, max_rotatable_bonds=MAX_ROTATABLE_BONDS
    )
    report = analyzer.add_molecules(_read_corpus(corpus))

    seconds = {}
    start = perf_counter()
    analyzer.analyze()
    seconds["analyze"] = perf_counter() - start

    with tempfile.TemporaryDirectory(prefix="mmpa-compare-") as directory:
        database = str(Path(directory) / "compare.duckdb")
        start = perf_counter()
        store = build.open_store(database, False)
        store.save_analyzer(analyzer, query_options=build.options)
        del store  # the last reference: closing checkpoints the file
        seconds["save"] = perf_counter() - start

        start = perf_counter()
        store = build.open_store(database, True)
        pairs, transforms, series = build.read_store(store)
        del store
        seconds["store_read"] = perf_counter() - start

    return {
        "extension": build.extension,
        "seconds": seconds,
        "counts": {
            "molecules": build.accepted_count(report),
            "pairs": len(pairs),
            "transforms": len(transforms),
            "series": len(series),
        },
    }


# ---------------------------------------------------------------------------
# Parent side: drives both interpreters and judges the timings.
# ---------------------------------------------------------------------------


def _display_path(path):
    """Show a path inside the repository relative to it, so output names no home."""
    resolved = Path(path).resolve()
    return str(resolved.relative_to(REPO_ROOT)) if resolved.is_relative_to(REPO_ROOT) else str(path)


def _invoke(python, build_name, corpus, threads=None, probe=False):
    """Run this script as a child of ``python`` and return its result."""
    command = [python, "-P", str(Path(__file__).resolve()), "--child", build_name]
    command += ["--corpus", str(corpus)]
    if probe:
        command.append("--probe")
    environment = dict(os.environ)
    # A PYTHONPATH inherited from the caller could put another copy of a
    # package ahead of the install; the oemmpa launcher sets its own.
    environment.pop("PYTHONPATH", None)
    if threads is not None:
        environment.update({name: str(threads) for name in THREAD_VARIABLES})
    completed = subprocess.run(command, env=environment, text=True, capture_output=True)
    if completed.returncode != 0:
        raise SystemExit(
            f"the {build_name} run failed with exit status {completed.returncode}:\n"
            f"{completed.stderr.strip()}"
        )
    return json.loads(completed.stdout.strip().splitlines()[-1])


def _format_run(seconds):
    return "  ".join(f"{stage} {seconds[stage]:.4f} s" for stage in STAGES)


def _measure(pythons, corpus, threads, runs):
    """Time both builds at one thread setting.

    :returns: Seconds per build and stage, one entry per kept run.
    """
    timings = {build: {stage: [] for stage in STAGES} for build in BUILDS}
    counts = {}
    for build in BUILDS:
        result = _invoke(pythons[build], build, corpus, threads)
        print(f"threads {threads} warm-up {build}: {_format_run(result['seconds'])} (discarded)")
        counts[build] = result["counts"]
    if counts["vallis"] != counts["oemmpa"]:
        raise SystemExit(f"the builds did different work: {counts}")
    print(f"threads {threads} counts: {json.dumps(counts['vallis'], sort_keys=True)}")
    for run in range(1, runs + 1):
        for build in BUILDS:
            result = _invoke(pythons[build], build, corpus, threads)
            print(f"threads {threads} run {run} {build}: {_format_run(result['seconds'])}")
            for stage in STAGES:
                timings[build][stage].append(result["seconds"][stage])
    return timings


def _judge(threads, timings):
    """Print one verdict per stage and return whether every stage passed."""
    passed = True
    for stage in STAGES:
        vallis_runs, oemmpa_runs = timings["vallis"][stage], timings["oemmpa"][stage]
        stage_passed = verdict(vallis_runs, oemmpa_runs)
        passed = passed and stage_passed
        print(
            f"threads {threads} {stage}: vallis median {statistics.median(vallis_runs):.4f} s, "
            f"oemmpa median {statistics.median(oemmpa_runs):.4f} s, "
            f"oemmpa max {max(oemmpa_runs):.4f} s, bound {_bound(oemmpa_runs):.4f} s; "
            f"verdict: {'pass' if stage_passed else 'fail'}"
        )
    return passed


def _parse_arguments(argv):
    parser = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    parser.add_argument("--oemmpa-python", help="Interpreter that imports oemmpa 6.0.0.")
    parser.add_argument("--vallis-python", help="Interpreter that imports vallis-chem.")
    parser.add_argument("--runs", type=int, default=5, help="Kept runs per build (default 5).")
    parser.add_argument(
        "--threads", type=int, nargs="+", default=[1, 8], help="Thread settings (default 1 8)."
    )
    parser.add_argument("--corpus", type=Path, default=None, help="Default: the committed fixture.")
    parser.add_argument("--vallis-root", type=Path, default=DEFAULT_VALLIS_ROOT)
    parser.add_argument("--oemmpa-root", type=Path, action="append", default=None)
    # The child side of the protocol; not meant to be called by hand.
    parser.add_argument("--child", choices=BUILDS, help=argparse.SUPPRESS)
    parser.add_argument("--probe", action="store_true", help=argparse.SUPPRESS)
    arguments = parser.parse_args(argv)
    if arguments.child is None:
        if not (arguments.oemmpa_python and arguments.vallis_python):
            parser.error("--oemmpa-python and --vallis-python are required")
        if arguments.runs < 1:
            parser.error("--runs must be at least 1")
    elif arguments.corpus is None:
        parser.error("--child needs --corpus")
    return arguments


def _committed_corpus():
    if __package__ in (None, ""):
        sys.path.insert(0, str(REPO_ROOT))
        from benchmarks.mmpa.corpus import COMMITTED_CORPUS
    else:
        from .corpus import COMMITTED_CORPUS
    return COMMITTED_CORPUS


def main(argv=None):
    """Run the comparison, or one child run when called with ``--child``.

    :returns: 0 when every verdict passes, else 1.
    """
    arguments = _parse_arguments(argv)
    if arguments.child is not None:
        print(json.dumps(_run_child(arguments.child, arguments.corpus, arguments.probe)))
        return 0

    corpus = arguments.corpus or _committed_corpus()
    pythons = {"oemmpa": arguments.oemmpa_python, "vallis": arguments.vallis_python}
    extensions = {
        build: _invoke(pythons[build], build, corpus, probe=True)["extension"] for build in BUILDS
    }
    for build in BUILDS:
        print(f"{build} python: {pythons[build]}")
        print(f"{build} extension: {extensions[build]}")
    check_loaded_paths(
        extensions["vallis"],
        extensions["oemmpa"],
        arguments.vallis_root,
        arguments.oemmpa_root or DEFAULT_OEMMPA_ROOTS,
    )
    print(f"corpus: {_display_path(corpus)} ({len(_read_corpus(corpus))} molecules)")
    print(f"runs: {arguments.runs} per build after one discarded warm-up, alternating builds")

    passed = True
    for threads in arguments.threads:
        timings = _measure(pythons, corpus, threads, arguments.runs)
        passed = _judge(threads, timings) and passed
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
