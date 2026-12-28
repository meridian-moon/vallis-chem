"""Check that vallis-chem writes and reads oemmpa 6.0.0's store format.

The mmpa port keeps oemmpa's DuckDB store format, so a store built by either
package opens in the other. ``tests/python/mmpa/test_oemmpa_store_fixture.py``
checks one direction with a committed store that oemmpa 6.0.0 built; this
script checks the other, once, locally, because it needs oemmpa 6.0.0 in its
own environment:

1. Each package builds a store from the parity fixture,
   ``tests/data/mmpa/surechembl_mmp_fixture.smi``, with the synthetic
   ``pIC50`` of the DuckDB golden fixtures (``5.0 + (i % 7) * 0.1`` for the
   i-th molecule), saved with the default options.
2. Three reads print a snapshot each, as JSON: the summary, every pair and the
   ``pIC50`` rule-environment statistics. oemmpa reads both stores; vallis-chem
   reads its own.
3. Two checks compare the snapshots value by value. Writer parity: oemmpa reads
   the same data from the store vallis-chem built as from the store it built
   itself, so a store that vallis-chem writes incompletely cannot pass merely
   because both packages read it the same way. Reader parity: the two packages
   read the same data from the store vallis-chem built.

The snapshot is also what the oemmpa store fixture's expected JSON holds
(with ``--pair-limit 20``), so the fixture test and this script compare the
same thing. Standard library only at import time; each mode imports its
package inside the interpreter it runs in.

Exit status:

- 0 when both checks agree; the last line is ``store compatibility: ok``.
- 1 when a check finds a difference: one ``differs: <check>.<key>`` line per
  differing JSON key (``writer.pairs[3].transform``, say), then
  ``store compatibility: failed``.
- 2 when there is nothing trustworthy to compare: a step's interpreter fails
  (its error output is passed on), prints something other than a JSON
  snapshot, or reads a snapshot with no summary, pairs or statistics rows.

Example::

    python scripts/migration/check_store_compat.py \\
        --oemmpa-python <oemmpa 6.0.0 interpreter> \\
        --vallis-python .venv/bin/python --workdir <scratch directory>

The internal modes, which the check runs in the two interpreters, can be run
by hand; the second wrote the store fixture's expected JSON::

    python scripts/migration/check_store_compat.py --build <store> --package vallis
    python scripts/migration/check_store_compat.py --snapshot <store> \\
        --package oemmpa --pair-limit 20
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
from collections.abc import Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
PARITY_FIXTURE = REPO_ROOT / "tests" / "data" / "mmpa" / "surechembl_mmp_fixture.smi"
PROPERTY_NAME = "pIC50"
PACKAGES = ("oemmpa", "vallis")
STORE_NAMES = {"oemmpa": "oemmpa-store.duckdb", "vallis": "vallis-chem-store.duckdb"}
# Each check compares two reads, named (reading package, building package).
CHECKS = {
    "writer": (("oemmpa", "oemmpa"), ("oemmpa", "vallis")),
    "reader": (("oemmpa", "vallis"), ("vallis", "vallis")),
}
READS = tuple(dict.fromkeys(read for reads in CHECKS.values() for read in reads))
# A snapshot without these parts would let an empty store compare equal to
# another empty store, so the check refuses it instead.
REQUIRED_PARTS = ("summary", "pairs", "rule_environment_statistics")


def _package(package: str) -> Any:
    """Import one package's mmpa module, in the interpreter that runs a mode.

    :param package: ``oemmpa`` or ``vallis``.
    :returns: ``oemmpa`` or ``vallis.chem.mmpa``.
    """
    if package == "vallis":
        from vallis.chem import mmpa

        return mmpa
    import oemmpa  # type: ignore[import-not-found]

    return oemmpa


def _load_molecules(package: str, smiles_path: Path) -> tuple[Any, list[str], Any]:
    """Load a SMILES file into a new analyzer with one package's API.

    The two packages name the loader and its report's IDs differently (the
    API map's ``add_molecules_from_file`` and ``accepted_ids`` rows), but
    share the rest of the build.

    :param package: ``oemmpa`` or ``vallis``.
    :param smiles_path: Whitespace-separated SMILES and ID per line.
    :returns: The analyzer, the accepted molecule IDs in file order and the
        package's ``DuckDBStore`` class.
    """
    module = _package(package)
    analyzer = module.Analyzer()
    if package == "vallis":
        report = analyzer.add_molecules_from_smiles_file(str(smiles_path))
        accepted_ids = list(report.get_accepted_ids())
    else:
        accepted_ids = analyzer.add_molecules_from_file(str(smiles_path)).accepted_ids
    return analyzer, accepted_ids, module.DuckDBStore


def build_store(package: str, path: Path, smiles_path: Path = PARITY_FIXTURE) -> None:
    """Build a store with one package from a SMILES file and a synthetic property.

    :param package: ``oemmpa`` or ``vallis``.
    :param path: The store to create; an existing file is replaced.
    :param smiles_path: Whitespace-separated SMILES and ID per line.
    """
    analyzer, accepted_ids, store_class = _load_molecules(package, smiles_path)
    # The DuckDB golden fixtures' synthetic property, so the statistics are
    # populated without any proprietary data.
    for index, molecule_id in enumerate(accepted_ids):
        analyzer.add_property(molecule_id, PROPERTY_NAME, 5.0 + (index % 7) * 0.1)
    analyzer.analyze()
    path.unlink(missing_ok=True)
    # Default save options in both packages, as oemmpa's Analyzer.save uses.
    # The store holds the write lock until it is released, which happens when
    # this statement ends.
    store_class(str(path)).save_analyzer(analyzer)


def _read_store(package: str, path: Path, property_name: str) -> tuple[Any, Any, Any]:
    """Read the summary, pairs and statistics with one package's API.

    The two packages name the reads differently (the API map's ``summary`` to
    ``get_summary`` rows), but their collections share ``to_dicts()``.

    :param package: ``oemmpa`` or ``vallis``.
    :param path: The store, opened read-only.
    :param property_name: The property whose statistics are read.
    :returns: The summary as a dict, the pair collection and the statistics
        collection.
    """
    store = _package(package).open_store(str(path), read_only=True)
    if package == "vallis":
        return (
            store.get_summary().to_dict(),
            store.get_pairs(),
            store.get_rule_environment_statistics(property_name),
        )
    return (
        store.summary(),
        store.pairs(),
        store.rule_environment_statistics(property_name),
    )


def _pair_order(row: dict[str, Any]) -> tuple[str, str, str]:
    """Sort pairs by their molecule IDs, then by the whole row for ties.

    :param row: A pair's ``to_dict()``.
    :returns: The sort key.
    """
    return row["source_id"], row["target_id"], json.dumps(row, sort_keys=True)


def read_snapshot(
    package: str,
    path: Path,
    property_name: str = PROPERTY_NAME,
    pair_limit: int | None = None,
) -> dict[str, Any]:
    """Read a store's summary, pairs and statistics as JSON values.

    Pairs are sorted by their molecule IDs and statistics by rule-environment
    ID, so the snapshot does not depend on the order a query returns rows in.
    The result goes through JSON, so it compares equal to a snapshot read back
    from a file.

    :param package: ``oemmpa`` or ``vallis``.
    :param path: The store, opened read-only.
    :param property_name: The property whose statistics are read.
    :param pair_limit: Keep only this many pairs, after sorting; all when None.
    :returns: A dict with ``summary``, ``pairs`` and
        ``rule_environment_statistics``.
    """
    summary, pairs, statistics = _read_store(package, path, property_name)
    pair_rows = sorted(pairs.to_dicts(), key=_pair_order)[:pair_limit]
    statistics_rows = sorted(statistics.to_dicts(), key=lambda row: row["rule_environment_id"])
    snapshot = {
        "summary": summary,
        "pairs": pair_rows,
        "rule_environment_statistics": statistics_rows,
    }
    return json.loads(json.dumps(snapshot))


def _same_scalar(left: Any, right: Any) -> bool:
    """Compare two JSON scalars, counting two NaNs as equal.

    :param left: One value.
    :param right: The other value.
    :returns: Whether they are the same value.
    """
    if isinstance(left, float) and isinstance(right, float) and math.isnan(left):
        return math.isnan(right)
    return type(left) is type(right) and left == right


def differences(left: Any, right: Any, key: str = "") -> list[str]:
    """List the JSON keys whose values differ between two snapshots.

    :param left: One snapshot, or a value inside it.
    :param right: The other.
    :param key: The key path of ``left`` and ``right``; empty at the top.
    :returns: Key paths such as ``summary.pairs`` or ``pairs[3].transform``;
        a list of a different length gives its own path with both lengths.
    """
    if isinstance(left, dict) and isinstance(right, dict):
        found: list[str] = []
        for name in sorted(left.keys() | right.keys()):
            path = f"{key}.{name}" if key else name
            if name not in left or name not in right:
                found.append(path)
            else:
                found.extend(differences(left[name], right[name], path))
        return found
    if isinstance(left, list) and isinstance(right, list):
        if len(left) != len(right):
            return [f"{key} (length {len(left)} != {len(right)})"]
        found = []
        for index, (left_item, right_item) in enumerate(zip(left, right, strict=True)):
            found.extend(differences(left_item, right_item, f"{key}[{index}]"))
        return found
    return [] if _same_scalar(left, right) else [key]


def report(comparisons: Mapping[str, tuple[Any, Any]]) -> int:
    """Print the differing keys of each check and the verdict line.

    :param comparisons: Maps a check's name to its two snapshots; the name
        prefixes the check's differing keys.
    :returns: 0 when every check agrees, 1 otherwise.
    """
    found = [
        key for name, (left, right) in comparisons.items() for key in differences(left, right, name)
    ]
    for key in found:
        print(f"differs: {key}")
    print(f"store compatibility: {'failed' if found else 'ok'}")
    return 1 if found else 0


def _run(python: Path, *arguments: str) -> str | None:
    """Run this script in another interpreter.

    :param python: The interpreter.
    :param arguments: This script's arguments.
    :returns: The standard output, or None when the run failed (its error
        output is then printed).
    """
    command = [str(python), str(Path(__file__).resolve()), *arguments]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    if result.returncode != 0:
        print(f"{' '.join(command)} exited {result.returncode}", file=sys.stderr)
        sys.stderr.write(result.stderr)
        return None
    return result.stdout


def _child_snapshot(python: Path, package: str, store: Path) -> dict[str, Any] | None:
    """Read a store's snapshot in another interpreter and check it has rows.

    :param python: The interpreter.
    :param package: The package it reads with.
    :param store: The store.
    :returns: The snapshot, or None when the run failed, printed something
        other than a JSON snapshot, or read no summary, pairs or statistics
        rows (the reason is then printed).
    """
    output = _run(python, "--snapshot", str(store), "--package", package)
    if output is None:
        return None
    read = f"{package} reading {store.name}"
    try:
        snapshot = json.loads(output)
    except json.JSONDecodeError:
        snapshot = None
    if not isinstance(snapshot, dict):
        print(f"{read} printed no JSON snapshot:", file=sys.stderr)
        sys.stderr.write(output)
        return None
    missing = [name for name in REQUIRED_PARTS if not snapshot.get(name)]
    if missing:
        print(f"{read} found no {' and no '.join(missing)}", file=sys.stderr)
        return None
    return snapshot


def check(oemmpa_python: Path, vallis_python: Path, workdir: Path) -> int:
    """Build a store with each package and run the writer and reader checks.

    :param oemmpa_python: An interpreter that imports oemmpa 6.0.0.
    :param vallis_python: An interpreter that imports vallis-chem.
    :param workdir: Where the stores are written.
    :returns: The exit status.
    """
    workdir.mkdir(parents=True, exist_ok=True)
    pythons = {"oemmpa": oemmpa_python, "vallis": vallis_python}
    stores = {package: workdir / STORE_NAMES[package] for package in PACKAGES}
    # The builds write different files and the reads open the stores
    # read-only, so the interpreters of each stage run at the same time.
    with ThreadPoolExecutor() as pool:
        builds = pool.map(
            lambda package: _run(
                pythons[package], "--build", str(stores[package]), "--package", package
            ),
            PACKAGES,
        )
        if None in list(builds):
            return 2
        results = pool.map(
            lambda read: _child_snapshot(pythons[read[0]], read[0], stores[read[1]]), READS
        )
        snapshots = {
            read: snapshot
            for read, snapshot in zip(READS, results, strict=True)
            if snapshot is not None
        }
    if len(snapshots) != len(READS):
        return 2
    for (reader, writer), snapshot in snapshots.items():
        print(
            f"{reader} reading {STORE_NAMES[writer]}: "
            f"{snapshot['summary']['compounds']} compounds, {len(snapshot['pairs'])} pairs, "
            f"{len(snapshot['rule_environment_statistics'])} {PROPERTY_NAME} statistics rows"
        )
    return report(
        {name: (snapshots[left], snapshots[right]) for name, (left, right) in CHECKS.items()}
    )


def _parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    """Parse the command line.

    :param argv: Arguments without the program name, or ``None`` for ``sys.argv``.
    :returns: The parsed arguments.
    """
    parser = argparse.ArgumentParser(
        description="Build a store with oemmpa 6.0.0 and one with vallis-chem from the "
        "same input. Writer parity: oemmpa reads the same summary, pairs and "
        "rule-environment statistics from both. Reader parity: both packages read the "
        "same from the vallis-chem store. Exit 0 with the last line 'store "
        "compatibility: ok', 1 with 'differs: <check>.<key>' lines when a check finds a "
        "difference, 2 when a step fails or reads an empty snapshot.",
    )
    parser.add_argument("--oemmpa-python", type=Path, help="interpreter that imports oemmpa")
    parser.add_argument("--vallis-python", type=Path, help="interpreter that imports vallis-chem")
    parser.add_argument("--workdir", type=Path, help="directory for the store")
    parser.add_argument("--build", type=Path, metavar="STORE", help="internal: build STORE")
    parser.add_argument(
        "--snapshot", type=Path, metavar="STORE", help="internal: print STORE's snapshot as JSON"
    )
    parser.add_argument(
        "--package", choices=PACKAGES, help="the package --build or --snapshot uses"
    )
    parser.add_argument("--pair-limit", type=int, help="pairs --snapshot keeps (default all)")
    args = parser.parse_args(argv)
    for flag, value in (("--build", args.build), ("--snapshot", args.snapshot)):
        if value is not None and args.package is None:
            parser.error(f"{flag} needs --package")
    if args.build is None and args.snapshot is None:
        missing = [
            flag
            for flag, value in (
                ("--oemmpa-python", args.oemmpa_python),
                ("--vallis-python", args.vallis_python),
                ("--workdir", args.workdir),
            )
            if value is None
        ]
        if missing:
            parser.error(f"the following arguments are required: {', '.join(missing)}")
    return args


def main(argv: Sequence[str] | None = None) -> int:
    """Run the check, or one of its internal modes, and return the exit status.

    :param argv: Arguments without the program name, or ``None`` for ``sys.argv``.
    :returns: 0 when both checks agree, 1 when a check finds a difference, 2 when
        a step fails or reads an empty snapshot.
    """
    args = _parse_args(argv)
    if args.build is not None:
        build_store(args.package, args.build)
        return 0
    if args.snapshot is not None:
        snapshot = read_snapshot(args.package, args.snapshot, pair_limit=args.pair_limit)
        json.dump(snapshot, sys.stdout, indent=2, sort_keys=True)
        sys.stdout.write("\n")
        return 0
    return check(args.oemmpa_python, args.vallis_python, args.workdir)


if __name__ == "__main__":
    sys.exit(main())
