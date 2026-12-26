"""Time vallis-chem select predicates when OpenEye calls them.

Run it with an interpreter that has vallis-chem installed::

    python benchmarks/select/bench_predicates.py --pdb tests/data/1IGT.pdb

A ``select.Select`` handed to an OpenEye function is a Python adapter that
costs one Python call per atom. Evaluating the selection once into an
``oechem.OEIsAtomMember`` leaves OpenEye to test membership in C++. Each
measure builds its predicate inside the timed region:

- ``adapter_count``: ``oechem.OECount(mol, select.Select(mol, s))``;
- ``adapter_getatoms``: ``list(mol.GetAtoms(select.Select(mol, s)))``;
- ``snapshot_count`` and ``snapshot_getatoms``: the same two with an
  ``oechem.OEIsAtomMember`` built from
  ``select.atom_bond_set(mol, s).GetAtoms()``.

It prints one tab-separated line per measure: name, median wall seconds,
atoms in the molecule, atoms per second (molecule atoms over the median), and
the number of runs. Lines starting with ``#`` carry the run's metadata and the
adapter-to-snapshot time ratios.

Each measure runs once untimed before its timed runs. Results recorded before
that warm-up run was added have none.
"""

from __future__ import annotations

import argparse
import os
import platform
import sys
from collections.abc import Callable
from pathlib import Path
from typing import Any

from openeye import oechem

from vallis.chem import __version__ as vallis_version
from vallis.chem import select

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _timing import measure

SELECTION = "protein and name CA"


def report(name: str, runs: int, atoms: int, func: Callable[[], Any]) -> float:
    """Time ``func`` and print the median wall time on one line.

    :param name: Measure name printed in the first column.
    :param runs: Number of timed runs, after one untimed warm-up run.
    :param atoms: Number of atoms in the molecule, for the rate.
    :param func: Work to time; its result is discarded.
    :returns: The median wall time in seconds.
    """
    wall = measure(func, runs=runs, count=atoms).wall
    print(f"{name}\t{wall:.6f}\t{atoms}\t{atoms / wall:.0f}\t{runs}", flush=True)
    return wall


def main() -> None:
    """Parse the command line and run every measure."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdb", required=True, help="PDB file to benchmark")
    parser.add_argument("--runs", type=int, default=5, help="runs per measure (median is printed)")
    args = parser.parse_args()
    runs = args.runs

    mol = oechem.OEGraphMol()
    ifs = oechem.oemolistream(args.pdb)
    if not oechem.OEReadMolecule(ifs, mol):
        raise SystemExit(f"could not read a molecule from {args.pdb}")
    atoms = mol.NumAtoms()
    sel = SELECTION

    def snapshot() -> Any:
        return oechem.OEIsAtomMember(select.atom_bond_set(mol, sel).GetAtoms())

    print(f"# vallis-chem {vallis_version}, python {platform.python_version()}")
    print(f"# machine {platform.machine()}, {platform.platform()}, cpu count {os.cpu_count()}")
    print(f"# openeye {oechem.OEChemGetVersion()}")
    print(f"# pdb {args.pdb}, atoms {atoms}, selection {sel!r}, runs {runs}")
    print("# columns: measure, median wall s, atoms, atoms per second, runs")

    adapter_count = report(
        "adapter_count", runs, atoms, lambda: oechem.OECount(mol, select.Select(mol, sel))
    )
    adapter_atoms = report(
        "adapter_getatoms", runs, atoms, lambda: list(mol.GetAtoms(select.Select(mol, sel)))
    )
    snapshot_count = report("snapshot_count", runs, atoms, lambda: oechem.OECount(mol, snapshot()))
    snapshot_atoms = report(
        "snapshot_getatoms", runs, atoms, lambda: list(mol.GetAtoms(snapshot()))
    )
    print(f"# adapter/snapshot ratio, count: {adapter_count / snapshot_count:.1f}")
    print(f"# adapter/snapshot ratio, getatoms: {adapter_atoms / snapshot_atoms:.1f}")


if __name__ == "__main__":
    main()
